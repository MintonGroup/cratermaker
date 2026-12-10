import tempfile
import unittest
from pathlib import Path

import numpy as np
import pytest
from uxarray import INT_FILL_VALUE

from cratermaker import Rng, Simulation, Surface, Target
from cratermaker.bindings import surface_bindings
from cratermaker.components.surface.hireslocal import HiResLocalSurface
from cratermaker.utils.general_utils import normalize_coords
from cratermaker.utils.montecarlo_utils import get_random_location

surfacetypes = Surface.available()
gridlevel = 4
target = Target(name="Moon")
pix = target.radius / 10.0
local_location = (0, 0)
local_radius = pix * 2
superdomain_scale_factor = 100
surface_args = {
    "icosphere": {
        "grid_level": gridlevel,
    },
    "arbitrary_resolution": {"resolution": pix},
    "hireslocal": {
        "resolution": pix,
        "local_location": local_location,
        "local_radius": local_radius,
        "superdomain_scale_factor": superdomain_scale_factor,
    },
    "datasurface": {
        "local_location": local_location,
        "local_radius": local_radius,
        "resolution": pix,
        "superdomain_scale_factor": superdomain_scale_factor,
    },
}

PDS_LOLA_TEST_DEM_URL = (
    "https://pds-geosciences.wustl.edu/lro/lro-l-lola-3-rdr-v1/"
    "lrolol_1xxx/data/lola_gdr/cylindrical/float_img/ldem_4_float.xml"
)

for surface_type in surface_args:
    surface_args[surface_type]["ask_overwrite"] = False


def _offline_surface_args(name: str, simdir: str | Path) -> dict:
    args = dict(surface_args[name])
    if name == "datasurface":
        root = Path(simdir)
        root.mkdir(parents=True, exist_ok=True)
        dem_path = TestOfflineDataSurfaceAndComposer._write_synthetic_dem(root / "synthetic_moon.tif")
        args["dem_file_list"] = [dem_path]
        args["superdomain_dem_file"] = dem_path
    return args


class TestSurface(unittest.TestCase):
    @pytest.fixture(autouse=True)
    def _pass_fixtures(self, capsys):
        self.capsys = capsys

    def test_initialize_surface(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            # Initializing it first should run the mesh generator
            surface = Surface(sim_dir=simdir, grid_level=gridlevel, target=target, reset=True)
            del surface

            # Try initializing the surface again with the same parameters. This should find the existing grid file and load it
            surface = Surface(sim_dir=simdir, grid_level=gridlevel, target=target, reset=False)

            # Test regridding if the parameters change
            n_face_orig = surface.uxgrid.n_face
            del surface

            surface = Surface(
                sim_dir=simdir,
                grid_level=gridlevel - 1,
                target=target,
                reset=False,
            )
            self.assertGreater(n_face_orig, surface.uxds.uxgrid.n_face)
            del surface

            # Test different target values
            surface = Surface(
                sim_dir=simdir,
                grid_level=gridlevel,
                target=Target(name="Mars"),
                reset=False,
            )
            del surface

            surface = Surface(sim_dir=simdir, grid_level=gridlevel, target="Mercury", reset=False)
            del surface

            # Test bad values
            with self.assertRaises(TypeError):
                Surface(sim_dir=simdir, grid_level=gridlevel, target=1, reset=False)
            with self.assertRaises(ValueError):
                Surface(
                    sim_dir=simdir,
                    grid_level=gridlevel,
                    target="Arrakis",
                    reset=False,
                )
            with self.assertRaises(ValueError):
                Surface(
                    sim_dir=simdir,
                    grid_level=gridlevel,
                    target=Target(name="Salusa Secundus"),
                    reset=False,
                )
        return

    def test_update_elevation(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, grid_level=gridlevel, target=target, reset=True)
            rng = np.random.default_rng(42)
            # Test with valid elevation data
            new_elev = rng.random(surface.uxds.uxgrid.n_node)  # Generate deterministic elevation data
            surface.update_elevation(new_elev)

            # Test with invalid elevation data (wrong size)
            new_elev = rng.random(surface.uxds.uxgrid.n_node + 1)  # Incorrect size

            # Expect ValueError for incorrect size
            with self.assertRaises(ValueError):
                surface.update_elevation(new_elev)

            surface.update_elevation(0.0, overwrite=True)

            # Check if the elevation data is set to zero
            np.testing.assert_array_equal(
                surface.uxds["node_elevation"].values,
                np.zeros(surface.uxds.uxgrid.n_node),
            )
            np.testing.assert_array_equal(
                surface.uxds["face_elevation"].values,
                np.zeros(surface.uxds.uxgrid.n_face),
            )

        return

    def test_calculate_haversine_distance(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            # Example coordinates (lat/lon in radians)
            reference_location = (0, 0)  # Equator, prime meridian
            locations = [(90, 0)]  # 90 degrees East, equator
            surface = Surface(sim_dir=simdir, grid_level=gridlevel, target="Earth", reset=True)

            # Known distance should be 1/4 the circumference of the Earth
            expected_distance = np.pi * surface.radius / 2
            calculated_distance = surface.compute_distances(reference_location, locations)[0]

            # Compare the expected and calculated distances
            self.assertAlmostEqual(calculated_distance, expected_distance, places=1)

    def test_get_face_distance(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, grid_level=gridlevel, target=target, reset=True)

            location = get_random_location(rng=Rng(seed=42))[0]
            lon = location[0]
            lat = location[1]

            # Convert important points to radians
            north = (lon, lat + 90)
            south = (lon, lat - 90)
            antipode = (lon - 180, -lat)

            north = normalize_coords(north)
            south = normalize_coords(south)
            antipode = normalize_coords(antipode)

            north_idx = surface.find_nearest_face(north)
            south_idx = surface.find_nearest_face(south)
            antipode_idx = surface.find_nearest_face(antipode)

            north_distance = surface.target.radius * np.pi / 2
            south_distance = surface.target.radius * np.pi / 2
            antipode_distance = surface.target.radius * np.pi
            delta = 2 * pix

            # Test distances
            distances, _ = surface.calculate_face_and_node_distances(location)
            self.assertAlmostEqual(
                distances[north_idx],
                north_distance,
                delta=delta,
                msg=f"North face distance ratio: {distances[north_idx].item() / north_distance}",
            )
            self.assertAlmostEqual(
                distances[south_idx],
                south_distance,
                delta=delta,
                msg=f"South face distance ratio: {distances[south_idx].item() / south_distance}",
            )
            self.assertAlmostEqual(
                distances[antipode_idx],
                antipode_distance,
                delta=delta,
                msg=f"Antipode face distance ratio: {distances[antipode_idx].item() / antipode_distance}",
            )

    def test_get_node_distance(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, grid_level=gridlevel, target=target, reset=True)

            location = get_random_location(rng=Rng(seed=42))[0]
            lon = location[0]
            lat = location[1]

            # Convert important points to radians
            north = (lon, lat + 90)
            south = (lon, lat - 90)
            antipode = (lon + 180, -lat)

            north = normalize_coords(north)
            south = normalize_coords(south)
            antipode = normalize_coords(antipode)

            north_idx = surface.find_nearest_node(north)
            south_idx = surface.find_nearest_node(south)
            antipode_idx = surface.find_nearest_node(antipode)

            north_distance = surface.target.radius * np.pi / 2
            south_distance = surface.target.radius * np.pi / 2
            antipode_distance = surface.target.radius * np.pi
            delta = 2 * pix

            # Test distances
            _, node_distances = surface.calculate_face_and_node_distances(location)
            self.assertAlmostEqual(
                node_distances[north_idx],
                north_distance,
                delta=delta,
                msg=f"North node distance ratio: {node_distances[north_idx].item() / north_distance}",
            )
            self.assertAlmostEqual(
                node_distances[south_idx],
                south_distance,
                delta=delta,
                msg=f"South node distance ratio: {node_distances[south_idx].item() / south_distance}",
            )
            self.assertAlmostEqual(
                node_distances[antipode_idx],
                antipode_distance,
                delta=delta,
                msg=f"Antipode node distance ratio: {node_distances[antipode_idx].item() / antipode_distance}",
            )

    def test_calculate_initial_bearing(self):
        # Example coordinates (lat/lon in radians)
        reference_location = (0, 0)
        locations = [(90, 0)]

        # The bearing from (0, 0) to (90, 0) should be 90 degrees
        expected_bearing = 90.0

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, grid_level=gridlevel, target=target, reset=True)
            calculated_bearing = surface.compute_bearings(locations=locations, reference_location=reference_location).item()

            # Compare the expected and calculated bearings
            self.assertAlmostEqual(calculated_bearing, expected_bearing, places=1)

    def test_compute_location_from_distance_bearing(self):
        # Example coordinates (lat/lon in radians)
        reference_locations = [(0, 0), (180, 0), (270, 0), (0, 90), (0, -90), (45, 45)]
        reference_locations = [(0, 0), (180, 0), (270, 0), (0, 89.99), (0, -89.99), (45, 45)]
        distances = np.array([1.0, 1.0e3, 1.0e4])
        bearings = np.array([0, 45, 90, 135, 180, 225, 270, 315])

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, grid_level=gridlevel, target=target, reset=True)
            for reference_location in reference_locations:
                for distance in distances:
                    dist_arr = np.full_like(bearings, distance)
                    computed_locations = surface.compute_location_from_distance_bearing(
                        reference_location=reference_location, distances=dist_arr, bearings=bearings
                    )
                    computed_distances = surface.compute_distances(
                        reference_location=reference_location, locations=computed_locations
                    )
                    computed_bearings = surface.compute_bearings(
                        reference_location=reference_location, locations=computed_locations
                    )

                    # Compare the expected and calculated locations
                    np.testing.assert_array_almost_equal(
                        computed_distances,
                        dist_arr,
                        decimal=5,
                        err_msg=f"Center location: {reference_location}, Distance: {distance}, Distance differences: {computed_distances - dist_arr}",
                    )
                    np.testing.assert_array_almost_equal(
                        computed_bearings,
                        bearings,
                        decimal=5,
                        err_msg=f"Center location: {reference_location}, Distance: {distance}, Bearing differences: {computed_bearings - bearings}",
                    )

    def test_get_random_on_face(self):
        # Tests that the random location is within the face we expect
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(sim_dir=simdir, grid_level=gridlevel, target=target, seed=42, reset=True)
            n_per_face = 10
            for original_face_index in range(surface.n_face):
                for _ in range(n_per_face):
                    location = surface.get_random_location_on_face(face_index=original_face_index)
                    new_face_index = surface.find_nearest_face(location.item())
                    neighbors = surface.face_face_connectivity[new_face_index].tolist()
                    neighbors.append(new_face_index)
                    self.assertIn(
                        original_face_index,
                        neighbors,
                        msg=f"Face {original_face_index} not found in neighbors of face {new_face_index}",
                    )

    def test_face_surface_values(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            # Tests that the face_surface generates the correct values
            surface = Surface(sim_dir=simdir, grid_level=gridlevel, target=target, reset=True)
            total_area_1 = surface.uxgrid.calculate_total_face_area()
            total_area_2 = surface.face_area.sum().item()
            ratio = np.sqrt(total_area_2 / total_area_1) / target.radius
            self.assertAlmostEqual(ratio, 1.0, places=2)
            self.assertAlmostEqual(total_area_2 / (4 * np.pi * target.radius**2), 1.0, places=2)

    def test_generate_grid(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            for name in surface_args:
                sub_simdir = Path(simdir) / name
                surface = Surface(name, sim_dir=sub_simdir, **_offline_surface_args(name, sub_simdir))
                self.assertTrue(Path(surface.grid_file).exists())

        return

    def test_add_data(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            test_value = 76.0
            surface = Surface(sim_dir=simdir, grid_level=gridlevel, target=target, reset=True)
            region = surface.extract_region(location=(0, 0), region_radius=100e3)

            for obj, uxds in zip([surface, region], [surface.uxds, region.surface.uxds], strict=False):
                surface.reset()
                obj.add_data(
                    name="test_data",
                    long_name="data for testing",
                    units="furlongs per fortnight",
                    data=test_value,
                )
                n_face = obj.n_face
                n_node = obj.n_node
                face_indices = obj.face_indices
                node_indices = obj.node_indices
                # Test that the attributes were added correctly
                self.assertIn("test_data", uxds)
                self.assertEqual(uxds["test_data"].long_name, "data for testing")
                self.assertEqual(uxds["test_data"].units, "furlongs per fortnight")
                np.testing.assert_array_equal(
                    uxds["test_data"].sel(n_face=face_indices).values,
                    np.full(n_face, test_value),
                )
                assert hasattr(obj, "test_data")
                obj.add_data(
                    name="test_data",
                    data=-test_value,
                    long_name="this should be ignored",
                    units="slug angstrom² / fortnight^2",
                    overwrite=True,
                )
                # test that the attributes were ignored but the data was added
                self.assertIn("test_data", uxds)
                self.assertEqual(uxds["test_data"].long_name, "data for testing")
                self.assertEqual(uxds["test_data"].units, "furlongs per fortnight")
                np.testing.assert_array_equal(
                    uxds["test_data"].sel(n_face=face_indices).values,
                    np.full(n_face, -test_value),
                )

                # Add scalar node data
                obj.add_data(name="scalar_node", data=test_value, isfacedata=False)
                self.assertIn("scalar_node", uxds)
                assert hasattr(obj, "scalar_node")
                np.testing.assert_array_equal(
                    uxds["scalar_node"].data[node_indices],
                    np.full(n_node, test_value),
                )

                # Add array face data
                data_array = np.arange(n_face)
                obj.add_data(name="array_face", data=data_array)
                assert hasattr(obj, "array_face")
                np.testing.assert_array_equal(uxds["array_face"].sel(n_face=face_indices).values, data_array)

                # Overwrite behavior
                obj.add_data(name="array_face", data=np.ones(n_face), overwrite=False)
                np.testing.assert_array_equal(
                    uxds["array_face"].sel(n_face=face_indices).values,
                    data_array + 1,
                )

                obj.add_data(name="array_face", data=np.zeros(n_face), overwrite=True)
                np.testing.assert_array_equal(
                    uxds["array_face"].sel(n_face=face_indices).values,
                    np.zeros(n_face),
                )

    def test_diffusion(self):
        def initial_elevation(r, h0, sigma):
            return h0 * np.exp(-(r**2) / (2 * sigma**2))

        def analytical_elevation(r, h0, sigma, kappa):
            variance_t = sigma**2 + 2 * kappa
            return h0 * (sigma**2 / variance_t) * np.exp(-(r**2) / (2 * variance_t))

        local_radius = 2000.0
        pix = 10.0
        local_location = (0, 0)
        h0 = 100.0
        sigma = 200.0
        kdiff = 20000.0

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                local_location=local_location,
                resolution=pix,
                local_radius=local_radius,
            )

            region_view = sim.surface.local
            rvals = region_view.face_distance

            # Initial elevation setup
            h_initial = initial_elevation(rvals, h0, sigma)
            region_view.update_elevation(h_initial)

            # Compute the analytical solution result after
            h_analytical = analytical_elevation(rvals, h0, sigma, kdiff)
            hnorm = h_analytical.max()
            h_analytical /= hnorm  # Normalize the elevations so that the maximum expected value is 1.0
            region_view.apply_diffusion(kdiff, model="linear")
            h_numerical = region_view.face_elevation / hnorm
            np.testing.assert_array_almost_equal(
                h_analytical, h_numerical, decimal=2, err_msg="Diffusion did not match analytical solution"
            )

    def test_transport_length_diffusion(self):
        """
        Transport-length diffusion conserves volume and degrades steep topography faster than linear diffusion.

        It is linear diffusion when the critical slope is very steep.
        """
        h0 = 300.0
        sigma = 250.0  # flanks up to about 0.73, close to the default critical slope of 0.8
        kdiff = 5000.0

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir, surface="hireslocal", local_location=(0, 0), resolution=20.0, local_radius=2000.0
            )
            region = sim.surface.local
            area = region.face_area
            h_initial = h0 * np.exp(-(region.face_distance**2) / (2 * sigma**2))

            def diffuse(**kwargs):
                region.update_elevation(h_initial - region.face_elevation)
                region.apply_diffusion(kdiff, track_regolith=False, **kwargs)
                return np.array(region.face_elevation)

            h_linear = diffuse(model="linear")
            h_tl = diffuse()
            h_nearly_linear = diffuse(model="transport_length", critical_slope_angle=89.999)

            for h in (h_linear, h_tl, h_nearly_linear):
                assert abs(np.sum((h - h_initial) * area)) < 1e-10 * np.sum(np.abs(h - h_initial) * area)
            # The nonlinear flux degrades the steep hill faster than linear diffusion
            assert h_tl.max() < h_linear.max() - 1.0
            np.testing.assert_allclose(h_nearly_linear, h_linear, atol=1e-6 * h0)

            with pytest.raises(ValueError):
                region.apply_diffusion(kdiff, model="nonlinear")

    def test_extract_region_matches_numpy_reference(self):
        """The Rust region builders must reproduce the original NumPy construction of a region and its local connectivity."""
        from uxarray import INT_FILL_VALUE

        def unique_valid(a):
            u = np.unique(a)
            return u[u != INT_FILL_VALUE]

        def remap(conn, rows, values, total):
            subset = conn[rows]
            lookup = np.full(total, -1, dtype=np.int64)
            lookup[values] = np.arange(values.size)
            valid = (subset != INT_FILL_VALUE) & (subset >= 0) & (subset < total)
            mapped = lookup[np.where(valid, subset, 0)]
            out = np.full_like(subset, INT_FILL_VALUE)
            keep = valid & (mapped >= 0)
            out[keep] = mapped[keep]
            return out

        def reference(s, seed):
            edges = unique_valid(s.face_edge_connectivity[seed])
            nodes = unique_valid(s.face_node_connectivity[seed])
            faces = unique_valid(
                np.concatenate(
                    (
                        np.ravel(seed),
                        s.face_face_connectivity[seed].ravel(),
                        s.node_face_connectivity[nodes].ravel(),
                        s.edge_face_connectivity[edges].ravel(),
                    )
                )
            )
            nodes = unique_valid(s.face_node_connectivity[faces])
            return faces, nodes, edges

        def check_region(s, region, ref):
            for got, expected in zip((region.face_indices, region.node_indices, region.edge_indices), ref, strict=True):
                np.testing.assert_array_equal(got, expected)
            f, n, e = ref
            expected_conn = {
                "face_edge_connectivity": remap(s.face_edge_connectivity, f, e, s.n_edge),
                "face_node_connectivity": remap(s.face_node_connectivity, f, n, s.n_node),
                "face_face_connectivity": remap(s.face_face_connectivity, f, f, s.n_face),
                "node_face_connectivity": remap(s.node_face_connectivity, n, f, s.n_face),
                "edge_face_connectivity": remap(s.edge_face_connectivity, e, f, s.n_face),
                "edge_node_connectivity": remap(s.edge_node_connectivity, e, n, s.n_node),
            }
            for name, expected in expected_conn.items():
                np.testing.assert_array_equal(getattr(region, name), expected, err_msg=name)

        rng = Rng(42)
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            s = Surface(sim_dir=simdir, grid_level=5, target=target)
            for radius in [1.0, 50e3, 150e3, 400e3, 1000e3]:
                for _ in range(5):
                    loc = get_random_location(rng=rng)[0]
                    location = (float(loc["lon"]), float(loc["lat"]))
                    region = s.extract_region(location=location, region_radius=radius, at_least_one_face=True)
                    seed = s.face_tree.query_radius(np.asarray(location), np.rad2deg(radius / s.radius))
                    if len(seed) == 0:
                        seed = np.array([s.find_nearest_face(location)])
                    check_region(s, region, reference(s, np.asarray(seed)))

                    # A subregion is a fast path to the same result as extracting a smaller region at the same center
                    sub_radius = 0.5 * radius
                    sub = region.extract_subregion(sub_radius)
                    direct = s.extract_region(location=location, region_radius=sub_radius)
                    if direct is None:
                        self.assertIsNone(sub)
                    else:
                        self.assertIsNotNone(sub)
                        expected = (direct.face_indices, direct.node_indices, direct.edge_indices)
                        check_region(s, sub, expected)
                        sub_seed = region.face_indices[region.face_distance <= sub_radius]
                        check_region(s, sub, reference(s, sub_seed))

    def test_export(self):

        # Test a non-continguous set of save intervals
        save_intervals = [0, 1, 2, 4]

        # Export argument test cases
        export_args_list = [
            {
                "driver": "GPKG",
                "interval": None,
            },
            {
                "driver": "VTK",
                "interval": None,
            },
            {
                "driver": "ESRI Shapefile",
                "interval": None,
            },
            {
                "driver": "VTK",
                "interval": 0,
            },
            {
                "driver": "VTK",
                "interval": 4,
            },
            {
                "driver": "VTK",
                "interval": -1,
            },
        ]

        # Expected output files:
        expected_file_list = [
            [f"surface{i:06d}.gpkg" for i in save_intervals],
            [f"surface{i:06d}.vtp" for i in save_intervals] + ["grid.vtp"],
            [f"surface{i:06d}.shp" for i in save_intervals]
            + [f"surface{i:06d}.shx" for i in save_intervals]
            + [f"surface{i:06d}.dbf" for i in save_intervals]
            + [f"surface{i:06d}.cpg" for i in save_intervals]
            + [f"surface{i:06d}.prj" for i in save_intervals],
            [f"surface{export_args_list[3]['interval']:06d}.vtp"] + ["grid.vtp"],
            [f"surface{export_args_list[4]['interval']:06d}.vtp"] + ["grid.vtp"],
            [f"surface{save_intervals[-1]:06d}.vtp"] + ["grid.vtp"],
        ]

        hireslocal_extra_files_list = [
            [f"local_surface{i:06d}.gpkg" for i in save_intervals],
            [f"local_surface{i:06d}.vtp" for i in save_intervals] + ["local_grid.vtp"],
            [f"local_surface{i:06d}.shp" for i in save_intervals]
            + [f"local_surface{i:06d}.shx" for i in save_intervals]
            + [f"local_surface{i:06d}.dbf" for i in save_intervals]
            + [f"local_surface{i:06d}.cpg" for i in save_intervals]
            + [f"local_surface{i:06d}.prj" for i in save_intervals],
            [f"local_surface{export_args_list[3]['interval']:06d}.vtp"] + ["local_grid.vtp"],
            [f"local_surface{export_args_list[4]['interval']:06d}.vtp"] + ["local_grid.vtp"],
            [f"local_surface{save_intervals[-1]:06d}.vtp"] + ["local_grid.vtp"],
        ]

        for surface_name in surfacetypes:
            for i, export_args in enumerate(export_args_list):
                with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                    surface_dir = Path(simdir) / "surface"
                    if surface_dir.exists():
                        for f in surface_dir.iterdir():
                            f.unlink()

                    surface = Surface(surface=surface_name, sim_dir=simdir, **_offline_surface_args(surface_name, simdir))
                    for interval in save_intervals:
                        surface.save(interval=interval)

                    expected_files = expected_file_list[i].copy()
                    if isinstance(surface, HiResLocalSurface):
                        expected_files += hireslocal_extra_files_list[i]
                        surface.export(**export_args, superdomain=True)
                    else:
                        surface.export(**export_args)
                    for file in expected_files:
                        output_file = surface.export_dir / file
                        if not output_file.exists():
                            raise FileNotFoundError(f"{surface_name} test {i}: Expected output file not created: {output_file}")




class TestLocationValidation(unittest.TestCase):
    def test_latitude_guard_and_poles(self):
        from cratermaker.utils.general_utils import normalize_coords, validate_and_normalize_location

        # A latitude beyond +/-90 degrees (e.g. swapped longitude and latitude) is an error
        with self.assertRaises(ValueError):
            validate_and_normalize_location((-74.66, 132.85))
        # A location exactly at a pole is moved just off it
        self.assertEqual(validate_and_normalize_location((0.0, 90.0)), (0.0, 89.99999))
        self.assertEqual(validate_and_normalize_location((10.0, -90.0)), (10.0, -89.99999))
        self.assertEqual(validate_and_normalize_location((370.0, 45.0)), (10.0, 45.0))
        # Computed points past a pole are reflected, with the longitude kept within [-180, 180)
        lon, lat = normalize_coords((-74.66, 132.85))
        self.assertTrue(-180.0 <= lon < 180.0)
        self.assertAlmostEqual(lat, 47.15)



class TestHiResLocalGrid(unittest.TestCase):
    def test_grid_independent_of_seed_and_morphology(self):
        """The superdomain is sized with the nominal basicmoon crater, so the grid is the same for any seed or morphology."""
        import tempfile

        import cratermaker

        grids = []
        for morphology, seed in (("realmoon", 5), ("realmoon", 6), ("basicmoon", 7)):
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                sim = cratermaker.Simulation(
                    sim_dir=simdir, surface="hireslocal", morphology=morphology, local_location=(0, 0), local_radius=30e3,
                    resolution=1000.0, overwrite=True, seed=seed, save_observed=False, save_emplaced=False,
                )
                grids.append((sim.surface.superdomain_scale_factor, sim.surface.n_face, np.asarray(sim.surface.face_area).copy()))
        for g in grids[1:]:
            self.assertEqual(g[0], grids[0][0])
            self.assertEqual(g[1], grids[0][1])
            np.testing.assert_array_equal(g[2], grids[0][2])


class TestGeoTiffExport(unittest.TestCase):
    def test_export_geotiff(self):
        """Exporting a hireslocal surface to GeoTIFF writes the face elevation of the local region."""
        import rasterio

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir, surface="hireslocal", resolution=200.0, local_radius=10e3, local_location=(0, 0),
                overwrite=True, seed=1, save_observed=False, save_emplaced=False,
            )
            sim.emplace(diameter=5e3, location=(0, 0))
            sim.save()
            sim.surface.export(driver="GeoTIFF")
            files = list(Path(simdir).rglob("*.tif"))
            self.assertEqual(len(files), 1)
            with rasterio.open(files[0]) as src:
                elevation = src.read(1)
            self.assertGreater(np.sum(np.isfinite(elevation)), 1000)
            self.assertLess(np.nanmin(elevation), -100.0)


class TestRaster(unittest.TestCase):
    def test_is_global(self):
        """A uniform global mesh is global; a hireslocal surface is not."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(sim_dir=simdir, surface="icosphere", grid_level=4, overwrite=True)
            self.assertTrue(sim.surface.is_global)
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir, surface="hireslocal", resolution=1000.0, local_radius=10e3, local_location=(0, 0),
                overwrite=True,
            )
            self.assertFalse(sim.surface.is_global)

    def test_raster_follows_the_faces(self):
        """Each pixel of a local raster takes the elevation of its face; the pixel-to-face map is reused, the values are not."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir, surface="hireslocal", resolution=500.0, local_radius=10e3, local_location=(0, 0),
                overwrite=True, seed=1,
            )
            region = sim.surface.local
            region.update_elevation(np.arange(region.n_face, dtype=np.float64), overwrite=True)
            raster, extent, transform, crs = region.to_raster()
            # Every face of the region shows in the raster, with its own elevation (here its index)
            values = raster[np.isfinite(raster)]
            self.assertTrue(np.array_equal(values, np.round(values)))
            self.assertGreaterEqual(len(np.unique(values)), 0.9 * region.n_face)
            # A new elevation shows in the next raster, drawn with the cached map
            region.update_elevation(np.full(region.n_face, 7.0), overwrite=True)
            again, *_ = region.to_raster()
            self.assertTrue(np.all(again[np.isfinite(again)] == 7.0))
            self.assertTrue(np.array_equal(np.isfinite(raster), np.isfinite(again)))

    def test_dual_mesh(self):
        """The display mesh is the dual of the mesh: a point at each face center, raised by the face's elevation."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir, surface="hireslocal", resolution=500.0, local_radius=10e3, local_location=(0, 0),
                overwrite=True, seed=1,
            )
            region = sim.surface.local
            region.update_elevation(np.linspace(-100.0, 100.0, region.n_face), overwrite=True)
            mesh = region.to_vtk_dual_mesh()
            self.assertEqual(mesh.n_points, region.n_face)
            # Every face of the region is a corner of some polygon of the dual (the faces around each interior node)
            corners = mesh.irregular_faces if hasattr(mesh, "irregular_faces") else None
            used = np.unique(np.concatenate(corners)) if corners is not None else np.unique(mesh.faces)
            self.assertGreater(len(used), 0.95 * region.n_face)
            self.assertGreater(mesh.n_cells, 0.9 * region.n_face)
            radius = np.linalg.norm(mesh.points, axis=1)
            face_radius = np.linalg.norm(np.c_[region.face_x, region.face_y, region.face_z], axis=1)
            np.testing.assert_allclose(radius - face_radius, region.face_elevation, atol=1e-6)
            np.testing.assert_array_equal(mesh.point_data["face_elevation"], region.face_elevation)


class TestNoise(unittest.TestCase):
    def test_noise_height(self):
        """The relief applied by apply_noise is of the order of noise_height, in meters."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(sim_dir=simdir, surface="icosphere", grid_level=5, overwrite=True, seed=1)
            sim.surface.apply_noise(noise_width=500e3, noise_height=10e3)
            elevation = np.asarray(sim.surface.face_elevation)
            self.assertGreater(elevation.std(), 1e3)
            self.assertLess(np.abs(elevation).max(), 3 * 10e3)
            self.assertAlmostEqual(np.sum(elevation * sim.surface.face_area) / np.sum(sim.surface.face_area), 0.0, delta=1e-6 * 10e3)


class TestZarrSurfaceStore(unittest.TestCase):
    def test_zarr_multi_interval_bit_exact_and_lazy_load(self):
        """Multi-interval Zarr v3 store preserves bit-identical float64 data and supports lazy variable reads."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surf = Surface("icosphere", grid_level=4, sim_dir=simdir, reset=True, shard_size=3)
            expected = []
            for iv in range(6):
                vals = np.linspace(-100.0 + iv, 100.0 + iv, surf.n_face, dtype=np.float64)
                surf.update_elevation(vals, overwrite=True)
                surf.save(interval=iv, time_variables={"time": 3800.0 - 10.0 * iv, "elapsed_time": 10.0 * iv})
                expected.append(vals.copy())

            self.assertTrue(surf.zarr_store_path.exists())
            self.assertEqual(surf.get_saved_interval_numbers()[0], list(range(6)))

            # Metadata-only time variables
            tda = surf.get_time_variables(interval=3)
            self.assertEqual(float(tda["time"].values[0]), 3770.0)

            # Bit-exact random access across shard boundaries
            for iv, ref in enumerate(expected):
                ds = surf.read_saved_output(interval=iv).isel(interval=0)
                np.testing.assert_array_equal(ds["face_elevation"].values.view(np.uint64), ref.view(np.uint64))

            # Lazy single-variable load (skips unrequested mesh arrays like node_elevation)
            ds_lazy = surf.read_saved_output(interval=4, variables=["face_elevation"]).isel(interval=0)
            self.assertIn("face_elevation", ds_lazy.data_vars)
            self.assertNotIn("node_elevation", ds_lazy.data_vars)
            np.testing.assert_array_equal(ds_lazy["face_elevation"].values.view(np.uint64), expected[4].view(np.uint64))

    def test_zarr_storage_precision_keeps_keyframes_and_latest_exact(self):
        """With storage_precision set, intermediate frames stay within tolerance while keyframes and latest are bit-exact."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surf = Surface(
                "icosphere",
                grid_level=4,
                sim_dir=simdir,
                reset=True,
                shard_size=10,
                storage_precision=1e-3,
            )
            elev = np.full(surf.n_face, 50.0, dtype=np.float64)
            history = []
            for iv in range(5):
                elev = elev + 1e-5  # sub-threshold global diffusion
                if iv == 2:
                    elev[0] -= 25.0  # large crater
                surf.update_elevation(elev, overwrite=True)
                surf.save(interval=iv)
                history.append(elev.copy())

            # Keyframe (0) and latest (4) must be strictly bit-identical
            ds0 = surf.read_saved_output(interval=0).isel(interval=0)
            ds4 = surf.read_saved_output(interval=4).isel(interval=0)
            np.testing.assert_array_equal(ds0["face_elevation"].values.view(np.uint64), history[0].view(np.uint64))
            np.testing.assert_array_equal(ds4["face_elevation"].values.view(np.uint64), history[4].view(np.uint64))

            # Intermediate interval (2) stays within tolerance and exact where crater formed
            ds2 = surf.read_saved_output(interval=2).isel(interval=0)
            self.assertEqual(ds2["face_elevation"].values[0], history[2][0])
            self.assertLess(np.max(np.abs(ds2["face_elevation"].values - history[2])), 1e-3)

    def test_legacy_netcdf_backwards_compatibility(self):
        """Surface seamlessly reads legacy surface*.nc directories when surface.zarr is absent."""
        import shutil

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surf = Surface("icosphere", grid_level=4, sim_dir=simdir, reset=True)
            vals = np.arange(surf.n_face, dtype=np.float64)
            surf.update_elevation(vals, overwrite=True)

            # Remove zarr store and write a legacy NetCDF interval file via explicit filename
            shutil.rmtree(surf.zarr_store_path)
            surf._surface_store = None
            surf.save(interval=0, filename="surface000000.nc", time_variables={"time": 3500.0})

            self.assertFalse(surf._has_zarr_store())
            self.assertEqual(surf.get_saved_interval_numbers()[0], [0])
            ds = surf.read_saved_output(interval=0).isel(interval=0)
            np.testing.assert_array_equal(ds["face_elevation"].values, vals)

    def test_migrate_surface_storage_tool(self):
        """migrate_surface_storage converts legacy surface*.nc files to surface.zarr bit-identically and preserves the grid store."""
        import shutil

        from cratermaker.utils.migrate_storage import main as migrate_cli
        from cratermaker.utils.migrate_storage import migrate_surface_storage

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surf = Surface("icosphere", grid_level=4, sim_dir=simdir, reset=True)
            shutil.rmtree(surf.zarr_store_path)
            surf._surface_store = None

            expected = []
            for iv in range(4):
                vals = np.linspace(-50.0 + iv, 50.0 + iv, surf.n_face, dtype=np.float64)
                surf.update_elevation(vals, overwrite=True)
                surf.save(interval=iv, filename=f"surface{iv:06d}.nc", time_variables={"time": 3800.0 - 10.0 * iv})
                expected.append(vals.copy())

            res = migrate_surface_storage(simdir, shard_size=2, verify="all", remove_legacy=False, show_progress=False)
            self.assertEqual(res["n_intervals"], 4)
            self.assertTrue(res["verified"])
            self.assertEqual(res["removed_legacy_files"], 0)
            self.assertTrue(surf.grid_file.exists())
            self.assertTrue(surf.zarr_store_path.exists())

            # Verify CLI entrypoint returns non-zero when target already exists without --overwrite
            self.assertEqual(migrate_cli([simdir, "--quiet"]), 1)

            # Re-run with overwrite + remove_legacy and confirm legacy files are deleted
            res2 = migrate_surface_storage(
                simdir, shard_size=2, verify="all", remove_legacy=True, overwrite=True, show_progress=False
            )
            self.assertEqual(res2["removed_legacy_files"], 4)
            self.assertEqual(list(surf.output_dir.glob("surface[0-9]*.nc")), [])

            # Reopen surface and confirm bit-identical reads from migrated store
            reopened = Surface("icosphere", grid_level=4, sim_dir=simdir, reset=False)
            self.assertEqual(reopened.get_saved_interval_numbers()[0], [0, 1, 2, 3])
            for iv, ref in enumerate(expected):
                ds = reopened.read_saved_output(interval=iv).isel(interval=0)
                np.testing.assert_array_equal(ds["face_elevation"].values.view(np.uint64), ref.view(np.uint64))


class TestRaggedFaceData(unittest.TestCase):
    def test_unlimited_crater_id_tags_and_zarr_roundtrip(self):
        """Ragged crater_id supports >8 overlapping tags per face and persists bit-identically across Zarr shards."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surf = Surface("icosphere", grid_level=4, sim_dir=simdir, reset=True, shard_size=2)
            region = surf.extract_region(location=(0.0, 0.0), region_radius=500e3)
            center = int(surf.find_nearest_face((0.0, 0.0)))

            # Add 15 overlapping tags (well past the old 8-layer cap) across 5 intervals
            for iv in range(5):
                for k in range(3):
                    tag_id = iv * 100 + k + 1
                    region.add_tag("crater_id", tag=tag_id)
                if iv == 3:
                    region.remove_tag("crater_id", tag=102)
                surf.save(interval=iv)

            cid = surf.get_ragged("crater_id")
            center_tags = sorted(int(x) for x in cid.unique_u64(np.array([center], dtype=np.int64)))
            self.assertEqual(len(center_tags), 14)
            self.assertNotIn(102, center_tags)

            # Reopen from disk and verify interval 2 (9 tags) and interval 4 (14 tags)
            reopened = Surface("icosphere", grid_level=4, sim_dir=simdir, reset=False)
            cid_final = reopened.get_ragged("crater_id")
            self.assertEqual(
                sorted(int(x) for x in cid_final.unique_u64(np.array([center], dtype=np.int64))),
                center_tags,
            )
            iv2 = reopened.read_saved_ragged(interval=2)["crater_id"]
            self.assertEqual(len(iv2.unique_u64(np.array([center], dtype=np.int64))), 9)

            # Verify LocalSurface CSR slicing
            outer_off, outer_cols, inner_off, _, _, _ = region.get_ragged_csr("crater_id")
            self.assertIsNone(inner_off)
            self.assertEqual(outer_off.size, region.n_face + 1)
            self.assertTrue(np.all(np.diff(outer_off) == 14))
            self.assertGreater(outer_cols["values"].size, 0)

    def test_ctem_record_and_lunarstrat_nested_layers(self):
        """General-purpose 1-level (CTEM) and 2-level nested (Lunarstrat) ragged datasets persist in surface.zarr."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surf = Surface("icosphere", grid_level=4, sim_dir=simdir, reset=True, shard_size=2)

            # 1-level CTEM-style record stack
            regolith = surf.add_ragged_data(
                "regolith_layers",
                kind="record",
                fields={
                    "thickness_m": "float64",
                    "comp": "float64",
                    "age_ga": "float64",
                    "source_id": "uint64",
                },
                attrs={"model": "ctem"},
            )
            regolith.set_face_record(
                0,
                {
                    "thickness_m": np.array([1.25, 0.5], dtype=np.float64),
                    "comp": np.array([0.8, 0.2], dtype=np.float64),
                    "age_ga": np.array([3.8, 3.2], dtype=np.float64),
                    "source_id": np.array([10, 20], dtype=np.uint64),
                },
            )

            # 2-level Lunarstrat-style nested stratigraphy + interned registry
            strat = surf.add_ragged_data(
                "stratigraphy",
                kind="nested",
                outer_fields={"thickness_m": "float64"},
                inner_field_name="populations",
                inner_fields={"pop_id": "uint32", "volume_m3": "float64"},
                attrs={"registry": {"materials": ["anorthosite", "mare_basalt"], "version": 1}},
            )
            strat.set_face_nested(
                3,
                {"thickness_m": np.array([2.0, 0.4], dtype=np.float64)},
                np.array([0, 2, 3], dtype=np.uint64),
                {
                    "pop_id": np.array([0, 1, 1], dtype=np.uint32),
                    "volume_m3": np.array([12.5, 3.5, 1.0], dtype=np.float64),
                },
            )
            surf.save(interval=0)

            # Evolve on interval 1 and 2 (crossing shard boundary)
            strat.set_face_nested(
                4,
                {"thickness_m": np.array([0.75], dtype=np.float64)},
                np.array([0, 1], dtype=np.uint64),
                {
                    "pop_id": np.array([0], dtype=np.uint32),
                    "volume_m3": np.array([4.0], dtype=np.float64),
                },
            )
            surf.save(interval=1)
            surf.save(interval=2)

            reopened = Surface("icosphere", grid_level=4, sim_dir=simdir, reset=False)
            r_reg = reopened.get_ragged("regolith_layers")
            o_off, o_cols, _, _, _, r_attrs = r_reg.to_csr(np.array([0], dtype=np.int64))
            np.testing.assert_array_equal(o_off, [0, 2])
            np.testing.assert_array_equal(o_cols["thickness_m"], [1.25, 0.5])
            self.assertEqual(r_attrs["model"], "ctem")

            r_strat = reopened.get_ragged("stratigraphy")
            s_off, s_outer, s_ioff, s_inner, _, s_attrs = r_strat.to_csr(np.array([3, 4], dtype=np.int64))
            np.testing.assert_array_equal(s_off, [0, 2, 3])
            np.testing.assert_array_equal(s_outer["thickness_m"], [2.0, 0.4, 0.75])
            np.testing.assert_array_equal(s_ioff, [0, 2, 3, 4])
            np.testing.assert_array_equal(s_inner["pop_id"], [0, 1, 1, 0])
            self.assertEqual(s_attrs["registry"]["materials"], ["anorthosite", "mare_basalt"])

            # Optional awkward roundtrip if awkward is installed
            try:
                import awkward as ak
            except ImportError:
                ak = None
            if ak is not None:
                arr = r_strat.to_awkward(np.array([3, 4], dtype=np.int64))
                self.assertEqual(len(arr), 2)
                self.assertEqual(ak.to_list(arr[0].thickness_m), [2.0, 0.4])
                self.assertEqual(ak.to_list(arr[0].populations.pop_id), [[0, 1], [1]])

    def test_legacy_dense_crater_id_auto_upgrade(self):
        """Opening a legacy NetCDF surface with dense (n_face, 8) uint64 crater_id auto-upgrades it to RaggedFaceData."""
        import shutil

        import uxarray as uxr

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surf = Surface("icosphere", grid_level=4, sim_dir=simdir, reset=True)
            shutil.rmtree(surf.zarr_store_path)
            surf._surface_store = None

            dense = np.zeros((surf.n_face, 8), dtype=np.uint64)
            dense[0, 0] = 77
            dense[0, 1] = 88
            dense[5, 0] = 99
            surf._uxds["crater_id"] = uxr.UxDataArray(
                data=dense,
                dims=("n_face", "layer"),
                name="crater_id",
                attrs={"long_name": "legacy tags"},
                uxgrid=surf.uxgrid,
            )
            surf.save(interval=0, filename="surface000000.nc")

            reopened = Surface("icosphere", grid_level=4, sim_dir=simdir, reset=False)
            self.assertIn("crater_id", reopened.ragged)
            self.assertNotIn("crater_id", reopened.uxds.data_vars)
            cid = reopened.get_ragged("crater_id")
            self.assertEqual(sorted(int(x) for x in cid.unique_u64(np.array([0], dtype=np.int64))), [77, 88])
            self.assertEqual(sorted(int(x) for x in cid.unique_u64(np.array([5], dtype=np.int64))), [99])
            self.assertEqual(cid.attrs.get("long_name"), "legacy tags")


class TestIsSameGridRobustness(unittest.TestCase):
    def test_hireslocal_superdomain_hash_and_grid_validation(self):
        """Verify _is_same_grid catches superdomain curve changes, Zarr/grid mismatches, and stale local indices."""
        import json

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            kwargs = {
                "resolution": 173.8e3,
                "local_radius": 347.5e3,
                "local_location": (0.0, 0.0),
                "superdomain_scale_factor": 2.0,
            }
            surf = Surface("hireslocal", sim_dir=simdir, reset=True, **kwargs)
            surf.save(interval=0)
            n_face_orig = surf.n_face
            n_node_orig = surf.n_node
            orig_id = surf._id
            orig_mtime = surf.grid_file.stat().st_mtime_ns

            # 1. Reopening with identical parameters reuses the grid store without regridding
            reopened = Surface("hireslocal", sim_dir=simdir, reset=False, **kwargs)
            self.assertTrue(reopened._is_same_grid)
            self.assertEqual(reopened.grid_file.stat().st_mtime_ns, orig_mtime)
            self.assertEqual(reopened.n_face, n_face_orig)
            self.assertEqual(reopened.n_node, n_node_orig)

            # 2. Subtle change to superdomain slope/exponent changes _id and marks grid stale
            object.__setattr__(reopened, "_superdomain_function_exponent", 1.35)
            self.assertNotEqual(reopened._id, orig_id)
            self.assertFalse(reopened._is_same_grid)

            # 3. An out-of-bounds stored local region is cleanly detected and regenerated instead of crashing
            surface_bindings.save_grid_region(
                reopened.grid_file,
                "local",
                np.array([0, n_face_orig + 999], dtype=np.int64),
                np.array([0, n_node_orig + 999], dtype=np.int64),
                np.array([0, 1], dtype=np.int64),
            )
            repaired = Surface("hireslocal", sim_dir=simdir, reset=False, **kwargs)
            self.assertLess(int(repaired.local.face_indices.max()), repaired.n_face)
            self.assertLess(int(repaired.local.node_indices.max()), repaired.n_node)

            # 4. Simulated Zarr/grid n_face mismatch (even with matching _id) triggers clean regrid instead of crashing
            manifest_path = repaired.zarr_store_path / "cratermaker_index.json"
            manifest = json.loads(manifest_path.read_text())
            for shard in manifest.get("shards", []):
                for meta in shard.get("schema", {}).values():
                    if "n_face" in meta.get("dims", []):
                        idx = meta["dims"].index("n_face")
                        meta["shape"][idx] = n_face_orig + 17
            manifest_path.write_text(json.dumps(manifest))

            self.assertFalse(repaired._is_same_grid)
            rebuilt = Surface("hireslocal", sim_dir=simdir, reset=False, **kwargs)
            self.assertEqual(rebuilt.n_face, n_face_orig)
            self.assertTrue(rebuilt._is_same_grid)

    def test_icosphere_expected_counts_catches_wrong_grid_size(self):
        """Verify _is_same_grid rejects an icosphere grid store whose n_face/n_node don't match gridlevel even if _id matches."""
        from cratermaker.components.surface._grid import save_grid

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surf = Surface("icosphere", grid_level=3, sim_dir=simdir, reset=True)
            self.assertTrue(surf._is_same_grid)

            # Overwrite the grid store with a grid_level=2 mesh stamped with grid_level=3's _id
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp2:
                surf2 = Surface("icosphere", grid_level=2, sim_dir=tmp2, reset=True)
                save_grid(surf.grid_file, surf2.node_lon, surf2.node_lat, surf2.face_node_connectivity, surf._id)

            # Metadata-only check catches the count mismatch and triggers clean regrid
            self.assertFalse(surf._is_same_grid)
            rebuilt = Surface("icosphere", grid_level=3, sim_dir=simdir, reset=False)
            self.assertEqual(rebuilt.n_face, 10 * 4**3 + 2)
            self.assertEqual(rebuilt.n_node, 20 * 4**3)
            self.assertTrue(rebuilt._is_same_grid)


    def test_legacy_grid_nc_is_converted_on_load(self):
        """A simulation directory with only a legacy grid.nc is converted to grid.zarr on load, without regridding."""
        import shutil

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surf = Surface("icosphere", grid_level=3, sim_dir=simdir, reset=True)
            vals = np.linspace(-10.0, 10.0, surf.n_face)
            surf.update_elevation(vals, overwrite=True)
            surf.save(interval=0)
            grid_id = surf._id
            # Write the grid the way older versions did (UGRID NetCDF with the hash in its attributes) and drop grid.zarr
            from cratermaker.utils.general_utils import default_netcdf_engine

            ds = surf.uxgrid.to_xarray()
            ds.attrs["_id"] = grid_id
            ds.to_netcdf(surf.legacy_grid_file, engine=default_netcdf_engine())
            shutil.rmtree(surf.grid_file)

            reopened = Surface("icosphere", grid_level=3, sim_dir=simdir, reset=False)
            self.assertTrue(reopened.grid_file.exists())
            self.assertTrue(reopened.legacy_grid_file.exists())
            self.assertEqual(surface_bindings.read_grid_attrs(reopened.grid_file)["_id"], grid_id)
            np.testing.assert_array_equal(reopened.face_node_connectivity, surf.face_node_connectivity)
            # The saved data survived, so no regrid/reset happened
            np.testing.assert_array_equal(reopened.face_elevation, vals)

    def test_rust_grid_matches_uxarray(self):
        """The Rust-derived grid has UXarray's connectivity numbering exactly and its geometry to rounding level."""
        import uxarray as uxr

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            for name, args in (("icosphere", {"grid_level": 3}), ("arbitrary_resolution", {"resolution": 300e3})):
                surf = Surface(name, sim_dir=simdir, reset=True, **args)
                ref = uxr.Grid.from_topology(
                    surf.node_lon, surf.node_lat, surf.face_node_connectivity, fill_value=INT_FILL_VALUE
                )
                for conn in (
                    "edge_node_connectivity",
                    "face_edge_connectivity",
                    "edge_face_connectivity",
                    "face_face_connectivity",
                    "node_face_connectivity",
                ):
                    np.testing.assert_array_equal(getattr(surf, conn), getattr(ref, conn).values, err_msg=f"{name} {conn}")
                np.testing.assert_allclose(surf.face_lat, ref.face_lat.values, rtol=0, atol=1e-12)
                np.testing.assert_allclose(surf.face_x, ref.face_x.values * surf.radius, rtol=1e-14)
                np.testing.assert_allclose(surf.face_area, ref.face_areas.values * surf.radius**2, rtol=1e-6)


class TestOfflineDataSurfaceAndComposer(unittest.TestCase):
    """Offline tests for DataSurface and DataComposer using a synthetic local GeoTIFF DEM."""

    @staticmethod
    def _write_synthetic_dem(path: Path, radius: float = 1737530.0) -> Path:
        import rasterio
        from rasterio.crs import CRS
        from rasterio.transform import from_bounds

        width, height = 720, 360
        half_w = np.pi * radius
        half_h = 0.5 * np.pi * radius
        transform = from_bounds(-half_w, -half_h, half_w, half_h, width, height)
        crs = CRS.from_proj4(f"+proj=eqc +lat_ts=0 +lat_0=0 +lon_0=0 +R={radius} +units=m +no_defs")

        lons = np.linspace(-179.75, 179.75, width)
        lats = np.linspace(89.75, -89.75, height)
        lon2d, lat2d = np.meshgrid(lons, lats)
        # Smooth analytical topography: +1000 m at (0, 0), 0 m at +/-90 deg & poles
        elev = (1000.0 * np.cos(np.deg2rad(lat2d)) * np.cos(np.deg2rad(lon2d))).astype(np.float32)

        with rasterio.open(
            path,
            "w",
            driver="GTiff",
            height=height,
            width=width,
            count=1,
            dtype="float32",
            crs=crs,
            transform=transform,
            nodata=-9999.0,
        ) as dst:
            dst.write(elev, 1)
        return path

    def test_datasurface_and_datacomposer_from_synthetic_geotiff(self):

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            dem_path = self._write_synthetic_dem(Path(simdir) / "synthetic_moon.tif")

            # 1. DataSurface loads completely offline from local GeoTIFFs
            surf = Surface(
                "datasurface",
                local_location=(45.0, 10.0),
                local_radius=150e3,
                resolution=25e3,
                dem_file_list=[dem_path],
                superdomain_dem_file=dem_path,
                sim_dir=simdir,
                reset=True,
            )
            local_elev = np.asarray(surf.local.face_elevation)
            local_lon = np.asarray(surf.local.face_lon)
            local_lat = np.asarray(surf.local.face_lat)
            expected = 1000.0 * np.cos(np.deg2rad(local_lat)) * np.cos(np.deg2rad(local_lon))
            # Exclude outer buffer faces (where local_distance > local_radius) if any
            interior = np.asarray(surf.local.face_distance) < 120e3
            self.assertGreater(int(interior.sum()), 10)
            np.testing.assert_allclose(local_elev[interior], expected[interior], atol=25.0)

            # 2. DataComposer samples the same raster onto an IcosphereSurface
            ico = Surface("icosphere", grid_level=3, sim_dir=Path(simdir) / "ico", reset=True)
            ico.add_data(
                name="synthetic_dem",
                long_name="Synthetic DEM",
                units="m",
                data=dem_path,
                overwrite=True,
            )
            got = np.asarray(ico.uxds["synthetic_dem"].values)
            ico_expected = 1000.0 * np.cos(np.deg2rad(ico.face_lat)) * np.cos(np.deg2rad(ico.face_lon))
            # Check eastern hemisphere faces (lon in [5, 175]) away from the 0/360 wrap seam
            mask = (ico.face_lon > 5.0) & (ico.face_lon < 175.0) & (np.abs(ico.face_lat) < 80.0)
            np.testing.assert_allclose(got[mask], ico_expected[mask], atol=40.0)

    def test_grid_version_bump_and_local_region_closure_guards(self):
        from cratermaker import Simulation
        from cratermaker.components.surface._grid import save_grid

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as tmp:
            tmp_p = Path(tmp)

            # 1. HiResLocalSurface self-heals an incomplete regions/local cache (missing corner nodes)
            hires_dir = tmp_p / "hires"
            surf = Surface(
                "hireslocal",
                local_location=(0.0, 0.0),
                local_radius=20e3,
                resolution=5e3,
                superdomain_scale_factor=20.0,
                sim_dir=hires_dir,
                reset=True,
            )
            full_nodes = np.asarray(surf.local.node_indices).copy()
            self.assertGreater(len(full_nodes), 15)
            # Corrupt regions/local by dropping the last 5 local nodes while staying in-bounds
            surface_bindings.save_grid_region(
                surf.grid_file,
                "local",
                np.ascontiguousarray(surf.local.face_indices, dtype=np.int64),
                np.ascontiguousarray(full_nodes[:-5], dtype=np.int64),
                np.ascontiguousarray(surf.local.edge_indices, dtype=np.int64),
                {"location": [0.0, 0.0], "region_radius": 20e3},
            )
            self.assertFalse(
                surf._get_grid_handle().is_region_valid(
                    np.ascontiguousarray(surf.local.face_indices, dtype=np.int64),
                    np.ascontiguousarray(full_nodes[:-5], dtype=np.int64),
                    np.ascontiguousarray(surf.local.edge_indices, dtype=np.int64),
                )
            )
            reloaded = Surface(
                "hireslocal",
                local_location=(0.0, 0.0),
                local_radius=20e3,
                resolution=5e3,
                superdomain_scale_factor=20.0,
                sim_dir=hires_dir,
                reset=False,
            )
            np.testing.assert_array_equal(reloaded.local.node_indices, full_nodes)

            # 2. DataSurface rebuilds grid.zarr + dem_data.nc when GRID_BUILDER_VERSION (_id) or regions/local is stale,
            #    while Simulation.load (allow_legacy=True, reset=False) still opens archived runs without regridding.
            dem_path = self._write_synthetic_dem(tmp_p / "synthetic_moon.tif")
            ds_dir = tmp_p / "ds_sim"
            sim = Simulation(
                sim_dir=ds_dir,
                surface="datasurface",
                local_location=(45.0, 10.0),
                local_radius=150e3,
                resolution=25e3,
                dem_file_list=[str(dem_path)],
                superdomain_dem_file=str(dem_path),
                overwrite=True,
            )
            current_id = sim.surface._id
            self.assertTrue(surface_bindings.GRID_BUILDER_VERSION.startswith("v2026."))

            # Stamp a legacy _id onto grid.zarr to simulate an older GRID_BUILDER_VERSION cache
            save_grid(
                sim.surface.grid_file,
                sim.surface.node_lon,
                sim.surface.node_lat,
                sim.surface.face_node_connectivity,
                "legacy_v2026_11_1_id",
            )
            surface_bindings.save_grid_region(
                sim.surface.grid_file,
                "local",
                np.ascontiguousarray(sim.surface.local.face_indices, dtype=np.int64),
                np.ascontiguousarray(sim.surface.local.node_indices, dtype=np.int64),
                np.ascontiguousarray(sim.surface.local.edge_indices, dtype=np.int64),
                {"location": [45.0, 10.0], "region_radius": 150e3},
            )

            # Archived read-only load preserves legacy _id without regridding
            loaded_arch = Simulation.load(ds_dir)
            self.assertEqual(
                surface_bindings.read_grid_attrs(loaded_arch.surface.grid_file)["_id"],
                "legacy_v2026_11_1_id",
            )

            # Re-running with overwrite=True detects the stale version _id and rebuilds cleanly
            rebuilt_sim = Simulation(
                sim_dir=ds_dir,
                surface="datasurface",
                local_location=(45.0, 10.0),
                local_radius=150e3,
                resolution=25e3,
                dem_file_list=[str(dem_path)],
                superdomain_dem_file=str(dem_path),
                overwrite=True,
            )
            self.assertEqual(
                surface_bindings.read_grid_attrs(rebuilt_sim.surface.grid_file)["_id"],
                current_id,
            )
            self.assertTrue(
                rebuilt_sim.surface._get_grid_handle().is_region_valid(
                    np.ascontiguousarray(rebuilt_sim.surface.local.face_indices, dtype=np.int64),
                    np.ascontiguousarray(rebuilt_sim.surface.local.node_indices, dtype=np.int64),
                    np.ascontiguousarray(rebuilt_sim.surface.local.edge_indices, dtype=np.int64),
                )
            )

    @pytest.mark.network
    def test_datasurface_remote_pds_dem(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surf = Surface(
                "datasurface",
                local_location=local_location,
                local_radius=local_radius,
                superdomain_scale_factor=superdomain_scale_factor,
                dem_file_list=[PDS_LOLA_TEST_DEM_URL],
                ask_overwrite=False,
                sim_dir=simdir,
            )
            self.assertTrue(Path(surf.grid_file).exists())


if __name__ == "__main__":
    unittest.main()
