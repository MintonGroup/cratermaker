import math
import tempfile
import unittest

from cratermaker import Counting, Crater, Morphology, Surface, Target

target = Target(name="Moon")
pix = target.radius / 10000.0
local_location = (0, 0)
local_radius = pix * 50
superdomain_scale_factor = 10000
surface_args = {
    "icosphere": {
        "grid_level": 6,
    },
    "hireslocal": {
        "resolution": pix,
        "local_location": local_location,
        "local_radius": local_radius,
        "superdomain_scale_factor": superdomain_scale_factor,
    },
}

crater = {
    "icosphere": {"diameter": 1000.0e3, "location": local_location},
    "hireslocal": {"diameter": 2000.0, "location": local_location},
}


class TestCounting(unittest.TestCase):
    def test_emplace(self):
        for surface_type, args in surface_args.items():
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                surface = Surface(surface_type, sim_dir=simdir, target=target, reset=True, **args)
                counting = Counting(surface=surface)
                morphology = Morphology(counting=counting, ejecta_truncation=4.0)
                morphology.emplace(**crater[surface_type])
                self.assertEqual(counting.n_observed, 1, msg=f"Failed for surface type {surface_type}")
                self.assertEqual(counting.n_emplaced, 1, msg=f"Failed for surface type {surface_type}")
                del surface
                del counting
                del morphology

    def test_cookie_cutting(self):
        for surface_type, args in surface_args.items():
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                surface = Surface(surface_type, sim_dir=simdir, target=target, reset=True, **args)
                counting = Counting(surface=surface)
                morphology = Morphology(counting=counting, ejecta_truncation=4.0)
                diameter = crater[surface_type]["diameter"]
                crater1 = Crater(diameter=diameter, location=local_location)
                crater2 = Crater(diameter=2 * diameter, location=local_location)
                morphology.emplace(crater1)
                self.assertEqual(counting.n_observed, 1, msg=f"Failed for surface type {surface_type}")
                self.assertEqual(counting.n_emplaced, 1, msg=f"Failed for surface type {surface_type}")
                morphology.emplace(crater2)
                self.assertEqual(counting.n_observed, 1, msg=f"Failed for surface type {surface_type}")
                self.assertEqual(counting.n_emplaced, 2, msg=f"Failed for surface type {surface_type}")
                del surface
                del counting
                del morphology

    def test_crater_type(self):
        # Tests that the associated Crater type is correct for the morphology model
        from cratermaker.components.morphology import MorphologyCrater

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            # Create a lightweight Surface for the Counting object
            surface = Surface(sim_dir=simdir, target=target, grid_level=4, reset=True)
            counting = Counting(surface=surface)
            # The default counting model Crater type should be the base Crater, not derived from a MorphologyCrater
            self.assertTrue(issubclass(counting.Crater, Crater))
            self.assertFalse(issubclass(counting.Crater, MorphologyCrater))

            # Once it is associated with a Morphology model, the counting model's Crater type should match that of the morphology type
            morphology = Morphology(counting=counting, ejecta_truncation=4.0)
            self.assertTrue(counting.Crater is morphology.Crater)

    def test_tally(self):
        # A fresh crater should survive a tally of the surface and of a local region
        surface_type = "hireslocal"
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(
                surface_type, sim_dir=simdir, target=target, reset=True, **surface_args[surface_type]
            )
            counting = Counting(surface=surface)
            morphology = Morphology(counting=counting, ejecta_truncation=4.0)
            morphology.emplace(**crater[surface_type])
            self.assertEqual(counting.n_observed, 1)
            counting.tally(quiet=True)
            self.assertEqual(counting.n_observed, 1)
            counting.tally(region=surface.local, quiet=True)
            self.assertEqual(counting.n_observed, 1)
            with self.assertRaises(TypeError):
                counting.tally(region="not a region", quiet=True)

    def test_to_xarray_and_from_xarray_roundtrip(self):
        """Counting.to_xarray and Crater.from_xarray preserve dtypes, missing/optional fields, intervals, and legacy ring skips."""
        import numpy as np
        import xarray as xr

        morphology = Morphology("realmoon", seed=17)
        c1 = morphology.Crater(final_diameter=1200.0, location=(10.0, -20.0), morphology=morphology, conserve_volume=False)
        c2 = morphology.Crater(
            final_diameter=45e3,
            location=(30.0, 40.0),
            morphology=morphology,
            conserve_volume=False,
            name="NamedCrater",
            ray_seed=42,
            degradation_state=250.5,
            production_time=(100.0, 5.0),
            production_ND=(1000.0, 1e-3, 1e-4),
            production_sequence=3,
        )
        self.assertEqual(Counting.to_xarray([]).sizes, {})

        ds = Counting.to_xarray([c2, c1])
        # Sorted by uint64 crater id, with long_name preserved
        expected_ids = sorted([c1.id, c2.id])
        np.testing.assert_array_equal(ds["id"].values, np.asarray(expected_ids, dtype=np.uint64))
        self.assertEqual(ds["id"].attrs.get("long_name"), "Unique crater identification number")

        # NetCDF round-trip with interval coordinate and 0-D interval-scoped time variables (as written by Counting.save)
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            from cratermaker.utils.general_utils import default_netcdf_engine

            nc_path = f"{simdir}/craters.nc"
            ds_interval = ds.expand_dims(dim="interval").assign_coords({"interval": [0]})
            ds_interval["elapsed_time"] = xr.DataArray(data=[44.13], dims=["interval"], coords={"interval": [0]})
            ds_interval.to_netcdf(nc_path, engine=default_netcdf_engine())
            loaded = morphology.Crater.from_file(nc_path, morphology=morphology)

        by_id = {c.id: c for c in loaded}
        self.assertEqual(set(by_id), {c1.id, c2.id})
        self.assertIsNone(by_id[c1.id].name)
        self.assertEqual(by_id[c1.id].morphology_type, c1.morphology_type)
        self.assertEqual(by_id[c2.id].name, "NamedCrater")
        self.assertEqual(by_id[c2.id].morphology_type, c2.morphology_type)
        self.assertEqual(by_id[c2.id].ray_seed, 42)
        self.assertAlmostEqual(by_id[c2.id].degradation_state, 250.5)
        self.assertEqual(by_id[c2.id].production_time, (100.0, 5.0))
        self.assertEqual(by_id[c2.id].production_ND, (1000.0, 1e-3, 1e-4))
        self.assertEqual(by_id[c2.id].production_sequence, 3)

        # Legacy ring rows ("morphology_type" == "ring") and "isring"/"parent" columns are dropped cleanly
        ds_legacy = ds.assign(
            morphology_type=("id", ["ring", by_id[expected_ids[1]].morphology_type]),
            isring=("id", [True, False]),
            parent=("id", [expected_ids[1], 0]),
        )
        kept = morphology.Crater.from_xarray(ds_legacy, morphology=morphology)
        self.assertEqual([c.id for c in kept], [expected_ids[1]])

    def test_bound_crater_from_xarray_reuses_morphology(self):
        """morphology.Crater.from_xarray reuses its bound morphology without constructing a default one or regridding."""
        from unittest.mock import patch

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface("icosphere", grid_level=4, sim_dir=simdir)
            morphology = Morphology("realmoon", surface=surface, sim_dir=simdir, seed=17)
            crater = morphology.Crater(final_diameter=500e3, location=(25.0, 30.0), conserve_volume=False)
            ds = Counting.to_xarray([crater])

            with patch.object(Surface, "maker", side_effect=AssertionError("Surface.maker should not be called")):
                loaded = morphology.Crater.from_xarray(ds)

            self.assertEqual(len(loaded), 1)
            self.assertEqual(loaded[0].id, crater.id)
            self.assertIs(loaded[0].morphology, morphology)
            self.assertEqual(surface.gridlevel, 4)

    def test_tag_layers_and_batch_remove(self):
        """Overlapping craters populate successive tag layers without overwriting layer -1, and remove_many clears them."""
        import numpy as np

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(
                "hireslocal",
                sim_dir=simdir,
                target=target,
                reset=True,
                **surface_args["hireslocal"],
            )
            counting = Counting(surface=surface)
            morphology = Morphology("basicmoon", counting=counting, seed=11)
            # Place 4 equal-sized craters (R = 1000 m, tag radius = 1500 m) at 1100 m N/E/S/W of (0, 0):
            # all 4 tag regions overlap at (0, 0) while none cookie-cuts another.
            locs = surface.compute_location_from_distance_bearing(
                distances=[1100.0, 1100.0, 1100.0, 1100.0],
                bearings=[0.0, 90.0, 180.0, 270.0],
                reference_location=(0.0, 0.0),
            )
            emplaced = [
                morphology.emplace(diameter=2000.0, location=(float(loc[0]), float(loc[1])), monte_carlo=False)[0]
                for loc in locs
            ]
            self.assertEqual(counting.n_observed, 4)

            cid = surface.get_ragged("crater_id")
            center_face = surface.find_nearest_face((0, 0))
            present = {int(x) for x in cid.unique_u64(np.array([center_face], dtype=np.int64))}
            self.assertEqual(present, {c.id for c in emplaced})

            # Remove two craters at once via remove_many
            counting.remove_many([emplaced[0].id, emplaced[2].id])
            self.assertEqual(set(counting.observed), {emplaced[1].id, emplaced[3].id})
            self.assertFalse(cid.contains_u64(emplaced[0].id))
            self.assertFalse(cid.contains_u64(emplaced[2].id))
            self.assertTrue(cid.contains_u64(emplaced[1].id))
            self.assertTrue(cid.contains_u64(emplaced[3].id))

    def test_depthcount_degradation_and_visibility_accuracy(self):
        """DepthCount recovers applied diffusion K on simple and peaked complex craters and removes craters once K >= Kv."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            # 1. Simple crater (D = 500 m) diffusion & visibility removal test
            surface = Surface(
                "hireslocal",
                sim_dir=f"{simdir}/simple",
                target=target,
                resolution=12.5,
                local_location=(0, 0),
                local_radius=1200.0,
                superdomain_scale_factor=10000,
                reset=True,
            )
            counting = Counting("depthcount", surface=surface)
            morphology = Morphology("basicmoon", counting=counting, seed=42)
            c_simple = morphology.emplace(diameter=500.0, location=(0, 0), monte_carlo=False)[0]
            r2 = c_simple.radius**2

            # Fresh crater should measure near-zero degradation
            k0 = counting.measure_degradation_state(c_simple)
            self.assertLess(k0 / r2, 0.015)

            kv = counting.visibility_function(c_simple)
            self.assertGreater(kv / r2, 0.15)
            self.assertLess(kv / r2, 0.35)
            # The rim of a fresh crater is measured within half a face of its radius
            self.assertAlmostEqual(c_simple.measured_radius, c_simple.radius, delta=0.5 * 12.5)
            # Explicit Kv1 override remains supported
            self.assertAlmostEqual(counting.visibility_function(c_simple, Kv1=0.17), 0.17 * r2)

            # Apply 0.6 * Kv -> crater recovers K accurately and survives tally
            k_step1 = 0.6 * kv
            surface.local.apply_diffusion(k_step1)
            k_meas1 = counting.measure_degradation_state(c_simple)
            self.assertAlmostEqual(k_meas1 / r2, k_step1 / r2, delta=0.02)
            counting.tally(quiet=True)
            self.assertEqual(counting.n_observed, 1)

            # Apply an additional 0.65 * Kv (total 1.25 * Kv > Kv) -> crater is removed by tally
            surface.local.apply_diffusion(0.65 * kv)
            counting.tally(quiet=True)
            self.assertEqual(counting.n_observed, 0)

            # 2. Peaked complex crater (D = 80 km) — floor estimator must avoid the central peak so fresh K/r^2 ≈ 0
            surface_c = Surface(
                "hireslocal",
                sim_dir=f"{simdir}/complex",
                target=target,
                resolution=2000.0,
                local_location=(0, 0),
                local_radius=180.0e3,
                superdomain_scale_factor=100,
                reset=True,
            )
            counting_c = Counting("depthcount", surface=surface_c)
            morphology_c = Morphology("realmoon", counting=counting_c, seed=99)
            c_comp = morphology_c.emplace(diameter=80.0e3, location=(0, 0), monte_carlo=False)[0]
            self.assertGreater(c_comp.peak_height, 0.0)
            r2_c = c_comp.radius**2
            self.assertLess(counting_c.measure_degradation_state(c_comp) / r2_c, 0.02)

            surface_c.local.apply_diffusion(0.12 * r2_c)
            k_meas_c = counting_c.measure_degradation_state(c_comp) / r2_c
            self.assertAlmostEqual(k_meas_c, 0.12, delta=0.025)

            # 3. Visibility scaling across sizes and Monte Carlo depth scatter
            c_50m = morphology.Crater(diameter=50.0, morphology=morphology, morphology_type="simple", monte_carlo=False, conserve_volume=False)
            c_5km = morphology.Crater(diameter=5000.0, morphology=morphology, morphology_type="simple", monte_carlo=False, conserve_volume=False)
            c_deep = morphology.Crater(
                diameter=1000.0, floor_elevation=-220.0, rim_height=50.0, morphology=morphology, morphology_type="simple", conserve_volume=False
            )
            c_shallow = morphology.Crater(
                diameter=1000.0, floor_elevation=-120.0, rim_height=30.0, morphology=morphology, morphology_type="simple", conserve_volume=False
            )
            self.assertLess(counting.visibility_function(c_50m) / c_50m.radius**2, counting.visibility_function(c_5km) / c_5km.radius**2)
            self.assertGreater(counting.visibility_function(c_deep), counting.visibility_function(c_shallow))

    def test_overwritten_local_tags_removed_and_plot_bounds_preserved(self):
        """Overwritten craters on HiResLocalSurface are purged by tally, and Counting.plot preserves local bounds."""
        import matplotlib.pyplot as plt

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(
                "hireslocal",
                sim_dir=simdir,
                target=target,
                resolution=100.0,
                local_location=(0, 0),
                local_radius=3000.0,
                superdomain_scale_factor=1000,
                reset=True,
            )
            counting = Counting("depthcount", surface=surface)
            morphology = Morphology("basicmoon", counting=counting, seed=17)

            c_inner = morphology.emplace(diameter=1000.0, location=(0, 0), monte_carlo=False)[0]
            # Emplace a boundary crater whose rim overhangs the local region boundary
            c_edge = morphology.emplace(
                diameter=1600.0, relative_location={"distance": 2800.0, "bearing": 45.0}, monte_carlo=False
            )[0]
            self.assertIn(c_inner.id, counting.observed)
            self.assertIn(c_edge.id, counting.observed)

            # Simulate c_inner's tags being completely removed before tally runs
            surface.remove_tag("crater_id", c_inner.id)
            counting.tally(quiet=True)
            self.assertNotIn(c_inner.id, counting.observed)
            self.assertIn(c_edge.id, counting.observed)

            # Counting.plot must keep the LocalSurface viewport rather than expanding to overhanging rims
            ax_surf = surface.local.plot(plot_style="hillshade", show=False, save=False, close_when_done=False)
            xlim_expected = ax_surf.get_xlim()
            ylim_expected = ax_surf.get_ylim()
            plt.close(ax_surf.figure)

            ax_cnt = counting.plot(plot_style="hillshade", show=False, save=False, close_when_done=False)
            self.assertEqual(ax_cnt.get_xlim(), xlim_expected)
            self.assertEqual(ax_cnt.get_ylim(), ylim_expected)
            plt.close(ax_cnt.figure)


class TestCountingParquetStore(unittest.TestCase):
    def test_load_from_columns_and_to_dataframe(self):
        """A reloaded simulation has the saved craters exactly, emplaced ones made lazily, and to_dataframe reads the store."""
        import numpy as np

        from cratermaker import Simulation
        from cratermaker.components.counting._storage import _CraterTable

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                grid_level=4,
                morphology="basicmoon",
                seed=123,
                save_actions=None,
                save_observed=True,
                save_emplaced=True,
                overwrite=True,
            )
            sim.run(age=4100.0, n_intervals=3)
            observed_before = {cid: c.as_dict(skip_complex_data=True) for cid, c in sim.counting.observed.items()}
            emplaced_before = {c.id: c.as_dict(skip_complex_data=True) for c in sim.counting.emplaced}
            self.assertGreater(len(observed_before), 0)
            self.assertGreater(len(emplaced_before), 0)

            loaded = Simulation.load(simdir)
            cnt = loaded.counting
            self.assertIsInstance(cnt._pending_emplaced_batch, _CraterTable)
            self.assertEqual(cnt.n_emplaced, len(emplaced_before))
            self.assertEqual(cnt.get_diameters("emplaced", cumulative_emplaced=False).size, len(emplaced_before))
            self.assertIsInstance(cnt._pending_emplaced_batch, _CraterTable)
            self.assertEqual({cid: c.as_dict(skip_complex_data=True) for cid, c in cnt.observed.items()}, observed_before)
            self.assertEqual({c.id: c.as_dict(skip_complex_data=True) for c in cnt.emplaced}, emplaced_before)
            self.assertIsNone(cnt._pending_emplaced_batch)
            self.assertTrue(all(c.morphology is loaded.morphology for c in cnt.emplaced))
            # Each crater keeps its own time, which is not the time of the interval it was saved in
            interval_time = float(cnt.get_time_variables()[0]["time"].values[-1])
            self.assertTrue(any(c.time != interval_time for c in cnt.emplaced))

            _, emp_ivs = cnt.get_saved_interval_numbers()
            catalog = cnt.to_dataframe("emplaced")
            self.assertEqual(sorted(catalog["interval"].unique().tolist()), emp_ivs)
            last = catalog[catalog["interval"] == emp_ivs[-1]]
            self.assertEqual(len(last), len(emplaced_before))
            np.testing.assert_array_equal(last["time"].to_numpy(), [emplaced_before[cid]["time"] for cid in last["id"]])
            self.assertTrue((last["interval_time"] == interval_time).all())

            surface_now = cnt.to_dataframe("observed", interval=-1, columns=["diameter"], backend="pyarrow")
            self.assertEqual(surface_now.num_rows, len(observed_before))
            self.assertEqual(set(surface_now.column("id").to_pylist()), set(observed_before))
            self.assertIn("diameter", surface_now.column_names)
            self.assertNotIn("rim_height", surface_now.column_names)
            self.assertEqual(len(cnt.to_dataframe("observed", interval=10_000)), 0)

    def test_parquet_save_load_and_migrate(self):
        """Counting saves to sharded Parquet, reloads exact Crater objects, and migrates legacy NetCDF counting files."""
        import shutil
        import tempfile

        import numpy as np

        from cratermaker import Simulation, migrate_counting_storage

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                grid_level=4,
                morphology="basicmoon",
                seed=123,
                save_actions=None,
                save_observed=True,
                save_emplaced=True,
                overwrite=True,
            )
            sim.run(age=4100.0, n_intervals=3)

            self.assertTrue(sim.counting.parquet_store_path.exists())
            obs_ivs, emp_ivs = sim.counting.get_saved_interval_numbers()
            self.assertIsNotNone(obs_ivs)
            self.assertIsNotNone(emp_ivs)

            obs_ds, emp_ds = sim.counting.read_saved_output(interval=-1)
            self.assertGreater(obs_ds.sizes["id"], 0)
            self.assertGreater(emp_ds.sizes["id"], 0)

            # Export legacy NetCDF counting files from the saved datasets, remove parquet store, and test migration
            cdir = sim.counting.output_dir
            obs_all, emp_all = sim.counting.read_saved_output(interval=None)
            shutil.rmtree(sim.counting.parquet_store_path)
            sim.counting._counting_store = None

            from cratermaker.utils.general_utils import default_netcdf_engine

            nc_engine = default_netcdf_engine()
            if isinstance(obs_all, dict):
                for iv, ds in obs_all.items():
                    ds.to_netcdf(cdir / f"observed_craters{iv:06d}.nc", engine=nc_engine)
            elif obs_all is not None and len(obs_all) > 0:
                iv = int(obs_all.interval.values[0])
                obs_all.to_netcdf(cdir / f"observed_craters{iv:06d}.nc", engine=nc_engine)
            if isinstance(emp_all, dict):
                for iv, ds in emp_all.items():
                    ds.to_netcdf(cdir / f"emplaced_craters{iv:06d}.nc", engine=nc_engine)
            elif emp_all is not None and len(emp_all) > 0:
                iv = int(emp_all.interval.values[0])
                emp_all.to_netcdf(cdir / f"emplaced_craters{iv:06d}.nc", engine=nc_engine)

            self.assertFalse(sim.counting._has_parquet_store())
            res = migrate_counting_storage(simdir, shard_size=2, verify="all", remove_legacy=True, show_progress=False)
            self.assertTrue(res["verified"])
            self.assertTrue(sim.counting._has_parquet_store())
            self.assertEqual(list(cdir.glob("observed_craters*.nc")), [])
            self.assertEqual(list(cdir.glob("emplaced_craters*.nc")), [])

            # Reopen and verify exact match
            obs_after, emp_after = sim.counting.read_saved_output(interval=-1)
            np.testing.assert_array_equal(obs_after.coords["id"].values, obs_ds.coords["id"].values)
            np.testing.assert_array_equal(emp_after.coords["id"].values, emp_ds.coords["id"].values)

    def test_to_vector_file_gpkg_and_shapefile(self):
        """Counting.to_vector_file exports valid GPKG layers and ESRI Shapefiles (including hireslocal _AREA polygon)."""
        import geopandas as gpd

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface(
                "hireslocal",
                sim_dir=simdir,
                target=target,
                resolution=100.0,
                local_location=(0, 0),
                local_radius=3000.0,
                superdomain_scale_factor=1000,
                reset=True,
            )
            counting = Counting("depthcount", surface=surface)
            morphology = Morphology("basicmoon", counting=counting, seed=23)
            morphology.emplace(diameter=1000.0, location=(0.0, 0.0), monte_carlo=False)
            morphology.emplace(diameter=900.0, relative_location={"distance": 1500.0, "bearing": 90.0}, monte_carlo=False)
            counting.save(interval=0)

            # Export multi-layer GPKG (observed + emplaced)
            counting.export(driver="GPKG", crater_type="both", interval=0)
            gpkg_path = counting.export_dir / f"{counting.output_file_prefix}000000.gpkg"
            self.assertTrue(gpkg_path.exists())
            gdf_obs = gpd.read_file(gpkg_path, layer="observed")
            gdf_emp = gpd.read_file(gpkg_path, layer="emplaced")
            self.assertEqual(len(gdf_obs), 2)
            self.assertEqual(len(gdf_emp), 2)
            self.assertTrue(all(g.geom_type == "Polygon" for g in gdf_obs.geometry))
            self.assertEqual(gdf_obs.crs, surface.crs)

            # Export ESRI Shapefile + hireslocal _AREA polygon
            counting.export(driver="ESRI Shapefile", crater_type="observed", interval=0)
            shp_path = counting.export_dir / f"observed_{counting.output_file_prefix}000000.shp"
            area_path = surface.local.export_dir / "local_surface_AREA.shp"
            self.assertTrue(shp_path.exists())
            self.assertTrue(area_path.exists())
            gdf_shp = gpd.read_file(shp_path)
            self.assertEqual(len(gdf_shp), 2)
            self.assertTrue(all(len(c) <= 10 for c in gdf_shp.columns if c != "geometry"))

    def test_depthcount_target_scaled_transition_diameter(self):
        """DepthCount scales its simple-to-complex transition diameter with target gravity and composition."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            s_moon = Surface("icosphere", grid_level=3, target="Moon", sim_dir=f"{simdir}/moon")
            s_earth = Surface("icosphere", grid_level=3, target="Earth", sim_dir=f"{simdir}/earth")
            s_europa = Surface("icosphere", grid_level=3, target="Europa", sim_dir=f"{simdir}/europa")
            c_moon = Counting("depthcount", surface=s_moon)
            c_earth = Counting("depthcount", surface=s_earth)
            c_europa = Counting("depthcount", surface=s_europa)
            dtr_moon = c_moon._transition_diameter()
            dtr_earth = c_earth._transition_diameter()
            dtr_europa = c_europa._transition_diameter()
            self.assertLess(dtr_earth, dtr_moon)
            self.assertLess(dtr_europa, dtr_moon)
            # Visibility threshold for an untyped 5 km crater differs between Earth (complex) and Moon (simple)
            c5 = Crater(diameter=5000.0)
            c5._morphology_type = "unknown"
            self.assertNotAlmostEqual(c_moon.visibility_function(c5), c_earth.visibility_function(c5))

    def test_measure_morphometry_emplaced_and_crater_arg(self):
        """Native Rust morphometry tool accurately measures emplaced craters (Mode 1) and arbitrary Crater objects (Mode 2)."""
        from cratermaker import MeasuredMorphometry, MeasuredMorphometryBatch, Simulation

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                target="Moon",
                morphology="basicmoon",
                surface="hireslocal",
                sim_dir=simdir,
                local_location=(0.0, 0.0),
                local_radius=3200.0,
                resolution=8.0,
                overwrite=True,
                seed=123,
                do_slope_collapse=False,
            )
            crater = sim.crater(
                name="rim_height_test",
                diameter=1000.0,
                location=(0.0, 0.0),
                rim_height=41.0,
                peak_height=0.0,
                conserve_volume=False,
            )
            sim.emplace(crater, conserve_volume=False)

            # Mode 1: batch measurement via save_emplaced + crater_id tags
            batch = sim.measure_morphometry()
            self.assertIsInstance(batch, MeasuredMorphometryBatch)
            self.assertEqual(len(batch), 1)
            fit = batch[0]
            self.assertIsInstance(fit, MeasuredMorphometry)
            self.assertGreater(fit.n_tagged_faces, 0)
            self.assertAlmostEqual(fit.rim_height, 41.0, delta=0.35)
            self.assertAlmostEqual(fit["rim_height"], fit.rim_height)
            self.assertAlmostEqual(fit.floor_elevation, crater.floor_elevation, delta=0.6)
            self.assertAlmostEqual(fit.radius, 500.0, delta=2.5)
            self.assertAlmostEqual(fit.rim_width, crater.rim_width, delta=5.0)
            self.assertAlmostEqual(fit.floor_radius, crater.floor_radius, delta=5.0)
            self.assertAlmostEqual(fit.depth, 41.0 - crater.floor_elevation, delta=0.7)

            # DataFrame and xarray exports
            df = batch.to_dataframe()
            self.assertEqual(len(df), 1)
            self.assertIn("rim_height_std", df.columns)
            ds = batch.to_xarray()
            self.assertIn("rim_height", ds)

            # Integer crater_id lookup + update_crater
            fit_by_id = sim.measure_morphometry(int(crater.id), update_crater=True)
            self.assertAlmostEqual(fit_by_id.rim_height, fit.rim_height, places=6)
            self.assertAlmostEqual(crater.measured_radius, fit.radius, places=6)

            # Mode 2: pass a plain base Crater (nominal guess, untagged id) to Surface, LocalSurface, and Crater
            probe = Crater(diameter=1000.0, location=(0.0, 0.0))
            fit_probe = sim.surface.measure_morphometry(probe)
            self.assertEqual(fit_probe.n_tagged_faces, 0)
            self.assertAlmostEqual(fit_probe.rim_height, 41.0, delta=0.35)
            self.assertAlmostEqual(fit_probe.floor_elevation, crater.floor_elevation, delta=0.6)

            region = sim.surface.extract_region(location=(0.0, 0.0), region_radius=1500.0)
            fit_region = region.measure_morphometry(crater)
            self.assertAlmostEqual(fit_region.rim_height, 41.0, delta=0.35)

            fit_self = crater.measure_morphometry()
            self.assertAlmostEqual(fit_self.rim_height, fit.rim_height, places=6)
            self.assertFalse(fit_self.is_fast)

            # Fast mode (`fast=True`) returns unbiased rim/floor/depth, sets unfitted parameters & uncertainties to NaN,
            # and matches `crater.measured_rim_height` / `measured_floor_elevation` / `measured_depth_to_diameter`
            fit_fast = crater.measure_morphometry(fast=True, update_crater=True)
            self.assertTrue(fit_fast.is_fast)
            self.assertAlmostEqual(fit_fast.rim_height, fit.rim_height, delta=1.5)
            self.assertAlmostEqual(fit_fast.floor_elevation, fit.floor_elevation, delta=1.5)
            self.assertAlmostEqual(fit_fast.radius, fit.radius, delta=4.0)
            self.assertTrue(math.isnan(fit_fast.rim_width))
            self.assertTrue(math.isnan(fit_fast.wall_curvature))
            self.assertTrue(math.isnan(fit_fast.rim_height_std))
            self.assertEqual(fit_fast.radial_bins.size, 0)
            self.assertAlmostEqual(crater.measured_rim_height, fit_fast.rim_height, places=6)
            self.assertAlmostEqual(crater.measured_floor_elevation, fit_fast.floor_elevation, places=6)
            self.assertAlmostEqual(crater.measured_depth_to_diameter, fit_fast.depth_to_diameter, places=6)
            with self.assertRaises(ValueError):
                fit_fast.to_crater(morphology=sim.morphology)

            batch_fast = sim.measure_morphometry(fast=True)
            self.assertEqual(len(batch_fast), 1)
            self.assertTrue(batch_fast[0].is_fast)
            self.assertAlmostEqual(batch_fast[0].rim_height, fit_fast.rim_height, places=6)

            rebuilt = fit.to_crater(morphology=sim.morphology)
            self.assertAlmostEqual(rebuilt.rim_height, fit.rim_height, places=6)

    def test_measure_morphometry_complex_peak_tilt_and_overlapping_tags(self):
        """Complex craters recover central peak and floor tilt even when cookie-cut on the rim by a younger crater."""
        from cratermaker import Simulation

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                target="Moon",
                morphology="basicmoon",
                surface="hireslocal",
                sim_dir=simdir,
                local_location=(0.0, 0.0),
                local_radius=80_000.0,
                resolution=500.0,
                overwrite=True,
                seed=77,
                do_slope_collapse=False,
            )
            c_big = sim.crater(
                diameter=50_000.0,
                location=(0.0, 0.0),
                rim_height=1020.0,
                floor_elevation=-2300.0,
                peak_height=880.0,
                peak_width=2100.0,
                floor_tilt=1.9,
                floor_tilt_bearing=55.0,
                conserve_volume=False,
            )
            sim.emplace(c_big, conserve_volume=False)

            # Emplace a smaller younger crater directly on the eastern rim of `c_big`
            east_loc = sim.surface.compute_location_from_distance_bearing(
                distances=24_500.0, bearings=90.0, reference_location=(0.0, 0.0)
            )
            c_young = sim.crater(diameter=10_000.0, location=east_loc, conserve_volume=False)
            sim.emplace(c_young, conserve_volume=False)

            batch = sim.measure_morphometry()
            self.assertEqual(len(batch), 2)
            by_id = batch.by_id()
            m_big = by_id[int(c_big.id)]
            self.assertAlmostEqual(m_big.rim_height, 1020.0, delta=25.0)
            self.assertAlmostEqual(m_big.floor_elevation, -2300.0, delta=35.0)
            self.assertAlmostEqual(m_big.peak_height, 880.0, delta=45.0)
            self.assertAlmostEqual(m_big.floor_tilt, 1.9, delta=0.15)
            self.assertAlmostEqual(m_big.floor_tilt_bearing, 55.0, delta=4.0)

    def test_degraded_or_erased_crater_returns_zero_not_nan(self):
        """When a crater's rim cannot be fit due to degradation, breach, or tag erasure, measured rim/floor/d_over_D return 0.0 (not NaN)."""
        import numpy as np

        from cratermaker import Simulation

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                target="Moon",
                morphology="basicmoon",
                counting="depthcount",
                surface="hireslocal",
                sim_dir=simdir,
                local_location=(0.0, 0.0),
                local_radius=2000.0,
                resolution=20.0,
                overwrite=True,
                seed=101,
                do_slope_collapse=False,
            )
            c_small = sim.emplace(diameter=800.0, location=(0.0, 0.0), monte_carlo=False)[0]
            self.assertGreater(c_small.measured_rim_height, 0.0)
            self.assertGreater(c_small.measured_depth_to_diameter, 0.0)

            # Case 1: >180 deg rim breach (leaving < 180 deg of western tags before tally purges them)
            # so `measure_rim` cannot fit a closed outline -> fast morphometry returns 0.0, not NaN.
            sim.surface.local.apply_diffusion(5.0 * c_small.radius**2)
            east_loc = sim.surface.compute_location_from_distance_bearing(
                distances=350.0, bearings=90.0, reference_location=(0.0, 0.0)
            )
            c_breach = sim.morphology.Crater(diameter=1350.0, location=east_loc, monte_carlo=False)
            sim.morphology.form_craters([c_breach])
            c_small.reset()

            m_breached = c_small.measure_morphometry(fast=True)
            self.assertGreater(m_breached.n_tagged_faces, 0)
            self.assertFalse(m_breached.converged)
            self.assertEqual(m_breached.rim_height, 0.0)
            self.assertEqual(m_breached.floor_elevation, 0.0)
            self.assertEqual(m_breached.depth_to_diameter, 0.0)
            self.assertEqual(c_small.measured_rim_height, 0.0)
            self.assertEqual(c_small.measured_floor_elevation, 0.0)
            self.assertEqual(c_small.measured_depth_to_diameter, 0.0)
            self.assertFalse(np.isnan(c_small.measured_rim_height))
            self.assertGreater(
                sim.counting.measure_degradation_state(c_small),
                sim.counting.visibility_function(c_small),
            )

            # Case 2: After tally() / complete cookie-cutting (0 surviving crater_id tags on the surface),
            # measured properties also return 0.0 (never NaN) and report a fully degraded state.
            sim.counting.tally(quiet=True)
            self.assertNotIn(int(c_small.id), sim.counting.observed)
            c_small.reset()
            self.assertEqual(c_small.measured_rim_height, 0.0)
            self.assertEqual(c_small.measured_floor_elevation, 0.0)
            self.assertEqual(c_small.measured_depth_to_diameter, 0.0)
            self.assertGreater(
                sim.counting.measure_degradation_state(c_small),
                sim.counting.visibility_function(c_small),
            )

    def test_emplace_volume_retry_updates_returned_crater_in_place(self):
        """When sim.emplace redraws a crater that fails initial volume conservation, the returned Crater reflects the emplaced draw."""
        import numpy as np

        from cratermaker import Simulation

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                target="Moon",
                morphology="basicmoon",
                counting="depthcount",
                surface="hireslocal",
                sim_dir=simdir,
                local_location=(0.0, 0.0),
                local_radius=80.0,
                resolution=2.0,
                overwrite=True,
                seed=71234325,
            )
            # Construct a 20-face-wide crater (< 50 faces, >= 8 faces) whose exaggerated rim uplift yields
            # excavated_volume <= 0, forcing a Monte Carlo retry.
            unbalanced = sim.morphology.Crater(
                diameter=40.0,
                location=(0.0, 0.0),
                morphology_type="simple",
                rim_height=12.0,
                rim_width=18.0,
                floor_elevation=-0.5,
                floor_radius=2.0,
                morphology=sim.morphology,
                conserve_volume=False,
            )
            old_id = int(unbalanced.id)
            emplaced = sim.emplace(unbalanced)[0]

            self.assertIs(emplaced, unbalanced)
            self.assertNotEqual(int(emplaced.id), old_id)
            self.assertIn(int(emplaced.id), sim.counting.observed)
            self.assertTrue(np.isfinite(emplaced.measured_rim_height))
            self.assertGreater(emplaced.measured_rim_height, 0.0)
            self.assertGreater(emplaced.measured_depth_to_diameter, 0.0)


if __name__ == "__main__":
    unittest.main()
