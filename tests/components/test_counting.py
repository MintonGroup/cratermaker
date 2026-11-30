import tempfile
import unittest

from numpy.random import default_rng

from cratermaker import Counting, Crater, Morphology, Surface, Target

target = Target(name="Moon")
pix = target.radius / 10000.0
local_location = (0, 0)
local_radius = pix * 50
superdomain_scale_factor = 10000
surface_args = {
    "icosphere": {
        "gridlevel": 6,
    },
    "hireslocal": {
        "pix": pix,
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
                surface = Surface.maker(surface_type, simdir=simdir, target=target, ask_overwrite=False, reset=True, **args)
                counting = Counting.maker(surface=surface)
                morphology = Morphology.maker(counting=counting, ejecta_truncation=4.0)
                morphology.emplace(**crater[surface_type])
                self.assertEqual(counting.n_observed, 1, msg=f"Failed for surface type {surface_type}")
                self.assertEqual(counting.n_emplaced, 1, msg=f"Failed for surface type {surface_type}")
                del surface
                del counting
                del morphology

    def test_cookie_cutting(self):
        for surface_type, args in surface_args.items():
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                surface = Surface.maker(surface_type, simdir=simdir, target=target, ask_overwrite=False, reset=True, **args)
                counting = Counting.maker(surface=surface)
                morphology = Morphology.maker(counting=counting, ejecta_truncation=4.0)
                diameter = crater[surface_type]["diameter"]
                crater1 = Crater.maker(diameter=diameter, location=local_location)
                crater2 = Crater.maker(diameter=2 * diameter, location=local_location)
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
            surface = Surface.maker(simdir=simdir, target=target, gridlevel=4, ask_overwrite=False, reset=True)
            counting = Counting.maker(surface=surface)
            # The default counting model Crater type should be the base Crater, not derived from a MorphologyCrater
            self.assertTrue(issubclass(counting.Crater, Crater))
            self.assertFalse(issubclass(counting.Crater, MorphologyCrater))

            # Once it is associated with a Morphology model, the counting model's Crater type should match that of the morphology type
            morphology = Morphology.maker(counting=counting, ejecta_truncation=4.0)
            self.assertTrue(counting.Crater is morphology.Crater)

    def test_tally(self):
        # A fresh crater should survive a tally of the surface and of a local region
        surface_type = "hireslocal"
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            surface = Surface.maker(
                surface_type, simdir=simdir, target=target, ask_overwrite=False, reset=True, **surface_args[surface_type]
            )
            counting = Counting.maker(surface=surface)
            morphology = Morphology.maker(counting=counting, ejecta_truncation=4.0)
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

        morphology = Morphology.maker("realmoon", rng_seed=17)
        c1 = morphology.Crater.maker(final_diameter=1200.0, location=(10.0, -20.0), morphology=morphology, conserve_volume=False)
        c2 = morphology.Crater.maker(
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
            nc_path = f"{simdir}/craters.nc"
            ds_interval = ds.expand_dims(dim="interval").assign_coords({"interval": [0]})
            ds_interval["elapsed_time"] = xr.DataArray(data=[44.13], dims=["interval"], coords={"interval": [0]})
            ds_interval.to_netcdf(nc_path, engine="h5netcdf")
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
            surface = Surface.maker("icosphere", gridlevel=4, simdir=simdir, ask_overwrite=False)
            morphology = Morphology.maker("realmoon", surface=surface, simdir=simdir, ask_overwrite=False, rng_seed=17)
            crater = morphology.Crater.maker(final_diameter=500e3, location=(25.0, 30.0), conserve_volume=False)
            ds = Counting.to_xarray([crater])

            with patch.object(Surface, "maker", side_effect=AssertionError("Surface.maker should not be called")):
                loaded = morphology.Crater.from_xarray(ds)

            self.assertEqual(len(loaded), 1)
            self.assertEqual(loaded[0].id, crater.id)
            self.assertIs(loaded[0].morphology, morphology)
            self.assertEqual(surface.gridlevel, 4)


if __name__ == "__main__":
    unittest.main()
