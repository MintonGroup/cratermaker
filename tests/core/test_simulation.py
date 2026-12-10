import tempfile
import unittest

# This will suppress the warning issued by xarray starting in version 2023.12.0 about the change in the API regarding .dims
# The API change does not affect the functionality of the code, so we can safely ignore the warning
import warnings
from pathlib import Path

import numpy as np

import cratermaker
from cratermaker import Crater, Target

warnings.filterwarnings("ignore", category=FutureWarning, module="xarray")
warnings.filterwarnings("ignore", category=FutureWarning, module="uxarray")


def warning_with_breakpoint(message, category, filename, lineno, file=None, line=None):
    print(f"{category} Warning in line {lineno} of {filename} : {message}")
    return


class TestSimulation(unittest.TestCase):
    def setUp(self):
        orig_showwarning = warnings.showwarning
        warnings.showwarning = warning_with_breakpoint
        self.addCleanup(setattr, warnings, "showwarning", orig_showwarning)
        # Initialize a target and surface for testing
        target = Target(name="Moon")
        self.pix = target.radius / 10.0
        self.gridlevel = 5

    def test_simulation_defaults(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cratermaker.Simulation(sim_dir=simdir, grid_level=self.gridlevel)
            self.assertEqual(sim.target.name, "Moon")

    def test_simulation_save(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            # Test basic save operation
            sim = cratermaker.Simulation(sim_dir=simdir, grid_level=self.gridlevel)
            sim.save()

            # Test that variables are saved correctly
            sim.surface.update_elevation(1.0)
            np.testing.assert_array_equal(
                sim.surface.uxds["node_elevation"].values,
                np.ones(sim.surface.uxds.uxgrid.n_node),
            )
            np.testing.assert_array_equal(
                sim.surface.uxds["face_elevation"].values,
                np.ones(sim.surface.uxds.uxgrid.n_face),
            )

            sim.save()
            self.assertTrue(sim.surface.zarr_store_path.exists())
            ds = sim.surface.read_saved_output(interval=sim.interval).isel(interval=-1)
            np.testing.assert_array_equal(ds["node_elevation"].values, np.ones(sim.surface.uxds.uxgrid.n_node))
            np.testing.assert_array_equal(ds["face_elevation"].values, np.ones(sim.surface.uxds.uxgrid.n_face))

            # Verify lazy single-variable loading skips unrequested variables
            ds_lazy = sim.surface.read_saved_output(interval=sim.interval, variables=["face_elevation"]).isel(interval=-1)
            self.assertIn("face_elevation", ds_lazy.data_vars)
            self.assertNotIn("node_elevation", ds_lazy.data_vars)
            np.testing.assert_array_equal(ds_lazy["face_elevation"].values, np.ones(sim.surface.uxds.uxgrid.n_face))

        return

    def test_emplace(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            cdiam = 2 * self.pix
            sim = cratermaker.Simulation(sim_dir=simdir, grid_level=self.gridlevel, save_actions=None)
            crater = cratermaker.Crater(diameter=cdiam)
            sim.emplace(crater)
            pdiam = crater.projectile_diameter

            sim.emplace(diameter=cdiam)
            sim.emplace(projectile_diameter=pdiam)
        return

    def test_populate(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cratermaker.Simulation(sim_dir=simdir, grid_level=self.gridlevel, save_actions=None)
            # Test that populate will work even if no craters are returned
            sim.populate(age=1e-6)
            sim.populate(age=3.8e3)
        return

    def test_run(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            common_args = {
                "sim_dir": simdir,
                "grid_level": self.gridlevel,
                "overwrite": True,
                "save_actions": None,
            }
            sim = cratermaker.Simulation(do_subpixel_degradation=True, **common_args)
            sim.run(age=1000)

            sim = cratermaker.Simulation(**common_args)
            sim.run(age=1000, time_interval=100)

            # Test that the simulation doesn't fail when the age doesn't divide evenly by the time_interval
            sim = cratermaker.Simulation(**common_args)
            sim.run(age=1010, time_interval=100)

            # Test runs with a single time interval between time_start and time_end
            sim = cratermaker.Simulation(**common_args)
            sim.run(time_start=1010, time_end=1000, time_interval=10)

            # Tests if a run can continue where a previous run left off
            sim.run(time_start=1000, time_end=900, time_interval=10)

            # Tests that runs can continue without passing time_start explicitly
            sim.run(time_end=880, time_interval=10)
        return

    def test_invalid_run_args(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cratermaker.Simulation(sim_dir=simdir, grid_level=self.gridlevel, save_actions=None)

            # Test case: Neither the age nor the diameter_number argument is provided
            with self.assertRaises(ValueError):
                sim.run()

            # Test case: Both the age and diameter_number arguments are provided
            with self.assertRaises(ValueError):
                sim.run(age=3.8e3, diameter_number=(300e3, 80))

            # Test case: Both the time_end and diameter_number_end arguments are provided
            with self.assertRaises(ValueError):
                sim.run(time_end=3.0e3, diameter_number_end=(300e3, 80))

            # Test case: The age argument is provided but is not a scalar
            with self.assertRaises(ValueError):
                sim.run(age=[3.8e3])

            # Test case: The time_end argument is provided but is not a scalar
            with self.assertRaises(ValueError):
                sim.run(time_end=[3.0e3])

            # Test case: The time_interval is provided but is not a positive scalar
            with self.assertRaises(ValueError):
                sim.run(time_start=3.8e3, time_interval=-100.0)

            # Test case: The time_interval provided is negative, or is greater than age - time_end
            with self.assertRaises(ValueError):
                sim.run(time_start=3.8e3, time_end=3.0e3, time_interval=1000.0)

            # Test case: The diameter_number argument is not a pair of values, or any of them are less than 0
            with self.assertRaises(ValueError):
                sim.run(diameter_number=(300e3, -80))

            # Test case: The diameter_number_end argument is not a pair of values, or any of them are less than 0
            with self.assertRaises(ValueError):
                sim.run(diameter_number_end=(300e3, -80))

            # Test case: The diameter_number_interval argument is not a pair of values, or any of them are less than 0
            with self.assertRaises(ValueError):
                sim.run(diameter_number_interval=(300e3, -80))

            # Test case: The ninterval is provided but is not an integer or is less than 1
            with self.assertRaises(ValueError):
                sim.run(age=3.8e3, n_intervals=0)

            # Test case: The ninterval is provided and  time_interval is also provided
            with self.assertRaises(ValueError):
                sim.run(age=3.8e3, n_intervals=100, time_interval=100.0)

        return

    def test_simulation_to_config(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            # First simulation: no target passed, should default to "Moon"
            sim = cratermaker.Simulation(sim_dir=simdir, grid_level=self.gridlevel, overwrite=True)
            self.assertIsInstance(sim.target, Target)
            self.assertEqual(sim.target.name, "Moon")
            del sim

            # Second simulation: override target with "Mars"
            sim = cratermaker.Simulation.load(simdir, target="Mars")
            self.assertEqual(sim.target.name, "Mars")
            self.assertEqual(sim.production.version, "Mars")
            del sim

            # Third simulation: no target passed, should read "Mars" from config
            sim = cratermaker.Simulation.load(simdir)
            self.assertEqual(sim.target.name, "Mars")
            del sim
        return

    def test_save_actions(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            common_args = {"sim_dir": simdir, "grid_level": self.gridlevel, "overwrite": True}

            # Test default behavior (no surprise plotting by default; opt-in via save_actions="default")
            sim = cratermaker.Simulation(**common_args)
            self.assertEqual(len(sim.save_actions), 0)
            sim = cratermaker.Simulation(save_actions="default", **common_args)
            self.assertEqual(len(sim.save_actions), 1)
            sim = cratermaker.Simulation(save_actions=None, **common_args)
            self.assertEqual(len(sim.save_actions), 0)

            new_sim_save_action = {
                "plot": {
                    "include_counting": True,
                    "show": False,
                    "save": True,
                }
            }
            new_counting_save_action = {"export": {"driver": "SCC", "crater_type": "both"}}
            ninterval = 4

            old_sim_action_len = len(sim.save_actions)
            old_count_action_len = len(sim.counting.save_actions)
            sim.add_save_action(new_sim_save_action)
            sim.counting.add_save_action(new_counting_save_action)
            self.assertEqual(len(sim.save_actions), old_sim_action_len + 1)
            self.assertEqual(len(sim.counting.save_actions), old_count_action_len + 1)
            sim.run(age=4000, n_intervals=ninterval)
            img_out = list(sim.counting.plot_dir.glob(f"*.{sim.counting._output_image_file_extension}"))
            self.assertEqual(len(img_out), ninterval + 1)
            scc_out = list(sim.counting.export_dir.glob("*.scc"))
            self.assertEqual(len(scc_out), 2 * (ninterval + 1))
        return

    def test_volume_conservation(self):
        # Craters and their ejecta, and the degradation they cause, only move material around, so a simulation should not change
        # the total volume of the surface beyond rounding error. Craters that the mesh resolves so poorly that their sampled shape
        # removes no material are skipped, as their ejecta could not balance them. Peak-ring and multiring basins above 250 km
        # undergo crustal thinning and mantle rebound (_REBOUND_ONSET) so their post-relaxation cavity is not held to local volume
        # conservation; craters are therefore limited to <= 250 km here. (Modeled on example 1.2.)
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cratermaker.Simulation(
                target="Moon",
                morphology="basicmoon",
                largest_crater=250e3,
                grid_level=self.gridlevel,
                save_observed=False,
                save_emplaced=False,
                sim_dir=simdir,
                overwrite=True,
                seed=3234653,
            )
            area = np.asarray(sim.surface.face_area)
            initial_elevation = np.array(sim.surface.face_elevation, dtype=float)
            sim.run(age=4310)
            change = np.asarray(sim.surface.face_elevation) - initial_elevation
            net = np.sum(change * area)
            gross = np.sum(np.abs(change) * area)
            self.assertGreater(gross, 0.0)
            self.assertLess(abs(net) / gross, 1e-12, f"net volume change {net:.3e} m3 out of {gross:.3e} m3 moved")

    def test_count_superdomain(self):
        # On a hireslocal surface, a crater centered outside the local region is only tagged for counting when count_superdomain
        # is set, either for the simulation (passed to the Counting model) or for one emplace call, and the setting is kept when
        # the simulation is resumed
        def offside_crater(sim, **kwargs):
            local_radius = sim.surface.local.radius
            sim.emplace(radius=800e3, relative_location={"distance": local_radius + 200e3, "bearing": 90.0}, **kwargs)
            return len(sim.counting.observed)

        settings = {"resolution": 10e3, "local_radius": 250e3, "seed": 234471661}
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cratermaker.Simulation(surface="hireslocal", sim_dir=simdir, overwrite=True, **settings)
            self.assertFalse(sim.counting.count_superdomain)
            self.assertEqual(offside_crater(sim), 0)
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cratermaker.Simulation(surface="hireslocal", sim_dir=simdir, overwrite=True, **settings)
            self.assertEqual(offside_crater(sim, count_superdomain=True), 1)
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cratermaker.Simulation(surface="hireslocal", sim_dir=simdir, overwrite=True, count_superdomain=True, **settings)
            self.assertTrue(sim.counting.count_superdomain)
            self.assertEqual(offside_crater(sim), 1)
            sim.save()
            resumed = cratermaker.Simulation.load(simdir)
            self.assertTrue(resumed.counting.count_superdomain)

    def test_resume_reproduces_run(self):
        # A run resumed from its saved state continues exactly as an uninterrupted run would: the state of the random number
        # generator saved with the simulation is restored, not replaced by one freshly seeded (and advanced by the setup)
        kw = {"morphology": "basicmoon", "seed": 230982307, "grid_level": 4, "save_actions": [], "do_counting": True}

        def interval_craters(sim_obj, interval):
            _obs, emp = sim_obj.counting.read_saved_output(interval=interval)
            return np.sort(emp["diameter"].values.ravel())

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as continuous, tempfile.TemporaryDirectory(
            ignore_cleanup_errors=True
        ) as resumed:
            sim_cont = cratermaker.Simulation(sim_dir=continuous, overwrite=True, **kw)
            sim_cont.run(time_start=4310, time_end=4290, time_interval=10)
            final_state = sim_cont.rng.state

            sim = cratermaker.Simulation(sim_dir=resumed, overwrite=True, **kw)
            sim.run(time_start=4310, time_end=4300, time_interval=10)
            saved_state = sim.rng.state
            del sim
            sim = cratermaker.Simulation.load(resumed, **kw)
            self.assertEqual(sim.rng.state, saved_state)
            sim.run(time_start=4310, time_end=4290, time_interval=10)
            self.assertEqual(sim.rng.state, final_state)
            np.testing.assert_array_equal(interval_craters(sim_cont, 2), interval_craters(sim, 2))

    def test_crater_size_limits(self):
        # The smallest and largest crater sizes given to the constructor are applied, limited to the surface and the target, and
        # kept when the simulation is resumed (unless new ones are given)
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cratermaker.Simulation(
                target="Moon",
                grid_level=self.gridlevel,
                sim_dir=simdir,
                overwrite=True,
                smallest_crater=100e3,
                largest_crater=400e3,
            )
            self.assertEqual(sim.smallest_crater, 100e3)
            self.assertEqual(sim.largest_crater, 400e3)
            sim.save()
            resumed = cratermaker.Simulation.load(simdir)
            self.assertEqual(resumed.smallest_crater, 100e3)
            self.assertEqual(resumed.largest_crater, 400e3)
            overridden = cratermaker.Simulation.load(simdir, largest_crater=300e3)
            self.assertEqual(overridden.largest_crater, 300e3)
            capped = cratermaker.Simulation(
                target="Moon", grid_level=self.gridlevel, sim_dir=simdir, overwrite=True, largest_crater=1e9
            )
            self.assertEqual(capped.largest_crater, capped.target.diameter)

    def test_quasimc_reproducible(self):
        # The quasi-Monte Carlo craters must be created with the simulation's random number generator, so that two simulations
        # with the same seed produce the same craters (including the randomly drawn projectile properties).
        attrs = ("id", "time", "diameter", "transient_diameter", "projectile_velocity", "projectile_angle", "orientation")
        results = []
        for _ in range(2):
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                quasimc_file = Path(simdir) / "qmc.csv"
                with Path.open(quasimc_file, "w") as f:
                    f.write(
                        "name,latitude,longitude,diameter,production_time,production_time_stdev,production_D,production_N,production_N_stdev,production_sequence\n"
                    )
                    f.write("South Pole-Aitken,-53,191,2400000,,,20,999,,0\n")
                    f.write("Nectaris,-15.6,35.1,885000,,,20,172,20,40\n")
                    f.write("Imbrium,37,341.5,1321000,3922,12,,,,100\n")
                sim = cratermaker.Simulation(
                    sim_dir=simdir,
                    grid_level=4,
                    overwrite=True,
                    quasimc_file=quasimc_file,
                    seed=8675309,
                )
                from_file = [tuple(getattr(c, a) for a in attrs) for c in sim.quasimc_craters]
                merged = sim.populate(time_start=4500, time_end=3800, emplace=False)
                named = [tuple(getattr(c, a) for a in attrs) for c in merged if c.name is not None]
                results.append((from_file, named))
        self.assertEqual(len(results[0][1]), 3)
        self.assertEqual(results[0], results[1])

    def test_quasimc(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            quasimc_file = Path(simdir) / "qmc.csv"
            with Path.open(quasimc_file, "w") as f:
                f.write(
                    "name,latitude,longitude,diameter,production_time,production_time_stdev,production_D,production_N,production_N_stdev,production_sequence\n"
                )
                f.write("South Pole-Aitken,-53,191,2400000,,,20,999,,0\n")
                f.write("Vaporum,14.2,3.1,410000,,,,,,5\n")
                f.write("Fecunditatis,-4.6,52,690000,,,90,10,4,10\n")
                f.write("Nectaris,-15.6,35.1,885000,,,20,172,20,40\n")
                f.write("Imbrium,37,341.5,1321000,3922,12,,,,100\n")

            sim = cratermaker.Simulation(
                sim_dir=simdir, grid_level=self.gridlevel, overwrite=True, quasimc_file=quasimc_file
            )
            self.assertEqual(len(sim.quasimc_craters), 5)
            self.assertTrue(all(isinstance(crater, Crater) for crater in sim.quasimc_craters))
            self.assertTrue(
                all(
                    crater.name in ["South Pole-Aitken", "Vaporum", "Fecunditatis", "Nectaris", "Imbrium"]
                    for crater in sim.quasimc_craters
                )
            )
            self.assertTrue(all(crater.time is not None for crater in sim.quasimc_craters))
            min_diameter = min([crater.diameter for crater in sim.quasimc_craters])
            self.assertEqual(sim.largest_crater, min_diameter)

            sim.quasimc_craters.append(
                sim.Crater(
                    name="Copernicus",
                    location=(339.9214, 9.6209),
                    diameter=96070,
                    production_time=(800.0, 15.0),
                    production_sequence=200,
                )
            )

            self.assertEqual(len(sim.quasimc_craters), 6)
            self.assertTrue(all(isinstance(crater, Crater) for crater in sim.quasimc_craters))
            self.assertTrue(
                all(
                    crater.name in ["South Pole-Aitken", "Vaporum", "Fecunditatis", "Nectaris", "Imbrium", "Copernicus"]
                    for crater in sim.quasimc_craters
                )
            )
            self.assertTrue(all(crater.time is not None for crater in sim.quasimc_craters))
            min_diameter = min([crater.diameter for crater in sim.quasimc_craters])
            self.assertEqual(sim.largest_crater, min_diameter)

            with Path.open(quasimc_file, "w") as f:
                f.write(
                    "name,latitude,longitude,diameter,production_time,production_time_stdev,production_D,production_N,production_N_stdev,production_sequence\n"
                )
                f.write("South Pole-Aitken,-53,191,2400000,,,20,999,,0\n")
                f.write("Vaporum,14.2,3.1,410000,,,,,,5\n")
                f.write("Fecunditatis,-4.6,52,690000,,,90,10,4,10\n")
                f.write("Nectaris,-15.6,35.1,885000,,,20,172,20,40\n")
                f.write("Imbrium,37,341.5,1321000,3922,12,,,,100\n")
                f.write("Tycho,-43.2958,348.7847,85294,109,4,,,,300\n")

            sim.quasimc_file = quasimc_file
            self.assertEqual(len(sim.quasimc_craters), 6)
            self.assertTrue(
                all(
                    crater.name in ["South Pole-Aitken", "Vaporum", "Fecunditatis", "Nectaris", "Imbrium", "Tycho"]
                    for crater in sim.quasimc_craters
                )
            )
            self.assertTrue(all(crater.time is not None for crater in sim.quasimc_craters))
            min_diameter = min([crater.diameter for crater in sim.quasimc_craters])
            self.assertEqual(sim.largest_crater, min_diameter)

            sim.largest_crater = 200e3
            self.assertEqual(sim.largest_crater, 200e3)
            self.assertEqual(sim.production.diameter_range[1], 200e3)

        return

    def test_positive_only_regolith(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cratermaker.Simulation(
                sim_dir=simdir, grid_level=4, save_actions=None, save_observed=False, seed=42
            )
            sim.run(age=4310)
            self.assertFalse(any(sim.surface.regolith_thickness < 0))

        return

    def test_repeatable_crater_copy(self):
        """
        Tests two things: Copied+modified craters retain their old non-modified values and repeated craters called with the same simulation rng_seed are the same.
        """
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            crater_vals = []
            diffs = ["location", "projectile_velocity", "orientation", "id"]
            sames = ["diameter", "time"]
            ignores = ["ejecta_rmax", "emplaceable"]
            for sim_num in range(2):
                sim = cratermaker.Simulation(
                    sim_dir=simdir, grid_level=self.gridlevel, overwrite=True, seed=2345253
                )

                for iteration in range(2):
                    crater = sim.Crater(diameter=5000.0, time=1000.0)
                    new_crater = sim.Crater(crater=crater, time=2000.0)
                    crater_dict = crater.as_dict()
                    crater_vals.append(crater_dict)
                    new_crater_dict = new_crater.as_dict()
                    test_dict = {
                        k: crater_dict[k] != new_crater_dict[k]
                        if k == "time" or k == "id"
                        else crater_dict[k] == new_crater_dict[k]
                        for k in crater_dict
                        if k not in ignores
                    }
                    mismatch = {k: v for k, v in test_dict.items() if not v}
                    self.assertTrue(
                        all(test_dict.values()),
                        msg=f"Failed for sim_num {sim_num} iteration {iteration}. Mismatched keys: {mismatch.keys()}",
                    )

                self.assertTrue(
                    all(crater_vals[-2][k] == crater_vals[-1][k] for k in sames),
                    msg=f"Failed same values check on sim_num {sim_num}",
                )
                self.assertTrue(
                    all(crater_vals[-2][k] != crater_vals[-1][k] for k in diffs),
                    msg=f"Failed different values check on sim_num {sim_num}",
                )

            combo = diffs + sames
            self.assertTrue(
                all(crater_vals[0][k] == crater_vals[2][k] for k in combo),
                msg="Failed repeatability of iteration 0 between the two sims",
            )
            self.assertTrue(
                all(crater_vals[1][k] == crater_vals[3][k] for k in combo),
                msg="Failed repeatability of iteration 1 between the two sims",
            )

    def test_resume_loads_saved_counting_data(self):
        """Resuming a saved simulation with reset=False reloads saved observed and emplaced craters."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cratermaker.Simulation(
                sim_dir=simdir, grid_level=self.gridlevel, save_actions=None, seed=42
            )
            sim.emplace(diameter=500e3, location=(25.0, 30.0))
            sim.save()
            self.assertGreaterEqual(sim.counting.n_observed, 1)
            self.assertGreaterEqual(sim.counting.n_emplaced, 1)

            resumed = cratermaker.Simulation.load(simdir)
            self.assertEqual(resumed.surface.gridlevel, self.gridlevel)
            self.assertEqual(resumed.counting.n_observed, sim.counting.n_observed)
            self.assertEqual(resumed.counting.n_emplaced, sim.counting.n_emplaced)
            self.assertIs(resumed.counting.emplaced[0].morphology, resumed.morphology)

    def test_prebuilt_components_propagate_dependencies(self):
        """Passing pre-built component instances to Simulation propagates their embedded dependencies."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            mars_surface = cratermaker.Surface(
                "icosphere", grid_level=self.gridlevel, target="Mars", sim_dir=simdir
            )
            sim_from_surface = cratermaker.Simulation(surface=mars_surface, sim_dir=simdir, overwrite=True)
            self.assertIs(sim_from_surface.surface, mars_surface)
            self.assertIs(sim_from_surface.target, mars_surface.target)
            self.assertIs(sim_from_surface.scaling.target, mars_surface.target)
            self.assertIs(sim_from_surface.production.target, mars_surface.target)
            self.assertIs(sim_from_surface.projectile.target, mars_surface.target)

            morph = cratermaker.Morphology("realmoon", surface=mars_surface, sim_dir=simdir, seed=7)
            sim_from_morph = cratermaker.Simulation(morphology=morph, sim_dir=simdir, overwrite=True)
            self.assertIs(sim_from_morph.morphology, morph)
            self.assertIs(sim_from_morph.surface, morph.surface)
            self.assertIs(sim_from_morph.counting, morph.counting)
            self.assertIs(sim_from_morph.scaling, morph.scaling)
            self.assertIs(sim_from_morph.target, morph.surface.target)


class TestPre10API(unittest.TestCase):
    def test_in_memory_context_manager_and_no_cwd_pollution(self):
        import os

        with tempfile.TemporaryDirectory() as cwd_tmp:
            orig_cwd = Path.cwd()
            try:
                os.chdir(cwd_tmp)
                with cratermaker.Simulation(grid_level=3, seed=42) as sim:
                    tmp_path = Path(sim.sim_dir)
                    self.assertTrue(tmp_path.exists())
                    self.assertEqual(len(sim.save_actions), 0)
                    sim.emplace(diameter=300e3, location=(0.0, 0.0))
                    self.assertEqual(sim.elevation.shape, (sim.surface.n_face,))
                self.assertFalse(tmp_path.exists())
                # Nothing written to CWD
                self.assertEqual(list(Path(cwd_tmp).iterdir()), [])
            finally:
                os.chdir(orig_cwd)

    def test_overwrite_and_load_lifecycle(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim1 = cratermaker.Simulation(sim_dir=simdir, target="Mars", grid_level=3, seed=7)
            sim1.emplace(diameter=400e3, location=(10.0, 20.0))
            sim1.save()

            # Default overwrite=False refuses to clobber existing simulation
            with self.assertRaises(FileExistsError):
                cratermaker.Simulation(sim_dir=simdir, grid_level=3)

            # Simulation.load resumes cleanly
            resumed = cratermaker.Simulation.load(simdir)
            self.assertEqual(resumed.target.name, "Mars")
            self.assertEqual(resumed.sim_dir, Path(simdir).resolve())

            # overwrite=True replaces cleanly
            fresh = cratermaker.Simulation(sim_dir=simdir, target="Moon", grid_level=3, overwrite=True)
            self.assertEqual(fresh.target.name, "Moon")

    def test_direct_constructors_and_snake_case(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            target = cratermaker.Target("Mars")
            self.assertEqual(target.name, "Mars")

            surf = cratermaker.Surface("icosphere", grid_level=3, sim_dir=simdir)
            self.assertEqual(surf.grid_level, 3)

            prod = cratermaker.Production("zahnle", target="Europa")
            self.assertEqual(prod.component_name, "zahnle")

            morph = cratermaker.Morphology("basicmoon", do_rays=True, surface=surf, sim_dir=simdir)
            self.assertTrue(morph.do_rays)

            scaling = cratermaker.Scaling("ctem", target=target)
            self.assertEqual(scaling.component_name, "ctem")

            proj = cratermaker.Projectile("asteroids", target=target)
            self.assertEqual(proj.component_name, "asteroids")

    def test_strict_kwargs_typo_validation(self):
        with self.assertRaises(TypeError) as ctx:
            cratermaker.Simulation(grid_levl=3)
        msg = str(ctx.exception)
        self.assertIn("grid_levl", msg)
        self.assertIn("did you mean", msg)

    def test_iter_run_on_interval_quantity_and_fluent_subsurface(self):
        import astropy.units as u

        from cratermaker.components.surface import _resolve_variable_name

        self.assertEqual(_resolve_variable_name("elevation"), "face_elevation")
        self.assertEqual(_resolve_variable_name("regolith"), "regolith_thickness")
        self.assertEqual(_resolve_variable_name("albedo"), "surface_albedo")

        with cratermaker.Simulation(
            grid_level=3,
            morphology="basicmoon",
            do_rays=False,
            subsurface="composition",
            seed=11,
        ) as sim:
            comp = sim.subsurface.composition
            chained = (
                comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35)
                .add_material("basalt", bulk_density=3000.0, albedo=0.09)
                .set_basement("anorthosite")
                .set_mixing("none")
            )
            self.assertIs(chained, comp)
            self.assertIsNotNone(sim.albedo)

            c = sim.crater(diameter=250 * u.km, location=(0.0, 0.0))
            self.assertAlmostEqual(c.diameter, 250e3, places=3)

            steps = []
            for step in sim.iter_run(age=1.0 * u.Gyr, n_intervals=2):
                steps.append(step)
            self.assertEqual(steps, [1, 2])

    def test_deprecation_warnings(self):
        import warnings

        # New API should emit zero DeprecationWarnings
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", DeprecationWarning)
            with cratermaker.Simulation(grid_level=3, morphology="basicmoon", do_rays=False, seed=5) as sim:
                sim.run(age=100.0, n_intervals=1)
                _ = sim.Crater(diameter=1000.0)
            _ = cratermaker.Crater(diameter=1000.0)
            surf = cratermaker.Surface("icosphere", grid_level=3, sim_dir=sim.sim_dir)
            self.assertEqual(surf.grid_level, 3)
        cm_pkg_dir = Path(cratermaker.__file__).resolve().parent
        cm_deprecations = [
            w
            for w in caught
            if issubclass(w.category, DeprecationWarning)
            and "is deprecated" in str(w.message)
            and Path(w.filename).resolve().is_relative_to(cm_pkg_dir)
        ]
        self.assertEqual(cm_deprecations, [])

        # Legacy API calls should emit clear DeprecationWarnings
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", DeprecationWarning)
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                sim = cratermaker.Simulation(
                    simdir=simdir,
                    gridlevel=3,
                    morphology="basicmoon",
                    dorays=False,
                    rng_seed=5,
                    reset=True,
                    ask_overwrite=False,
                )
                sim.run(age=100.0, ninterval=1)
                _ = cratermaker.Surface.maker("icosphere", gridlevel=3, simdir=simdir)
                _ = cratermaker.Crater.maker(diameter=1000.0)
        msgs = [str(w.message) for w in caught if issubclass(w.category, DeprecationWarning)]
        for expected in (
            "simdir",
            "gridlevel",
            "dorays",
            "rng_seed",
            "reset",
            "ask_overwrite",
            "ninterval",
            "Surface.maker",
            "Crater.maker",
        ):
            self.assertTrue(any(expected in m for m in msgs), f"Expected DeprecationWarning for '{expected}', got: {msgs}")

    def test_unified_directory_layout_and_lazy_creation(self):
        """Verify unified data/, plots/, exports/ layout, lazy creation, CWD isolation, and legacy fallback."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as td:
            sim_path = Path(td) / "run1"
            sim = cratermaker.Simulation(
                sim_dir=sim_path,
                grid_level=3,
                save_actions=[],
                overwrite=True,
                seed=11,
                quiet=True,
            )
            # Unified paths
            self.assertEqual(sim.data_dir, sim.sim_dir / "data")
            self.assertEqual(sim.surface.output_dir, sim.sim_dir / "data")
            self.assertEqual(sim.counting.output_dir, sim.sim_dir / "data")
            self.assertEqual(sim.plot_dir, sim.sim_dir / "plots")
            self.assertEqual(sim.surface.plot_dir, sim.sim_dir / "plots")
            self.assertEqual(sim.counting.plot_dir, sim.sim_dir / "plots")
            self.assertEqual(sim.export_dir, sim.sim_dir / "exports")
            self.assertEqual(sim.surface.export_dir, sim.sim_dir / "exports")
            self.assertEqual(sim.counting.export_dir, sim.sim_dir / "exports")

            # Lazy creation: plots/ and exports/ must not exist until written
            self.assertTrue((sim_path / "cratermaker.yaml").exists())
            self.assertFalse((sim_path / "plots").exists())
            self.assertFalse((sim_path / "exports").exists())
            self.assertFalse((sim_path / "surface_images").exists())
            self.assertFalse((sim_path / "counting_images").exists())

            # Saving data creates data/ only, not plots/ or exports/
            sim.save()
            self.assertTrue((sim_path / "data").exists())
            self.assertFalse((sim_path / "plots").exists())
            self.assertFalse((sim_path / "exports").exists())

            # Exporting creates exports/ lazily
            sim.counting.to_scc_file(interval=0)
            self.assertTrue((sim_path / "exports").exists())
            self.assertTrue(any((sim_path / "exports").glob("*.scc")))

            # Ephemeral sim_dir=None: no CWD pollution for Simulation OR standalone Surface, export_dir -> CWD
            cwd_before = set(Path.cwd().iterdir())
            with cratermaker.Simulation(grid_level=3, save_actions=[], quiet=True) as tmp_sim:
                self.assertEqual(tmp_sim.export_dir, Path.cwd())
                self.assertEqual(tmp_sim.surface.export_dir, Path.cwd())
                self.assertEqual(tmp_sim.counting.export_dir, Path.cwd())
                self.assertNotEqual(tmp_sim.sim_dir.resolve(), Path.cwd().resolve())
            standalone_surf = cratermaker.Surface("icosphere", grid_level=3)
            self.assertNotEqual(standalone_surf.sim_dir.resolve(), Path.cwd().resolve())
            self.assertEqual(standalone_surf.export_dir, Path.cwd())
            self.assertEqual(set(Path.cwd().iterdir()), cwd_before)

            # Legacy fallback: if data/ doesn't exist but surface/ or counting/ does, output_dir reads legacy folder
            legacy_dir = Path(td) / "legacy_sim"
            (legacy_dir / "surface").mkdir(parents=True)
            (legacy_dir / "counting").mkdir(parents=True)
            leg_surf = cratermaker.Surface("icosphere", grid_level=3, sim_dir=legacy_dir)
            self.assertEqual(leg_surf.output_dir.resolve(), (legacy_dir / "surface").resolve())
            leg_cnt = cratermaker.Counting("depthcount", surface=leg_surf, sim_dir=legacy_dir)
            self.assertEqual(leg_cnt.output_dir.resolve(), (legacy_dir / "counting").resolve())

    def test_smallest_and_largest_crater_projectile_bounds(self):
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = cratermaker.Simulation(
                sim_dir=simdir,
                target="Europa",
                grid_level=4,
                overwrite=True,
                save_actions=[],
                quiet=True,
            )
            self.assertEqual(sim.production.generator_type, "projectile")
            sim.smallest_crater = 200e3
            sim.largest_crater = 800e3
            p_lo, p_hi = sim.production.diameter_range
            self.assertGreater(p_lo, 0.0)
            self.assertGreater(p_hi, p_lo)
            self.assertAlmostEqual(sim.smallest_crater, 200e3, delta=10.0)
            self.assertAlmostEqual(sim.largest_crater, 800e3, delta=100.0)

    def test_ray_model_simulation_and_yaml_persistence(self):
        """Simulation forwards ray_model to native populate/emplace and persists it across cratermaker.yaml reloads."""
        for model_name, expected_nmax, expected_npatt in (
            ("Blevins25", 5, 8),
            ("Minton19", 16, 1),
            ("Huang17", 5, 8),
        ):
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                sim = cratermaker.Simulation(
                    sim_dir=simdir,
                    grid_level=4,
                    morphology="basicmoon",
                    do_rays=True,
                    ray_model=model_name.lower(),
                    overwrite=True,
                    seed=23,
                    save_actions=[],
                    quiet=True,
                )
                self.assertEqual(sim.morphology.ray_model, model_name)
                self.assertEqual(sim.morphology.ray_nmax, expected_nmax)
                self.assertEqual(sim.morphology.ray_npatt, expected_npatt)
                sim.run(age=200.0, n_intervals=1)
                sim.save()
                sim.close()

                reloaded = cratermaker.Simulation.load(simdir, quiet=True)
                self.assertEqual(reloaded.morphology.ray_model, model_name)
                self.assertEqual(reloaded.morphology.ray_nmax, expected_nmax)
                self.assertEqual(reloaded.morphology.ray_npatt, expected_npatt)
                reloaded.close()


if __name__ == "__main__":
    unittest.main()
