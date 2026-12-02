import tempfile
import unittest

import numpy as np

from cratermaker import Simulation


class TestSubsurfaceComposition(unittest.TestCase):
    def test_mare_highlands_contact_transport_with_rays_and_persistence(self):
        """Two-material (anorthosite/basalt) hireslocal run with dorays=True transports material across contact and persists in Zarr."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                simdir=simdir,
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=10e3,
                pix=200.0,
                dorays=True,
                subsurface=["composition"],
                rng_seed=42,
                ask_overwrite=False,
                reset=True,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35)
            comp.add_material("basalt", bulk_density=3000.0, albedo=0.09)
            with self.assertRaises(ValueError):
                comp.add_material("invalid_albedo", albedo=1.5)

            # Anorthosite basement everywhere; thick basalt on western half (lon < 0)
            comp.set_basement("anorthosite")
            basalt_mask = sim.surface.face_lon < 0.0
            comp.add_initial_layer("basalt", thickness=np.where(basalt_mask, 500.0, 0.0))

            local_lon = np.asarray(sim.surface.local.face_lon)
            init_basalt = comp.surface_fraction("basalt", depth=1.0)
            np.testing.assert_allclose(init_basalt[local_lon < 0.0], 1.0)
            np.testing.assert_allclose(init_basalt[local_lon >= 0.0], 0.0)
            init_albedo = comp.surface_albedo(depth=1.0)
            np.testing.assert_allclose(init_albedo[local_lon < 0.0], 0.09)
            np.testing.assert_allclose(init_albedo[local_lon >= 0.0], 0.35)

            # Emplace a 2 km crater on the basalt side near the contact (-0.06 deg lon ~ -1.8 km)
            sim.emplace(diameter=2e3, location=(-0.06, 0.0))
            after_basalt = comp.surface_fraction("basalt", depth=1.0)

            # Basalt ejecta must now be deposited across the contact onto the eastern anorthosite side!
            east_basalt = after_basalt[local_lon > 0.0]
            self.assertGreater(float(east_basalt.max()), 0.5)
            self.assertGreater(int((east_basalt > 0.05).sum()), 10)

            # Virtual drill core on the eastern side near the contact shows fragmented basalt over competent anorthosite basement
            east_enriched_idx = int(np.where(local_lon > 0.0)[0][np.argmax(east_basalt)])
            loc_fi = int(sim.surface.local.face_indices[east_enriched_idx])
            core = comp.sample_core(face_index=loc_fi, max_depth=20.0)
            self.assertGreaterEqual(len(core["thicknesses"]), 2)
            self.assertGreater(core["fractions"]["basalt"][0], 0.5)
            self.assertAlmostEqual(core["fragmented"][0], 1.0)
            self.assertAlmostEqual(core["fractions"]["anorthosite"][-1], 1.0)
            self.assertAlmostEqual(core["fragmented"][-1], 0.0)

            # Subsurface regolith_thickness is synced onto surface.local.regolith_thickness
            reg_local = comp.regolith_thickness()
            self.assertGreater(float(reg_local.max()), 0.0)
            np.testing.assert_allclose(sim.surface.local.regolith_thickness, reg_local)

            # Save and reload from Zarr v3 ragged_shards (preserving both composition and fragmented regolith state)
            sim.save(skip_actions=True)
            reloaded = Simulation(simdir=simdir, reset=False, ask_overwrite=False, quiet=True)
            self.assertIsNotNone(reloaded.subsurface)
            reloaded_basalt = reloaded.subsurface.composition.surface_fraction("basalt", depth=1.0)
            np.testing.assert_allclose(reloaded_basalt, after_basalt, atol=1e-5)
            reloaded_reg = reloaded.subsurface.composition.regolith_thickness()
            np.testing.assert_allclose(reloaded_reg, reg_local, atol=1e-5)

            # Subpixel vertical mixing dilutes a thin veneer into the underlying substrate and fragments bedrock
            comp.apply_vertical_mixing(5.0)
            mixed_basalt = comp.surface_fraction("basalt", depth=0.0)
            self.assertLess(float(mixed_basalt[east_enriched_idx]), float(after_basalt[east_enriched_idx]) + 1e-9)
            self.assertGreaterEqual(float(comp.regolith_thickness().min()), 5.0 - 1e-9)

            # Stochastic Poisson overturning on subpixel primary SFD executes cleanly and stays in [0, 1]
            comp.set_mixing("poisson", excavation_ratio=0.1, secondary_factor=1.0)
            comp.apply_subpixel_poisson_mixing(sim.production, time_start=3500.0, time_end=3000.0, rng=sim.rng)
            after_poisson = comp.surface_fraction("basalt", depth=0.0)
            self.assertTrue(np.all((after_poisson >= 0.0) & (after_poisson <= 1.0)))

    def test_lateral_transport_and_volume_conservation(self):
        """Diffusive degradation and slope collapse transport material laterally while conserving every material's volume."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                simdir=simdir,
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=5e3,
                pix=250.0,
                dorays=True,
                subsurface=["composition"],
                rng_seed=123,
                ask_overwrite=False,
                reset=True,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35)
            comp.add_material("basalt", bulk_density=3000.0, albedo=0.09)
            comp.set_basement("anorthosite")

            # Thick explicit layers on both sides (1000 m) so neither diffusion nor slope collapse pops into basement
            west = sim.surface.face_lon < 0.0
            comp.add_initial_layer("basalt", thickness=np.where(west, 1000.0, 0.0))
            comp.add_initial_layer("anorthosite", thickness=np.where(west, 0.0, 1000.0))

            # Build a steep topographic scarp along the contact (west side 400 m higher than east side)
            # so both slope collapse and diffusive degradation drive basalt downhill onto anorthosite.
            local_lon = np.asarray(sim.surface.local.face_lon)
            scarp = np.where(local_lon < 0.0, 400.0, 0.0)
            sim.surface.local.update_elevation(scarp)

            datum = -2000.0
            vols_initial = comp.material_volumes(datum=datum, superdomain=True)
            self.assertGreater(vols_initial["basalt"], 0.0)
            self.assertGreater(vols_initial["anorthosite"], 0.0)

            # 1. Slope collapse across the scarp: must conserve both materials to machine precision
            #    and deposit basalt onto the eastern anorthosite side.
            sim.surface.local.slope_collapse(critical_slope_angle=30.0)
            vols_after_collapse = comp.material_volumes(datum=datum, superdomain=True)
            for mat in ("basalt", "anorthosite"):
                rel_err = abs(vols_after_collapse[mat] - vols_initial[mat]) / vols_initial[mat]
                self.assertLess(rel_err, 1e-12, f"Slope collapse did not conserve {mat}: rel_err={rel_err}")
            east_after_collapse = comp.surface_fraction("basalt", depth=1.0)[local_lon >= 0.0]
            self.assertGreater(float(east_after_collapse.max()), 0.5)

            # 2. Diffusive degradation across the remaining slope: must conserve both materials to machine precision
            #    and transport additional basalt further east.
            east_sum_before_diff = float(east_after_collapse.sum())
            sim.surface.local.apply_diffusion(kdiff=5e4)
            vols_after_diff = comp.material_volumes(datum=datum, superdomain=True)
            for mat in ("basalt", "anorthosite"):
                rel_err = abs(vols_after_diff[mat] - vols_initial[mat]) / vols_initial[mat]
                self.assertLess(rel_err, 1e-12, f"Diffusion did not conserve {mat}: rel_err={rel_err}")
            east_after_diff = comp.surface_fraction("basalt", depth=1.0)[local_lon >= 0.0]
            self.assertGreater(float(east_after_diff.sum()), east_sum_before_diff)

            # 3. Vertical mixing must also conserve every material's volume to machine precision
            comp.apply_vertical_mixing(10.0)
            vols_after_mix = comp.material_volumes(datum=datum, superdomain=True)
            for mat in ("basalt", "anorthosite"):
                rel_err = abs(vols_after_mix[mat] - vols_initial[mat]) / vols_initial[mat]
                self.assertLess(rel_err, 1e-12, f"Vertical mixing did not conserve {mat}: rel_err={rel_err}")

            # 4. Full crater emplacement (excavation + breccia lens + ejecta/rays + burial & degradation
            #    diffusion + secondary mixing + slope collapse) must conserve total volume to machine precision
            tot_before_crater = sum(vols_after_mix.values())
            sim.emplace(diameter=1.5e3, location=(-0.02, 0.0))
            vols_after_crater = comp.material_volumes(datum=datum, superdomain=True)
            tot_after_crater = sum(vols_after_crater.values())
            tot_rel_err = abs(tot_after_crater - tot_before_crater) / tot_before_crater
            self.assertLess(tot_rel_err, 1e-12, f"Crater emplacement did not conserve total volume: rel_err={tot_rel_err}")

    def test_huang2018_impact_glass_age_distribution_and_persistence(self):
        """Impact glass production with 50 Ma age bins, onset-distance cutoff, and Zarr round-trip."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                simdir=simdir,
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=5e3,
                pix=250.0,
                dorays=True,
                subsurface=["composition"],
                rng_seed=7,
                ask_overwrite=False,
                reset=True,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            comp.add_material("regolith", bulk_density=2700.0, albedo=0.20)
            comp.add_material("impact glass", bulk_density=2800.0, albedo=0.15, track_age=True)
            comp.set_basement("regolith")
            comp.set_age_bins(time_start=3000.0, time_end=0.0, bin_width=50.0)
            comp.set_production(
                "impact glass",
                model="huang2018_glass",
                glass_fraction=0.05,
                onset_radius_ratio=10.0,
            )
            sim.largest_crater = 15e3
            sim.run(time_start=3000.0, time_end=0.0, ninterval=2)

            dist_10cm = comp.age_distribution("impact glass", depth=0.10, sigma=50.0)
            dist_3m = comp.age_distribution("impact glass", depth=3.0, sigma=50.0)
            self.assertEqual(len(dist_10cm["bin_centers"]), 60)
            self.assertGreater(float(dist_10cm["abundances"].sum()), 0.0)
            self.assertGreater(float(dist_3m["abundances"].sum()), 0.0)
            self.assertAlmostEqual(
                float(np.trapezoid(dist_10cm["relative_probability"], dist_10cm["ages"])),
                1.0,
                places=3,
            )

            # Save and reload from Zarr and verify age distribution is preserved
            sim.save(skip_actions=True)
            reloaded = Simulation(simdir=simdir, reset=False, ask_overwrite=False, quiet=True)
            dist_reloaded = reloaded.subsurface.composition.age_distribution("impact glass", depth=0.10, sigma=50.0)
            np.testing.assert_allclose(dist_reloaded["abundances"], dist_10cm["abundances"], rtol=1e-4, atol=1e-7)


if __name__ == "__main__":
    unittest.main()
