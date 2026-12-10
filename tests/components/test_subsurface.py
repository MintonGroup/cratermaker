import tempfile
import unittest

import numpy as np

from cratermaker import Simulation


class TestSubsurfaceComposition(unittest.TestCase):
    def test_mare_highlands_contact_transport_with_rays_and_persistence(self):
        """Two-material (anorthosite/basalt) hireslocal run with do_rays=True transports material across contact and persists in Zarr."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=10e3,
                resolution=200.0,
                do_rays=True,
                subsurface=["composition"],
                seed=42,
                overwrite=True,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            self.assertEqual(comp.component_name, "composition")
            self.assertEqual(sim.subsurface.component_name, ["composition"])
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
            reloaded = Simulation.load(simdir, quiet=True)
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
                sim_dir=simdir,
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=5e3,
                resolution=250.0,
                do_rays=True,
                subsurface=["composition"],
                seed=123,
                overwrite=True,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            self.assertEqual(comp.component_name, "composition")
            self.assertEqual(sim.subsurface.component_name, ["composition"])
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

            # 4. Full crater emplacement (excavation + rim uplift + breccia lens + ejecta/rays + burial &
            #    degradation diffusion + ballistic sedimentation + slope collapse) must conserve EVERY
            #    individual material's volume to machine precision (no artificial rim-uplift sink).
            sim.emplace(diameter=1.5e3, location=(-0.02, 0.0))
            vols_after_crater = comp.material_volumes(datum=datum, superdomain=True)
            for mat in ("basalt", "anorthosite"):
                rel_err = abs(vols_after_crater[mat] - vols_initial[mat]) / vols_initial[mat]
                self.assertLess(
                    rel_err,
                    1e-11,
                    f"Crater emplacement did not conserve {mat}: before={vols_initial[mat]}, after={vols_after_crater[mat]}, rel_err={rel_err}",
                )

    def test_huang2018_impact_glass_age_distribution_and_persistence(self):
        """Impact glass production with 50 Ma age bins, onset-distance cutoff, and Zarr round-trip."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=5e3,
                resolution=250.0,
                do_rays=True,
                subsurface=["composition"],
                seed=7,
                overwrite=True,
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
            sim.run(time_start=3000.0, time_end=0.0, n_intervals=2)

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

            # Save and reload from Zarr and verify age distribution is preserved AND continued runs still form glass
            sim.save(skip_actions=True)
            reloaded = Simulation.load(simdir, quiet=True)
            dist_reloaded = reloaded.subsurface.composition.age_distribution("impact glass", depth=0.10, sigma=50.0)
            np.testing.assert_allclose(dist_reloaded["abundances"], dist_10cm["abundances"], rtol=1e-4, atol=1e-7)

            # Verify sim.load(interval=0) synchronizes subsurface.composition back to initial zero-glass state
            reloaded.load(interval=0, save_current_interval=False)
            glass_iv0 = reloaded.subsurface.composition.surface_fraction("impact glass", depth=1.0)
            np.testing.assert_allclose(glass_iv0, 0.0, atol=1e-12)

            # Reload final interval and emplace a fresh young crater to confirm glass production persists after reload. The
            # crater is small enough that its glass, deposited beyond onset_radius_ratio crater radii (2.5 km), reaches the
            # local region, so the youngest age bin must grow
            reloaded.load(interval=-1, save_current_interval=False)
            before_young = float(
                reloaded.subsurface.composition.age_distribution("impact glass", depth=1.0)["abundances"][0]
            )
            reloaded.emplace(diameter=500.0, location=(0.05, 0.0), time=10.0)
            after_young = float(
                reloaded.subsurface.composition.age_distribution("impact glass", depth=1.0)["abundances"][0]
            )
            self.assertGreater(after_young, before_young)

    def test_inert_tracer_central_peak_ballistic_sedimentation_and_subpixel_time(self):
        """Regression tests for zero tracer loss, complex crater conservation, Oberbeck mixing, and 100% subpixel time."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=15e3,
                resolution=300.0,
                do_rays=True,
                subsurface=["composition"],
                seed=99,
                overwrite=True,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            self.assertEqual(comp.component_name, "composition")
            self.assertEqual(sim.subsurface.component_name, ["composition"])
            comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35)
            comp.add_material("basalt", bulk_density=3000.0, albedo=0.09)
            comp.add_material("tracer", bulk_density=2800.0, albedo=0.20)
            comp.set_basement("anorthosite")
            comp.add_initial_layer("basalt", thickness=3000.0, fragmented=False)
            comp.add_initial_layer("tracer", thickness=1.0, fragmented=True)

            datum = -6000.0
            vols0 = comp.material_volumes(datum=datum, superdomain=True)

            # 1. Emplace a 2 km simple crater AND a 22 km complex crater (with central peak):
            #    all three materials (including the 1 m surface tracer) must be strictly conserved!
            sim.emplace(diameter=2e3, location=(0.0, 0.0))
            vols1 = comp.material_volumes(datum=datum, superdomain=True)
            for mat in ("anorthosite", "basalt", "tracer"):
                rel_err = abs(vols1[mat] - vols0[mat]) / max(vols0[mat], 1.0)
                self.assertLess(rel_err, 1e-11, f"Simple crater lost {mat}: rel_err={rel_err}")

            sim.emplace(diameter=22e3, location=(0.05, 0.0))
            vols2 = comp.material_volumes(datum=datum, superdomain=True)
            for mat in ("anorthosite", "basalt", "tracer"):
                rel_err = abs(vols2[mat] - vols0[mat]) / max(vols0[mat], 1.0)
                self.assertLess(rel_err, 1e-11, f"Complex crater with central peak lost {mat}: rel_err={rel_err}")

            # 2. Emplace a distant 60 km highland crater (~8 deg = ~240 km away) onto a fresh mare local domain:
            #    Oberbeck ballistic sedimentation (mu ~ 2.15 at 240 km) must dilute incoming highland ejecta
            #    with >50% local mare basalt even where ejecta thickness exceeds 1 m!
            sim.subsurface.reset()
            comp = sim.subsurface.composition
            comp.set_basement("anorthosite")
            mare_local = sim.surface.face_lon < 2.0
            comp.add_initial_layer("basalt", thickness=np.where(mare_local, 3000.0, 0.0), fragmented=True)
            elev_before = sim.surface.local.face_elevation.copy()
            sim.emplace(diameter=60e3, location=(8.0, 0.0))
            dz_local = sim.surface.local.face_elevation - elev_before
            thick_mask = dz_local > 0.5
            if np.any(thick_mask):
                basalt_top = comp.surface_fraction("basalt", depth=0.5)[thick_mask]
                self.assertGreater(
                    float(basalt_top.mean()),
                    0.50,
                    f"Distal ejecta at ~240 km was not diluted by local substrate: mean basalt={basalt_top.mean()}",
                )

            # 3. Verify 100% of elapsed time is integrated in compute_subpixel_degradation across populate()
            integrated_dt = []
            orig_sub = sim.morphology.compute_subpixel_degradation

            def wrapped_sub(time_start, time_end, **kw):
                integrated_dt.append(float(time_start) - float(time_end))
                return orig_sub(time_start=time_start, time_end=time_end, **kw)

            sim.morphology.compute_subpixel_degradation = wrapped_sub
            sim.largest_crater = 30e3
            sim.populate(time_start=3000.0, time_end=2900.0)
            self.assertAlmostEqual(sum(integrated_dt), 100.0, places=9)

    def test_hybrid_minton_costello_gardening(self):
        """Verify hybrid Minton->Costello gardening reworks the upper decimeters and conserves material volume."""
        results = {}
        for mode in ("primary_only", "hybrid"):
            with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
                sim = Simulation(
                    sim_dir=simdir,
                    surface="hireslocal",
                    local_location=(0.0, 0.0),
                    local_radius=5e3,
                    resolution=250.0,
                    do_rays=True,
                    subsurface=["composition"],
                    seed=1234,
                    overwrite=True,
                    save_actions=[],
                    quiet=True,
                )
                comp = sim.subsurface.composition
                comp.set_mixing(mode=mode)
                comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35)
                comp.add_material("marker", bulk_density=2700.0, albedo=0.10)
                comp.set_basement("anorthosite")
                comp.add_initial_layer("anorthosite", thickness=10.0, fragmented=True)
                comp.add_initial_layer("marker", thickness=0.05, fragmented=True)

                vols0 = comp.material_volumes(datum=-100e3, superdomain=True)
                sim.largest_crater = 150e3
                sim.populate(time_start=100.0, time_end=0.0)
                vols1 = comp.material_volumes(datum=-100e3, superdomain=True)

                for mat in ("anorthosite", "marker"):
                    rel_err = abs(vols1[mat] - vols0[mat]) / max(vols0[mat], 1.0)
                    self.assertLess(rel_err, 1e-4, f"{mode} mode lost {mat}: rel_err={rel_err}")

                # Mean marker fraction in the top 5 cm: unmixed = 1.0; gardening dilutes it downward into the top 30-50 cm
                results[mode] = float(comp.surface_fraction("marker", depth=0.05).mean())

        self.assertLess(
            results["hybrid"],
            results["primary_only"] * 0.75,
            f"Hybrid secondary gardening did not dilute surface marker much faster than primary_only: {results}",
        )

    def test_ray_target_and_named_crater_glass(self):
        """Verify ray_target aims a primary ray across local_location and crater_name attributes glass exclusively."""
        from cratermaker import Crater

        apollo12 = (-23.42157, -3.01239)
        copernicus_loc = (-20.0786, 9.6209)

        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                local_location=apollo12,
                local_radius=20e3,
                resolution=1000.0,
                do_rays=True,
                subsurface=["composition"],
                seed=77,
                overwrite=True,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            self.assertEqual(comp.component_name, "composition")
            self.assertEqual(sim.subsurface.component_name, ["composition"])
            comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35)
            comp.add_material("basalt", bulk_density=3000.0, albedo=0.09)
            comp.add_material("local glass", bulk_density=2850.0, albedo=0.14)
            comp.add_material("copernicus glass", bulk_density=2800.0, albedo=0.22)
            comp.add_material("exotic glass", bulk_density=2780.0, albedo=0.18)
            comp.set_basement("anorthosite")
            comp.add_initial_layer("basalt", thickness=1000.0, fragmented=True)

            comp.set_production("local glass", glass_fraction=0.05, onset_radius_ratio=5.0, max_crater_distance=300e3)
            comp.set_production("copernicus glass", glass_fraction=0.05, onset_radius_ratio=5.0, crater_name="Copernicus")
            comp.set_production("exotic glass", glass_fraction=0.05, onset_radius_ratio=5.0, min_crater_distance=300e3)

            # 1. Emplace Copernicus (~396 km away = 8.25 R) aimed directly at Apollo 12
            cop = Crater(
                name="Copernicus",
                diameter=96.07e3,
                location=copernicus_loc,
                ray_target=apollo12,
                ray_seed=12345,
            )
            sim.emplace(cop)

            g_cop = comp.surface_fraction("copernicus glass", depth=0.5)
            g_exo = comp.surface_fraction("exotic glass", depth=0.5)
            g_loc = comp.surface_fraction("local glass", depth=0.5)
            self.assertGreater(float(g_cop.max()), 1e-4, "Oriented Copernicus ray must deposit copernicus glass on local patch")
            self.assertEqual(float(g_exo.max()), 0.0, "Copernicus must not double-count into generic exotic glass")
            self.assertEqual(float(g_loc.max()), 0.0, "Copernicus must not count as local glass")

            # Verify center of Apollo 12 receives stronger column-integrated ray glass than the patch mean
            # (depth=50 m integrates through the full Oberbeck-mixed ray deposit)
            g_cop_col = comp.surface_fraction("copernicus glass", depth=50.0)
            center_core = comp.sample_core(location=apollo12, max_depth=50.0)
            center_glass_col = float(np.sum(center_core["thicknesses"] * center_core["fractions"]["copernicus glass"])) / 50.0
            self.assertGreater(center_glass_col, float(g_cop_col.mean()))

            # 2. Emplace an unnamed exotic crater (>300 km away) aimed at Apollo 12 -> must go into exotic glass only
            other = Crater(
                name="Kepler_Analog",
                diameter=60e3,
                location=(-38.0, 8.1),
                ray_target=apollo12,
                ray_seed=54321,
            )
            sim.emplace(other)
            self.assertGreater(float(comp.surface_fraction("exotic glass", depth=0.5).max()), 1e-5)

    def test_impact_melt_floor_sheet_and_ejecta(self):
        """Verify model='impact_melt' emplaces a coherent floor melt sheet in the lowest floor contours and tags ejecta."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=35e3,
                resolution=700.0,
                do_rays=True,
                subsurface=["composition"],
                seed=314,
                overwrite=True,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            self.assertEqual(comp.component_name, "composition")
            self.assertEqual(sim.subsurface.component_name, ["composition"])
            comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35)
            comp.add_material("impact melt", bulk_density=2800.0, albedo=0.12)
            comp.set_basement("anorthosite")
            comp.add_initial_layer("anorthosite", thickness=100.0, fragmented=True)
            comp.set_production("impact melt", model="impact_melt")

            # Emplace a 30 km complex crater (has flat floor + central peak) centered in the local patch
            sim.emplace(diameter=30e3, location=(0.0, 0.0))

            local = sim.surface.local
            elev = np.asarray(local.face_elevation, dtype=np.float64)
            dist = np.asarray(local.face_distance, dtype=np.float64)
            melt_surf = comp.surface_fraction("impact melt", depth=0.5)
            reg_thick = np.asarray(local.regolith_thickness, dtype=np.float64)

            interior = dist < 15e3
            exterior = (dist > 16e3) & (dist < 30e3)

            # 1. Coherent interior melt sheet ponds in the lowest floor contours (with regolith_thickness == 0)
            melt_pond = interior & (melt_surf > 0.9)
            self.assertGreater(int(melt_pond.sum()), 10, "Complex crater floor must host a ponded coherent melt sheet")
            self.assertEqual(
                float(reg_thick[melt_pond].max()),
                0.0,
                "Fresh coherent floor melt sheet must have 0 m regolith thickness",
            )

            # 2. The ponded melt sheet must occupy lower elevations than unmelted interior faces (central peak / walls)
            unmelted_interior = interior & (melt_surf < 0.1)
            self.assertGreater(int(unmelted_interior.sum()), 10, "Central peak / upper walls should rise above the melt pool")
            self.assertLess(
                float(elev[melt_pond].max()),
                float(elev[unmelted_interior].min()) + 50.0,
                "Melt sheet should follow the lowest elevation contours of the crater floor",
            )

            # 3. Ejecta outside the rim must also contain impact melt (onset_radius_ratio=0.0 default)
            self.assertGreater(
                float(melt_surf[exterior].max()),
                1e-4,
                "model='impact_melt' must also tag melt in the ejecta blanket",
            )

            # 4. Verify persistence roundtrip preserves the melt sheet & emplace_interior_melt rule
            sim.save()
            reloaded = Simulation.load(simdir, quiet=True)
            np.testing.assert_allclose(
                reloaded.subsurface.composition.surface_fraction("impact melt", depth=0.5),
                melt_surf,
                atol=1e-6,
            )

    def test_impact_melt_radial_enrichment_in_ejecta(self):
        """Verify Maxwell Z-model streamtube transport enriches distal ejecta in impact melt relative to proximal rim ejecta."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="hireslocal",
                local_location=(0.0, 0.0),
                local_radius=120e3,
                resolution=2000.0,
                do_rays=False,
                subsurface=["composition"],
                seed=777,
                overwrite=True,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            self.assertEqual(comp.component_name, "composition")
            self.assertEqual(sim.subsurface.component_name, ["composition"])
            comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35)
            comp.add_material("impact melt", bulk_density=2800.0, albedo=0.12)
            comp.set_basement("anorthosite")
            comp.set_mixing(None)
            comp.set_production("impact melt", model="impact_melt", shock_radius_ratio=1.0)

            # Emplace a 40 km crater (R = 20 km) so local_radius = 120 km covers 1R to 6R
            sim.emplace(diameter=40e3, location=(0.0, 0.0))

            local = sim.surface.local
            dist = np.asarray(local.face_distance, dtype=np.float64)
            # Depth = 0.0 samples the freshly deposited top ejecta layer directly (unaffected by ejecta thickness thinning)
            melt_top = comp.surface_fraction("impact melt", depth=0.0)

            proximal = (dist >= 22e3) & (dist <= 30e3)   # 1.1R - 1.5R
            mid_range = (dist >= 50e3) & (dist <= 70e3)  # 2.5R - 3.5R
            distal = (dist >= 95e3) & (dist <= 115e3)    # 4.75R - 5.75R

            m_prox = float(np.mean(melt_top[proximal]))
            m_mid = float(np.mean(melt_top[mid_range]))
            m_dist = float(np.mean(melt_top[distal]))

            self.assertGreater(m_prox, 0.0, "Proximal ejecta should contain nonzero impact melt")
            self.assertGreater(m_mid, m_prox, f"Mid-range melt ({m_mid:.4f}) must exceed proximal ({m_prox:.4f})")
            self.assertGreater(m_dist, m_mid, f"Distal melt ({m_dist:.4f}) must exceed mid-range ({m_mid:.4f})")

    def test_mixing_none_skips_native_subpixel_poisson(self):
        """Verify comp.set_mixing(None) disables subpixel Poisson vertical overturning in native Simulation.run."""
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            sim = Simulation(
                sim_dir=simdir,
                surface="icosphere",
                grid_level=3,
                morphology="basicmoon",
                do_subpixel_degradation=True,
                save_observed=False,
                save_emplaced=False,
                subsurface=["composition"],
                seed=123,
                overwrite=True,
                save_actions=[],
                quiet=True,
            )
            comp = sim.subsurface.composition
            comp.add_material("anorthosite", bulk_density=2700.0, albedo=0.35)
            comp.add_material("basalt", bulk_density=3000.0, albedo=0.10)
            comp.set_basement("anorthosite")
            comp.add_initial_layer("basalt", thickness=0.20, fragmented=False)
            comp.set_mixing(None)
            # At grid_level=3, smallest_crater ~ 229 km so 50 Ma produces 0 resolved craters while subpixel runs
            sim.run(time_start=50.0, time_end=0.0, n_intervals=1)

            basalt_top = comp.surface_fraction("basalt", depth=0.10)
            np.testing.assert_allclose(basalt_top, 1.0, atol=1e-12)

    def test_lazy_subpixel_poisson_and_ensemble_age_averaging(self):
        """Verify lazy subpixel Poisson gardening + lateral transport conserve volume and average age PDFs in Rust."""
        from cratermaker.components.subsurface.composition import CompositionModel

        runs = []
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            for seed in (201, 202):
                sim = Simulation(
                    sim_dir=simdir,
                    surface="hireslocal",
                    local_location=(0.0, 0.0),
                    local_radius=2e3,
                    resolution=100.0,
                    morphology="basicmoon",
                    do_rays=True,
                    do_subpixel_degradation=True,
                    save_observed=False,
                    save_emplaced=False,
                    subsurface=["composition"],
                    seed=seed,
                    overwrite=True,
                    save_actions=[],
                    quiet=True,
                )
                comp = sim.subsurface.composition
                comp.add_material("regolith", bulk_density=2700.0, albedo=0.20)
                comp.add_material("impact glass", bulk_density=2800.0, albedo=0.15, track_age=True)
                comp.set_basement("regolith")
                comp.set_age_bins(time_start=1000.0, time_end=0.0, bin_width=100.0)
                comp.set_production("impact glass", model="huang2018_glass", glass_fraction=0.05, onset_radius_ratio=3.0)
                comp.set_mixing("hybrid", excavation_ratio=0.1, secondary_factor=0.1)
                sim.largest_crater = 5e3

                vols_before = comp.material_volumes(datum=-2000.0, superdomain=True)
                total_before = sum(vols_before.values())
                elev_before = float(
                    np.sum(np.asarray(sim.surface.face_elevation) * np.asarray(sim.surface.face_area))
                )

                sim.run(time_start=1000.0, time_end=0.0, n_intervals=1)

                vols_after = comp.material_volumes(datum=-2000.0, superdomain=True)
                elev_after = float(
                    np.sum(np.asarray(sim.surface.face_elevation) * np.asarray(sim.surface.face_area))
                )
                expected_after = total_before + (elev_after - elev_before)
                self.assertAlmostEqual(sum(vols_after.values()) / expected_after, 1.0, places=6)

                dist = comp.age_distribution("impact glass", depth=0.10, sigma=50.0)
                self.assertGreater(float(dist["abundances"].sum()), 0.0)
                runs.append(dist)

        avg = CompositionModel.average_age_distributions(runs, sigma=50.0)
        area = float(np.trapezoid(avg["relative_probability"], avg["ages"]))
        self.assertAlmostEqual(area, 1.0, places=3)


if __name__ == "__main__":
    unittest.main()
