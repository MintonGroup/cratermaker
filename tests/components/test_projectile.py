import unittest

import numpy as np

from cratermaker import Projectile, Target
from cratermaker.bindings import projectile_bindings


class TestProjectile(unittest.TestCase):
    def test_sample_false_requires_velocity(self):
        with self.assertRaises(ValueError):
            Projectile("generic", monte_carlo=False)

    def test_sample_false_defaults(self):
        projectile = Projectile("generic", monte_carlo=False, projectile_velocity=15e3)
        self.assertEqual(projectile.velocity, 15e3)
        self.assertEqual(projectile.angle, 45.0)
        self.assertEqual(projectile.direction, 0.0)
        self.assertEqual(projectile.density, 1000.0)
        self.assertEqual(projectile.location, (0.0, 0.0))
        projectile = projectile.new_projectile()
        self.assertEqual(projectile.velocity, 15e3)
        self.assertEqual(projectile.angle, 45.0)
        self.assertEqual(projectile.direction, 0.0)
        self.assertEqual(projectile.density, 1000.0)
        self.assertEqual(projectile.location, (0.0, 0.0))

    def test_sample_false_custom_angle_direction(self):
        projectile = Projectile(
            "generic",
            monte_carlo=False,
            projectile_velocity=15e3,
            projectile_angle=45.0,
            projectile_direction=180.0,
            projectile_location=(120.0, -50.0),
        )
        self.assertEqual(projectile.angle, 45.0)
        self.assertEqual(projectile.direction, 180.0)
        self.assertEqual(projectile.density, 1000.0)
        self.assertEqual(projectile.location, (120.0, -50.0))
        projectile = projectile.new_projectile()
        self.assertEqual(projectile.velocity, 15e3)
        self.assertEqual(projectile.angle, 45.0)
        self.assertEqual(projectile.direction, 180.0)
        self.assertEqual(projectile.density, 1000.0)
        self.assertEqual(projectile.location, (120.0, -50.0))

    def test_density_default_and_override(self):
        default = Projectile("generic", monte_carlo=False, projectile_velocity=10e3)
        self.assertEqual(default.density, 1000.0)
        projectile = Projectile("generic", monte_carlo=False, projectile_velocity=10e3, projectile_density=3000.0)
        self.assertEqual(projectile.density, 3000.0)

        projectile = projectile.new_projectile()
        self.assertEqual(projectile.velocity, 10e3)
        self.assertEqual(projectile.angle, 45.0)
        self.assertEqual(projectile.direction, 0.0)
        self.assertEqual(projectile.density, 3000.0)

    def test_sampled_vals(self):
        popnames = ["generic", "asteroids", "comets"]
        for popname in popnames:
            projectile = Projectile(popname, monte_carlo=True, projectile_mean_velocity=20e3)

            velocities = []
            angles = []
            directions = []
            lons = []
            lats = []
            Nsamples = 1000
            for _ in range(Nsamples):
                projectile = projectile.new_projectile()
                velocities.append(projectile.velocity)
                angles.append(projectile.angle)
                directions.append(projectile.direction)
                lons.append(projectile.location[0])
                lats.append(projectile.location[1])
            velocities = np.array(velocities)
            angles = np.array(angles)
            directions = np.array(directions)
            lons = np.array(lons)
            lats = np.array(lats)

            vmean = np.mean(velocities)
            anglemean = np.mean(angles)
            directionmean = np.mean(directions)

            self.assertAlmostEqual(vmean / projectile.mean_velocity, 1.0, delta=0.1)
            self.assertAlmostEqual(anglemean / 45, 1.0, delta=0.1)
            self.assertAlmostEqual(directionmean / 180, 1.0, delta=0.1)

    def test_defaults(self):
        inner = ["Mercury", "Venus", "Earth", "Moon", "Vesta", "Ceres"]
        outer = ["Europa", "Umbriel", "Titan", "Triton", "Pluto", "Charon"]
        unknown_targets = [
            Target(name="Arrakis", radius=5995.0e3, mass=4.98e24, material="Sand", transition_scale_type="silicate"),
            Target(name="Salusa Secundus", radius=7200.0e3, mass=8.62e24, material="Hard Rock", transition_scale_type="silicate"),
        ]

        # Real projectile velocity catalogues match Rust bindings and format cleanly via .catalogue
        p_moon = Projectile("asteroids", target="Moon")
        self.assertEqual(p_moon._catalogue, projectile_bindings.asteroid_velocities())
        self.assertIn("Moon", p_moon.catalogue)
        p_eur = Projectile("comets", target="Europa")
        self.assertEqual(p_eur._catalogue, projectile_bindings.comet_velocities())
        self.assertIn("Europa", p_eur.catalogue)

        for target in inner:
            projectile = Projectile(target=target)
            self.assertEqual(projectile.target.name, target)
            self.assertEqual(projectile.population, "asteroids")
        for target in outer:
            projectile = Projectile(target=target)
            self.assertEqual(projectile.target.name, target)
            self.assertEqual(projectile.population, "comets")
        for target in unknown_targets:
            with self.assertRaises(ValueError):
                Projectile(target=target)
            projectile = Projectile("generic", target=target)
            self.assertEqual(projectile.target.name, target.name)
            self.assertEqual(projectile.population, "generic")

    def test_deterministic_mode_and_small_body_velocities(self):
        # monte_carlo=False must work without crashing for both asteroids and comets, with 45 deg nominal angle
        p_ast = Projectile("asteroids", target="Moon", monte_carlo=False)
        self.assertAlmostEqual(p_ast.velocity, p_ast.mean_velocity)
        self.assertAlmostEqual(p_ast.mean_velocity, 17400.0)
        self.assertEqual(p_ast.angle, 45.0)
        p_com = Projectile("comets", target="Europa", monte_carlo=False)
        self.assertAlmostEqual(p_com.velocity, p_com.mean_velocity)
        self.assertEqual(p_com.angle, 45.0)

        # User-supplied projectile_mean_velocity is honored on catalogued populations
        p_override = Projectile("asteroids", target="Moon", projectile_mean_velocity=25000.0, monte_carlo=False)
        self.assertAlmostEqual(p_override.mean_velocity, 25000.0)
        self.assertAlmostEqual(p_override.velocity, 25000.0)

        # Phobos & Deimos Mars-system asteroid velocities with gravitational focusing (Minton & Malhotra 2010)
        p_phobos = Projectile(target="Phobos", monte_carlo=False)
        self.assertEqual(p_phobos.population, "asteroids")
        self.assertAlmostEqual(p_phobos.mean_velocity, 12650.0)
        p_deimos = Projectile(target="Deimos", monte_carlo=False)
        self.assertEqual(p_deimos.population, "asteroids")
        self.assertAlmostEqual(p_deimos.mean_velocity, 12320.0)

        # Inner-body macroscopic JFC comet velocities (Jeffers et al. 2001 / Anslow et al. 2023)
        p_moon_comet = Projectile("comets", target="Moon", monte_carlo=False)
        self.assertAlmostEqual(p_moon_comet.mean_velocity, 21300.0)

        # Arrokoth comet velocity
        p_arr = Projectile(target="Arrokoth", monte_carlo=False)
        self.assertEqual(p_arr.population, "comets")
        self.assertAlmostEqual(p_arr.mean_velocity, 500.0)


if __name__ == "__main__":
    unittest.main()
