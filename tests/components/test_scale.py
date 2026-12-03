import unittest

from cratermaker import Scaling, Target


class TestScale(unittest.TestCase):
    def test_scale_from_catalogue(self):
        # Test creating a scaling from the catalogue
        scaling = Scaling(material="Soft Rock")
        self.assertEqual(scaling.K1, 0.20)
        self.assertEqual(scaling.mu, 0.55)
        self.assertEqual(scaling.Ybar, 7.60e6)
        self.assertEqual(scaling.target.density, 2250.0)
        self.assertEqual(scaling.projectile.density, 2250.0)
        self.assertIsInstance(scaling.K1, float)
        self.assertIsInstance(scaling.mu, float)
        self.assertIsInstance(scaling.Ybar, float)
        self.assertIsInstance(scaling.target.density, float)
        self.assertIsInstance(scaling.projectile.density, float)
        return

    def test_scale_override_catalogue(self):
        # Test overriding a property from the catalogue
        scaling = Scaling(material="Soft Rock", Ybar=0.0)
        self.assertEqual(scaling.Ybar, 0.0)
        return

    def test_custom_scale(self):
        # Test creating a custom scaling
        scaling = Scaling(material="Flubber", K1=3.8, mu=0.1, Ybar=1e7, density=2000.0)
        self.assertEqual(scaling.K1, 3.8)
        self.assertEqual(scaling.mu, 0.1)
        self.assertEqual(scaling.Ybar, 1e7)
        self.assertEqual(scaling.target.density, 2000.0)
        return

    def test_incomplete_custom_scale(self):
        # Test incomplete custom scaling creation
        with self.assertRaises(ValueError):
            Scaling(material="Flubber", density=2000.0)
        with self.assertRaises(ValueError):
            Scaling(material="Blorp", mu=0.1, Ybar=1e7, density=2000.0)
        return

    def test_scale_override_catalogue(self):
        # Test overriding a property from the catalogue
        target = Target(name="Mars")
        scaling = Scaling(target=target, material="Sand")
        self.assertEqual(scaling.material, "Sand")

    def test_scaling_inherits_projectile_target_and_syncs_target_setter(self):
        """Scaling inherits target from a pre-built Projectile and keeps projectile.target in sync."""
        from unittest.mock import patch

        from cratermaker import Projectile

        mars_proj = Projectile("asteroids", target="Mars")
        scaling = Scaling(projectile=mars_proj)
        self.assertIs(scaling.target, mars_proj.target)
        self.assertIs(scaling.projectile, mars_proj)

        # Updating scaling.target also updates scaling.projectile.target
        scaling.target = "Mercury"
        self.assertEqual(scaling.target.name, "Mercury")
        self.assertIs(scaling.projectile.target, scaling.target)

        # Creating a new Scaling with a projectile string does not instantiate Projectile twice
        orig_proj_maker = Projectile.maker
        proj_calls = 0

        def proj_spy(*args, **kwargs):
            import warnings

            nonlocal proj_calls
            proj_calls += 1
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", DeprecationWarning)
                return orig_proj_maker(*args, **kwargs)

        with patch.object(Projectile, "maker", side_effect=proj_spy):
            Scaling("montecarlo", projectile="asteroids", target="Mars")
        self.assertEqual(proj_calls, 1)


if __name__ == "__main__":
    unittest.main()
