import unittest

from cratermaker import Target
from cratermaker.bindings import target_bindings


class TestTarget(unittest.TestCase):
    def test_target_from_catalogue(self):
        # Test creating a target from the built-in catalogue
        planets = ["Mercury", "Venus", "Earth", "Moon", "Mars", "Ceres", "Vesta"]
        for planet in planets:
            target = Target(name=planet)
            v = Target._catalogue[planet]
            self.assertEqual(target.radius, v["radius"])
            self.assertEqual(target.mass, v["mass"])
            self.assertEqual(target.material, v["material"])
            self.assertEqual(target.transition_scale_type, v["transition_scale_type"])
            self.assertIsInstance(target.radius, float)
            self.assertIsInstance(target.mass, float)
            self.assertIsInstance(target.material, str)
            self.assertIsInstance(target.transition_scale_type, str)

        # Verify built-in catalogue API and formatted string property
        rust_cat = target_bindings.target_catalogue()
        self.assertEqual(set(Target._catalogue.keys()), set(rust_cat.keys()))
        self.assertIn("Moon", Target("Moon").catalogue)

        # Test creating a target from a custom nested-dict catalogue
        catalogue = {
            "Arrakis": {
                "radius": 5995.0e3,
                "mass": 4.98e24,
                "material": "Sand",
                "transition_scale_type": "silicate",
            },
            "Salusa Secundus": {
                "radius": 7200.0e3,
                "mass": 8.62e24,
                "material": "Hard Rock",
                "transition_scale_type": "silicate",
            },
        }
        for planet, v in catalogue.items():
            target = Target(name=planet, catalogue={k: dict(val) for k, val in catalogue.items()})
            self.assertEqual(target.radius, v["radius"])
            self.assertEqual(target.mass, v["mass"])
            self.assertEqual(target.material, v["material"])
            self.assertEqual(target.transition_scale_type, v["transition_scale_type"])
            self.assertIsInstance(target.radius, float)
            self.assertIsInstance(target.mass, float)

    def test_custom_target(self):
        # Test creating a custom target
        target = Target(
            name="Arrakis",
            radius=5995.0e3,
            mass=4.98e24,
            material="Sand",
            transition_scale_type="silicate",
        )
        self.assertEqual(target.radius, 5995.0e3)
        self.assertEqual(target.mass, 4.98e24)
        self.assertEqual(target.material, "Sand")

    def test_invalid_target(self):
        # Test incomplete custom target creation or invalid arguments
        with self.assertRaises(ValueError):
            Target("Arrakis")

        # Invalid name type
        with self.assertRaises(TypeError):
            Target(123)
        with self.assertRaises(ValueError):
            Target("Moon", transition_scale_type="flubber")

    def test_target_to_config_roundtrip(self):
        # Catalogue target stays minimal (no target_* overrides recorded)
        moon = Target("Moon")
        self.assertEqual(moon.to_config(remove_common_args=True), {})

        # Custom target round-trips all custom overrides
        custom = Target(
            "Arrakis",
            target_radius=5995.0e3,
            target_mass=4.98e24,
            target_material="Sand",
            target_density=2500.0,
            target_transition_scale_type="silicate",
        )
        cfg = custom.to_config(remove_common_args=True)
        self.assertEqual(cfg["target_radius"], 5995.0e3)
        self.assertEqual(cfg["target_mass"], 4.98e24)
        self.assertEqual(cfg["target_material"], "Sand")
        self.assertEqual(cfg["target_density"], 2500.0)
        self.assertEqual(cfg["target_transition_scale_type"], "silicate")

        reloaded = Target("Arrakis", **cfg)
        self.assertEqual(reloaded.radius, 5995.0e3)
        self.assertEqual(reloaded.mass, 4.98e24)
        self.assertEqual(reloaded.material, "Sand")
        self.assertEqual(reloaded.density, 2500.0)
        self.assertEqual(reloaded.transition_scale_type, "silicate")

        # Post-construction property mutation is also tracked in to_config()
        mars = Target("Mars")
        mars.radius = 3500.0e3
        self.assertEqual(mars.to_config(remove_common_args=True).get("target_radius"), 3500.0e3)


if __name__ == "__main__":
    unittest.main()
