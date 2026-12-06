import unittest

from cratermaker import Target
from cratermaker.utils.general_utils import _set_properties, parameter

mock_catalogue = {
    "foo": {"prop": 1.00, "param": 2.00},
    "bar": {"prop": 3.00, "param": 4.00},
}


class Dummy:
    def __init__(self):
        self._name = None
        self._prop = None
        self._param = None
        self._user_defined = set()

    @property
    def name(self):
        return self._name

    @name.setter
    def name(self, value):
        self._name = value

    @property
    def prop(self):
        return self._prop

    @prop.setter
    def prop(self, value):
        self._prop = value

    @parameter
    def param(self):
        return self._param

    @param.setter
    def param(self, value):
        self._param = value

    @property
    def catalogue_key(self):
        return "name"


class TestGeneralUtils(unittest.TestCase):
    def setUp(self):
        # Set up any initial configurations or objects you need before each test
        self.dummy = Dummy()
        return

    def test_kwargs(self):
        _set_properties(self.dummy, name="baz", prop=5.0, param=6.0)
        self.assertEqual(self.dummy.name, "baz")
        self.assertEqual(self.dummy.prop, 5.0)
        self.assertEqual(self.dummy.param, 6.0)

        return

    def test_catalogue(self):
        # Test setting properties from a nested-dict catalogue as well as Target._catalogue
        catalogue = {k: dict(v) for k, v in mock_catalogue.items()}
        for k, v in catalogue.items():
            _set_properties(self.dummy, catalogue=catalogue, name=k)
            self.assertEqual(self.dummy.name, k)
            self.assertEqual(self.dummy.prop, v["prop"])
            self.assertEqual(self.dummy.param, v["param"])

        # Verify real built-in Target._catalogue matches nested-dict contract expected by _set_properties
        self.assertIn("Moon", Target._catalogue)
        self.assertIsInstance(Target._catalogue["Moon"], dict)

        # Test a single entry catalogue (name can be omitted)
        name = next(iter(catalogue))
        _set_properties(self.dummy, catalogue={name: dict(catalogue[name])})

        # Create an invalid catalogue structure
        invalid_catalogue = {"invalid_key": "invalid_value"}

        # Test if TypeError is raised for invalid catalogue structure or other problems
        with self.assertRaises(TypeError):
            _set_properties(self.dummy, catalogue="bad_value")  # Not even a dict
        with self.assertRaises(TypeError):
            _set_properties(self.dummy, catalogue=invalid_catalogue, key="invalid_key")  # Not a nested dict

        return

    def test_kwarg_override(self):
        param_new = 42.0
        catalogue = {k: dict(v) for k, v in mock_catalogue.items()}
        name = next(iter(catalogue))
        _set_properties(self.dummy, catalogue=catalogue, key=name, param=param_new)
        self.assertEqual(self.dummy.name, name)
        self.assertEqual(self.dummy.prop, catalogue[name]["prop"])
        self.assertEqual(self.dummy.param, param_new)

        # test that overrides are ignored when None is passed:
        _set_properties(self.dummy, catalogue=catalogue, key=name, param=None)
        self.assertEqual(self.dummy.param, catalogue[name]["param"])
        return

    def test_cleanup_and_structured_location_validation(self):
        import tempfile
        from pathlib import Path

        import numpy as np

        from cratermaker.utils.general_utils import cleanup, format_large_units, validate_and_normalize_location

        # Structured array with ("lon", "lat") fields is accepted and normalized
        arr = np.array([(370.0, 45.0), (-10.0, 90.0)], dtype=[("lon", "f8"), ("lat", "f8")])
        norm = validate_and_normalize_location(arr)
        self.assertEqual(len(norm), 2)
        self.assertAlmostEqual(float(norm[0][0]), 10.0)
        self.assertAlmostEqual(float(norm[0][1]), 45.0)
        self.assertAlmostEqual(float(norm[1][1]), 89.99999)

        # format_large_units handles zero and standard SI scales cleanly
        self.assertIn("m", format_large_units(0.0, quantity="length"))
        self.assertIn("km", format_large_units(5000.0, quantity="length"))

        # cleanup removes unified data/, plots/, exports/ directories and cratermaker.yaml
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as simdir:
            root = Path(simdir)
            for sub in ("data", "plots", "exports"):
                d = root / sub
                d.mkdir()
                (d / "dummy.txt").write_text("x")
            (root / "cratermaker.yaml").write_text("seed: 1\n")
            cleanup(simdir=root)
            for sub in ("data", "plots", "exports"):
                self.assertFalse((root / sub).exists())
            self.assertFalse((root / "cratermaker.yaml").exists())


if __name__ == "__main__":
    unittest.main()
