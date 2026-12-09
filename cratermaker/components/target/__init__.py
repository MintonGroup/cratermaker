from __future__ import annotations

from typing import Any

from cratermaker.bindings import scaling_bindings, target_bindings
from cratermaker.constants import FloatLike
from cratermaker.core.base import ComponentBase, import_components
from cratermaker.utils.general_utils import (
    _set_properties,
    format_large_units,
    parameter,
)

# CODATA 2022 Newtonian constant of gravitation [m^3 kg^-1 s^-2]
GRAVITATIONAL_CONSTANT: float = float(target_bindings.GRAVITATIONAL_CONSTANT)


class Target(ComponentBase):
    """
    Represents the target body in a crater simulation.

    This class encapsulates the properties of the target that is impacted, including its material composition, size, and other relevant physical characteristics.
    """

    _catalogue_header = [
        "name",
        "radius",
        "mass",
        "material",
        "transition_scale_type",
    ]
    _catalogue = target_bindings.target_catalogue()

    _density_catalogue = {
        name: float(entry["density"])
        for name, entry in scaling_bindings.material_catalogue().items()
    }

    def __init__(
        self,
        name: str | None = "Moon",
        radius: FloatLike | None = None,
        diameter: FloatLike | None = None,
        mass: FloatLike | None = None,
        transition_scale_type: str | None = None,
        material: str | None = None,
        density: FloatLike | None = None,
        **kwargs: Any,
    ):
        """
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        name : str or None
            Name of the target body.
        radius : FloatLike or None
            Radius of the target body in meters.
        diameter : FloatLike or None
            Diameter of the target body in meters.
        mass : FloatLike or None
            Mass of the target body in kg.
        transition_scale_type : str or None
            Simple-to-complex transition scaling to use for the surface (either "silicate" or "ice").
        material : str or None
            Name of the material composition of the target body.
        density : FloatLike or None
            Volumetric density of the surface of the target body in kg/m³.
        **kwargs : Any
            |kwargs|

        Notes
        -----
        - The `radius` and `diameter` parameters are mutually exclusive. Only one of them should be provided.
        - Parameters set explicitly using keyword arguments will override those drawn from the catalogue.
        """
        super().__init__(**kwargs)
        pre_user_defined = set(self._user_defined)
        object.__setattr__(self, "_name", None)
        object.__setattr__(self, "_radius", None)
        object.__setattr__(self, "_mass", None)
        object.__setattr__(self, "_transition_scale_type", None)
        object.__setattr__(self, "_material", None)
        object.__setattr__(self, "_density", None)
        object.__setattr__(self, "_gravity", None)
        object.__setattr__(self, "_escape_velocity", None)

        from cratermaker.utils.general_utils import coerce_density, coerce_length, coerce_mass

        radius = coerce_length(radius)
        diameter = coerce_length(diameter)
        mass = coerce_mass(mass)
        density = coerce_density(density)

        # ensure that only either diamter of radius is passed
        size_values_set = sum(x is not None for x in [diameter, radius])
        if size_values_set > 1:
            raise ValueError("Only one of diameter or radius may be set")
        if diameter is not None:
            radius = diameter / 2.0

        if name is None:
            name = "Moon"
        catalogue = kwargs.pop("catalogue", self.__class__._catalogue)

        user_overrides: set[str] = set()
        if radius is not None or diameter is not None:
            user_overrides.add("target_radius")
        if mass is not None:
            user_overrides.add("target_mass")
        if material is not None:
            user_overrides.add("target_material")
        if density is not None:
            user_overrides.add("target_density")
        if transition_scale_type is not None:
            user_overrides.add("target_transition_scale_type")

        # Set properties for the Target object based on the arguments passed to the function
        matched, _ = _set_properties(
            self,
            name=name,
            radius=radius,
            mass=mass,
            material=material,
            catalogue=catalogue,
            density=density,
            transition_scale_type=transition_scale_type,
            **kwargs,
        )
        file_target_keys = {k for k in matched if k.startswith("target_")}
        self._user_defined = pre_user_defined | user_overrides | file_target_keys
        if (
            self._transition_scale_type is None
            and self.diameter is not None
            and self.mass is not None
            and isinstance(self.material, str)
        ):
            self._transition_scale_type = target_bindings.infer_transition_scale_type(self.material)

        arg_check = sum(x is None for x in [self.name, self.diameter, self.mass, self.transition_scale_type])
        if arg_check > 0:
            raise ValueError("Invalid Target")

        if self._density is None and isinstance(self.material, str) and self.material.title() in self._density_catalogue:
            self._density = self._density_catalogue[self.material.title()]

    def __str__(self) -> str:
        diameter = format_large_units(self.diameter, quantity="length")
        escape_velocity = format_large_units(self.escape_velocity, quantity="velocity")
        str_repr = (
            f"<Target: {self.name}>\n"
            f"Material: {self.material}\n"
            f"Diameter: {diameter}\n"
            f"Mass: {self.mass:.2e} kg\n"
            f"Surface density: {self.density:.1f} kg/m³\n"
            f"Transition Type: {self.transition_scale_type}\n"
            f"Escape Velocity: {escape_velocity}\n"
            f"Gravity: {self.gravity:.3f} m/s²\n"
        )
        return str_repr

    @classmethod
    def maker(
        cls: type[Target],
        target: Target | str = "Moon",
        target_radius: FloatLike | None = None,
        target_diameter: FloatLike | None = None,
        target_mass: FloatLike | None = None,
        target_transition_scale_type: str | None = None,
        transition_scale_type: str | None = None,
        target_material: str | None = None,
        target_density: FloatLike | None = None,
        **kwargs: Any,
    ) -> Target:
        """
        Initialize the target object, setting properties from the provided arguments.

        Parameters
        ----------
        target : str, Target, or None
            Name of the target body or a Target object.
        target_radius : FloatLike or None
            Radius of the target body in meters.
        target_diameter : FloatLike or None
            Diameter of the target body in meters.
        target_mass : FloatLike or None
            Mass of the target body in kg.
        transition_scale_type : str or None
            Simple-to-complex transition scaling to use for the surface (either "silicate" or "ice").
        target_material : str or None
            Name of the material composition of the target body.
        target_density : FloatLike or None
            Volumetric density of the surface of the target body in kg/m³.
        **kwargs : Any
            |kwargs|

        Notes
        -----
        - The `radius` and `diameter` parameters are mutually exclusive. Only one of them should be provided.
        - Parameters set explicitly using keyword arguments will override those drawn from the catalogue.
        - The names used before the target_ prefix was added (radius, diameter, mass, material, density) are still accepted,
          so that simulations saved with them can be loaded. An argument given with its current name takes precedence.
        """
        legacy = {
            "radius": target_radius,
            "diameter": target_diameter,
            "mass": target_mass,
            "material": target_material,
            "density": target_density,
        }
        for name, value in list(legacy.items()):
            old_value = kwargs.pop(name, None)
            legacy[name] = value if value is not None else old_value
        target_radius = legacy["radius"]
        target_diameter = legacy["diameter"]
        target_mass = legacy["mass"]
        target_material = legacy["material"]
        target_density = legacy["density"]
        if target_transition_scale_type is not None:
            transition_scale_type = target_transition_scale_type
        if target is None:
            try:
                target = cls(
                    name="Moon",
                    radius=target_radius,
                    diameter=target_diameter,
                    mass=target_mass,
                    transition_scale_type=transition_scale_type,
                    material=target_material,
                    density=target_density,
                    **kwargs,
                )
            except Exception as e:
                raise RuntimeError("Error initializing target.") from e
        elif isinstance(target, str):
            try:
                target = cls(
                    name=target,
                    radius=target_radius,
                    diameter=target_diameter,
                    mass=target_mass,
                    transition_scale_type=transition_scale_type,
                    material=target_material,
                    density=target_density,
                    **kwargs,
                )
            except KeyError as e:
                raise ValueError(f"Target '{target}' not found in the catalogue. Please provide a valid target name.") from e
        elif not isinstance(target, Target):
            raise TypeError("target must be a string or a Target object")
        target._component_name = target.name

        return target

    @parameter
    def target_radius(self) -> float | None:
        """The radius of the target body in meters."""
        return self._radius

    @target_radius.setter
    def target_radius(self, value: FloatLike) -> None:
        self.radius = value

    @property
    def radius(self) -> float | None:
        """The radius of the target body in meters."""
        return self._radius

    @radius.setter
    def radius(self, value: FloatLike):
        if value is not None and value <= 0:
            raise ValueError("Radius must be positive")
        self._radius = float(value)
        self._gravity = None
        self._escape_velocity = None
        self._user_defined.add("target_radius")

    @property
    def diameter(self) -> float | None:
        """The diameter of the target body in meters."""
        if self._radius is not None:
            return 2 * self._radius

    @property
    def surface_area(self) -> float | None:
        """The surface area of the target body in m²."""
        if self.radius is not None:
            return target_bindings.surface_area(float(self.radius))

    @property
    def volume(self) -> float | None:
        """The volume of the target body in m³."""
        if self.radius is not None:
            return target_bindings.sphere_volume(float(self.radius))

    @property
    def circumference(self) -> float | None:
        """The circumference of the target body in meters."""
        if self.radius is not None:
            return target_bindings.circumference(float(self.radius))

    @parameter
    def target_mass(self) -> float:
        """The mass of the target body in kilograms."""
        return self._mass

    @target_mass.setter
    def target_mass(self, value: FloatLike) -> None:
        self.mass = value

    @property
    def mass(self) -> float | None:
        """The mass of the target body in kilograms."""
        return self._mass

    @mass.setter
    def mass(self, value: FloatLike):
        if value is not None and value <= 0:
            raise ValueError("Mass must be positive")
        self._mass = float(value)
        self._gravity = None
        self._escape_velocity = None
        self._user_defined.add("target_mass")

    @property
    def name(self):
        """The name of the target body."""
        return self._name

    @name.setter
    def name(self, value):
        if not isinstance(value, str) and value is not None:
            raise TypeError("name must be a string or None")
        self._name = value

    @parameter
    def target_material(self):
        """The name of the material composition of the target body's surface, which is used for crater scaling."""
        return self._material

    @target_material.setter
    def target_material(self, value) -> None:
        self.material = value

    @property
    def material(self):
        """The name of the material composition of the target body's surface, which is used for crater scaling."""
        return self._material

    @material.setter
    def material(self, value):
        if not isinstance(value, str) and value is not None:
            raise TypeError("material must be a string or None")
        self._material = value
        self._user_defined.add("target_material")

    @parameter
    def target_density(self):
        """The volumetric density of the surface of the target body in kg/m³."""
        return self._density

    @target_density.setter
    def target_density(self, value) -> None:
        self.density = value

    @property
    def density(self):
        """The volumetric density of the surface of the target body in kg/m³."""
        return self._density

    @density.setter
    def density(self, value):
        if value is not None:
            if not isinstance(value, FloatLike):
                raise TypeError("density must be a numeric value or None")
            if value <= 0:
                raise ValueError("density must be a positive number")
            self._density = float(value)
        else:
            self._density = None
        self._user_defined.add("target_density")
        return

    @property
    def catalogue(self) -> str:
        """Catalogue of predefined target bodies."""
        from cratermaker.utils.general_utils import format_large_units

        if self.__class__._catalogue is None:
            return "This Target component does not have a catalogue."
        lines = []
        # Use the self.__class__._catalogue_header list to make the header
        header = "|".join([f"{h:<11}" for h in self.__class__._catalogue_header])
        lines.append(header)
        lines.append(len(header) * "-")
        for name, entry in self.__class__._catalogue.items():
            line = ""
            for k, v in entry.items():
                if k == "radius":
                    val = format_large_units(v, quantity="length")
                elif k == "mass":
                    val = f"{v:.2e} kg"
                else:
                    val = v
                line += f"|{val:<11}"
            lines.append(f"{name:<11}{line}")
        return "\n".join(lines)

    @property
    def catalogue_key(self):
        """The key used to identify the property used as the key in a catalogue."""
        return "name"

    @parameter
    def target_transition_scale_type(self) -> str | None:
        """The type of simple-to-complex transition scaling used for the surface, either 'silicate' or 'ice'."""
        return self._transition_scale_type

    @target_transition_scale_type.setter
    def target_transition_scale_type(self, value) -> None:
        self.transition_scale_type = value

    @property
    def transition_scale_type(self):
        """The type of simple-to-complex transition scaling used for the surface, either 'silicate' or 'ice'."""
        return self._transition_scale_type

    @transition_scale_type.setter
    def transition_scale_type(self, value):
        valid_types = ["silicate", "ice"]
        if value not in valid_types and value is not None:
            raise ValueError(f"Invalid transition_scale_type: {value}. Must be one of {valid_types} or None")
        self._transition_scale_type = value
        self._user_defined.add("target_transition_scale_type")

    @property
    def escape_velocity(self) -> float:
        """The escape velocity for the target body in m/s."""
        cached = getattr(self, "_escape_velocity", None)
        if cached is None and self._mass is not None and self._radius is not None:
            cached = target_bindings.escape_velocity(float(self._mass), float(self._radius))
            self._escape_velocity = cached
        return cached

    @property
    def gravity(self) -> float | None:
        """The gravitational acceleration at the surface of the target body in m/s²."""
        cached = getattr(self, "_gravity", None)
        if cached is None and self._mass is not None and self._radius is not None:
            cached = target_bindings.surface_gravity(float(self._mass), float(self._radius))
            self._gravity = cached
        return cached


import_components(__name__, __path__)
