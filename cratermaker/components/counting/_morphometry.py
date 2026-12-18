"""High-level Python interface and result containers for native Rust crater morphometry measurement."""

from __future__ import annotations

import contextlib
from collections.abc import Iterator, Mapping, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
from numpy.typing import NDArray

from cratermaker.bindings import counting_bindings
from cratermaker.components.crater import Crater

if TYPE_CHECKING:
    import pandas as pd
    import xarray as xr

    from cratermaker.components.morphology import Morphology
    from cratermaker.components.surface import LocalSurface, Surface


MORPHOMETRY_PARAMETER_NAMES: tuple[str, ...] = (
    "diameter",
    "radius",
    "rim_height",
    "rim_width",
    "floor_elevation",
    "floor_radius",
    "wall_curvature",
    "floor_blend",
    "frac_ejrim",
    "ejprofile",
    "depth",
    "depth_to_diameter",
    "peak_height",
    "peak_width",
    "peak_ring_radius",
    "floor_tilt",
    "floor_tilt_bearing",
    "scarp_radius",
    "scarp_height",
    "scarp_width",
)

_SCALAR_KEYS: tuple[str, ...] = (
    "crater_id",
    "location",
    "morphology_type",
    "diameter",
    "diameter_std",
    "radius",
    "radius_std",
    "rim_height",
    "rim_height_std",
    "rim_width",
    "rim_width_std",
    "floor_elevation",
    "floor_elevation_std",
    "floor_radius",
    "floor_radius_std",
    "wall_curvature",
    "wall_curvature_std",
    "floor_blend",
    "floor_blend_std",
    "frac_ejrim",
    "frac_ejrim_std",
    "ejprofile",
    "ejprofile_std",
    "depth",
    "depth_std",
    "depth_to_diameter",
    "depth_to_diameter_std",
    "peak_height",
    "peak_height_std",
    "peak_width",
    "peak_width_std",
    "peak_ring_radius",
    "peak_ring_radius_std",
    "floor_tilt",
    "floor_tilt_std",
    "floor_tilt_bearing",
    "floor_tilt_bearing_std",
    "scarp_radius",
    "scarp_radius_std",
    "scarp_height",
    "scarp_height_std",
    "scarp_width",
    "scarp_width_std",
    "rms_misfit",
    "rms_misfit_rel",
    "reference_plane",
    "plane_rms",
    "n_faces",
    "n_tagged_faces",
    "converged",
)

_PROFILE_KEYS: tuple[str, ...] = (
    "radial_bins",
    "binned_elevation",
    "binned_std",
    "fitted_profile",
)

_ALL_KEYS: tuple[str, ...] = _SCALAR_KEYS + _PROFILE_KEYS


class MeasuredMorphometry(Mapping[str, Any]):
    """
    Measured crater morphometric parameters, 1-sigma uncertainties, reference-plane diagnostics, and radial profiles.

    Supports both attribute access (``fit.rim_height``, ``fit.rim_height_std``) and mapping access
    (``fit["rim_height"]``, ``dict(fit)``).
    """

    crater_id: int | None
    location: tuple[float, float]
    morphology_type: str
    diameter: float
    diameter_std: float
    radius: float
    radius_std: float
    rim_height: float
    rim_height_std: float
    rim_width: float
    rim_width_std: float
    floor_elevation: float
    floor_elevation_std: float
    floor_radius: float
    floor_radius_std: float
    wall_curvature: float
    wall_curvature_std: float
    floor_blend: float
    floor_blend_std: float
    frac_ejrim: float
    frac_ejrim_std: float
    ejprofile: float
    ejprofile_std: float
    depth: float
    depth_std: float
    depth_to_diameter: float
    depth_to_diameter_std: float
    peak_height: float
    peak_height_std: float
    peak_width: float
    peak_width_std: float
    peak_ring_radius: float
    peak_ring_radius_std: float
    floor_tilt: float
    floor_tilt_std: float
    floor_tilt_bearing: float
    floor_tilt_bearing_std: float
    scarp_radius: float
    scarp_radius_std: float
    scarp_height: float
    scarp_height_std: float
    scarp_width: float
    scarp_width_std: float
    rms_misfit: float
    rms_misfit_rel: float
    reference_plane: tuple[float, float, float]
    plane_rms: float
    n_faces: int
    n_tagged_faces: int
    converged: bool
    radial_bins: NDArray[np.float64]
    binned_elevation: NDArray[np.float64]
    binned_std: NDArray[np.float64]
    fitted_profile: NDArray[np.float64]

    def __init__(self, raw: Mapping[str, Any]) -> None:
        cid = raw.get("crater_id")
        self.crater_id = int(cid) if cid is not None else None
        loc = raw["location"]
        self.location = (float(loc[0]), float(loc[1]))
        self.morphology_type = str(raw["morphology_type"])

        for name in MORPHOMETRY_PARAMETER_NAMES:
            setattr(self, name, float(raw[name]))
            std_key = f"{name}_std"
            setattr(self, std_key, float(raw[std_key]))

        self.rms_misfit = float(raw["rms_misfit"])
        self.rms_misfit_rel = float(raw["rms_misfit_rel"])
        plane = raw["reference_plane"]
        self.reference_plane = (float(plane[0]), float(plane[1]), float(plane[2]))
        self.plane_rms = float(raw["plane_rms"])
        self.n_faces = int(raw["n_faces"])
        self.n_tagged_faces = int(raw["n_tagged_faces"])
        self.converged = bool(raw["converged"])

        for pkey in _PROFILE_KEYS:
            setattr(self, pkey, np.asarray(raw[pkey], dtype=np.float64))

    def __getitem__(self, key: str) -> Any:
        if key in _ALL_KEYS:
            return getattr(self, key)
        raise KeyError(key)

    def __iter__(self) -> Iterator[str]:
        return iter(_ALL_KEYS)

    def __len__(self) -> int:
        return len(_ALL_KEYS)

    @property
    def parameters(self) -> dict[str, float]:
        """Dictionary of primary measured morphometric parameter values."""
        return {k: getattr(self, k) for k in MORPHOMETRY_PARAMETER_NAMES}

    @property
    def uncertainties(self) -> dict[str, float]:
        """Dictionary of 1-sigma parameter uncertainties keyed by parameter name."""
        return {k: getattr(self, f"{k}_std") for k in MORPHOMETRY_PARAMETER_NAMES}

    @property
    def is_fast(self) -> bool:
        """Return ``True`` when produced by ``measure_morphometry(..., fast=True)`` (rim/floor only, no profile fit)."""
        return self.radial_bins.size == 0

    def as_dict(self, *, include_profiles: bool = False) -> dict[str, Any]:
        """Return a dictionary of scalar fields (and radial profile arrays if ``include_profiles=True``)."""
        keys = _ALL_KEYS if include_profiles else _SCALAR_KEYS
        return {k: getattr(self, k) for k in keys}

    def to_crater(
        self,
        morphology: Morphology | None = None,
        crater: Crater | None = None,
    ) -> Crater:
        """Construct a Cratermaker ``Crater`` populated with the measured morphometric parameters."""
        if self.is_fast:
            raise ValueError(
                "Cannot construct a full profile Crater from a fast=True measurement "
                "(unfitted shape parameters are NaN); re-run measure_morphometry(..., fast=False)."
            )
        from cratermaker.components.morphology import Morphology

        if morphology is None and crater is not None and hasattr(crater, "morphology"):
            morphology = crater.morphology
        morph = Morphology.maker(morphology) if morphology is not None else Morphology.maker("basicmoon")
        kw: dict[str, Any] = {
            "diameter": self.diameter,
            "location": self.location,
            "morphology_type": self.morphology_type,
            "rim_height": self.rim_height,
            "rim_width": self.rim_width,
            "floor_elevation": self.floor_elevation,
            "floor_radius": self.floor_radius,
            "wall_curvature": self.wall_curvature,
            "floor_blend": self.floor_blend,
            "frac_ejrim": self.frac_ejrim,
            "ejprofile": self.ejprofile,
            "peak_height": self.peak_height,
            "peak_width": self.peak_width,
            "peak_ring_radius": self.peak_ring_radius,
            "floor_tilt": self.floor_tilt,
            "floor_tilt_bearing": self.floor_tilt_bearing,
            "scarp_radius": self.scarp_radius,
            "scarp_height": self.scarp_height,
            "scarp_width": self.scarp_width,
            "conserve_volume": False,
        }
        return morph.Crater.maker(morphology=morph, **kw)

    def plot(
        self,
        ax: Any | None = None,
        *,
        plotfile: str | None = None,
        show: bool = False,
        normalize_radius: bool = True,
        initial_crater: Crater | None = None,
        show_parameters: bool = True,
        plot_vars: Sequence[str] | None = None,
        show_guides: bool = True,
    ) -> Any:
        """
        Plot the desloped binned radial elevation profile, 1-sigma azimuthal band, fitted curve, and parameter box.

        Parameters
        ----------
        ax : matplotlib.axes.Axes, optional
            Existing Matplotlib axes to draw on. If ``None``, a new figure and axes are created.
        plotfile : str or Path, optional
            Output image path to save the figure.
        show : bool, optional
            Whether to call ``plt.show()``. Default is ``False``.
        normalize_radius : bool, optional
            Normalize the horizontal axis by the measured crater radius ``R``. Default is ``True``.
        initial_crater : Crater, optional
            Optional initial/prescribed crater object whose 1-D profile is overplotted as a dashed reference curve.
        show_parameters : bool, optional
            Annotate a rounded box listing the measured morphometric parameters and 1-sigma uncertainties.
            Default is ``True``.
        plot_vars : Sequence[str], optional
            Explicit subset of parameter names to list in the parameter box. If ``None``, all active morphometric
            parameters for the crater are shown.
        show_guides : bool, optional
            Draw dotted reference guides and uncertainty bands for the measured rim crest and floor. Default is ``True``.
        """
        if self.is_fast:
            raise ValueError(
                "Cannot plot radial profile for a fast=True measurement (radial_bins is empty); "
                "re-run measure_morphometry(..., fast=False)."
            )
        import matplotlib.pyplot as plt

        from cratermaker.utils.general_utils import format_large_units

        created_fig = ax is None
        if created_fig:
            fig, ax = plt.subplots(figsize=(10.2, 4.6), layout="constrained")
        else:
            fig = ax.figure

        scale_r = self.radius if (normalize_radius and self.radius > 0.0) else 1.0
        x = self.radial_bins / scale_r
        xmax = float(np.max(x)) if x.size > 0 else 2.5

        y_all_min = float(np.min(self.binned_elevation - self.binned_std)) if x.size > 0 else self.floor_elevation
        y_all_max = float(np.max(self.binned_elevation + self.binned_std)) if x.size > 0 else self.rim_height
        y_span = max(y_all_max - y_all_min, 1e-3)
        ymin = min(y_all_min, self.floor_elevation) - 0.08 * y_span
        ymax = max(y_all_max, self.rim_height) + 0.14 * y_span
        ax.set_xlim(0.0, xmax * (1.10 if show_guides else 1.03))
        ax.set_ylim(ymin, ymax)

        if show_guides and self.radius > 0.0:
            r_rim_x = self.radius / scale_r
            r_rim_std_x = self.radius_std / scale_r
            r_fl_x = self.floor_radius / scale_r
            r_fl_std_x = self.floor_radius_std / scale_r

            ax.vlines(r_rim_x, ymin, self.rim_height, linestyle=":", color="#b22222", linewidth=0.9, zorder=2)
            ax.hlines(self.rim_height, r_rim_x, xmax, linestyle=":", color="#b22222", linewidth=0.9, zorder=2)
            ax.text(
                xmax * 1.01,
                self.rim_height,
                "Rim",
                va="center",
                ha="left",
                fontsize=8.0,
                color="#b22222",
            )
            ax.vlines(r_fl_x, ymin, self.floor_elevation, linestyle=":", color="#7b52ab", linewidth=0.9, zorder=2)
            ax.hlines(self.floor_elevation, r_fl_x, xmax, linestyle=":", color="#7b52ab", linewidth=0.9, zorder=2)
            ax.text(
                xmax * 1.01,
                self.floor_elevation,
                "Floor",
                va="center",
                ha="left",
                fontsize=8.0,
                color="#7b52ab",
            )

            for mult in (1, 2, 3):
                if r_rim_std_x > 0.0:
                    ax.axvspan(
                        max(0.0, r_rim_x - mult * r_rim_std_x),
                        r_rim_x + mult * r_rim_std_x,
                        ymin=0.0,
                        ymax=float(np.clip((self.rim_height - ymin) / (ymax - ymin), 0.0, 1.0)),
                        color="#d62728",
                        alpha=0.10,
                        linewidth=0,
                        zorder=1,
                    )
                if self.rim_height_std > 0.0:
                    ax.fill_between(
                        [r_rim_x, xmax],
                        self.rim_height - mult * self.rim_height_std,
                        self.rim_height + mult * self.rim_height_std,
                        color="#d62728",
                        alpha=0.10,
                        linewidth=0,
                        zorder=1,
                    )
                if r_fl_std_x > 0.0:
                    ax.axvspan(
                        max(0.0, r_fl_x - mult * r_fl_std_x),
                        r_fl_x + mult * r_fl_std_x,
                        ymin=0.0,
                        ymax=float(np.clip((self.floor_elevation - ymin) / (ymax - ymin), 0.0, 1.0)),
                        color="#9467bd",
                        alpha=0.10,
                        linewidth=0,
                        zorder=1,
                    )
                if self.floor_elevation_std > 0.0:
                    ax.fill_between(
                        [r_fl_x, xmax],
                        self.floor_elevation - mult * self.floor_elevation_std,
                        self.floor_elevation + mult * self.floor_elevation_std,
                        color="#9467bd",
                        alpha=0.10,
                        linewidth=0,
                        zorder=1,
                    )

        ax.fill_between(
            x,
            self.binned_elevation - self.binned_std,
            self.binned_elevation + self.binned_std,
            color="#9ecae1",
            alpha=0.4,
            label=r"Binned $\pm 1\sigma$",
            zorder=3,
        )
        ax.plot(x, self.binned_elevation, "o", markersize=2.8, color="#1f77b4", label="Measured binned profile", zorder=4)
        ax.plot(x, self.fitted_profile, "-", linewidth=2.0, color="#d62728", label="Fitted profile", zorder=5)

        if initial_crater is not None and hasattr(initial_crater, "rim_height"):
            from cratermaker.bindings import basicmoon_bindings

            zeros = np.zeros_like(self.radial_bins)
            with contextlib.suppress(TypeError, ValueError, AttributeError):
                init_prof = basicmoon_bindings.basicmoon_profile(
                    self.radial_bins, zeros, zeros, initial_crater, True, True
                )
                ax.plot(x, init_prof, "--", linewidth=1.4, color="#444444", label="Initial crater profile", zorder=6)

        ax.axhline(0.0, color="#666666", linestyle=":", linewidth=0.8, zorder=2)
        ax.set_xlabel("Radial distance ($r / R$)" if normalize_radius else "Radial distance (m)")
        ax.set_ylabel("Elevation relative to reference plane (m)")
        d_str = format_large_units(self.diameter, quantity="length")
        ax.set_title(
            f"Measured Morphometry ($D$ = {d_str}, {self.morphology_type})",
            fontsize=11.0,
        )

        if show_parameters:
            if plot_vars is not None:
                vars_to_show = [v for v in plot_vars if hasattr(self, v)]
            else:
                vars_to_show = [
                    "radius",
                    "floor_elevation",
                    "floor_radius",
                    "wall_curvature",
                    "floor_blend",
                    "rim_width",
                    "rim_height",
                    "frac_ejrim",
                    "ejprofile",
                ]
                if self.peak_height > 0.0:
                    vars_to_show.extend(["peak_height", "peak_width"])
                    if self.peak_ring_radius > 0.0:
                        vars_to_show.append("peak_ring_radius")
                if self.floor_tilt > 0.0:
                    vars_to_show.extend(["floor_tilt", "floor_tilt_bearing"])
                if self.scarp_height > 0.0:
                    vars_to_show.extend(["scarp_radius", "scarp_height", "scarp_width"])

            unit_map = {
                "diameter": " m",
                "radius": " m",
                "rim_height": " m",
                "rim_width": " m",
                "floor_elevation": " m",
                "floor_radius": " m",
                "depth": " m",
                "peak_height": " m",
                "peak_width": " m",
                "peak_ring_radius": " m",
                "scarp_radius": " m",
                "scarp_height": " m",
                "scarp_width": " m",
                "floor_tilt": "°",
                "floor_tilt_bearing": "°",
            }

            def _fmt_val_std(val: float, std: float, unit: str) -> str:
                if abs(val) >= 100.0:
                    v_txt = f"{val:.2f}"
                elif abs(val) >= 1.0:
                    v_txt = f"{val:.3f}"
                else:
                    v_txt = f"{val:.4f}"
                if std <= 1e-12:
                    return f"{v_txt}{unit}"
                if std >= 0.01:
                    s_txt = f"{std:.3f}"
                elif std >= 1e-4:
                    s_txt = f"{std:.4f}"
                else:
                    s_txt = f"{std:.2e}"
                return f"{v_txt} ± {s_txt}{unit}"

            fit_lines = []
            for k in vars_to_show:
                val = float(getattr(self, k))
                std = float(getattr(self, f"{k}_std", 0.0))
                fit_lines.append(f"{k}: {_fmt_val_std(val, std, unit_map.get(k, ''))}")

            if fit_lines:
                ax.annotate(
                    "\n".join(fit_lines),
                    xy=(1.02, 0.5),
                    xycoords="axes fraction",
                    va="center",
                    ha="left",
                    multialignment="left",
                    fontsize=8.0,
                    annotation_clip=False,
                    in_layout=True,
                    bbox={
                        "boxstyle": "round,pad=0.35",
                        "facecolor": "white",
                        "alpha": 0.95,
                        "edgecolor": "black",
                        "linewidth": 0.9,
                    },
                    zorder=20,
                )
                engine = fig.get_layout_engine()
                if engine is not None and hasattr(engine, "set"):
                    with contextlib.suppress(TypeError, ValueError):
                        engine.set(rect=(0.0, 0.0, 0.99, 1.0))

        ax.legend(loc="upper left", frameon=True, fontsize=8.5)

        if plotfile is not None:
            save_kw: dict[str, Any] = {"dpi": 240}
            if not fig.get_constrained_layout():
                save_kw["bbox_inches"] = "tight"
            fig.savefig(plotfile, **save_kw)
        if show:
            plt.show()
        elif created_fig and plotfile is not None:
            plt.close(fig)
        return ax

    def __repr__(self) -> str:
        return (
            f"MeasuredMorphometry(crater_id={self.crater_id!r}, diameter={self.diameter:.3f}, "
            f"rim_height={self.rim_height:.3f}, floor_elevation={self.floor_elevation:.3f}, "
            f"depth={self.depth:.3f}, rms_misfit={self.rms_misfit:.4f})"
        )

    def __str__(self) -> str:
        lines = [
            "<MeasuredMorphometry>",
            f"  Crater ID:        {self.crater_id}",
            f"  Location:         ({self.location[0]:.4f}°, {self.location[1]:.4f}°)",
            f"  Morphology type:  {self.morphology_type}",
            f"  Diameter:         {self.diameter:,.3f} ± {self.diameter_std:,.3f} m",
            f"  Radius:           {self.radius:,.3f} ± {self.radius_std:,.3f} m",
            f"  Rim height:       {self.rim_height:,.3f} ± {self.rim_height_std:,.3f} m",
            f"  Rim width:        {self.rim_width:,.3f} ± {self.rim_width_std:,.3f} m",
            f"  Floor elevation:  {self.floor_elevation:,.3f} ± {self.floor_elevation_std:,.3f} m",
            f"  Floor radius:     {self.floor_radius:,.3f} ± {self.floor_radius_std:,.3f} m",
            f"  Depth:            {self.depth:,.3f} ± {self.depth_std:,.3f} m (d/D = {self.depth_to_diameter:.4f} ± {self.depth_to_diameter_std:.4f})",
            f"  Wall curvature:   {self.wall_curvature:.4f} ± {self.wall_curvature_std:.4f}",
            f"  Floor blend:      {self.floor_blend:.4f} ± {self.floor_blend_std:.4f}",
            f"  Ejecta rim frac:  {self.frac_ejrim:.4f} ± {self.frac_ejrim_std:.4f}",
            f"  Ejecta exponent:  {self.ejprofile:.4f} ± {self.ejprofile_std:.4f}",
        ]
        if self.peak_height > 0.0:
            lines.append(
                f"  Peak / ring:      h = {self.peak_height:,.3f} ± {self.peak_height_std:,.3f} m, "
                f"w = {self.peak_width:,.3f} m, r_ring = {self.peak_ring_radius:,.3f} m"
            )
        if self.floor_tilt > 0.0:
            lines.append(
                f"  Floor tilt:       {self.floor_tilt:.4f}° ± {self.floor_tilt_std:.4f}° towards {self.floor_tilt_bearing:.2f}°"
            )
        if self.scarp_height > 0.0:
            lines.append(
                f"  Ring scarp:       h = {self.scarp_height:,.3f} m at r = {self.scarp_radius:,.3f} m (w = {self.scarp_width:,.3f} m)"
            )
        lines.append(
            f"  Fit diagnostics:  RMS = {self.rms_misfit:.4f} m ({100.0 * self.rms_misfit_rel:.3f}% depth), "
            f"plane_rms = {self.plane_rms:.4f} m, n_faces = {self.n_faces} (tagged: {self.n_tagged_faces})"
        )
        return "\n".join(lines)


class MeasuredMorphometryBatch(list[MeasuredMorphometry]):
    """List container of :class:`MeasuredMorphometry` results with DataFrame and xarray conversion helpers."""

    def by_id(self) -> dict[int, MeasuredMorphometry]:
        """Return a dictionary mapping ``crater_id`` to its :class:`MeasuredMorphometry`."""
        return {m.crater_id: m for m in self if m.crater_id is not None}

    def to_dataframe(self) -> pd.DataFrame:
        """Convert all measured scalar fields and uncertainties into a :class:`pandas.DataFrame`."""
        import pandas as pd

        rows = []
        for m in self:
            row = m.as_dict(include_profiles=False)
            lon, lat = row.pop("location")
            pa, pb, pc = row.pop("reference_plane")
            row["lon"] = lon
            row["lat"] = lat
            row["plane_dz_dx"] = pa
            row["plane_dz_dy"] = pb
            row["plane_intercept"] = pc
            rows.append(row)
        return pd.DataFrame(rows)

    def to_xarray(self) -> xr.Dataset:
        """Convert all measured fields into an :class:`xarray.Dataset` indexed along dimension ``crater``."""
        import xarray as xr

        df = self.to_dataframe()
        if df.empty:
            return xr.Dataset()
        ds = xr.Dataset.from_dataframe(df.rename_axis("crater"))
        return ds


def _resolve_transition_diameter(
    surface: Surface,
    morphology: Morphology | None = None,
    transition_diameter: float | None = None,
) -> float:
    if transition_diameter is not None:
        return float(transition_diameter)
    if morphology is not None and hasattr(morphology, "scaling") and morphology.scaling is not None:
        td = getattr(morphology.scaling, "transition_diameter", None)
        if td is not None:
            return float(td)
    target = getattr(surface, "target", None)
    if target is not None and hasattr(target, "transition_diameter") and target.transition_diameter is not None:
        return float(target.transition_diameter)
    return 15_600.0


def measure_surface_morphometry(
    surface_or_region: Surface | LocalSurface,
    craters: Crater | Sequence[Crater],
    *,
    fast: bool = False,
    fit_range: tuple[float, float] = (0.0, 2.5),
    plane_annulus: tuple[float, float] = (2.4, 3.0),
    n_radial_bins: int = 200,
    warp_to_rim: bool = True,
    tare_ejecta_in_plane: bool = True,
    use_tags: bool = True,
    require_tags: bool = False,
    fit_rim: bool = True,
    fit_vars: Sequence[str] | None = None,
    update_crater: bool = False,
    count_superdomain: bool = False,
    transition_diameter: float | None = None,
    morphology: Morphology | None = None,
) -> MeasuredMorphometry | MeasuredMorphometryBatch:
    """
    Measure morphometric parameters for one or more craters on a ``Surface`` or ``LocalSurface``.
    """
    from cratermaker.components.surface import LocalSurface, Surface

    single_input = isinstance(craters, Crater)
    crater_list: list[Crater] = [craters] if single_input else list(craters)
    if not crater_list:
        if single_input:
            raise ValueError("crater cannot be empty")
        return MeasuredMorphometryBatch()

    fit_range_pair = (
        0.0 if fit_range[0] is None else float(fit_range[0]),
        2.5 if fit_range[1] is None else float(fit_range[1]),
    )
    plane_pair = (float(plane_annulus[0]), float(plane_annulus[1]))
    fit_vars_list = [str(v) for v in fit_vars] if fit_vars is not None else None

    if isinstance(surface_or_region, LocalSurface):
        region = surface_or_region
        surface = region.surface
        td = _resolve_transition_diameter(surface, morphology=morphology, transition_diameter=transition_diameter)

        # Fast pre-extracted single-crater path when `region` is already centered on the single crater
        # and large enough to enclose `fit_range` / `plane_annulus`.
        if (
            single_input
            and region.is_local
            and region.location is not None
            and crater_list[0].location is not None
            and abs(region.location[0] - crater_list[0].location[0]) < 1e-9
            and abs(region.location[1] - crater_list[0].location[1]) < 1e-9
            and region._face_distance is not None
        ):
            raw = counting_bindings.measure_morphometry_region(
                region,
                crater_list[0],
                fast=bool(fast),
                fit_range=fit_range_pair,
                plane_annulus=plane_pair,
                n_radial_bins=int(n_radial_bins),
                warp_to_rim=bool(warp_to_rim),
                tare_ejecta_in_plane=bool(tare_ejecta_in_plane),
                use_tags=bool(use_tags),
                require_tags=bool(require_tags),
                fit_rim=bool(fit_rim),
                fit_vars=fit_vars_list,
                update_crater=bool(update_crater),
                transition_diameter=td,
            )
            return MeasuredMorphometry(raw)

        if region.is_global:
            allowed_faces = None
        else:
            allowed_faces = (
                region.face_indices
                if isinstance(region.face_indices, slice)
                else np.ascontiguousarray(np.asarray(region.face_indices, dtype=np.int64).ravel())
            )
    elif isinstance(surface_or_region, Surface):
        surface = surface_or_region
        td = _resolve_transition_diameter(surface, morphology=morphology, transition_diameter=transition_diameter)
        if not count_superdomain and not surface.is_global and hasattr(surface, "local") and surface.local is not None:
            loc_idx = surface.local.face_indices
            allowed_faces = (
                loc_idx
                if isinstance(loc_idx, slice)
                else np.ascontiguousarray(np.asarray(loc_idx, dtype=np.int64).ravel())
            )
        else:
            allowed_faces = None
    else:
        raise TypeError(f"Expected a Surface or LocalSurface, got {type(surface_or_region).__name__}.")

    if surface.uxds is None or "face_elevation" not in surface.uxds.variables:
        raise ValueError("Surface has no initialized face_elevation data.")

    cid_rdata = surface.ragged.get("crater_id") if use_tags else None
    has_nonempty_tags = cid_rdata is not None and cid_rdata.total_outer_len() > 0

    face_elev = np.ascontiguousarray(surface.uxds.variables["face_elevation"].data, dtype=np.float64)
    face_area = np.ascontiguousarray(surface.face_area, dtype=np.float64)
    face_lon = np.ascontiguousarray(surface.face_lon, dtype=np.float64)
    face_lat = np.ascontiguousarray(surface.face_lat, dtype=np.float64)
    face_face = surface._global_connectivity_args["face_face_connectivity"]

    if single_input:
        c0 = crater_list[0]
        f_idx = None
        if cid_rdata is not None and morphology is not None and getattr(morphology, "counting", None) is not None:
            tf = getattr(morphology.counting, "_tagged_faces", {}).get(c0.id)
            if tf is not None and tf.size > 0:
                f_idx = int(tf[0])
        if f_idx is None:
            f_idx = getattr(c0, "_face_index", None)
        if f_idx is None and hasattr(c0, "_var"):
            f_idx = getattr(c0._var, "_face_index", None)
        if f_idx is None and c0.location is not None:
            try:
                f_idx = int(surface.find_nearest_face(c0.location))
            except Exception:
                f_idx = None
        if f_idx is not None and int(f_idx) >= 0:
            raw = counting_bindings.measure_morphometry_single(
                c0,
                int(f_idx),
                face_elev,
                face_area,
                face_lon,
                face_lat,
                face_face,
                float(surface.radius),
                crater_tags=cid_rdata,
                allowed_faces=allowed_faces,
                fast=bool(fast),
                fit_range=fit_range_pair,
                plane_annulus=plane_pair,
                n_radial_bins=int(n_radial_bins),
                warp_to_rim=bool(warp_to_rim),
                tare_ejecta_in_plane=bool(tare_ejecta_in_plane),
                use_tags=bool(use_tags),
                require_tags=bool(require_tags),
                fit_rim=bool(fit_rim),
                fit_vars=fit_vars_list,
                update_crater=bool(update_crater),
                transition_diameter=td,
            )
            return MeasuredMorphometry(raw)

    # Supply spatial-tree seed faces when craters lack `face_index` and tags are unavailable/unused.
    seed_faces = np.full(len(crater_list), -1, dtype=np.int64)
    for k, c in enumerate(crater_list):
        f_idx = getattr(c, "_face_index", None)
        if f_idx is None and hasattr(c, "_var"):
            f_idx = getattr(c._var, "_face_index", None)
        if f_idx is not None:
            seed_faces[k] = int(f_idx)
        elif not has_nonempty_tags and c.location is not None:
            try:
                seed_faces[k] = int(surface.find_nearest_face(c.location))
            except Exception:
                seed_faces[k] = -1

    raw_list = counting_bindings.measure_morphometry_batch(
        crater_list,
        face_elev,
        face_area,
        face_lon,
        face_lat,
        face_face,
        float(surface.radius),
        crater_tags=cid_rdata,
        allowed_faces=allowed_faces,
        seed_faces=seed_faces,
        fast=bool(fast),
        fit_range=fit_range_pair,
        plane_annulus=plane_pair,
        n_radial_bins=int(n_radial_bins),
        warp_to_rim=bool(warp_to_rim),
        tare_ejecta_in_plane=bool(tare_ejecta_in_plane),
        use_tags=bool(use_tags),
        require_tags=bool(require_tags),
        fit_rim=bool(fit_rim),
        fit_vars=fit_vars_list,
        update_crater=bool(update_crater),
        transition_diameter=td,
    )

    if single_input:
        if not raw_list or raw_list[0] is None:
            raise ValueError(
                f"Could not measure morphometry for crater at location {crater_list[0].location!r} "
                f"(radius={crater_list[0].radius!r})."
            )
        return MeasuredMorphometry(raw_list[0])

    return MeasuredMorphometryBatch(MeasuredMorphometry(d) for d in raw_list if d is not None)


class _CountingMorphometryMixin:
    """Mixin adding ``.measure_morphometry(...)`` to :class:`Counting`."""

    def measure_morphometry(
        self,
        crater: Crater | Sequence[Crater] | int | None = None,
        *,
        fast: bool = False,
        source: str = "emplaced",
        fit_range: tuple[float, float] = (0.0, 2.5),
        plane_annulus: tuple[float, float] = (2.4, 3.0),
        n_radial_bins: int = 200,
        warp_to_rim: bool = True,
        tare_ejecta_in_plane: bool = True,
        use_tags: bool = True,
        require_tags: bool | None = None,
        fit_rim: bool = True,
        fit_vars: Sequence[str] | None = None,
        update_crater: bool = False,
    ) -> MeasuredMorphometry | MeasuredMorphometryBatch:
        """
        Measure morphometric parameters of emplaced/observed craters or user-supplied crater object(s).

        Parameters
        ----------
        crater : Crater, Sequence[Crater], int, or None, optional
            - ``None`` (default): Measure all craters in ``source`` (``"emplaced"`` or ``"observed"``)
              in parallel and return a :class:`MeasuredMorphometryBatch`.
            - ``Crater``: Measure that single crater (using its ``location``, ``id`` if tagged, and initial
              morphometric properties) and return a :class:`MeasuredMorphometry`.
            - ``int``: Look up the crater with matching ``id`` in ``emplaced`` / ``observed`` and return a
              single :class:`MeasuredMorphometry`.
            - ``Sequence[Crater]``: Measure the provided craters in parallel and return a
              :class:`MeasuredMorphometryBatch`.
        fast : bool, optional
            If ``True``, run the fast rim-and-floor path used by :py:meth:`tally` (populating ``diameter``,
            ``radius``, ``rim_height``, ``floor_elevation``, ``depth``, ``depth_to_diameter``, and
            ``reference_plane`` while setting unfitted shape parameters and uncertainties to ``NaN`` and
            profile arrays to empty arrays). Default is ``False`` (full profile fit + 1-sigma uncertainties).
        source : {"emplaced", "observed"}, optional
            Catalog to measure when ``crater is None``. Default is ``"emplaced"``.
        fit_range : tuple[float, float], optional
            Radial fitting interval ``(r_min, r_max)`` in multiples of the initial crater radius. When ``r_max >= 2``,
            the vertical datum (the reference plane's elevation) is fitted together with the profile, so it follows
            the crater's own exterior rather than the terrain in ``plane_annulus``. Default ``(0.0, 2.5)``.
        plane_annulus : tuple[float, float], optional
            Exterior annulus ``(r_inner, r_outer)`` in multiples of the initial crater radius used to fit
            the background reference plane. The plane's tilt always comes from this annulus; its elevation does
            only when ``fit_range[1] < 2``. Default ``(2.4, 3.0)``.
        n_radial_bins : int, optional
            Number of radial profile bins across ``fit_range``. Default ``200``.
        warp_to_rim : bool, optional
            Trace the Fourier rim outline and warp radial distances by ``R_geom / R_crest(theta)``. Default ``True``.
        tare_ejecta_in_plane : bool, optional
            Iteratively subtract predicted distal ejecta thickness from the exterior reference plane. Used only
            when ``fit_range[1] < 2``; otherwise the fitted datum already accounts for it. Default ``True``.
        use_tags : bool, optional
            Use surviving ``crater_id`` tags inside ``1.5 R`` when present to exclude younger overlapping craters.
            Default ``True``.
        require_tags : bool or None, optional
            When ``True``, skip craters with zero surviving ``crater_id`` tags. Defaults to ``True`` during
            batch catalog scans when ``crater_id`` tags are populated on the surface, and ``False`` otherwise.
        fit_rim : bool, optional
            Allow ``radius`` to vary during profile fitting when ``fit_vars`` is ``None``. Default ``True``.
        fit_vars : Sequence[str] or None, optional
            Optional explicit subset of parameter names to optimize; unlisted parameters remain fixed.
        update_crater : bool, optional
            If ``True``, update ``measured_radius``, ``measured_rim_height``, and ``measured_floor_elevation``
            on the input crater object(s). Default ``False``.

        Returns
        -------
        MeasuredMorphometry or MeasuredMorphometryBatch
            A single :class:`MeasuredMorphometry` when given a single ``Crater`` or ``crater_id``, or a
            :class:`MeasuredMorphometryBatch` when ``crater is None`` or a sequence of craters is passed.
        """
        surface = self.surface
        has_surface_tags = (
            use_tags
            and surface.uxds is not None
            and "crater_id" in surface.ragged
            and surface.ragged["crater_id"].total_outer_len() > 0
        )

        target_craters: Crater | list[Crater]
        if crater is None:
            src = source.strip().lower()
            if src == "emplaced":
                target_craters = list(self.emplaced)
                if not target_craters and self.observed:
                    raise ValueError(
                        "No emplaced craters are stored (save_emplaced may be False); "
                        "pass source='observed' or pass a Crater object directly."
                    )
            elif src == "observed":
                target_craters = list(self.observed.values())
            else:
                raise ValueError(f"source must be 'emplaced' or 'observed', got {source!r}")
            req_tags = has_surface_tags if require_tags is None else bool(require_tags)
        elif isinstance(crater, (int, np.integer)):
            cid = int(crater)
            found = self.observed.get(cid)
            if found is None:
                for emp in reversed(self.emplaced):
                    if int(emp.id) == cid:
                        found = emp
                        break
            if found is None:
                raise KeyError(f"Crater id {cid} not found in emplaced or observed catalogs.")
            target_craters = found
            req_tags = False if require_tags is None else bool(require_tags)
        elif isinstance(crater, Crater):
            target_craters = crater
            req_tags = False if require_tags is None else bool(require_tags)
        elif isinstance(crater, Sequence):
            target_craters = list(crater)
            req_tags = False if require_tags is None else bool(require_tags)
        else:
            raise TypeError(
                f"crater must be None, a Crater, an integer crater_id, or a sequence of Craters; got {type(crater).__name__}."
            )

        return measure_surface_morphometry(
            surface,
            target_craters,
            fast=fast,
            fit_range=fit_range,
            plane_annulus=plane_annulus,
            n_radial_bins=n_radial_bins,
            warp_to_rim=warp_to_rim,
            tare_ejecta_in_plane=tare_ejecta_in_plane,
            use_tags=use_tags,
            require_tags=req_tags,
            fit_rim=fit_rim,
            fit_vars=fit_vars,
            update_crater=update_crater,
            count_superdomain=self.count_superdomain,
            morphology=self.morphology,
        )
