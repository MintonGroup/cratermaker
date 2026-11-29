from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import scipy.ndimage
import xarray as xr
from numpy.typing import ArrayLike, NDArray

from cratermaker.bindings import basicmoon_bindings, realmoon_bindings
from cratermaker.components.crater import Crater
from cratermaker.components.morphology import Morphology, MorphologyCraterVariable
from cratermaker.components.morphology.basicmoon import (
    BasicMoonCrater,
    BasicMoonCraterFixed,
    BasicMoonMorphology,
    peak_ring_layout,
)

# The H-field model of fresh lunar craters (Lunar_Morphometry_Revisited, data/hfield/model.nc), distributed with the package
# in compact form (the modes packed as 16-bit integers, accurate to ~2e-5). Another model file can be given with the
# hfield_model_file argument.
_HFIELD_MODEL_FILE = Path(__file__).resolve().parent / "hfield_model.nc"

# The polar grid of the model: 720 bearings and warped radii rho = r / R_rim from 0 to 2 in steps of 0.005
_N_THETA = 720
_RHO_MAX = 2.0
_DRHO = 0.005
_KMAX = _N_THETA // 2 - 1
_KMAX_RIM = 8  # the rim outline has azimuthal wavenumbers k <= 8
_N_SCARP = 72  # bearings of the variation of the ring scarp of multiring basins (see RealMoonMorphology.scarp_outline_data)
# Morphology types without a node of their own use those of complex craters. Multiring basins do too: the model's only basin
# (Orientale) is heavily degraded (freshness class D), and its field (about three times rougher in units of its relief than the
# largest complex crater's on the floor, and 30% rougher on the wall and rim) is mostly the cratering and modification it has
# accumulated, which leaves its rim indistinct. Basins therefore take the field of the largest complex crater of the model
# (Langrenus), scaled to their relief, with the profiles of the basin anchors and the ring scarp (basicmoon._BASIN_ANCHORS,
# basicmoon._SCARP).
_TYPE_ALIASES = {"basin": "complex", "peakring": "complex", "ring": "complex", "multiring": "complex"}
# The strength of the lobes of rim outlines varies from crater to crater more than the Gaussian draws of the model give: most
# fresh complex craters are nearly round, a few are strongly lobate. The drawn outline (k <= _KMAX_RIM) is scaled by a lognormal
# factor exp(sigma N - sigma^2), whose mean square is one, with sigma the scatter of the rms rim anomaly of fresh complex craters
# (classes A and B) about its trend with diameter beyond that of the Gaussian draws (Lunar_Morphometry_Revisited,
# rim_lobe_scatter.py).
_RIM_LOBE_SIGMA_LN = 0.32
# The wall of complex craters and basins: stacked rim-like levels (the crest and the terrace scarps below it; realmoon.rs,
# WallLevels; Lunar_Morphometry_Revisited, notes section 19 and scallop_levels.py). The walls of fresh complex craters are made
# of many overlapping scarp arcs at different radii; a single rim outline with lobes, or the H-field's broad structure, moves
# the whole wall smoothly into large lobes, while the real rims are nearly round with small irregular lobes. Each level is a
# continuous, nearly round closed curve with lobes of its own (ln radius a random function of bearing with rms _WALL_WOBBLE and a
# spectrum falling as k^-_WALL_WOBBLE_SLOPE up to _WALL_WOBBLE_KMAX), a scarp whose strength varies along it (a random function
# of rms _WALL_STRENGTH_SD about _WALL_STRENGTH_MEAN up to _WALL_STRENGTH_KMAX, clipped to 0-1) and an elevation offset that
# varies along it as turbulence (octaves of |band-limited noise| from _WALL_OFFSET_K0, rms _WALL_OFFSET_SD of the mean drop
# between levels). The levels go from the crest (1) down to the floor edge (for a multiring basin, to the outer edge of its
# ring scarp), spaced by a lognormal amount (median _WALL_SPACING of the rim radius, ln scatter _WALL_SPACING_SIGMA). They wobble
# into each other, and where they collide their scarps merge, which makes them read as overlapping arcs. A turbulence field of
# rms _WALL_TURBULENCE of the mean drop between levels, with largest wavelength _WALL_TURBULENCE_WAVELENGTH, is added over the
# wall. The per-crater lobe strength scatter (_RIM_LOBE_SIGMA_LN) scales the lobes of all levels. All of these scale with the
# crater, basins included. The H-field gives these craters only its texture, above wavenumber _WALL_FIELD_KMIN, and the levels
# hold the wall's structure below it: their radius and offset are low-passed to k <= _WALL_FIELD_KMIN (the wobble's spectrum ends
# there; the offset's turbulence has _WALL_TURBULENCE_OCTAVES octaves, to k = 32; the strength ends at k = 18). With the levels'
# irregularities extending to k = 60-128 and the wall turbulence at 0.15 of the drop (6 octaves), the short-wavelength texture
# (0.02-0.2 rim radii) of the walls and rims of realmoon complex craters was 2-4 times that of fresh complex craters, in radial
# streaks and serrated scarps; now it is 1.3-1.7 times at 0.035-0.2 R (2.4 times at 0.02-0.035 R, about the face spacing in those
# tests, from the scarps on the mesh; Lunar_Morphometry_Revisited, complex_texture.py). The parameters
# were chosen by comparing renders with Langrenus and Copernicus, and the lobes calibrated so
# that the rim outlines of synthetic craters, traced as the rims of the model are (with the fit extended to k <= 24), have
# close to the rms of those of the fresh complex craters in each band of k (an amplitude of 0.040 matches it within 4-10%; it
# was reduced to 0.035 by eye, about 3-15% below; Lunar_Morphometry_Revisited, rim_shape_spectrum.py).
_WALL_TYPES = ("complex", "multiring")
_WALL_SPACING = 0.08
_WALL_SPACING_SIGMA = 0.3
_WALL_WOBBLE = 0.035
_WALL_WOBBLE_SLOPE = 1.2
_WALL_WOBBLE_KMAX = 30
_WALL_STRENGTH_MEAN = 0.65
_WALL_STRENGTH_SD = 0.45
_WALL_STRENGTH_KMAX = 18
_WALL_OFFSET_SD = 0.6
_WALL_OFFSET_K0 = 2
_WALL_TURBULENCE_OCTAVES = 4
_WALL_TURBULENCE_PERSISTENCE = 0.5
_WALL_TURBULENCE = 0.05
_WALL_TURBULENCE_WAVELENGTH = 0.25
_WALL_FIELD_KMIN = 30
# The floor of a complex crater or basin, inside its lowest wall level, holds the whole field (its broad structure too: the
# hummocks and undulations of the floor, which the wall levels do not supply), fading to the texture alone over _FLOOR_FIELD_FADE
# (rim radii) inside the lowest level. The floor's texture is made isotropic as that of a crater without wall levels (from
# _TEXTURE_KMIN), with a shallower spectrum than the walls' (2-D spectrum ~ kappa^-(_FLOOR_SPECTRAL_SLOPE + 1)). With the
# texture alone, the floors (0.3-0.55 R) of realmoon complex craters had 0.3-0.55 times the texture of the floors of fresh
# complex craters in bands of wavelength 0.02-0.5 R; with the whole field, 0.4-0.8 times, falling towards short wavelengths
# (with the slope of the walls, 3); with slopes of 2.5 and 2, 0.57-0.8 and 0.78-0.96 times (Lunar_Morphometry_Revisited,
# complex_texture.py).
_FLOOR_FIELD_FADE = 0.1
_FLOOR_SPECTRAL_SLOPE = 2.0
# Crater floors are flat zones with islands of fine roughness (hummocks, blocks; on the floors of complex craters, clusters of
# blocks poking up out of a flat sheet of impact melt). The field holds too little of it on the floors of simple craters
# (inside 0.1 R the model replaces the craters' field by its continuation from the wall): their fine texture (wavelengths below
# 0.1 R) was 0.23 times that of the floors of fresh simple craters. So the floor of every crater is given islands
# (`_floor_roughness`): where a smooth isotropic noise (wavelengths up to _FLOOR_ISLAND_WAVELENGTH rim radii, standardized over
# the floor) exceeds _FLOOR_ISLAND_THRESHOLD standard deviations, rising to full strength over a further _FLOOR_ISLAND_EDGE
# (by type: islands covering most of the floor of a simple crater, which is evenly speckled; large, sharp-edged clusters on
# the floor of a complex crater). The floor is flat (it keeps only the broad structure of the field, k < _TEXTURE_KMIN), and
# the islands stand up from it: the magnitude of fine isotropic noise (wavelengths below _FLOOR_NOISE_WAVELENGTH rim radii,
# 2-D spectrum ~ kappa^-(_FLOOR_NOISE_SLOPE + 1)), never below the floor, with rms _FLOOR_NOISE over the floor (units of the
# relief, by type; basins take the complex values); both fade out over the outer _FLOOR_NOISE_FADE of the floor.
# These were fitted to the floors of fresh craters of each type (19 simple, 11 transitional and 24 complex): the medians of the
# rms in bands of wavelength 0.02-0.2 R and of the fine texture are within 0.7-1.1 times the data's for each type (complex
# craters of 20-35 and 60-140 km, 0.97 and 0.94 times; those of 35-60 km, whose floors are rougher than the trend, 0.57 times);
# the islands are as intermittent as the data's (1.0-1.1 times; transitional floors 1.5 times, from the field), and as they
# only stand up from the floor, the kurtosis is higher (1.7-2.6 times) (Lunar_Morphometry_Revisited, floor_texture.py).
_FLOOR_NOISE = {"simple": 0.0029, "transitional": 0.0015, "complex": 0.0086}
# The fine roughness of the floors of complex craters grows with their size (as D^0.62, from 0.0022 of the relief at 22 km to
# 0.006 at 100-140 km): the rms of their noise is _FLOOR_NOISE times (D / _FLOOR_NOISE_REFERENCE_DIAMETER)^_FLOOR_NOISE_SIZE_SLOPE,
# held at its value at _FLOOR_NOISE_MAX_DIAMETER (about the largest crater it was fitted to, Langrenus; there it is 0.031 of
# the relief, and extrapolated it would reach 0.081 at 300 km). It varies from crater to crater with a lognormal scatter of
# _FLOOR_NOISE_SCATTER (that of the fresh craters' floors about the trend, 0.29 for simple and 0.37 for complex craters).
_FLOOR_NOISE_SIZE_SLOPE = {"simple": 0.0, "transitional": 0.0, "complex": 1.25}
_FLOOR_NOISE_REFERENCE_DIAMETER = 50e3
_FLOOR_NOISE_MAX_DIAMETER = 140e3
_FLOOR_NOISE_SCATTER = 0.3
_FLOOR_NOISE_WAVELENGTH = 0.3
_FLOOR_ISLAND_WAVELENGTH = {"simple": 0.25, "transitional": 0.25, "complex": 0.5}
_FLOOR_ISLAND_THRESHOLD = {"simple": -1.0, "transitional": 0.0, "complex": 0.5}
_FLOOR_ISLAND_EDGE = {"simple": 2.0, "transitional": 1.0, "complex": 0.3}
_FLOOR_NOISE_SLOPE = 3.0
_FLOOR_NOISE_FADE = 0.3
_NO_WALL = (np.zeros(0), np.zeros((3, 0, 0)), np.zeros(0))
# The size of a field (wavenumbers x radii) below which its modes are gathered for every wavenumber at once (see _draw_hfield)
_GATHER_ALL_LIMIT = 5000

# The texture of the field (its azimuthal wavenumbers k >= _TEXTURE_KMIN) is modulated by a turbulence envelope (see
# `_texture_envelope`). The field drawn from the model is a Gaussian random field, and its texture is evenly spread and
# radially coherent (it shows as regular radial spikes on the wall, rim and near the rim), whereas the texture of fresh lunar
# craters is patchy and heavy-tailed (isolated blocks, slumps and gullies on a quieter background). The envelope's strength
# sigma(rho) (the standard deviation of its logarithm) is interpolated in rho between the nodes of _TEXTURE_ENVELOPE, tuned so
# that the texture of the drawn fields matches that of the 141 craters of the model in each zone (floor, wall, rim, near
# ejecta) in intermittency (the variation of its strength between azimuthal sectors), excess kurtosis and radial coherence
# (Lunar_Morphometry_Revisited, hfield_texture_stats.py). The turbulence has _TEXTURE_ENVELOPE_OCTAVES octaves from
# _TEXTURE_ENVELOPE_K0 cycles around the crater.
# The texture is made isotropic in the plane (see `_isotropic_texture`): drawn by the model, it is a Fourier series in bearing
# whose components keep the same wavenumber at every radius and are coherent along the radius, so that its features narrow
# towards the center and line up as radial spokes. It is replaced by a Gaussian random field in the plane of the crater with a
# power-law spectrum, rescaled at each rho to the rms of the drawn texture there. The azimuthal spectra of the texture of fresh
# craters are near power laws of the same slope in physical wavenumber on the floor, wall and rim (-3.5, -2.8 and -3.1 in the
# median, 1-D), as an isotropic field's are: the field's 2-D spectrum falls as kappa^-(_TEXTURE_SPECTRAL_SLOPE + 1), from
# the wavelength of wavenumber _TEXTURE_KMIN at the rim (Lunar_Morphometry_Revisited, hfield_texture_stats.py).
_TEXTURE_SPECTRAL_SLOPE = 3.0
_TEXTURE_KMIN = 8
# The texture of the proximal ejecta is calibrated on the fresh craters formed on smooth terrain (the maria): on the rough
# highlands the older terrain beneath the ejecta dominates its long wavelengths, and the H-field model, fitted mostly to
# highland craters, keeps only what Cratermaker's ejecta burial removes from the terrain beneath (it leaves the long
# wavelengths to that terrain). Its long-wavelength texture of the ejecta was so too weak, by up to 15 times at 1.6-2 R, and
# within 1.3 R it held the highland terrain's roughness. The ejecta's own texture (hummocks, ridges) is the same on any terrain,
# so beyond the rim the field blends (over _EJECTA_BLEND in rho, cosine) into an isotropic texture with a 2-D spectrum
# ~ kappa^-(_EJECTA_SPECTRAL_SLOPE + 1), shallower than the wall texture's (it fits the mare craters' ejecta texture in bands of
# wavelength 0.02-2 rim radii to within a factor 1.6), up to wavelengths of _EJECTA_TEXTURE_MAX_WAVELENGTH rim radii, with the rms of
# _EJECTA_TEXTURE (units of the relief), fitted by type to the medians of the mare craters' ejecta texture in those bands (20
# simple, 2 transitional and 4 complex craters on the maria or on terrain as smooth) at the centers of 1.05-1.3, 1.3-1.6 and
# 1.6-2.0 R (basins take the complex values). It is tapered to zero over _EJECTA_TEXTURE_TAPER, as the field ends at rho = 2
# (Lunar_Morphometry_Revisited, ejecta_texture_mare.py).
_EJECTA_BLEND = (1.0, 1.3)
_EJECTA_SPECTRAL_SLOPE = 2.5
_EJECTA_TEXTURE_MAX_WAVELENGTH = 2.0
_EJECTA_TEXTURE_TAPER = (1.9, 2.0)
_EJECTA_TEXTURE = {
    "simple": ((1.175, 1.45, 1.8), (0.0100, 0.0101, 0.0100)),
    "transitional": ((1.175, 1.45, 1.8), (0.0210, 0.0180, 0.0177)),
    "complex": ((1.175, 1.45, 1.8), (0.0378, 0.0323, 0.0287)),
}
_TEXTURE_ENVELOPE = ((0.0, 0.5, 0.55, 0.9, 1.1, 1.5, 2.0), (0.36, 0.36, 0.30, 0.30, 0.27, 0.50, 0.50))
_TEXTURE_ENVELOPE_K0 = 3.0
_TEXTURE_ENVELOPE_OCTAVES = 3

# Central peaks (built on the surface by the central peak model of the Rust crate, see central_peak.rs). The height of the
# peak above the floor, as a fraction of the crater's relief (rim height + floor depth), follows the peaks of the fresh
# craters of 36-139 km measured at the native SLDEM2015 spacing: 0.259 (D / 60 km)^0.89 with lognormal scatter 0.44. Above
# the fitted range it is held at its value at 139 km (it would otherwise exceed the relief by 300 km); below it, it is
# extrapolated, giving the smaller peaks of transitional craters. The envelope of a central peak is a Gaussian of standard
# deviation _PEAK_WIDTH of the rim radius. Central peaks open into peak rings as craters grow from 200 to 300 km (see
# basicmoon.peak_ring_layout), whose envelope is a Gaussian ring of standard deviation _PEAK_RING_WIDTH of the rim radius. The
# widths are calibrated with the rest of the peak model (central_peak.rs, PeakModel) against the central peaks of fresh craters
# and the peak rings of Schrodinger and Orientale (Lunar_Morphometry_Revisited, peak_model_calibrate.py). Multiring basins have a
# peak ring (their innermost ring) with the height of the largest complex craters; the peak ring of Orientale is degraded, so its
# height is a lower bound.
_PEAKED = ("transitional", "complex", "multiring")
_PEAK_HEIGHT_RELIEF = 0.259
_PEAK_HEIGHT_D_REF = 60e3
_PEAK_HEIGHT_EXPONENT = 0.89
_PEAK_HEIGHT_SIGMA_LN = 0.44
_PEAK_HEIGHT_D_MAX = 139e3
_PEAK_WIDTH = 0.108
# The offset of a peak's center from the crater center: a two-dimensional Gaussian of standard deviation _PEAK_OFFSET_SIGMA
# envelope widths in each direction (that of the peak model's calibration, central_peak.rs, PeakModel::offset_sigma), unrelated
# to the impact direction. It is drawn when the crater is made, unless given (peak_center_distance and peak_center_bearing).
_PEAK_OFFSET_SIGMA = 0.65
# The elongation of a central peak (the ratio of its long to its short axis): its logarithm is _PEAK_ELONGATION_SIGMA times a
# half-normal deviate truncated at _PEAK_MAX_ELONGATION (those of the peak model, central_peak.rs, PeakModel::elongation_sigma
# and max_elongation, fitted to the axis ratios of the isolated central peaks of fresh lunar craters; beyond the truncation the
# model's peaks become long ridges, more elongated than any observed), along a uniformly random bearing; peak rings stay
# circular. Both are drawn when the crater is made, unless given.
_PEAK_ELONGATION_SIGMA = 0.55
_PEAK_MAX_ELONGATION = 3.0
_PEAK_RING_WIDTH = 0.134


def _peak_height(diameter: float, relief: float, rng: np.random.Generator | None) -> float:
    """
    Draw the height of a central peak.

    Parameters
    ----------
    diameter : float
        The diameter of the crater (m).
    relief : float
        The relief of the crater (rim height + floor depth, m).
    rng : numpy.random.Generator or None
        The random number generator. If None, the nominal height is returned.

    Returns
    -------
    float
        The height of the peak above the floor (m).
    """
    d = min(diameter, _PEAK_HEIGHT_D_MAX)
    height = _PEAK_HEIGHT_RELIEF * (d / _PEAK_HEIGHT_D_REF) ** _PEAK_HEIGHT_EXPONENT * relief
    if rng is not None:
        height *= float(np.exp(_PEAK_HEIGHT_SIGMA_LN * rng.standard_normal()))
    return max(height, 0.0)


def _crater_rng(crater: Crater, stream: int, fallback: np.random.Generator) -> np.random.Generator:
    """
    The generator of one of the random draws of a crater's shape, seeded by its `hfield_seed` (and the stream: 0 for the rim
    outline, field and wall levels, 1 for the variation of the ring scarp), or the fallback generator if the crater has no seed.
    """
    seed = getattr(crater, "hfield_seed", None)
    return fallback if seed is None else np.random.default_rng([int(seed), stream])


def _copy_hfield(source: Crater | None, target: Crater) -> None:
    """
    Give the target the field of the source crater, if it has one and the target is the same crater.

    A copy with a different size or type is a different crater, which draws its own field.
    """
    if source is None or source.radius != target.radius or source.morphology_type != target.morphology_type:
        return
    for name in ("_hfield", "_wall", "_scarp_outline"):
        data = getattr(getattr(source, "_var", None), name, None)
        if data is not None:
            object.__setattr__(target._var, name, data)


@Crater.register("realmooncrater")
class RealMoonCrater(BasicMoonCrater):
    """
    A crater of the realistic lunar morphology.

    It is a basic lunar crater plus a rim outline and a field of variation around it (the H-field), and for complex craters and
    basins the stacked levels of its wall. The rim outline and field are drawn from the morphology's random number generator on first access (see
    `RealMoonMorphology.hfield_data`) and kept with the crater, including when it is copied without changing its size or type.
    """

    def __init__(
        self, crater: Crater | None = None, fixed_cls=BasicMoonCraterFixed, variable_cls=MorphologyCraterVariable, **kwargs
    ):
        super().__init__(crater=crater, fixed_cls=fixed_cls, variable_cls=variable_cls, **kwargs)
        _copy_hfield(crater, self)

    @classmethod
    def maker(cls, crater: Crater | None = None, morphology: Morphology | None = None, **kwargs: Any) -> RealMoonCrater:
        """
        Create a crater (see `BasicMoonCrater.maker`). A copy of a crater that keeps its size and type keeps its field.

        Unlike the analytic peak of basicmoon (complex craters and multiring basins only), a new realmoon crater also gets a
        central peak when it is transitional. This is intended.

        Parameters
        ----------
        crater : Crater, optional
            The crater to copy, if any.
        morphology : Morphology, optional
            The morphology of the crater.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        RealMoonCrater
        """
        if isinstance(crater, RealMoonCrater):
            # A copy of a realmoon crater keeps its peak, its seeds and its field
            new = super().maker(crater=crater, morphology=morphology, **kwargs)
            _copy_hfield(crater, new)
            return new
        # A new crater: the basic crater first, then, in one more step, its central peak from the central peak model and the
        # random parameters of its shape and peak that are not given. The ejecta is balanced (volume conservation) only in that
        # last step, against the final crater.
        conserve_volume = kwargs.pop("conserve_volume", True)
        new = super().maker(crater=crater, morphology=morphology, conserve_volume=False, **kwargs)
        rng = getattr(morphology if morphology is not None else new.morphology, "rng", None)
        extra = {}
        peak_height, peak_width = new.peak_height, new.peak_width
        if kwargs.get("peak_height") is None:
            peaked = new.morphology_type in _PEAKED
            relief = new.rim_height - new.floor_elevation
            # The radius of the peak ring is that of the basic crater (see basicmoon.peak_ring_layout); the envelope widens from
            # that of a central peak to that of a peak ring as the peak opens
            ring_fraction, _ = peak_ring_layout(new.diameter)
            peak_height = _peak_height(new.diameter, relief, rng) if peaked else 0.0
            peak_width = ((1.0 - ring_fraction) * _PEAK_WIDTH + ring_fraction * _PEAK_RING_WIDTH) * new.radius if peaked else 0.0
            extra.update(peak_height=peak_height, peak_width=peak_width, peak_ring_radius=new.peak_ring_radius if peaked else 0.0)
        # The seed of the rim outline, field, wall levels and ring scarp variation, and for a crater with a peak, the offset of the
        # peak's center, its elongation and the bearing of its long axis, and the seed of its noise
        if rng is not None:
            if kwargs.get("hfield_seed") is None:
                extra["hfield_seed"] = int(rng.integers(2**63))
            if peak_height > 0.0:
                if kwargs.get("peak_center_distance") is None or kwargs.get("peak_center_bearing") is None:
                    dx, dy = _PEAK_OFFSET_SIGMA * peak_width * rng.standard_normal(2)
                    if kwargs.get("peak_center_distance") is None:
                        extra["peak_center_distance"] = float(np.hypot(dx, dy))
                    if kwargs.get("peak_center_bearing") is None:
                        extra["peak_center_bearing"] = float(np.degrees(np.arctan2(dx, dy)) % 360.0)
                if kwargs.get("peak_elongation") is None:
                    log_ratio = _PEAK_ELONGATION_SIGMA * abs(rng.standard_normal())
                    while log_ratio > np.log(_PEAK_MAX_ELONGATION):
                        log_ratio = _PEAK_ELONGATION_SIGMA * abs(rng.standard_normal())
                    extra["peak_elongation"] = float(np.exp(log_ratio))
                if kwargs.get("peak_elongation_bearing") is None:
                    extra["peak_elongation_bearing"] = float(rng.uniform(0.0, 180.0))
                if kwargs.get("peak_seed") is None:
                    extra["peak_seed"] = int(rng.integers(2**63))
        if extra or conserve_volume:
            new = super().maker(crater=new, morphology=morphology, conserve_volume=conserve_volume, **extra)
        _copy_hfield(crater, new)
        return new

    @property
    def hfield(self) -> tuple[NDArray[np.float64], NDArray[np.float64], float]:
        """The rim outline R_rim(theta) / R, the field of variation (m, n_theta x n_rho) and its largest warped radius."""
        data = getattr(self._var, "_hfield", None)
        if data is None:
            data = self.morphology.hfield_data(self)
            object.__setattr__(self._var, "_hfield", data)
        return data

    @property
    def wall(self) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
        """
        The stacked levels of the wall of a complex crater or basin.

        Drawn with the field (see `RealMoonMorphology.hfield_data`): their nominal radii, their radius, scarp strength and
        elevation offset (3 x n_levels x n_theta), and the wall turbulence (standard deviation in m, wavelength in rim radii,
        seed); all empty for other craters.
        """
        _ = self.hfield
        return getattr(self._var, "_wall", _NO_WALL)

    @property
    def scarp_outline(self) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """
        The variation of the ring scarp around a multiring basin.

        Its radius and height at _N_SCARP bearings, as factors of `scarp_radius` and `scarp_height` (empty for a crater without a
        scarp; see `RealMoonMorphology.scarp_outline_data`).
        """
        data = getattr(self._var, "_scarp_outline", None)
        if data is None:
            data = self.morphology.scarp_outline_data(self)
            object.__setattr__(self._var, "_scarp_outline", data)
        return data


@Morphology.register("realmoon")
class RealMoonMorphology(BasicMoonMorphology):
    """
    The realistic lunar crater morphology.

    A crater is the basic lunar crater (its profile and its size relations, with the ejecta and the degradation of the terrain
    under it), warped by an irregular rim outline, plus a random field of variation (terraces, slumps, the texture of the
    floor and walls, and the texture of the ejecta). The outline and field are drawn from the H-field model of fresh lunar
    craters: for each morphology type and size, the covariance between warped radii of the azimuthal Fourier components of
    the variation, decomposed into radial modes (empirical orthogonal functions). Central peaks and peak rings are not part of
    the field: transitional and complex craters get a central peak, and multiring basins a peak ring, built on the surface as a patchy population of columns
    (where noise exceeds a threshold, raised to a Gaussian envelope of standard deviation `peak_width`, offset to radius
    `peak_ring_radius` for a peak ring), with flanks at the critical slope, to the height `peak_height`. The model is described in the
    morphometry of fresh lunar craters by Minton et al. (2026, in prep.).

    Parameters
    ----------
    hfield_model_file : str or Path, optional
        The H-field model file. Default: the model packaged with cratermaker (hfield_model.nc).
    hfield_pix : float, optional
        The resolution (m) the field is drawn to. Default: the size of the smallest face the field of each crater is applied to
        (in its ejecta region), or of the face at its center if it has no region.
    **kwargs : Any
        Arguments of `BasicMoonMorphology`.
    """

    # The peak is built by the central peak model, which takes its volume from the crater floor (see `central_peak`), not by
    # the basic profile's Gaussian peak
    peak_in_profile = False

    def __init__(self, hfield_model_file: str | Path | None = None, hfield_pix: float | None = None, **kwargs: Any):
        if hfield_model_file is None:
            hfield_model_file = _HFIELD_MODEL_FILE
        hfield_model_file = Path(hfield_model_file)
        if not hfield_model_file.exists():
            raise FileNotFoundError(
                f"H-field model file {hfield_model_file} not found"
            )
        with xr.open_dataset(hfield_model_file) as ds:
            object.__setattr__(
                self,
                "_hfield_model",
                {
                    "type": ds["morphology_type"].values.astype(str),
                    "diameter": ds["diameter_km"].values.astype(np.float64) * 1e3,
                    "k_node": ds["k_node"].values.astype(np.int64),
                    "eigenvalue": ds["eigenvalue"].values.astype(np.float64),
                    "eigenvector": ds["eigenvector"].values.astype(np.float32),
                    "variance": ds["variance"].values.astype(np.float64),
                },
            )
        object.__setattr__(self, "_hfield_model_file", hfield_model_file)
        object.__setattr__(self, "_hfield_pix", hfield_pix)
        super().__init__(**kwargs)

    @property
    def _CraterType(self) -> type[RealMoonCrater]:
        """The class definition of the associated Crater type."""
        return RealMoonCrater

    @property
    def hfield_model_file(self) -> Path:
        """The H-field model file."""
        return self._hfield_model_file

    def _nodes(self, morphology_type: str, diameter: float) -> list[tuple[int, float]]:
        """The model nodes of the type that bracket the diameter, with their weights (linear in ln D)."""
        m = self._hfield_model
        mtype = _TYPE_ALIASES.get(morphology_type, morphology_type)
        nodes = np.where(m["type"] == mtype)[0]
        if len(nodes) == 0:
            nodes = np.where(m["type"] == "complex")[0]
        D = m["diameter"][nodes]
        o = np.argsort(D)
        nodes, D = nodes[o], D[o]
        x = np.log(diameter)
        if len(nodes) == 1 or x <= np.log(D[0]):
            return [(int(nodes[0]), 1.0)]
        if x >= np.log(D[-1]):
            return [(int(nodes[-1]), 1.0)]
        j = int(np.searchsorted(np.log(D), x)) - 1
        a = (x - np.log(D[j])) / (np.log(D[j + 1]) - np.log(D[j]))
        return [(int(nodes[j]), 1.0 - a), (int(nodes[j + 1]), a)]

    def hfield_data(self, crater: RealMoonCrater) -> tuple[NDArray[np.float64], NDArray[np.float64], float]:
        """
        Draw the rim outline and field of variation of a crater.

        The Fourier coefficients of [ln R_rim, D(rho)] at each azimuthal wavenumber k are drawn from the radial modes of the
        model nodes of the crater's type that bracket its diameter (the modes of the nearest wavenumber node, rescaled to the
        variance of the node at k; the draws of the two nodes are combined with weights sqrt(1 - a) and sqrt(a), so that the
        covariance is interpolated linearly in ln D). Only the wavenumbers and radii the surface resolves are drawn: k up to
        pi rho_max R / pix and steps in rho of at least pix / (2 R), with pix `hfield_pix` or the size of the smallest face the
        field is applied to (that of the crater's ejecta region, or of the face at its center if it has no region).
        The field is in units of the crater's relief (rim height + floor depth), converted to meters. The radial grid always
        ends at rho_max = 2, the extent of the model. For complex craters and basins (_WALL_TYPES), the field keeps only its
        texture (k > _WALL_FIELD_KMIN), the stacked wall levels are drawn too (see `_draw_wall` and `RealMoonCrater.wall`), and
        the rim outline is the smooth part (k <= _KMAX_RIM) of their outermost level. The texture of the field (k >= _TEXTURE_KMIN) is then modulated by a turbulence
        envelope, so that it is patchy as the texture of fresh craters is rather than evenly spread (see _TEXTURE_ENVELOPE),
        after being made isotropic in the plane (see _TEXTURE_SPECTRAL_SLOPE); beyond the rim it blends into the texture of the
        proximal ejecta, calibrated on craters formed on smooth terrain (see _EJECTA_TEXTURE).

        Parameters
        ----------
        crater : RealMoonCrater
            The crater.

        Returns
        -------
        rim : NDArray[np.float64]
            R_rim(theta) / R at the bearings of the field.
        field : NDArray[np.float64]
            The field (m), n_theta x n_rho, on bearings (i + 1/2) 360 / n_theta degrees and warped radii from 0 to rho_max.
        rho_max : float
            The largest warped radius of the field.
        """
        R = crater.radius
        pix = self._hfield_pix
        if pix is None:
            # The finest faces the field is applied to (those of the crater's ejecta region, which extends to the edge of the
            # field), so that a crater centered on coarse faces is still drawn to the resolution of the fine faces it overlaps
            try:
                region = crater.ejecta_region
                if region is not None and region.n_face > 0:
                    pix = float(np.sqrt(np.min(region.face_area)))
                else:
                    pix = float(np.sqrt(self.surface.face_area[crater.face_index]))
            except Exception:  # noqa: BLE001
                pix = 0.0
        kmax = _KMAX if pix <= 0 else int(min(_KMAX, max(_KMAX_RIM, np.ceil(np.pi * _RHO_MAX * R / pix))))
        n_theta = int(min(_N_THETA, max(16, 2 * (kmax + 1))))
        kmax = min(kmax, n_theta // 2 - 1)
        # The radial grid is thinned by a divisor of its number of intervals, so that it always ends at _RHO_MAX
        n_intervals = int(round(_RHO_MAX / _DRHO))
        wanted = 1 if pix <= 0 else max(1, int(np.floor(pix / (2 * R) / _DRHO)))
        step = max(d for d in range(1, n_intervals + 1) if n_intervals % d == 0 and d <= wanted)
        rows = np.arange(0, n_intervals + 1, step)
        rho_max = _RHO_MAX
        elements = np.concatenate(([0], 1 + rows))

        rng = _crater_rng(crater, 0, self.rng)
        rim, X = self._draw_hfield(rng, crater.morphology_type, crater.diameter, kmax, n_theta, elements)
        relief = max(crater.rim_height - crater.floor_elevation, 0.0)
        wall = _NO_WALL
        rho = rows * _DRHO
        floor = np.zeros(len(rho))
        if crater.morphology_type in _WALL_TYPES:
            # Only the texture of the field on the wall and beyond; the wall levels replace its broad structure and the rim
            # outline. The floor keeps the whole field (see _FLOOR_FIELD_FADE)
            full = X[:, 1:].copy()
            F = np.fft.rfft(X[:, 1:], axis=0)
            F[: _WALL_FIELD_KMIN + 1] = 0.0
            X = np.column_stack([X[:, :1], np.fft.irfft(F, n=n_theta, axis=0)])
            drawn = self._draw_wall(rng, crater, n_theta)
            lowest = drawn[0][-1] if drawn is not None else crater.floor_radius / crater.radius
            t = np.clip((lowest - rho) / _FLOOR_FIELD_FADE, 0.0, 1.0)
            floor = 0.5 * (1.0 - np.cos(np.pi * t))
            X[:, 1:] = floor[None, :] * full + (1.0 - floor)[None, :] * X[:, 1:]
            if drawn is not None:
                wall = drawn
                # The rim outline is the smooth part (k <= _KMAX_RIM, as the outlines of the model) of the crest, the outermost
                # level at each bearing; the crest's finer irregularities stay on the wall and fade outside it (see OUTLINE_FADE
                # in realmoon.rs), so that the warp of the profile by the outline does not carry them across the ejecta
                Fc = np.fft.rfft(np.log(wall[1][0].max(axis=0)))
                Fc[_KMAX_RIM + 1 :] = 0.0
                rim = np.ascontiguousarray(np.exp(np.fft.irfft(Fc, n=n_theta)), dtype=np.float64)
        object.__setattr__(crater._var, "_wall", wall)
        # The texture of the field is made isotropic in the plane (see _TEXTURE_SPECTRAL_SLOPE) and patchy, by a turbulence
        # envelope (see _TEXTURE_ENVELOPE)
        kmin = _WALL_FIELD_KMIN + 1 if crater.morphology_type in _WALL_TYPES else _TEXTURE_KMIN
        texture = self._isotropic_texture(rng, X[:, 1:], rho, kmin)
        if floor.any():
            # The floor's texture as that of a crater without wall levels
            floor_texture = self._isotropic_texture(rng, X[:, 1:], rho, _TEXTURE_KMIN, _FLOOR_SPECTRAL_SLOPE)
            texture = floor[None, :] * floor_texture + (1.0 - floor)[None, :] * texture
            kmin = _TEXTURE_KMIN
        X[:, 1:] = texture
        # Beyond the rim the field blends into the texture of the proximal ejecta (see _EJECTA_TEXTURE)
        t = np.clip((rho - _EJECTA_BLEND[0]) / (_EJECTA_BLEND[1] - _EJECTA_BLEND[0]), 0.0, 1.0)
        w = 0.5 * (1.0 - np.cos(np.pi * t))
        ejecta = self._ejecta_texture(rng, n_theta, rho, crater.morphology_type)
        X[:, 1:] = (1.0 - w)[None, :] * X[:, 1:] + w[None, :] * ejecta
        X[:, 1:] = self._texture_envelope(rng, X[:, 1:], rho, kmin)
        # The fine roughness of the floor, in islands (see _FLOOR_NOISE); the floor of a crater with wall levels ends at its
        # lowest level
        floor_rho = lowest if crater.morphology_type in _WALL_TYPES else crater.floor_radius / crater.radius
        noise_type = crater.morphology_type if crater.morphology_type in _FLOOR_NOISE else "complex"
        size = min(crater.diameter, _FLOOR_NOISE_MAX_DIAMETER) / _FLOOR_NOISE_REFERENCE_DIAMETER
        amplitude = _FLOOR_NOISE[noise_type] * size ** _FLOOR_NOISE_SIZE_SLOPE[noise_type]
        amplitude *= float(np.exp(_FLOOR_NOISE_SCATTER * rng.standard_normal()))
        X[:, 1:] = self._floor_roughness(rng, X[:, 1:], rho, floor_rho, amplitude, noise_type)
        field = np.ascontiguousarray(X[:, 1:] * relief, dtype=np.float64)
        return rim, field, float(rho_max)

    @staticmethod
    def _periodic_noise(rng: np.random.Generator, n: int, rms: float, kmax: float, slope: float = 0.0) -> NDArray[np.float64]:
        """A random periodic function at n bearings with power ~ k^-slope for 1 <= k <= kmax, with the given rms."""
        k = np.arange(n // 2 + 1)
        amp = np.where((k >= 1) & (k <= min(kmax, n // 2 - 1)), np.maximum(k, 1) ** (-slope / 2), 0.0)
        F = amp * (rng.standard_normal(len(k)) + 1j * rng.standard_normal(len(k)))
        values = np.fft.irfft(F, n=n)
        sd = values.std()
        return values * (rms / sd) if sd > 0 else values

    @staticmethod
    def _polar_turbulence(rng: np.random.Generator, n_theta: int, rho: NDArray[np.float64], k0: float, octaves: int) -> NDArray[np.float64]:
        """
        Standardized turbulence on a polar grid (n_theta bearings x the radii rho, evenly spaced, in rim radii).

        Octaves o of |band-limited noise| over the wavenumbers [k0 2^o, k0 2^(o+1)) (in cycles around the crater, the radial
        wavenumber counted at the rim so that features are as long radially as azimuthally there), weighted 0.5^o, with mean 0
        and standard deviation 1. The radial direction is not periodic: the noise is drawn over twice the extent of rho.
        """
        n_rho = len(rho)
        drho = rho[1] - rho[0] if n_rho > 1 else 1.0
        m = 2 * n_rho
        kt = np.fft.fftfreq(n_theta, 1.0 / n_theta)[:, None]
        kr = np.fft.fftfreq(m, drho)[None, :] * 2.0 * np.pi
        kk = np.hypot(kt, kr)
        values = np.zeros((n_theta, n_rho))
        for o in range(octaves):
            band = (kk >= k0 * 2**o) & (kk < k0 * 2 ** (o + 1))
            if not band.any():
                continue
            draws = rng.standard_normal((2, n_theta, m))
            noise = np.real(np.fft.ifft2(band * (draws[0] + 1j * draws[1])))[:, :n_rho]
            sd = noise.std()
            if sd > 0:
                values += 0.5**o * np.abs(noise / sd)
        sd = values.std()
        return (values - values.mean()) / sd if sd > 0 else values

    @staticmethod
    def _isotropic_texture(
        rng: np.random.Generator,
        X: NDArray[np.float64],
        rho: NDArray[np.float64],
        kmin: int,
        slope: float = _TEXTURE_SPECTRAL_SLOPE,
    ) -> NDArray[np.float64]:
        """
        Replace the texture of a drawn field by an isotropic one with the same rms at each rho (see _TEXTURE_SPECTRAL_SLOPE).

        The texture of the field X (n_theta x len(rho)) is its part at azimuthal wavenumbers k >= kmin. A Gaussian random field
        in the plane of the crater (in rim radii, over the square that holds the field, sampled at the field's azimuthal spacing
        at the rim) with a 2-D spectrum ~ kappa^-(_TEXTURE_SPECTRAL_SLOPE + 1) for kappa >= kmin / (2 pi) cycles per rim
        radius is sampled at the field's grid points, and rescaled at each rho to the rms of the drawn texture there; its
        mean around each circle is removed. The broad structure of the field (k < kmin) is kept.
        """
        n_theta, n_rho = X.shape
        F = np.fft.rfft(X, axis=0)
        broad = F.copy()
        broad[kmin:] = 0.0
        low = np.fft.irfft(broad, n=n_theta, axis=0)
        texture = X - low
        target = texture.std(axis=0)
        sampled = RealMoonMorphology._isotropic_plane(rng, n_theta, rho, kmin / (2.0 * np.pi), slope)
        return low + sampled * target[None, :]

    @staticmethod
    def _plane_field(
        rng: np.random.Generator, n_theta: int, rho: NDArray[np.float64], kappa_min: float, slope: float = _TEXTURE_SPECTRAL_SLOPE
    ) -> NDArray[np.float64]:
        """
        An isotropic Gaussian random field in the plane of the crater, sampled at the field's polar grid points.

        The field (in rim radii, over the square that holds the grid, at the grid's azimuthal spacing at the rim) has a 2-D
        spectrum ~ kappa^-(slope + 1) for kappa >= kappa_min (cycles per rim radius). It is sampled bilinearly at the grid points
        (n_theta bearings x the radii rho), as it is (with its arbitrary scale).
        """
        rho_max = float(rho[-1])
        h = 2.0 * np.pi / n_theta  # the azimuthal spacing at the rim (rim radii)
        n = int(2 ** np.ceil(np.log2(2.0 * rho_max / h + 2)))
        kx = np.fft.fftfreq(n, h)[:, None]
        ky = np.fft.fftfreq(n, h)[None, :]
        kappa = np.hypot(kx, ky)
        amplitude = np.where(kappa >= kappa_min, np.maximum(kappa, kappa_min) ** (-(slope + 1.0) / 2.0), 0.0)
        draws = rng.standard_normal((2, n, n))
        plane = np.real(np.fft.ifft2(amplitude * (draws[0] + 1j * draws[1])))
        # Sample the plane at the grid points (bearing theta clockwise from north: x east, y north), bilinearly
        theta = (np.arange(n_theta) + 0.5) * 2.0 * np.pi / n_theta
        x = rho[None, :] * np.sin(theta)[:, None]
        y = rho[None, :] * np.cos(theta)[:, None]
        centre = (n - 1) / 2.0
        return scipy.ndimage.map_coordinates(plane, [x / h + centre, y / h + centre], order=1, mode="wrap")

    @staticmethod
    def _isotropic_plane(
        rng: np.random.Generator, n_theta: int, rho: NDArray[np.float64], kappa_min: float, slope: float = _TEXTURE_SPECTRAL_SLOPE
    ) -> NDArray[np.float64]:
        """
        The isotropic field of `_plane_field` with its mean around each circle removed and scaled to unit rms on each circle (0
        where it does not vary, at rho = 0).
        """
        sampled = RealMoonMorphology._plane_field(rng, n_theta, rho, kappa_min, slope)
        sampled -= sampled.mean(axis=0, keepdims=True)
        sd = sampled.std(axis=0)
        return sampled / np.where(sd > 0, sd, np.inf)[None, :]

    @staticmethod
    def _floor_roughness(
        rng: np.random.Generator, X: NDArray[np.float64], rho: NDArray[np.float64], floor_rho: float, amplitude: float, kind: str
    ) -> NDArray[np.float64]:
        """
        The field X (n_theta x len(rho), units of the relief) with the floor (rho < floor_rho) made of flat zones and islands of
        fine roughness of rms `amplitude` over the floor (see _FLOOR_NOISE; `kind` is the morphology type whose parameters are
        used).
        """
        n_theta = X.shape[0]
        inside = rho < floor_rho
        if floor_rho <= 0.0 or inside.sum() < 2:
            return X
        r = rho[inside]
        area = np.broadcast_to(np.maximum(r, 0.5 * (rho[1] - rho[0])), (n_theta, len(r)))
        t = np.clip((floor_rho - r) / (_FLOOR_NOISE_FADE * floor_rho), 0.0, 1.0)
        fade = 0.5 * (1.0 - np.cos(np.pi * t))[None, :]
        # The floor is flat: it keeps only the broad structure of the field (k < _TEXTURE_KMIN)
        Y = X.copy()
        F = np.fft.rfft(X[:, inside], axis=0)
        F[_TEXTURE_KMIN:] = 0.0
        low = np.fft.irfft(F, n=n_theta, axis=0)
        Y[:, inside] = low + (X[:, inside] - low) * (1.0 - fade)
        if not amplitude > 0.0:
            return Y
        # The islands
        z = RealMoonMorphology._plane_field(rng, n_theta, r, 1.0 / _FLOOR_ISLAND_WAVELENGTH[kind])
        mean = np.average(z, weights=area)
        sd = np.sqrt(np.average((z - mean) ** 2, weights=area))
        mask = np.clip(((z - mean) / (sd if sd > 0 else 1.0) - _FLOOR_ISLAND_THRESHOLD[kind]) / _FLOOR_ISLAND_EDGE[kind], 0.0, 1.0)
        # Their roughness stands up from the flat floor and never dips below it: the magnitude of the fine noise
        fine = np.abs(RealMoonMorphology._plane_field(rng, n_theta, r, 1.0 / _FLOOR_NOISE_WAVELENGTH, _FLOOR_NOISE_SLOPE))
        noise = fade * mask * fine
        rms = np.sqrt(np.average(noise**2, weights=area))
        if rms > 0:
            Y[:, inside] += amplitude * noise / rms
        return Y

    @staticmethod
    def _ejecta_texture(rng: np.random.Generator, n_theta: int, rho: NDArray[np.float64], morphology_type: str) -> NDArray[np.float64]:
        """
        The texture of the proximal ejecta (in units of the relief), calibrated on craters formed on smooth terrain (see
        _EJECTA_TEXTURE): an isotropic field (`_isotropic_plane`, spectral slope _EJECTA_SPECTRAL_SLOPE, wavelengths up to
        _EJECTA_TEXTURE_MAX_WAVELENGTH rim radii)
        with the rms of _EJECTA_TEXTURE for the crater's type at each rho, tapered to zero over _EJECTA_TEXTURE_TAPER.
        """
        nodes, rms = _EJECTA_TEXTURE.get(morphology_type, _EJECTA_TEXTURE["complex"])
        profile = np.interp(rho, nodes, rms)
        t = np.clip((rho - _EJECTA_TEXTURE_TAPER[0]) / (_EJECTA_TEXTURE_TAPER[1] - _EJECTA_TEXTURE_TAPER[0]), 0.0, 1.0)
        profile = profile * 0.5 * (1.0 + np.cos(np.pi * t))
        plane = RealMoonMorphology._isotropic_plane(rng, n_theta, rho, 1.0 / _EJECTA_TEXTURE_MAX_WAVELENGTH, _EJECTA_SPECTRAL_SLOPE)
        return plane * profile[None, :]

    def _texture_envelope(self, rng: np.random.Generator, X: NDArray[np.float64], rho: NDArray[np.float64], kmin: int) -> NDArray[np.float64]:
        """
        Modulate the texture of a drawn field by a turbulence envelope (see _TEXTURE_ENVELOPE).

        The texture (azimuthal wavenumbers k >= kmin) of the field X (n_theta x len(rho)) is multiplied by exp(sigma(rho) g),
        with g standardized turbulence (`_polar_turbulence`), normalized at each rho to a mean square of 1, so that the
        variance of the field at each rho (and its spectrum, to first order) is kept; its broad structure (k < kmin) is kept
        unchanged.
        """
        n_theta = X.shape[0]
        F = np.fft.rfft(X, axis=0)
        broad = F.copy()
        broad[kmin:] = 0.0
        low = np.fft.irfft(broad, n=n_theta, axis=0)
        texture = X - low
        sigma = np.interp(rho, *_TEXTURE_ENVELOPE)
        g = self._polar_turbulence(rng, n_theta, rho, _TEXTURE_ENVELOPE_K0, _TEXTURE_ENVELOPE_OCTAVES)
        envelope = np.exp(sigma[None, :] * g)
        envelope /= np.sqrt(np.mean(envelope**2, axis=0, keepdims=True))
        return low + texture * envelope

    @staticmethod
    def _periodic_turbulence(rng: np.random.Generator, n: int, rms: float, k0: float) -> NDArray[np.float64]:
        """
        Periodic turbulence at n bearings, with its mean removed and the given rms.

        Octaves o of |band-limited noise| over k in [k0 2^o, k0 2^(o+1)), weighted _WALL_TURBULENCE_PERSISTENCE^o.
        """
        k = np.arange(n // 2 + 1)
        o = np.arange(_WALL_TURBULENCE_OCTAVES)[:, None]
        bands = (k >= k0 * 2**o) & (k < k0 * 2 ** (o + 1)) & (k <= n // 2 - 1)  # (octave, k)
        # All the octaves' noise in one draw (octave by octave, real then imaginary parts) and one transform
        draws = rng.standard_normal((_WALL_TURBULENCE_OCTAVES, 2, len(k)))
        octaves = np.fft.irfft(bands * (draws[:, 0] + 1j * draws[:, 1]), n=n, axis=1)
        values = np.zeros(n)
        for i in range(_WALL_TURBULENCE_OCTAVES):
            if bands[i].any():
                values += _WALL_TURBULENCE_PERSISTENCE**i * np.abs(octaves[i] / octaves[i].std())
        values -= values.mean()
        sd = values.std()
        return values * (rms / sd) if sd > 0 else values

    def _draw_wall(
        self, rng: np.random.Generator, crater: RealMoonCrater, n_theta: int
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]] | None:
        """
        Draw the stacked levels of the wall of a complex crater or basin (see _WALL_TYPES).

        Parameters
        ----------
        rng : numpy.random.Generator
            The generator the levels are drawn from.
        crater : RealMoonCrater
            The crater.
        n_theta : int
            The number of bearings of its field.

        Returns
        -------
        tuple or None
            The nominal radii of the levels, their radius, scarp strength and elevation offset (3 x n_levels x n_theta), and the
            wall turbulence (see `RealMoonCrater.wall`); None if the wall holds fewer than two levels.
        """
        R = crater.radius
        base = crater.floor_radius / R
        if crater.has_scarp:
            base = max(base, (crater.scarp_radius + crater.scarp_width) / R)
        levels = [1.0]
        while True:
            nxt = levels[-1] - _WALL_SPACING * float(np.exp(_WALL_SPACING_SIGMA * rng.standard_normal()))
            if nxt < base:
                break
            levels.append(nxt)
        if len(levels) < 2:
            return None
        nominal = np.array(levels)
        knots = np.asarray(
            basicmoon_bindings.basicmoon_profile(
                radial_distances=nominal * R, bearings=np.zeros(len(nominal)), reference_elevations=np.zeros(len(nominal)),
                crater=crater, include_crater=True, include_ejecta=False,
            ),
            dtype=np.float64,
        )
        drop = max((knots[0] - knots[-1]) / (len(levels) - 1), 0.0)
        lobes = _WALL_WOBBLE * float(np.exp(_RIM_LOBE_SIGMA_LN * rng.standard_normal() - _RIM_LOBE_SIGMA_LN**2))
        data = np.empty((3, len(levels), n_theta))
        for j, rho in enumerate(levels):
            data[0, j] = rho * np.exp(self._periodic_noise(rng, n_theta, lobes, _WALL_WOBBLE_KMAX, _WALL_WOBBLE_SLOPE))
            data[1, j] = np.clip(_WALL_STRENGTH_MEAN + self._periodic_noise(rng, n_theta, _WALL_STRENGTH_SD, _WALL_STRENGTH_KMAX), 0, 1)
            data[2, j] = self._periodic_turbulence(rng, n_theta, _WALL_OFFSET_SD * drop, _WALL_OFFSET_K0)
        # The levels hold the wall's structure up to wavenumber _WALL_FIELD_KMIN (the H-field's texture holds the rest; the
        # strength is already within it)
        F = np.fft.rfft(data[[0, 2]], axis=-1)
        F[..., _WALL_FIELD_KMIN + 1 :] = 0.0
        data[[0, 2]] = np.fft.irfft(F, n=n_theta, axis=-1)
        params = np.array([_WALL_TURBULENCE * drop, _WALL_TURBULENCE_WAVELENGTH, float(rng.integers(2**31))])
        return nominal, np.ascontiguousarray(data), params

    def _draw_hfield(
        self,
        rng: np.random.Generator,
        morphology_type: str,
        diameter: float,
        kmax: int,
        n_theta: int,
        elements: NDArray[np.int64],
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """
        Draw a rim outline and field from the model (see `hfield_data`).

        Parameters
        ----------
        rng : numpy.random.Generator
            The generator the field is drawn from.
        morphology_type : str
            The morphology type whose model nodes are used.
        diameter : float
            The diameter the nodes are interpolated to (m).
        kmax : int
            The largest azimuthal wavenumber drawn.
        n_theta : int
            The number of bearings.
        elements : NDArray[np.int64]
            The elements of the model drawn: 0 is ln R_rim, 1 + i is the field at rho = i _DRHO.

        Returns
        -------
        rim : NDArray[np.float64]
            R_rim(theta) / R (k <= _KMAX_RIM).
        X : NDArray[np.float64]
            The drawn elements at each bearing (n_theta x len(elements)); the field in units of the relief.
        """
        m = self._hfield_model
        F = np.zeros((n_theta // 2 + 1, len(elements)), dtype=np.complex128)
        ks = np.arange(1, kmax + 1)
        # The wavenumber node whose modes are used at each k
        nearest = np.argmin(np.abs(np.log(m["k_node"])[None, :] - np.log(ks)[:, None]), axis=1)
        for node, weight in self._nodes(morphology_type, diameter):
            # The modes of the nearest wavenumber node at each k (those with positive eigenvalues), restricted to the drawn
            # radii, weighted by their share of the variance and scaled to the variance of the node at k
            lam = np.maximum(m["eigenvalue"][node][nearest], 0.0)  # (k, mode)
            total = lam.sum(axis=1, keepdims=True)
            share = np.divide(lam, total, out=np.zeros_like(lam), where=total > 0)
            scale = np.sqrt(share) * np.sqrt(np.maximum(m["variance"][node][ks], 0.0))[:, None]
            z = (rng.standard_normal(scale.shape) + 1j * rng.standard_normal(scale.shape)) / np.sqrt(2.0)
            weights = np.sqrt(weight) * scale * z
            # The same sum, computed the faster way for the size of the field: for small fields (most craters), with the modes
            # gathered for every wavenumber at once; for large ones, with the modes of each wavenumber node gathered once and
            # applied to the wavenumbers that use it
            if len(ks) * len(elements) < _GATHER_ALL_LIMIT:
                V = m["eigenvector"][node][nearest[:, None], elements[None, :], :]  # (k, element, mode)
                F[ks] += np.einsum("km,kem->ke", weights, V)
            else:
                nodes_used, group = np.unique(nearest, return_inverse=True)
                V = m["eigenvector"][node][nodes_used[:, None], elements[None, :], :]  # (wavenumber node, element, mode)
                for g in range(len(nodes_used)):
                    sel = group == g
                    F[ks[sel]] += weights[sel] @ V[g].T
        X = np.fft.irfft(F * n_theta, n=n_theta, axis=0)
        Fr = np.fft.rfft(X[:, 0])
        Fr[_KMAX_RIM + 1 :] = 0.0
        Fr *= np.exp(_RIM_LOBE_SIGMA_LN * rng.standard_normal() - _RIM_LOBE_SIGMA_LN**2)
        rim = np.exp(np.fft.irfft(Fr, n=n_theta))
        return np.ascontiguousarray(rim, dtype=np.float64), X

    def scarp_outline_data(self, crater: RealMoonCrater) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """
        Draw the variation of the ring scarp of a multiring basin around the basin.

        The scarp is the rim of the peak-ring basin inside the multiring basin, so it varies as the rim of a complex crater of
        its diameter (2 `scarp_radius`): its radius as that crater's rim outline, and its height as that crater's rim height, the field of the model at the
        rim crest (in units of the relief) over the basin's rim fraction of the relief, (rim height) / (rim height + floor
        depth). The height is never negative.

        Parameters
        ----------
        crater : RealMoonCrater
            The basin.

        Returns
        -------
        radius_factor, height_factor : NDArray[np.float64]
            The scarp radius and height at _N_SCARP bearings (i + 1/2) 360 / _N_SCARP degrees, as factors of `scarp_radius`
            and `scarp_height`; both empty for a crater without a scarp.
        """
        if not crater.has_scarp:
            return np.zeros(0), np.zeros(0)
        i_crest = int(round(1.0 / _DRHO))
        rng = _crater_rng(crater, 1, self.rng)
        rim, X = self._draw_hfield(rng, "complex", 2.0 * crater.scarp_radius, _KMAX_RIM, _N_SCARP, np.array([0, 1 + i_crest]))
        relief = crater.rim_height - crater.floor_elevation
        rim_fraction = crater.rim_height / relief if relief > 0 else 1.0
        height = np.clip(1.0 + X[:, 1] / max(rim_fraction, 1e-6), 0.0, None)
        return np.ascontiguousarray(rim, dtype=np.float64), np.ascontiguousarray(height, dtype=np.float64)

    def _prepare_crater(self, crater: RealMoonCrater) -> None:
        """Draw the rim outline and field of the crater before the ray seed, so random numbers are drawn in a fixed order."""
        super()._prepare_crater(crater)
        _ = crater.hfield
        _ = crater.scarp_outline

    def _form_craters_binding(self, craters: list[RealMoonCrater], **kwargs: Any):
        data = [crater.hfield for crater in craters]
        scarps = [crater.scarp_outline for crater in craters]
        walls = [crater.wall for crater in craters]
        return realmoon_bindings.form_craters(
            craters=craters, rims=[d[0] for d in data], fields=[d[1] for d in data], scarp_radii=[s[0] for s in scarps],
            scarp_heights=[s[1] for s in scarps], wall_nominals=[w[0] for w in walls], wall_levels=[w[1] for w in walls],
            wall_params=[w[2] for w in walls], rho_max=_RHO_MAX, **kwargs
        )

    def crater_profile(
        self,
        crater: RealMoonCrater,
        radial_distances: ArrayLike,
        bearings: ArrayLike | None = None,
        reference_elevations: ArrayLike | None = None,
        crater_cls: type[Crater] = RealMoonCrater,
        include_crater: bool = True,
        include_ejecta: bool = False,
        **kwargs: Any,
    ) -> NDArray[np.float64]:
        """
        Compute the elevation of a realistic lunar crater (see `BasicMoonMorphology.crater_profile`).

        The profile does not include the central peak, which is built on the surface when the crater is formed.

        Parameters
        ----------
        crater : RealMoonCrater
            The crater.
        radial_distances : ArrayLike
            Radial distances from the crater center (m).
        bearings : ArrayLike, optional
            Bearings (degrees, clockwise from north) of the points. Default is 0.
        reference_elevations : ArrayLike, optional
            Reference elevations modified by the crater. Default is 0.
        crater_cls : type[Crater], optional
            Ignored: the crater is always cast to a `RealMoonCrater`.
        include_crater, include_ejecta : bool, optional
            Which parts of the profile to include. Where the basic profile stands above the reference surface, the field is shared between the crater and the ejecta in proportion to their parts of its height, so the ejecta thickness is never negative where the topography is above the reference surface.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        NDArray[np.float64]
            The elevation at each point.
        """
        # Always a realistic lunar crater (callers such as ejecta_profile pass the basic crater class)
        if not isinstance(crater, RealMoonCrater):
            crater = RealMoonCrater.maker(crater, morphology=self)
        r = np.asarray(radial_distances, dtype=np.float64)
        shape = r.shape
        r = np.ravel(r)
        b = np.zeros_like(r) if bearings is None else np.ravel(np.radians(np.asarray(bearings, dtype=np.float64)))
        ref = np.zeros_like(r) if reference_elevations is None else np.ravel(np.asarray(reference_elevations, dtype=np.float64))
        rim, field, rho_max = crater.hfield
        h = realmoon_bindings.realmoon_profile(
            radial_distances=np.ascontiguousarray(r),
            bearings=np.ascontiguousarray(np.broadcast_to(b, r.shape)),
            reference_elevations=np.ascontiguousarray(np.broadcast_to(ref, r.shape)),
            crater=crater,
            rim=rim,
            field=field,
            scarp_radius=crater.scarp_outline[0],
            scarp_height=crater.scarp_outline[1],
            wall_nominal=crater.wall[0],
            wall_levels=crater.wall[1],
            wall_params=crater.wall[2],
            rho_max=rho_max,
            include_crater=include_crater,
            include_ejecta=include_ejecta,
        )
        return np.reshape(np.asarray(h, dtype=np.float64), shape)
