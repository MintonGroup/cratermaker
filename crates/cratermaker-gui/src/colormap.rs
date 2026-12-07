//! Built-in scientific colormaps sampled into 256-entry RGBA8 lookup tables.

const LUT_ENTRIES: usize = 256;
const MATTE_GREY_BYTE: u8 = 0xE0;

/// Scientific colormap options for rendering surface scalar fields.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Colormap {
    /// Uniform diffuse `#e0e0e0` matte grey (no scalar tinting).
    MatteGrey,
    /// Perceptually uniform colorblind-safe Cividis palette.
    Cividis,
    /// Neutral planetary grayscale ramp.
    LunarGreys,
    /// Perceptually uniform Viridis palette.
    Viridis,
    /// High-contrast thermal Inferno palette.
    Inferno,
    /// Diverging blue-white-red Coolwarm palette.
    Coolwarm,
    /// Subtle warm neutral clay palette.
    ShadedClay,
}

impl Colormap {
    /// All selectable colormaps in UI display order.
    pub const ALL: [Colormap; 7] = [
        Colormap::MatteGrey,
        Colormap::Cividis,
        Colormap::LunarGreys,
        Colormap::Viridis,
        Colormap::Inferno,
        Colormap::Coolwarm,
        Colormap::ShadedClay,
    ];

    /// Display name of this colormap.
    pub fn name(self) -> &'static str {
        match self {
            Colormap::MatteGrey => "Matte Grey",
            Colormap::Cividis => "Cividis",
            Colormap::LunarGreys => "Lunar Greys",
            Colormap::Viridis => "Viridis",
            Colormap::Inferno => "Inferno",
            Colormap::Coolwarm => "Coolwarm",
            Colormap::ShadedClay => "Shaded Clay",
        }
    }

    /// Parse a colormap name (case-insensitive), falling back to [`Colormap::Cividis`].
    pub fn from_name(name: &str) -> Self {
        let trimmed = name.trim();
        if trimmed.eq_ignore_ascii_case("matte")
            || trimmed.eq_ignore_ascii_case("matte_grey")
            || trimmed.eq_ignore_ascii_case("matte gray")
            || trimmed.eq_ignore_ascii_case("matte grey")
        {
            return Colormap::MatteGrey;
        }
        if trimmed.eq_ignore_ascii_case("shaded clay")
            || trimmed.eq_ignore_ascii_case("shaded_clay")
        {
            return Colormap::ShadedClay;
        }
        Self::ALL
            .iter()
            .copied()
            .find(|c| c.name().eq_ignore_ascii_case(trimmed))
            .unwrap_or(Colormap::Cividis)
    }

    /// Position of this colormap in [`Self::ALL`].
    pub fn index(self) -> usize {
        Self::ALL.iter().position(|&c| c == self).unwrap_or(0)
    }

    /// Lookup a colormap by index in [`Self::ALL`].
    pub fn from_index(idx: usize) -> Self {
        Self::ALL.get(idx).copied().unwrap_or(Colormap::MatteGrey)
    }

    /// Generate a `256 x 1` RGBA8 lookup table (`1024` bytes).
    pub fn lut_rgba8(self) -> [[u8; 4]; LUT_ENTRIES] {
        if self == Colormap::MatteGrey {
            return [[MATTE_GREY_BYTE, MATTE_GREY_BYTE, MATTE_GREY_BYTE, 0xFF]; LUT_ENTRIES];
        }
        let stops: &[[f32; 3]] = match self {
            Colormap::MatteGrey => unreachable!(),
            Colormap::LunarGreys => &[
                [0.10, 0.10, 0.11],
                [0.32, 0.32, 0.33],
                [0.56, 0.56, 0.57],
                [0.78, 0.78, 0.79],
                [0.95, 0.95, 0.94],
            ],
            Colormap::Viridis => &[
                [0.267, 0.005, 0.329],
                [0.230, 0.322, 0.546],
                [0.128, 0.567, 0.551],
                [0.369, 0.789, 0.383],
                [0.993, 0.906, 0.144],
            ],
            Colormap::Inferno => &[
                [0.001, 0.000, 0.014],
                [0.341, 0.062, 0.429],
                [0.735, 0.216, 0.330],
                [0.978, 0.557, 0.035],
                [0.988, 0.998, 0.645],
            ],
            Colormap::Cividis => &[
                [0.000, 0.135, 0.305],
                [0.259, 0.305, 0.424],
                [0.489, 0.485, 0.471],
                [0.736, 0.681, 0.422],
                [0.996, 0.910, 0.220],
            ],
            Colormap::Coolwarm => &[
                [0.230, 0.299, 0.754],
                [0.554, 0.691, 0.996],
                [0.865, 0.865, 0.865],
                [0.958, 0.603, 0.482],
                [0.706, 0.016, 0.150],
            ],
            Colormap::ShadedClay => &[
                [0.64, 0.62, 0.59],
                [0.68, 0.66, 0.63],
                [0.72, 0.70, 0.67],
                [0.76, 0.74, 0.71],
                [0.80, 0.78, 0.75],
            ],
        };

        let mut out = [[0u8; 4]; LUT_ENTRIES];
        let last = (stops.len() - 1) as f32;
        let max_idx = (LUT_ENTRIES - 1) as f32;
        for (i, px) in out.iter_mut().enumerate() {
            let t = (i as f32 / max_idx) * last;
            let seg = (t.floor() as usize).min(stops.len() - 2);
            let frac = t - seg as f32;
            let a = stops[seg];
            let b = stops[seg + 1];
            let r = (a[0] + (b[0] - a[0]) * frac).clamp(0.0, 1.0);
            let g = (a[1] + (b[1] - a[1]) * frac).clamp(0.0, 1.0);
            let bl = (a[2] + (b[2] - a[2]) * frac).clamp(0.0, 1.0);
            *px = [
                (r * 255.0).round() as u8,
                (g * 255.0).round() as u8,
                (bl * 255.0).round() as u8,
                255,
            ];
        }
        out
    }
}

impl std::fmt::Display for Colormap {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.name())
    }
}
