pub mod composition;

pub use composition::{
    AgeBinConfig, CompositionStack, CraterEventInfo, FaceColumn, GlassProductionConfig, Layer,
    MaterialSpec, TransportMode, abramov_melt_fraction, apply_crater_transport,
    apply_lateral_transport, apply_structural_deformation, ejected_melt_fraction,
    minton_costello_secondary_lambda, oberbeck_mixing_ratio, sample_secondary_poisson_depth,
};
