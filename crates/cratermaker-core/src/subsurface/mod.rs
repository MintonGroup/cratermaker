//! Subsurface compositional stratigraphy, impact melt/glass scaling, ballistic mixing,
//! Poisson impact gardening, lateral edge transport, and 1D borehole extraction.

pub mod composition;

pub use composition::{
    AgeBinConfig, BoreholeLayerSummary, BoreholeSummary, CompositionStack, CraterEventInfo,
    CraterTransportConfig, DEFAULT_AGE_PDF_POINTS, DEFAULT_AGE_SAMPLE_DEPTH_M,
    DEFAULT_AGE_SIGMA_MA, DEFAULT_EXCAVATION_RATIO, DEFAULT_GLASS_FRACTION,
    DEFAULT_GLASS_ONSET_RADIUS_RATIO, DEFAULT_MATERIAL_ALBEDO, DEFAULT_MATERIAL_CONDUCTIVITY,
    DEFAULT_MATERIAL_DENSITY, DEFAULT_MAX_LAYERS_PER_FACE, DEFAULT_MELT_ENERGY_J_KG,
    DEFAULT_MERGE_TOLERANCE_M, DEFAULT_MIN_LAYER_THICKNESS_M, DEFAULT_REGOLITH_THRESHOLD,
    DEFAULT_SECONDARY_MIXING_FACTOR, DEFAULT_SHOCK_RADIUS_RATIO, FaceColumn, GlassProductionConfig,
    Layer, LazyPoissonTracker, MaterialSpec, PoissonMixingBin, PoissonMixingPlan,
    PoissonMixingTerm, PreparedSecondarySampler, SEC_D_MIN, SEC_H_RATIO, SEC_KP1, SEC_MAX_FRAC,
    SecondaryMixingParams, TransportMode, abramov_melt_fraction, apply_crater_transport,
    apply_interior_melt_sheet, apply_lateral_transport, apply_structural_deformation,
    ejected_melt_fraction, extract_regolith_fallback_borehole, hash_crater_name, maxwell_z_melt_u,
    maxwell_z_streamtube_melt_fraction, minton_costello_secondary_lambda,
    minton_costello_secondary_lambda_with_params, oberbeck_mixing_ratio,
    sample_secondary_poisson_depth, sample_secondary_poisson_depth_with_params,
};
