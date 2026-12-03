.. _api-utils:

.. currentmodule:: cratermaker.utils

#################
Utility functions
#################

.. _api-utils-montecarlo:

Monte Carlo
===========

.. autosummary::
   :toctree: generated/

    montecarlo_utils.get_random_location
    montecarlo_utils.get_random_impact_angle
    montecarlo_utils.get_random_velocity
    montecarlo_utils.get_random_size
    montecarlo_utils.bounded_norm
    montecarlo_utils.get_random_location_on_face
    montecarlo_utils.get_random_impact_direction
    montecarlo_utils.sample_pikefit
    montecarlo_utils.sample_logfit_heteroskedastic

.. _api-utils-general:

General utilities
=================

.. autosummary::
    :toctree: generated/

    general_utils.Parameter
    general_utils.normalize_coords
    general_utils.validate_and_normalize_location
    general_utils.format_large_units
    general_utils.cleanup
    general_utils.convert_deg2m_res


.. _api-utils-visualization:

Visualization & plotting utilities
==================================

.. autosummary::
    :toctree: generated/

    visualization_utils.CratermakerTheme
    visualization_utils.toggle_pyvista_actor
    visualization_utils.update_pyvista_help_message
    plotting_utils.AnalysisPlot
    plotting_utils.SFDPlot
    plotting_utils.TimeSeriesPlot
    plotting_utils.CorePlot
    plotting_utils.AgeDistributionPlot
    plotting_utils.TransectPlot
    plotting_utils.plot_isochrons
    plotting_utils.resolve_isochron_ages
    plotting_utils.format_natural_length
    plotting_utils.format_age_label
    plotting_utils.add_tilted_line_label

.. _api-utils-sfd:

Size-frequency distribution utilities
=====================================

.. autosummary::
    :toctree: generated/

    sfd_utils.SFDResult
    sfd_utils.compute_count_errors
    sfd_utils.make_diameter_bins
    sfd_utils.compute_cumulative
    sfd_utils.compute_differential
    sfd_utils.compute_relative
    sfd_utils.compute_hartmann
    sfd_utils.compute_sfd
    sfd_utils.evaluate_production_sfd
    sfd_utils.geometric_saturation_sfd
    sfd_utils.equilibrium_sfd
    sfd_utils.normalize_presentation
    sfd_utils.validate_method

.. _api-utils-migration:

Storage migration utilities
===========================

.. autosummary::
    :toctree: generated/

    migrate_storage.migrate_surface_storage
    migrate_storage.migrate_counting_storage


