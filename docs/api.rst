API reference
=============

Candidate vetting
-----------------

.. automodule:: pergamon.vetting
   :members: run_candidate_vetting, summarize_vetting_result, vetting_paths, retr_pathsard, init

Use ``pergamon.init`` for population analysis. For candidate vetting, call
``pergamon.run_candidate_vetting`` or ``pergamon.vetting.init``.

.. automodule:: pergamon.vetting_workflow
   :members: synthetic_target_truth, validated_classification, retr_pathvetting,
             retr_dictderi_effe, mile_work, init

Occurrence inference
--------------------

.. automodule:: pergamon.occurrence
   :members: log_likelihood_occurrence_rate, estimate_occurrence_rate, estimate_compact_object_occurrence_rate

Exoplanet catalog products
--------------------------

.. automodule:: pergamon.exoplanet_catalog
   :members: load_confirmed_exoplanets, enrich_exoplanets, add_measured_host_features, add_measured_orbit_orientation, load_mast_spectra, attach_atmosphere_observations, build_system_catalog, build_planet_pair_catalog, build_exoplanet_catalogs

Emission spectroscopy catalog
-----------------------------

.. automodule:: pergamon.emission_spectroscopy
   :members: fetch_esm_catalog, generate_esm_catalog_figure, generate_esm_distribution_figure, calc_tsmmesmm

Dictionary catalog adapters
---------------------------

.. automodule:: pergamon.catalogs
   :members: retr_toiitici, retr_dictpopltic8, retr_dictpoplrvel, retr_dicthostplan, retr_dicttoii, retr_toiifstr, retr_dictexar

Inherited population synthesis
------------------------------

.. automodule:: pergamon.population_synthesis
   :members: retr_dictpoplstarcomp

Population plots
----------------

.. automodule:: pergamon.population_visualization
   :members: load_population_catalog, prepare_exoplanet_population, visualize_exoplanet_population

The generalized visualizer supports ordered built-in or custom features, NASA
confirmed planets or TOIs, per-feature availability masks, highlighted hosts,
corner plots, marginal histograms, pairwise scatter plots, and all four-feature
combinations. Four-feature input order gives x, y, marker area, and marker color.
Each static view has a separate ``_timeseries`` GIF when animation is enabled.
Axis bounds, bins, color range, and size mapping remain fixed. Current values
are revealed by discovery year or TOI catalog-creation year. Missing fields are
never imputed. Source hashes, exact selected rows, and per-view counts accompany
the outputs.

.. automodule:: pergamon.exoplanet_demographics
   :members: add_demographic_quantities, plot_exoplanet_demographics

Mass-radius figures and animations
---------------------------------

.. automodule:: pergamon.mass_radius
   :members: select_discovery_planets, load_mass_radius_models, read_discovery_inputs, create_mass_radius_figure, create_discovery_animation, write_mass_radius_series

Model arrays contain mass in Earth masses and radius in Earth radii. Discovery
animations reveal current measurements by discovery year. Highlighted hosts,
selection cuts, model curves, citations, styles, and axis bounds are configurable.
No paper directory or particular host is required. The exporter supports static,
discovery-year, and model-emphasis variants with white/dark backgrounds, PNG/PDF
previews, GIF animations, source hashes, and output-collision protection.

Paths
-----

.. automodule:: pergamon.paths
   :members: get_repository_path, get_data_path, get_visuals_path, retr_pathgaia