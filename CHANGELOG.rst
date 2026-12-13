Changelog
=========

All notable changes to this project will be documented in this file.

The format is based on `Keep a Changelog <https://keepachangelog.com/en/1.0.0/>`_, and this project adheres to `Semantic Versioning <https://semver.org/spec/v2.0.0.html>`_.

The changes listed in this file are categorised as follows:

    - Added: new features
    - Changed: changes in existing functionality
    - Deprecated: soon-to-be removed features
    - Removed: now removed features
    - Fixed: any bug fixes
    - Security: in case of vulnerabilities.

[Unreleased]
---------------------------


### Changed

- Parallel result formatting uses numeric year columns for matching float64
  timeseries instead of object columns. Metadata and values remain unchanged.
- Removed use of `inplace=True` for DataFrame operations, now returning modified DataFrames instead.

[Version 2.1.5]
---------------------------

### Fixed

- Output `Effective Radiative Forcing|Anthropogenic|Aerosol` returned only the direct sulfate forcing (SO4_DIR) since v2.1.0; it is again the sum of SO4_DIR, SO4_IND, BC and OC. `...|Aerosol-radiation Interactions` likewise now includes BC and OC
- Aerosol totals now include NMVOC, NH3, and NOx in addition to SO4_DIR, SO4_IND, BC, and OC.
- Reject unavailable reference years and misaligned emissions rather than indexing an unintended year.

### Added

- Functionality to create, specify and send in reference values for species included in methane and ozone chemistry.
- Optional methane and ozone reference emissions via ``em_ref_file``, ``em_ref_data``, or individual ``em_ref_values``, including a direct ozone reference CH4 concentration. ``InputHandler.get_reference_values`` prepares a reusable dictionary from baseline inputs.

[Version 2.1.4]
---------------------------

### Fixed

- Input handler ignored volcanic input which was not given as separate files / data sets per hemisphere
- Fix heat uptake definition to multiply by the whole Earth area, rather than just the ocean area.

### Changed

- The upwelling-diffusion energy budget runs in a numba-compiled kernel, about 13 times faster per year with bit-identical results. ``numba`` is a new dependency.

### Added

- ``UpwellingDiffusionModel.run_years`` steps the thermal model through several years in one call, about 25 times faster than calling ``energy_budget`` before this change.
- ``use_numba`` option (run config or thermal-model parameters): ``False`` runs the previous numpy energy budget, bit-identical to the kernel and as fast as before this change. It is also used automatically when numba is not installed.


[Version 2.1.3]
---------------------------

### Added

- Parallelisation wrapper `cscmparwrapper.py` caps max number of workers if the number exceeds the number of configurations times scenarios to do.
- Support for Pacific Decadal Oscillation (PDO) pattern effects in the upwelling-diffusion thermal model. Monthly ``pdo_index_data`` can modulate the climate feedback through ``delta_lambda_pdo`` and ocean heat uptake through ``pdo_efficacy_scale``; both default to ``0.0`` to preserve existing behaviour.
- ``delta_lambda_pdo`` and ``pdo_efficacy_scale`` parameters in standard forcing configuration distributions.
- ``dynamic_lambda`` and ``anomalous_radiation`` thermal-model diagnostics, with ``Dynamic Feedback Lambda`` available in reformatted results.

### Changed

- The thermal-model ``energy_budget`` interface now accepts a forcing list, aerosol pattern weight, and simulation-year index so aerosol- and PDO-driven feedbacks are updated within each model timestep.

### Fixed

- PDO feedback and efficacy now reset when the PDO index returns to zero, instead of keeping the last non-zero month's value.
- `_run` no longer crashes when `pdo_index_data` is given in the config but `pamset_udm` is not, and no longer writes the PDO data into the caller's `pamset_udm`.
- `pdo_index_data` with the wrong shape now raises a `ValueError` at setup.
- User-supplied multi-column `rf_sun_data` / `rf_luc_data` DataFrames use the first column again.
- "Dynamic Feedback Lambda" output now has unit `W/m^2/K`.


[Version 2.1.2]
---------------------------

### Changed

- Changed solution of tridiagonal matrix in the `upwelling_diffusion_model.py` thermal model from scipy.linalg.solve_banded to LAPACK 
- Precalculating constant coefficients for ocean calculations in the `upwelling_diffusion_model.py` to avoid recalculating in every subyearly timestep.
- Output write using `pandas.DataFrame.to_csv` rewritten using a helper function that uses `numpy.savetext` instead, this increases speed and tidies up the code.
- Cutting out pandas for gaspam dataframe and emissions dataframe in `concentrations_emissions_handler.py` and dataframes for natural forcings in `ciceroscm.py`.

[Version 2.1.1]
---------------------------

### Changed

- Adaptive (single) extra stepping emulation for carbon_cycle_mod.py to avoid negative atmospheric CO2 concentrations. This is done by checking whether the predicted change in partial pressure in the timestep is too large, and if so recomputing the added air-sea flux using a midpoint value. For now this is done only once to avoid to convoluted code, it might be something that needs to be applied recursively in the future for even more extreme cases where multiple adaptive midpoint steps are needed.

### Fixed

- Changelog formatting and wrong version number for the latest release in the Changelog


[Version 2.1.0]
---------------------------

### Added

- Deployment workflow to publish package to PyPI on manual trigger
- Support that makes cscmparwrapper run serial if only one worker is specified.

### Changed

- Standard carbon cycle changed to have concentration based on initial concentration in concentrations_emissions handler and not absolute value
- Pattern-mediated climate feedback: a new ``delta_lambda_aero`` parameter (in ``pamset_udm``) makes the climate feedback depend on the magnitude-weighted aerosol forcing fraction, ``lambda_eff(t) = lambda_0 + delta_lambda_aero * w_aero(t)``. Defaults to ``0.0`` (no change in behaviour). Implemented as an opt-in capability protocol on the abstract thermal model (``get_feedback_gregory`` / ``set_feedback_gregory``); both shipped thermal models (``UpwellingDiffusionModel``, ``TwoLayerOceanModel``) implement it. A ``ValueError`` is raised at startup if a non-zero ``delta_lambda_aero`` is paired with a thermal model that does not implement the capability. ``AEROSOL_TRACERS`` constant added to ``ciceroscm.constants``. Forcing-driven (``rf_run``) mode auto-derives ``w_aero(t)`` when per-agent columns are present in the forcing file and falls back to ``w_aero = 0`` otherwise.
- ``ConcentrationsEmissionsHandler.conc2forc`` now returns a 4-tuple ``(tot_forc, forc_nh, forc_sh, w_aero)`` (was a 3-tuple). The new entry ``w_aero`` is the magnitude-weighted aerosol forcing fraction used by the pattern-mediated feedback wiring.
- ``CICEROSCM.forc_set`` now returns a 4-tuple ``(fn, fs, forc, w_aero)`` (was a 3-tuple), reading ``w_aero`` from the forcing dataframe when present.
- Integral convolution in carbon cycle changed from using np.dot to np.einsum which leads to a significant speed up for longer timeseries on linux machines.
- Other carbon cycle speed ups storing variables and checking states to avoid unnecessary calculations (especially problematic in back-calculations).
- There was an instability in the carbon cycle at very high CO2 concentrations for some parameter values (though it would emerge eventually for most choices). Now the mixed layer depth is prevented from going below 10 meters, and there is a polynomial validity cap for pCO2.
- Formatting tools to use naming scheme and comply with RCMIP phase 3.
- What was previously a logger warning for non-allowed change of nyend, nystart and emstart, is now an info to not produce infinite output in parallel runs

### Fixed

- Temperature feedbacks were not passed to partial_pressure calculation in carbon cycle, meaning that the carbon cycle was not responding to temperature changes, this is now fixed and the carbon cycle will respond to temperature changes through the temperature feedbacks to ocean solubility and mixed layer depth.
- ``ConcentrationsEmissionsHandler`` carbon-cycle output gating was a key-presence check (``if "carbon_cycle_outputs" in cfg:``) rather than a value check, so passing ``carbon_cycle_outputs=False`` still triggered the expensive back-calculation. Since ``CSCMParWrapper.run_over_cfgs`` always passes the key, every CICEROSCM run paid the cost (~30-50x per-member runtime on conc-driven runs). Gating is now ``if cfg.get("carbon_cycle_outputs"):``; ``False`` (or omitting the key) skips the back-calculation as intended. Regression test added in ``tests/integration/test_carbon_cycle_variables_integrated.py``.


[Version 2.0.1]
---------------------------

### Fixed

- Ensure code can run when ozone is not changing, avoiding divide by zero.
- Ensure calculation of airborne fraction gives nans when cumulative emissions are zero.
- Fix bug affecting backward compatibility with not sending explicit carbon_cycle argument to concentrations_emissions_handler

### Removed

[Version 2.0.0]
---------------------------

### Changed

- Simplified Tropospheric Ozone forcing calculation, using the same calculation throughout both before and after emstart 
    (previous implementation relied on fossil fuel CO2 concentration likely for historical reasons of missing data).

### Added

- Option to chunk configuration distributions to allow for millions of member runs without killing memory
- Option to output ozone and stratospheric water vapour effective radiative forcing in parallel run
- _config_distro can now write distribution files with full setup metadata, and Distroconfig can read in files with or with out shared metadata.
-  New structural switch functionality to allow for different structural configurations to be run for both carbon cycle and thermal model.
- A simplified box carbon model and a simplified two-layer ocean model as structural options.
- Option to run with regionally split aerosol species, also including functionality to make gaspamfile that supports this from forcing txt file.

### Fixed

- Skip precaclulation of empty concentrations matrix if emstart >= nyend
- Carbon cycle output functioninng for concentrations runs
- Parallel concentrations run pass back-calculated emissions series when prompted for Emissions|CO2
- Fix so standalone concentrations_emissions_handler will run without explicitly sending carbon cycle model argument, ensuring backward compatibility.

### Removed

- Removed old calibrator code, as calibration is now done in a separate repository.
- fnso (fraction of Northern hemisphere ocean to Southern hemisphere ocean) parameter removed from upwelling diffusion model. This parameter should be derived from the ratio between foan and foas, and not be something that can be set separately.

[Version 1.5.0]
---------------------------

### Changed

- Change so that non-changing gases are precalculated before a run in concentrations_emissions_handler.py to speed up and avoid looping over every component and looking up in pandas every timestep
- Removed use of scmdata, and changed parallel output to be pandas to offload extra dependencies
- Moved carbon cycle functionality out of concentrations_emissions_handler.py to separate module carbon_cycle_mod.py
- Changed methodology for parametrised decay functions for biotic decay (rb_function) and mixed layer pulse response rs_function, imposing a few more consistency criteria on them and makeing them changable by a dictionary for each with keys "coeffs" and "timescales" with values that should be lists or np.arrays of coefficient and timescale values 
- Upgrade infrasturucture for development
- Output data / output files no longer include empty columns for species that don't make sense (landuse albedo emissions, concentrations for aerosols like BC etc)
- Aerosol forcing is no longer scaled to a reference year, but is per change in annual emissions, this also changes aerosol forcing parameter values and units
- Added NMVOC, NH3 and NOx as forcing aerosols
- Changed default gaspam unit for SO2 to Tg_SO2 rather than Tg_S
- Carbon cycle parameters now passed in a separate dictionary
- Simplifying _config_distro


### Added

- Functionality to feedback current temperature change to the carbon cycle and have simple temperature feedback 
- Functionality to back calculate CO2 emissions from concentrations
- Functionality to calculate carbon fluxes to ocean and land
- Functionality to calculate airborne fraction
- Functionality to output new carbon cycle information
- Functionality to output new carbon cycle information in parallel runs
- Changeable parameter for the depth of the mixed_layer ocean seen by the carbon cycle
- Newer gaspam files
- Light check for emissions and gaspam file compatibility
- Changeable ocean efficacy parameter to the upwelling diffusion model
- Carbon cycle temperature feedbacks for mixed_layer ocean depth (sigmoid decline), 
- Land primary production (optimum increase and threshold dampening decline) and
- Ocean solubility (exponential scaling to limit)


### Fixed

- Removed `jupyter nbextension` from `Makefile` causing install errors
- Locked numpy in requirements to below version 2 to work with scmdata for now
- Fix error in flat N2O assumption in natural precalculate_natural_emissions.py script
- Change logging messages for misisng parameters from warning to info
- Fix bug in file cutting for read_inputfile in input_handler
- Temporarily mute docs generation with sphinx on github as it is not working, plan to work in different method
- Temporarily mute distribution generation, plan to work this back in with more updated package manager

[Versions 1.1.1 and v1.1.0]
---------------------------

### Added

- Support for flat natural emissions for NO2 and CH4 from gaspamfile as defaults
- Update script to make natural emissions for NO2 and CH4 using ODE solution
- Updates to default vulcanoe and solar forcing timeseries
- Rationalising _band implementation using library for speed and readibility
- Clearing out unused density realated methods
- Made the fertilisation factor beta_f part a changeable parameter
- Parallelisation wrapper for parallel runs
- Config distributions support to make parameter distributions
- Distrobution runner to run over distributions in parallel
- Calibrator to make calibrated set of configurations based on calibration data
- Made automatic plots more polished looking
- Taking out unused parts from gaspam-file
