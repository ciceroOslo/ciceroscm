.. _concentrations_emissions_handler-reference:

Concentrations and emissions handler API
----------------------------------------

Methane and ozone emissions references
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The optional ``pamset_emiconc`` keys ``em_ref_file``, ``em_ref_data`` and
``em_ref_values`` select reference emissions for TAR methane lifetime and
tropospheric ozone. The methane reference year is 2000; ozone uses ``ref_yr``
(2010 by default). For example:

.. code-block:: python

    pamset_emiconc = {
        "em_ref_file": "baseline_emissions.txt",
        "em_ref_values": {"NOx_ref_CH4": 30.0, "NOx_ref_O3": 35.0},
    }
    model._run({"results_as_dict": True}, pamset_emiconc=pamset_emiconc)

The dictionary may contain any of ``NOx_ref_CH4``, ``CO_ref_CH4``,
``NMVOC_ref_CH4``, ``NOx_ref_O3``, ``CO_ref_O3``, ``NMVOC_ref_O3`` and
``CH4_ref_O3``. Each supplied emissions value overrides the corresponding
value from the selected emissions dataset. Missing emissions values are
taken from ``em_ref_file`` or
``em_ref_data`` if supplied, otherwise from the current run's emissions
after perturbations. If both file and data are supplied, the file takes
precedence. An incomplete selected dataset raises an error rather than
falling back to scenario emissions.

``em_ref_data`` is a pandas DataFrame indexed by year, with precursor columns
named ``NOx``, ``CO`` and ``NMVOC``. ``em_ref_file`` uses the existing
emissions-file format, including its unit row, and is read without cutting
the reference years to the simulation period. File units are checked against
the gas parameters. DataFrame and dictionary values must use those same
units (typically Mt_N for NOx and Mt for CO and NMVOC); their units cannot
be inferred from raw numbers. Separate reference data are not perturbed and
do not change the scenario's actual emissions.

``CH4_ref_O3`` supplies the ozone CH4 concentration reference directly. If
omitted, it comes from the current input concentration at ``ref_yr``.
The value must be finite and positive, in the concentration units used by
the model (normally ppb). File-backed concentration inputs are cut to the
simulation period; provide ``CH4_ref_O3`` or suitable concentration data when
``ref_yr`` falls outside that period.

References are resolved on first use and cached until the handler is reset.
The dictionaries ``emission_references`` and ``emission_reference_sources``
on the handler expose resolved values and their origins. On reset, omitted
reference options retain their previous values; use an empty dictionary to
clear direct values and ``None`` to clear a dataset source. Supplying a new
file or DataFrame alone replaces the previous alternative dataset source.

An :ref:`InputHandler prepass <input_handler-reference>` can prepare the
dictionary once from its normal emissions and concentration inputs for reuse
across runs.
``extract_emissions_references(emissions, ref_yr=2010, keys=None)`` also
extracts it directly from a DataFrame. ``keys`` can restrict extraction to
individual references, for example when only one calculation is active.

.. automodule:: ciceroscm.concentrations_emissions_handler
