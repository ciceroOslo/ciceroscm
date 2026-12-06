.. _input_handler-reference:

Input handler API
-----------------

Preparing reusable references
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

An input handler can prepare a reference dictionary from its ordinary
emissions and concentrations inputs for multiple runs, without constructing
a model:

.. code-block:: python

    from ciceroscm.input_handler import InputHandler

    reference_input = InputHandler({
        "emissions_file": "baseline_emissions.txt",
        "concentrations_file": "baseline_concentrations.txt",
        "gaspam_file": "gas_parameters.txt",
    })
    references = reference_input.get_reference_values(ref_yr=2010)
    pamset_emiconc = {"ref_yr": 2010, "em_ref_values": references}

Pass ``pamset_emiconc`` to each run. Alternatively, use the normal
``emissions_data`` and ``concentrations_data`` DataFrames. Methane emissions
references are extracted from 2000; ozone emissions and CH4 concentration
references use ``ref_yr``. Choose the same ``ref_yr`` for the prepass and
the runs. Use ``keys`` to extract a subset when only some references are
needed. File-backed inputs are cut to the input handler's configured years,
which must include the years requested. Normal input unit checks apply.

Configured emissions perturbations are applied to a copy for extraction; the
input DataFrame is not modified. The returned dictionary includes
``CH4_ref_O3``, so the ozone CH4 reference can also be reused independently
of each run's concentration input.

.. automodule:: ciceroscm.input_handler
