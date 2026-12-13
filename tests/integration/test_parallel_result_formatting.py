import os
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pandas.testing as pdt
import pytest

from ciceroscm.parallel.cscmparwrapper import CSCMParWrapper, run_ciceroscm_parallel


def legacy_results(wrapper, cfgs, variables):
    """Construct results as the wrapper did before numeric result columns."""
    rows = []
    for config in cfgs:
        wrapper.cscm._run(
            {"results_as_dict": True, "carbon_cycle_outputs": True},
            pamset_udm=config.get("pamset_udm"),
            pamset_emiconc=config.get("pamset_emiconc"),
            pamset_carbon=config.get("pamset_carbon"),
        )
        for variable in variables:
            years, timeseries, unit = wrapper.resultsreader.get_variable_timeseries(
                wrapper.cscm.results, variable, wrapper.sdatagetter
            )
            if isinstance(years, pd.DataFrame) and years.empty:
                continue
            if unit == "NoUnit":
                continue
            data = [
                "CICERO-SCM-PY",
                wrapper.model,
                config["Index"],
                wrapper.scen,
                "World",
                variable,
                unit,
            ]
            data.extend(timeseries)
            index = [
                "climate_model",
                "model",
                "run_id",
                "scenario",
                "region",
                "variable",
                "unit",
            ]
            index.extend(years)
            rows.append(pd.Series(data=data, index=index))
    return pd.concat(rows, axis=1).transpose()


def assert_equivalent(actual, expected):
    pdt.assert_frame_equal(actual, expected, check_dtype=False, check_exact=True)
    pdt.assert_frame_equal(actual.iloc[:, :7], expected.iloc[:, :7], check_exact=True)


def fake_wrapper(mixed_years=False):
    class Model:
        def __init__(self):
            self.results = {"values": np.zeros(3)}

        def _run(self, cfg, pamset_udm=None, **kwargs):
            self.results["values"][:] = [pamset_udm["value"], np.nan, -0.5]

    class Reader:
        def get_variable_timeseries(self, results, variable, sdatagetter):
            if variable == "missing":
                return [], [], "NoUnit"
            if variable == "integer":
                if mixed_years:
                    return [2001, 2003], np.array([2**60 + 1, 2**60 + 3]), "count"
                return (
                    [2000, 2001, 2002],
                    np.array([2**60 + 1, 2**60 + 3, 2**60 + 5]),
                    "count",
                )
            years = [2000, 2001, 2002]
            if mixed_years and variable == "other":
                years = [1999, 2000, 2001]
            values = results["values"]
            if variable == "other":
                return years, pd.Series(values), "ZJ"
            return years, values, "K"

    wrapper = CSCMParWrapper.__new__(CSCMParWrapper)
    wrapper.cscm = Model()
    wrapper.resultsreader = Reader()
    wrapper.sdatagetter = SimpleNamespace()
    wrapper.model = "model"
    wrapper.scen = "scenario"
    return wrapper


def test_numeric_format_matches_legacy_and_copies_mutable_results():
    configs = [
        {"Index": "member-1", "pamset_udm": {"value": 1.25}},
        {"Index": "member-2", "pamset_udm": {"value": 4.75}},
    ]
    variables = ["temperature", "other", "missing"]
    expected = legacy_results(fake_wrapper(), configs, variables)
    actual = fake_wrapper().run_over_cfgs(configs, variables)

    assert_equivalent(actual, expected)
    assert all(dtype == np.dtype("float64") for dtype in actual.iloc[:, 7:].dtypes)
    assert actual.loc[0, 2000] == 1.25
    assert actual.loc[2, 2000] == 4.75


def test_nonuniform_years_and_large_integers_match_legacy():
    configs = [{"Index": "member", "pamset_udm": {"value": 1.25}}]
    variables = ["temperature", "other", "integer"]
    expected = legacy_results(fake_wrapper(mixed_years=True), configs, variables)
    actual = fake_wrapper(mixed_years=True).run_over_cfgs(configs, variables)

    assert_equivalent(actual, expected)
    assert actual.loc[2, 2001] == 2**60 + 1


def test_large_integers_are_not_coerced_to_float_on_matching_years():
    configs = [{"Index": "member", "pamset_udm": {"value": 1.25}}]
    variables = ["temperature", "integer"]
    expected = legacy_results(fake_wrapper(), configs, variables)
    actual = fake_wrapper().run_over_cfgs(configs, variables)

    assert_equivalent(actual, expected)
    assert actual.loc[1, 2000] == 2**60 + 1


def test_no_results_keeps_legacy_error():
    with pytest.raises(ValueError, match="No objects to concatenate"):
        fake_wrapper().run_over_cfgs([], ["temperature"])


@pytest.mark.parametrize("workers", [1, 3])
def test_serial_and_parallel_metadata_and_years_match_legacy(test_data_dir, workers):
    scenarios = [
        {
            "gaspam_file": os.path.join(test_data_dir, "gases_v1RCMIP.txt"),
            "scenname": name,
            "nystart": 1750,
            "nyend": end,
            "forc_data": np.full(end - 1749, forcing),
            "thermal_model": "twolayer",
        }
        for name, end, forcing in [("short", 1753, 0.5), ("long", 1755, 1.0)]
    ]
    configs = [
        {"Index": f"member-{i}", "pamset_udm": {"lambda": 1.0 + i / 10}}
        for i in range(4)
    ]
    variables = [
        "Surface Air Ocean Blended Temperature Change",
        "Heat Content|Ocean",
        "Heat Uptake",
        "Invalid Variable",
    ]

    batch_size = len(configs) if workers == 1 else 2
    expected = pd.concat(
        [
            legacy_results(
                CSCMParWrapper(scenario.copy()),
                configs[start : start + batch_size],
                variables,
            )
            for scenario in scenarios
            for start in range(0, len(configs), batch_size)
        ]
    )
    actual = run_ciceroscm_parallel(scenarios, configs, variables, max_workers=workers)

    assert_equivalent(actual, expected)
    assert set(actual["scenario"]) == {"short", "long"}
    assert set(actual["run_id"]) == {config["Index"] for config in configs}
    assert set(actual["unit"]) == {"K", "ZJ", "ZJ / yr"}
