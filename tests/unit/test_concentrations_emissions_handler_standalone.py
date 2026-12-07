import os

import numpy as np
import pandas as pd
import pandas.testing as pdt
import pytest

from ciceroscm import concentrations_emissions_handler, input_handler


def test_ce_handler_init(test_data_dir):
    ce_handler = concentrations_emissions_handler.ConcentrationsEmissionsHandler(
        input_handler.InputHandler(
            {
                "gaspam_file": os.path.join(
                    test_data_dir, "gases_vupdate_2022_AR6.txt"
                ),
                "concentrations_file": os.path.join(
                    test_data_dir, "ssp245_conc_RCMIP.txt"
                ),
                "emissions_file": os.path.join(test_data_dir, "ssp245_em_RCMIP.txt"),
                "nat_ch4_file": os.path.join(test_data_dir, "natemis_ch4.txt"),
                "nat_n2o_file": os.path.join(test_data_dir, "natemis_n2o.txt"),
                "nystart": 1750,
                "nyend": 2100,
            }
        ),
        pamset={"lifetime_mode": "CONSTANT_12"},
    )
    assert ce_handler.pamset["carbon_cycle_model"] == "default"
    ce_handler.reset_with_new_pams({"qo3": 0.4})
    assert ce_handler.pamset["qo3"] == 0.4
    assert ce_handler.pamset["qnh3"] == 0.0


@pytest.fixture
def ce_handler(test_data_dir):
    cfg = {
        "gaspam_file": os.path.join(test_data_dir, "gases_vupdate_2022_AR6.txt"),
        "concentrations_file": os.path.join(test_data_dir, "ssp245_conc_RCMIP.txt"),
        "emissions_file": os.path.join(test_data_dir, "ssp245_em_RCMIP.txt"),
        "nat_ch4_file": os.path.join(test_data_dir, "natemis_ch4.txt"),
        "nat_n2o_file": os.path.join(test_data_dir, "natemis_n2o.txt"),
        "perturb_em_data": pd.DataFrame(
            [
                {"component": "NOx", "year": 2000, "emission": 7.0},
                {"component": "CO", "year": 2010, "emission": 11.0},
            ]
        ),
    }
    return concentrations_emissions_handler.ConcentrationsEmissionsHandler(
        input_handler.InputHandler(cfg), {}
    )


def test_scenario_references_include_perturbations(ce_handler):
    helper = concentrations_emissions_handler.extract_emissions_references
    expected = helper(ce_handler.emis)
    ce_handler.methane_lifetime(0.1, 1751.0, 2001)
    ce_handler.conc["CH4"][1750] = ce_handler.conc_in.at[1750, "CH4"]
    ce_handler.tropospheric_ozone_forcing(1750)
    assert ce_handler.emission_references == expected
    assert set(ce_handler.emission_reference_sources.values()) == {"scenario emissions"}
    assert expected["NOx_ref_CH4"] == ce_handler.emis.at[2000, "NOx"]
    assert expected["CO_ref_O3"] == ce_handler.emis.at[2010, "CO"]
    assert ce_handler._ozone_ch4_reference == ce_handler.conc_in.at[2010, "CH4"]


def test_partial_references_and_reset(ce_handler):
    baseline = pd.DataFrame(
        {"NOx": [10.0, 20.0], "CO": [30.0, 40.0], "NMVOC": [50.0, 60.0]},
        index=[2000, 2010],
    )
    original = baseline.copy(deep=True)
    scenario = ce_handler.emis.copy(deep=True)
    ce_handler.reset_with_new_pams(
        {
            "em_ref_data": baseline,
            "em_ref_values": {"NOx_ref_CH4": 123.0, "CO_ref_O3": 456.0},
        }
    )
    ce_handler.methane_lifetime(0.1, 1751.0, 2001)
    ce_handler.conc["CH4"][1750] = ce_handler.conc_in.at[1750, "CH4"]
    ce_handler.tropospheric_ozone_forcing(1750)
    assert ce_handler.emission_references == {
        "NOx_ref_CH4": 123.0,
        "CO_ref_CH4": 30.0,
        "NMVOC_ref_CH4": 50.0,
        "NOx_ref_O3": 20.0,
        "CO_ref_O3": 456.0,
        "NMVOC_ref_O3": 60.0,
    }
    assert ce_handler.emission_reference_sources["NOx_ref_CH4"] == "em_ref_values"
    assert ce_handler.emission_reference_sources["CO_ref_CH4"] == "em_ref_data"
    pdt.assert_frame_equal(baseline, original)
    pdt.assert_frame_equal(ce_handler.emis, scenario)

    ce_handler.reset_with_new_pams({"em_ref_data": None, "em_ref_values": {}})
    ce_handler.methane_lifetime(0.1, 1751.0, 2001)
    assert ce_handler.emission_references["NOx_ref_CH4"] == scenario.at[2000, "NOx"]


def test_reference_file_and_dataframe_match(ce_handler, test_data_dir):
    path = os.path.join(test_data_dir, "ssp245_em_RCMIP.txt")
    data = input_handler.read_inputfile(path)
    ce_handler.reset_with_new_pams({"em_ref_file": path, "ref_yr": 2005})
    ce_handler.methane_lifetime(0.1, 1751.0, 2001)
    ce_handler.conc["CH4"][1750] = ce_handler.conc_in.at[1750, "CH4"]
    ce_handler.tropospheric_ozone_forcing(1750)
    expected = ce_handler.emission_references.copy()
    ce_handler.reset_with_new_pams({"em_ref_data": data, "ref_yr": 2005})
    ce_handler.methane_lifetime(0.1, 1751.0, 2001)
    ce_handler.conc["CH4"][1750] = ce_handler.conc_in.at[1750, "CH4"]
    ce_handler.tropospheric_ozone_forcing(1750)
    assert ce_handler.emission_references == expected
    assert set(ce_handler.emission_reference_sources.values()) == {"em_ref_data"}


def test_missing_references_are_not_taken_from_scenario(ce_handler):
    baseline = pd.DataFrame({"NOx": [5.0]}, index=[2000])
    ce_handler.reset_with_new_pams(
        {
            "em_ref_data": baseline,
            "em_ref_values": {"CO_ref_CH4": 1.0, "NMVOC_ref_CH4": 2.0},
        }
    )
    ce_handler.methane_lifetime(0.1, 1751.0, 2001)
    assert ce_handler.emission_references["NOx_ref_CH4"] == 5.0
    ce_handler.reset_with_new_pams({"em_ref_data": baseline, "em_ref_values": {}})
    with pytest.raises(ValueError, match="Missing column CO.*CO_ref_CH4"):
        ce_handler.methane_lifetime(0.1, 1751.0, 2001)


@pytest.mark.parametrize("value", [np.nan, np.inf, "3", True])
def test_invalid_reference_values_fail(ce_handler, value):
    ce_handler.reset_with_new_pams({"em_ref_values": {"NOx_ref_CH4": value}})
    with pytest.raises(ValueError, match="NOx_ref_CH4.*finite numeric"):
        ce_handler.methane_lifetime(0.1, 1751.0, 2001)


def test_missing_year_and_inactive_methane(ce_handler):
    ce_handler.reset_with_new_pams(
        {
            "lifetime_mode": "CONSTANT_12",
            "em_ref_data": pd.DataFrame({"NOx": [1.0]}, index=[2010]),
        }
    )
    ce_handler.methane_lifetime(0.1, 1751.0, 2001)
    assert not ce_handler.emission_references
    ce_handler.reset_with_new_pams({"lifetime_mode": "TAR"})
    with pytest.raises(ValueError, match="Missing year 2000.*NOx_ref_CH4"):
        ce_handler.methane_lifetime(0.1, 1751.0, 2001)


def test_emissions_alignment_is_checked(ce_handler):
    misaligned_emissions = ce_handler.emis.drop(index=1900)
    ih = input_handler.InputHandler(
        {
            "gaspam_data": ce_handler.df_gas,
            "concentrations_data": ce_handler.conc_in,
            "emissions_data": misaligned_emissions,
            "nat_ch4_data": ce_handler.nat_emis_ch4,
            "nat_n2o_data": ce_handler.nat_emis_n2o,
        }
    )
    with pytest.raises(ValueError, match="not aligned"):
        concentrations_emissions_handler.ConcentrationsEmissionsHandler(ih, {})
    ce_handler.emis = misaligned_emissions
    with pytest.raises(ValueError, match="not aligned"):
        ce_handler.reset_with_new_pams({})


def test_partial_values_fall_back_to_perturbed_scenario(ce_handler):
    ce_handler.reset_with_new_pams({"em_ref_values": {"NOx_ref_CH4": 42.0}})
    ce_handler.methane_lifetime(0.1, 1751.0, 2001)
    assert ce_handler.emission_references["NOx_ref_CH4"] == 42.0
    assert (
        ce_handler.emission_references["CO_ref_CH4"] == ce_handler.emis.at[2000, "CO"]
    )
    assert ce_handler.emission_reference_sources["CO_ref_CH4"] == "scenario emissions"


def test_direct_values_do_not_access_missing_source(ce_handler):
    ce_handler.reset_with_new_pams(
        {
            "em_ref_file": "not-a-real-file",
            "em_ref_values": {
                "NOx_ref_CH4": 1.0,
                "CO_ref_CH4": 2.0,
                "NMVOC_ref_CH4": 3.0,
            },
        }
    )
    ce_handler.methane_lifetime(0.1, 1751.0, 2001)
    assert ce_handler.emission_references["CO_ref_CH4"] == 2.0


def test_reference_file_units_are_checked(ce_handler, tmp_path):
    path = tmp_path / "references.txt"
    path.write_text(
        "Component NOx CO NMVOC\n"
        "Unit wrong Mt Mt\n"
        "Description total total total\n"
        "Reference test test test\n"
        "2000 1 2 3\n"
        "2010 4 5 6\n"
    )
    ce_handler.reset_with_new_pams({"em_ref_file": str(path)})
    with pytest.raises(ValueError, match="Incompatible units for NOx_ref_CH4"):
        ce_handler.methane_lifetime(0.1, 1751.0, 2001)


def test_reference_file_checks_only_columns_needed_by_each_calculation(
    ce_handler, tmp_path
):
    path = tmp_path / "references.txt"
    path.write_text(
        "Component NOx CO NMVOC\n"
        "Unit wrong Mt Mt\n"
        "Description total total total\n"
        "Reference test test test\n"
        "2000 1 2 3\n"
        "2010 4 5 6\n"
    )
    ce_handler.reset_with_new_pams(
        {"em_ref_file": str(path), "em_ref_values": {"NOx_ref_CH4": 42.0}}
    )
    ce_handler.methane_lifetime(0.1, 1751.0, 2001)
    assert ce_handler.emission_references["CO_ref_CH4"] == 2.0
    ce_handler.conc["CH4"][1750] = 700.0
    with pytest.raises(ValueError, match="Incompatible units for NOx_ref_O3"):
        ce_handler.tropospheric_ozone_forcing(1750)


@pytest.mark.parametrize("value", [0.0, -1.0, np.nan])
def test_ozone_reference_concentration_must_be_valid(ce_handler, value):
    ce_handler.conc_in.at[2010, "CH4"] = value
    ce_handler.conc["CH4"][1750] = 700.0
    with pytest.raises(ValueError, match="[Oo]zone reference CH4"):
        ce_handler.tropospheric_ozone_forcing(1750)


def test_ozone_concentration_reference_is_cached_until_reset(ce_handler):
    ce_handler.conc["CH4"][1750] = 700.0
    ce_handler.tropospheric_ozone_forcing(1750)
    reference = ce_handler._ozone_ch4_reference
    ce_handler.conc_in.at[2010, "CH4"] = -1.0
    ce_handler.conc["CH4"][1751] = 701.0
    ce_handler.tropospheric_ozone_forcing(1751)
    assert ce_handler._ozone_ch4_reference == reference

    ce_handler.reset_with_new_pams({})
    ce_handler.conc["CH4"][1750] = 700.0
    with pytest.raises(ValueError, match="Ozone reference CH4.*positive"):
        ce_handler.tropospheric_ozone_forcing(1750)


def test_direct_ozone_ch4_reference_works_without_concentration_year(ce_handler):
    ce_handler.conc_in = ce_handler.conc_in.drop(index=2010)
    ce_handler.reset_with_new_pams({"em_ref_values": {"CH4_ref_O3": 1800.0}})
    ce_handler.conc["CH4"][1750] = 700.0
    ce_handler.tropospheric_ozone_forcing(1750)
    assert ce_handler._ozone_ch4_reference == 1800.0

    ce_handler.reset_with_new_pams({"em_ref_values": {"CH4_ref_O3": 0.0}})
    ce_handler.conc["CH4"][1750] = 700.0
    with pytest.raises(ValueError, match="Ozone reference CH4.*positive"):
        ce_handler.tropospheric_ozone_forcing(1750)


def test_missing_scenario_reference_year_is_not_negative_indexed(ce_handler):
    ce_handler.reset_with_new_pams({"ref_yr": 1700})
    ce_handler.conc["CH4"][1750] = 700.0
    with pytest.raises(ValueError, match="Missing year 1700.*NOx_ref_O3"):
        ce_handler.tropospheric_ozone_forcing(1750)
