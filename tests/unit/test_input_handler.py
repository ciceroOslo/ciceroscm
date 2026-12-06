import os

import numpy as np
import pandas as pd
import pytest

from ciceroscm import input_handler


def test_check_inputfiles():
    cfg = {"gaspamfile": "definitely_not_a_valid_path"}
    with pytest.raises(FileNotFoundError):
        cfg = input_handler.check_inputfiles(cfg)
    cfg = {"nat_ch4_file": "definitely_not_a_valid_path"}
    cfg = input_handler.check_inputfiles(cfg)
    assert cfg["nat_ch4_file"] == os.path.join(
        os.getcwd(), "input_OTHER", "NATEMIS", "natemis_ch4.txt"
    )
    cfg = {"concentration_file": "also_not_a_valid_path"}
    with pytest.raises(FileNotFoundError):
        cfg = input_handler.check_inputfiles(cfg)


def test_read_components(test_data_dir):
    df_gas = input_handler.read_components(
        os.path.join(test_data_dir, "gases_v1RCMIP.txt")
    )
    print(df_gas.columns)
    assert df_gas.columns.tolist() == [
        "EM_UNIT",
        "CONC_UNIT",
        "BETA",
        "ALPHA",
        "TAU1",
        "TAU2",
        "TAU3",
        "NAT_EM",
        "SARF_TO_ERF",
    ]
    assert len(df_gas.index) == 46


def test_read_forc(test_data_dir):
    forc = input_handler.read_forc(os.path.join(test_data_dir, "CO2_1pros.txt"))
    assert isinstance(forc, np.ndarray)
    assert len(forc) == 736

    forc = input_handler.read_forc(os.path.join(test_data_dir, "AR6_ERF_1750-2019.csv"))
    assert isinstance(forc, pd.DataFrame)
    total = forc["total"].to_numpy()
    assert len(total) == 270
    assert total[1] == 0.2866421077706115


def test_get_data_and_more(test_data_dir):
    ih = input_handler.InputHandler(
        {
            "forc_file": os.path.join(test_data_dir, "CO2_1pros.txt"),
            "unicorn_emissions_file": os.path.join(test_data_dir, "CO2_1pros.txt"),
        }
    )
    forc = ih.get_data("forc")
    assert isinstance(forc, np.ndarray)
    assert len(forc) == 736
    assert ih.optional_pam("forc")
    assert not ih.optional_pam("made_up_pam")
    assert not ih.conc_run()
    with pytest.raises(KeyError, match="No user or default data for emissions"):
        ih.get_data("emissions")
    with pytest.raises(KeyError, match="No user or default data for unicorn_emissions"):
        ih.get_data("unicorn_emissions")


def test_get_reference_values_from_file_and_data(test_data_dir):
    emissions_file = os.path.join(test_data_dir, "ssp245_em_RCMIP.txt")
    concentrations_file = os.path.join(test_data_dir, "ssp245_conc_RCMIP.txt")
    gas_file = os.path.join(test_data_dir, "gases_vupdate_2022_AR6.txt")
    emissions = input_handler.read_inputfile(emissions_file)
    concentrations = input_handler.read_inputfile(concentrations_file)
    ih = input_handler.InputHandler(
        {
            "emissions_file": emissions_file,
            "concentrations_file": concentrations_file,
            "gaspam_file": gas_file,
        }
    )
    expected = {
        f"{species}_ref_{calculation}": emissions.at[year, species]
        for calculation, year in (("CH4", 2000), ("O3", 2005))
        for species in ("NOx", "CO", "NMVOC")
    }
    expected["CH4_ref_O3"] = concentrations.at[2005, "CH4"]
    assert ih.get_reference_values(ref_yr=2005) == expected

    data_handler = input_handler.InputHandler(
        {"emissions_data": emissions, "concentrations_data": concentrations}
    )
    assert data_handler.get_reference_values(ref_yr=2005) == expected
    assert data_handler.get_reference_values(
        ref_yr=2005, keys=["NOx_ref_O3"]
    ) == {"NOx_ref_O3": expected["NOx_ref_O3"]}


def test_get_reference_values_applies_perturbations_without_mutating_input():
    emissions = pd.DataFrame(
        {"NOx": [1.0, 4.0], "CO": [2.0, 5.0], "NMVOC": [3.0, 6.0]},
        index=[2000, 2010],
    )
    concentrations = pd.DataFrame({"CH4": [1800.0]}, index=[2010])
    original = emissions.copy(deep=True)
    ih = input_handler.InputHandler(
        {
            "emissions_data": emissions,
            "concentrations_data": concentrations,
            "perturb_em_data": pd.DataFrame(
                [{"component": "NOx", "year": 2000, "emission": 7.0}]
            ),
        }
    )
    references = ih.get_reference_values()
    assert references["NOx_ref_CH4"] == 8.0
    assert references["CH4_ref_O3"] == 1800.0
    pd.testing.assert_frame_equal(emissions, original)


def test_get_reference_values_requires_requested_concentration_year():
    ih = input_handler.InputHandler(
        {"concentrations_data": pd.DataFrame({"CH4": [1800.0]}, index=[2000])}
    )
    with pytest.raises(ValueError, match="Missing year 2010.*ozone reference CH4"):
        ih.get_reference_values(keys=["CH4_ref_O3"])


def test_read_volc_sun(test_data_dir):
    ih = input_handler.InputHandler(
        {
            "forc_file": os.path.join(test_data_dir, "CO2_1pros.txt"),
            "unicorn_emissions_file": os.path.join(test_data_dir, "CO2_1pros.txt"),
        }
    )

    # Testing volcano rf reading (12-column file -> 2D numpy)
    arr_volc = ih.read_data_on_year_row(
        os.path.join(test_data_dir, "meanVOLCmnd_ipcc_NH.txt")
    )
    assert arr_volc.shape == (351, 12)

    # Testing solar rf reading (single-column file -> 1D numpy)
    arr_sun = ih.read_data_on_year_row(os.path.join(test_data_dir, "solar_IPCC.txt"))
    assert arr_sun.shape == (351,)

    # Testing LUCalbedo rf reading (single-column file -> 1D numpy)
    arr_luc = ih.read_data_on_year_row(
        os.path.join(test_data_dir, "IPCC_LUCalbedo.txt")
    )
    assert arr_luc.shape == (351,)


def test_single_volc_series_used_for_both_hemispheres(test_data_dir):
    volc = np.full((351, 12), -0.5)
    ih = input_handler.InputHandler(
        {"sunvolc": 1, "rf_volc_data": volc, "rf_sun_data": np.zeros(351)}
    )
    assert np.array_equal(ih.get_data("rf_volc_n"), volc)
    assert np.array_equal(ih.get_data("rf_volc_s"), volc)


def test_gaspam_compatibility_check(test_data_dir):
    ih = input_handler.InputHandler(
        {
            "gaspam_file": os.path.join(test_data_dir, "gases_vupdate_2022_AR6.txt"),
            "emissions_file": os.path.join(test_data_dir, "ssp245_em_RCMIP.txt"),
            "concentrations_file": os.path.join(test_data_dir, "ssp245_conc_RCMIP.txt"),
        }
    )
    gaspam_testing = ih.get_data("gaspam")
    gaspam_testing.loc["CH4", "EM_UNIT"] = "Pg_C"
    gaspam_testing.loc["N2O", "CONC_UNIT"] = "NOUNIT"
    with pytest.raises(ValueError, match=r"Emissions file *"):
        input_handler.InputHandler(
            {
                "gaspam_data": gaspam_testing,
                "emissions_file": os.path.join(test_data_dir, "ssp245_em_RCMIP.txt"),
            }
        )
    with pytest.raises(ValueError, match=r"Concentrations file *"):
        input_handler.InputHandler(
            {
                "gaspam_data": gaspam_testing,
                "concentrations_file": os.path.join(
                    test_data_dir, "ssp245_conc_RCMIP.txt"
                ),
            }
        )


def test_read_forc_with_aerosol_pattern_effect(test_data_dir, tmpdir):
    # Case 1: CO2, BC, SO4_IND (SO4_IND has negative values)
    forc_csv_1 = tmpdir.join("forc_aero_basic.csv")
    forc_csv_1.write(
        "year,CO2,BC,SO4_IND\n"
        "2000,2.0,0.4,-0.8\n"
        "2001,3.0,0.3,-0.3\n"
        "2002,1.0,0.5,-0.5\n"
    )
    df1 = input_handler.read_forc(str(forc_csv_1))
    assert "w_aero" in df1.columns
    # w_aero = (|BC| + |SO4_IND|) / (|CO2| + |BC| + |SO4_IND|)
    expected_w_aero_1 = np.array(
        [
            (0.4 + 0.8) / (2.0 + 0.4 + 0.8),  # 1.2 / 3.2 = 0.375
            (0.3 + 0.3) / (3.0 + 0.3 + 0.3),  # 0.6 / 3.6 = 1/6
            (0.5 + 0.5) / (1.0 + 0.5 + 0.5),  # 1.0 / 2.0 = 0.5
        ]
    )
    np.testing.assert_allclose(df1["w_aero"].to_numpy(), expected_w_aero_1)

    # Case 2: CO2, BC, SO4_IND, OC_Asia, OC_Africa (all aerosol cols negative except BC)
    # OC_Asia and OC_Africa start with "OC" so they are picked up by aero_cols_reg
    forc_csv_2 = tmpdir.join("forc_aero_regional_oc.csv")
    forc_csv_2.write(
        "year,CO2,BC,SO4_IND,OC_Asia,OC_Africa\n"
        "2000,2.0,0.4,-0.8,-0.2,-0.1\n"
        "2001,3.0,0.3,-0.3,-0.15,-0.05\n"
        "2002,1.0,0.5,-0.5,-0.1,-0.1\n"
    )
    df2 = input_handler.read_forc(str(forc_csv_2))
    assert "w_aero" in df2.columns
    # w_aero = (|BC| + |SO4_IND| + |OC_Asia| + |OC_Africa|) / (|CO2| + |BC| + |SO4_IND| + |OC_Asia| + |OC_Africa|)
    expected_w_aero_2 = np.array(
        [
            (0.4 + 0.8 + 0.2 + 0.1) / (2.0 + 0.4 + 0.8 + 0.2 + 0.1),  # 1.5 / 3.5
            (0.3 + 0.3 + 0.15 + 0.05) / (3.0 + 0.3 + 0.3 + 0.15 + 0.05),  # 0.8 / 3.8
            (0.5 + 0.5 + 0.1 + 0.1) / (1.0 + 0.5 + 0.5 + 0.1 + 0.1),  # 1.2 / 2.2
        ]
    )
    np.testing.assert_allclose(df2["w_aero"].to_numpy(), expected_w_aero_2)

    # Case 3: same columns as Case 1 but w_aero is already present in the file;
    # read_forc should pass through the precalculated values unchanged.
    precalc_w_aero = expected_w_aero_1
    forc_csv_3 = tmpdir.join("forc_aero_precalc_w_aero.csv")
    forc_csv_3.write(
        f"year,CO2,BC,SO4_IND,w_aero\n"
        f"2000,2.0,0.4,-0.8,{precalc_w_aero[0]}\n"
        f"2001,3.0,0.3,-0.3,{precalc_w_aero[1]}\n"
        f"2002,1.0,0.5,-0.5,{precalc_w_aero[2]}\n"
    )
    df3 = input_handler.read_forc(str(forc_csv_3))
    assert "w_aero" in df3.columns
    np.testing.assert_allclose(df3["w_aero"].to_numpy(), precalc_w_aero)
