"""
Module to take care of reading in inputs
wither from files or as direct objects
"""

import logging
import os
from numbers import Real

import numpy as np
import pandas as pd

# from ._utils import check_numeric_pamset
from ._utils import cut_and_check_pamset
from .constants import AEROSOL_TRACERS
from .perturbations import perturb_emissions

LOGGER = logging.getLogger(__name__)

EMISSION_REFERENCE_KEYS = {
    f"{species}_ref_{calculation}": (species, calculation)
    for calculation in ("CH4", "O3")
    for species in ("NOx", "CO", "NMVOC")
}

default_data_dir = os.path.join(
    os.path.dirname(os.path.realpath(__file__)), "default_data"
)


def _reference_number(value, name):
    if isinstance(value, bool) or not isinstance(value, Real) or not np.isfinite(value):
        raise ValueError(f"{name} must be a finite numeric value")
    return value


def extract_emissions_references(emissions, ref_yr=2010, keys=None):
    """Extract emissions reference values by year from a DataFrame.

    ``keys`` can restrict extraction to individual reference names. CH4
    references use 2000 and O3 references use ``ref_yr``. Emissions must
    have unique year labels and the requested precursor columns.
    """
    if not isinstance(emissions, pd.DataFrame):
        raise ValueError("Reference emissions must be a pandas DataFrame")
    if not emissions.index.is_unique:
        raise ValueError("Reference emissions must have unique year labels")
    if not emissions.columns.is_unique:
        raise ValueError("Reference emissions must have unique column names")
    if keys is None:
        keys = EMISSION_REFERENCE_KEYS
    result = {}
    for key in keys:
        if key not in EMISSION_REFERENCE_KEYS:
            raise ValueError(f"Unknown emissions reference {key!r}")
        species, calculation = EMISSION_REFERENCE_KEYS[key]
        year = 2000 if calculation == "CH4" else ref_yr
        if year not in emissions.index:
            raise ValueError(f"Missing year {year} for emissions reference {key}")
        if species not in emissions.columns:
            raise ValueError(f"Missing column {species} for emissions reference {key}")
        result[key] = _reference_number(emissions.at[year, species], key)
    return result


def _ozone_ch4_reference(concentrations, ref_yr):
    if ref_yr not in concentrations.index:
        raise ValueError(f"Missing year {ref_yr} for ozone reference CH4 concentration")
    if "CH4" not in concentrations.columns:
        raise ValueError("Missing CH4 column for ozone reference concentration")
    value = _reference_number(concentrations.at[ref_yr, "CH4"], "ozone reference CH4")
    if value <= 0:
        raise ValueError("Ozone reference CH4 concentration must be positive")
    return value


def read_components(filename):
    """
    Read in components to be considered

    Read the gas_pam files and rename a few headers to
    make it easier to use

    Parameters
    ----------
    filename : int
            path to gaspamfile

    Returns
    -------
    pandas.Dataframe
        Dataframe with gases, and various info on them
    """
    df_gas = pd.read_csv(filename, sep=r"\s+", index_col=0)
    df_gas.rename(
        columns={"TAU1(YEARS)": "TAU1", "NATURAL_EMISSIONS": "NAT_EM"}, inplace=True
    )
    return df_gas


def read_natural_emissions(filename, component, startyear=1750, endyear=2500):
    """
    Read in single column natural emissions file

    A natural emissions file with data on a single column is read in
    to a pandas Dataframe. A an index of corresponding years is
    generated and added. Data in input is assumed to be yearly.

    Parameters
    ----------
    filename : str
               path to file with emissions
    component : str
                Name of component the emissions are for
    startyear: int
               Startyear for emissions
    endyear : int
              Endyear for emissions

    Returns
    -------
    pd.Dataframe
                Dataframe of natural emissions for component with years as index
    """
    df_natemis = pd.read_csv(filename, header=None, names=[component], index_col=False)
    df_natemis["year"] = np.arange(startyear, endyear + 1)
    df_natemis = df_natemis.set_index("year")
    return df_natemis


def read_inputfile(input_file, cut_years=False, year_start=1750, year_end=2100):
    """
    Read input from emissions or concentrations file

    Parameters
    ----------
    input_file : str
              Path to file to be read in
    cut_years : bool
             If unused years are to be cut, this option should
             be set to True, default is False
    year_start : int
             Start year for relevant input, default is 1750
    year_end : int
             End year for relevant input, default is 2100

    Returns
    -------
    pandas.Dataframe
        Dataframe with the intput from the file, possibly cut
        to relevant years
    """
    df_input = pd.read_csv(input_file, sep=r"\s+", index_col=0, skiprows=[1, 2, 3])
    if cut_years:
        min_year = df_input.index[0]
        max_year = df_input.index[-1]
        cut_rows = [*range(min_year, year_start), *range(year_end + 1, max_year + 1)]
        df_input.drop(index=cut_rows, inplace=True)
    return df_input


def check_inputfiles(cfg):
    """
    Check whether input files are present or not

    Checking configuration dictionary to see whether
    it necessary files for concentrations or
    emissions run are present.
    If natural emissions files are not found in cfg,
    standard file location is used.

    Parameters
    ----------
    cfg : dict
       Configurations dictionary which should contain
       locations of necessary files.

    Returns
    -------
    dict
        cfg possible augmented with standard locations
        for natural emissions files

    Raises
    ------
    FileNotFoundError
         If files are not found
    """
    with_defaults = ["nat_ch4_file", "nat_n2o_file"]
    for key in cfg:
        if key[-4:] == "file":
            if not os.path.exists(cfg[key]):
                if key not in with_defaults:
                    raise FileNotFoundError(f"Input file {key} not found at {cfg[key]}")
                fname = f"natemis_{key.split('_')[1]}.txt"
                cfg[key] = os.path.join(os.getcwd(), "input_OTHER", "NATEMIS", fname)
    return cfg


def read_forc(forc_file):
    """
    Read in forcing from forc_file

    Read in forcing file to dataframe, couple of options
    depending on file formatting

    Parameters
    ----------
    forc_file : str
             Full path of forcing file to be read

    Returns
    -------
    ndarray
           Forcing data, or possibly a  pandas.Dataframe if
           data is organized in several components

    """
    components = False
    with open(forc_file, "r", encoding="utf8") as fread:
        first_line = fread.readline()
        if first_line[:4].lower() == "year":
            components = True
    if not components:
        df_forc = np.loadtxt(forc_file)
    else:
        # Decide on formatting for this
        df_forc = pd.read_csv(forc_file, index_col=0)
        if "total" not in df_forc.columns:
            if "FORC_NH" in df_forc.columns and "FORC_SH" in df_forc.columns:
                df_forc["total"] = df_forc[["FORC_NH", "FORC_SH"]].mean()
            else:
                df_forc["total"] = df_forc[list(df_forc)].sum(axis=1)
                df_forc["FORC_NH"] = df_forc["total"]
                df_forc["FORC_SH"] = df_forc["total"]

        # Pattern-mediated feedback precomputation: when the
        # forcing file carries per-agent columns matching AEROSOL_TRACERS
        # we precompute the magnitude-weighted aerosol fraction
        # w_aero(t) = |F_aero| / sum_j |F_j| as a column. Forcing files
        # without per-agent decomposition simply omit it; the driver
        # falls back to w_aero = 0 (no pattern-effect modulation).
        if "w_aero" not in df_forc.columns:
            aero_cols = [c for c in AEROSOL_TRACERS if c in df_forc.columns]
            aero_cols_reg = [
                c for c in df_forc.columns if c[:2] in ["SO", "BC", "OC", "BM"]
            ]
            for c in aero_cols_reg:
                if c not in aero_cols:
                    aero_cols.append(c)
            agent_cols = [
                c for c in df_forc.columns if c not in ("total", "FORC_NH", "FORC_SH")
            ]
            if aero_cols and agent_cols:
                f_aero_mag = df_forc[aero_cols].abs().sum(axis=1)
                f_abs_total = df_forc[agent_cols].abs().sum(axis=1)
                df_forc["w_aero"] = (f_aero_mag / f_abs_total).where(
                    f_abs_total > 0, 0.0
                )
    return df_forc


def read_csv_no_index_col(filename):
    """
    Read input with pandas with no index column

    A method to wrap pandas.read_csv to have index_col = None
    so it can be called as a standard read in method for
    InputHandler.get_data

    Parameters
    ----------
    filename : str
              Path to file to be read in

    Returns
    -------
    pandas.Dataframe
        Dataframe with the intput from the file, possibly cut
        to relevant years
    """
    return pd.read_csv(filename, index_col=None)


class InputHandler:
    """
    Class to handle input sources of different kinds
    and taking care of how to get the correct input
    data
    """

    def __init__(self, cfg):
        """
        Initialise input handler

        Parameters
        ----------
        cfg : dict
           configurations such as input file locations
           Whether run is concentration run, if perturbations
           should be included etc.

        Raises
        ------
        FileNotFoundError
            If forcing file is not found when forcing run is chosen
        """
        self.read_methods = {
            "forc": read_forc,
            "gaspam": read_components,
            "nat_ch4": [read_natural_emissions, "CH4"],
            "nat_n2o": [read_natural_emissions, "N2O"],
            "concentrations": [
                read_inputfile,
                True,
                1750,
                2100,
            ],
            "emissions": self.read_emissions,
            "em_ref": read_inputfile,
            "perturb_em": read_csv_no_index_col,
            "perturb_forc": pd.read_csv,
            "rf_luc": self.read_data_on_year_row,
            "rf_sun": self.read_data_on_year_row,
            "rf_volc_n": self.read_data_on_year_row,
            "rf_volc_s": self.read_data_on_year_row,
        }
        used = {
            "sunvolc": 0,
            "conc_run": False,
            "idtm": 24,
        }
        for key in self.read_methods:
            used[f"{key}_file"] = 0
            used[f"{key}_data"] = 0
        # single volcanic series used for both hemispheres
        used["rf_volc_file"] = 0
        used["rf_volc_data"] = 0
        self.cfg = cut_and_check_pamset(
            {
                "nystart": 1750,
                "nyend": 2100,
                "emstart": 1850,
                "carbon_cycle_model": "default",
                "thermal_model": "default",
            },
            cfg,
            used=used,
            cut_warnings=True,
        )
        self.read_methods["concentrations"] = [
            read_inputfile,
            True,
            self.cfg["nystart"],
            self.cfg["nyend"],
        ]
        self.set_sun_volc_luc_defaults()

        for nat_emis in ["nat_ch4", "nat_n2o"]:
            if not self.optional_pam(nat_emis) and self.optional_pam("gaspam"):
                self.cfg[f"{nat_emis}_data"] = self.get_flat_natural_emissions(
                    nat_emis.split("_")[1].upper()
                )

        check_inputfiles(self.cfg)
        self.check_gaspam_compatibility()

    def check_gaspam_compatibility(self, em_ref_species=None):
        """
        Perform light compatibility check between data in
        gaspam file and in emissions and concentrations data

        Can only be performed if the InputHandler instance
        has access to gaspam data of some sort and paths to
        emissions and concentrations data files

        Parameters
        ----------
        em_ref_species : dict, optional
            Reference names mapped to the species needed from an
            ``em_ref_file``. Only those species are checked.
        """
        if "gaspam_file" in self.cfg or "gaspam_data" in self.cfg:
            df_gas = self.get_data("gaspam").drop(
                index=[
                    "LANDUSE",
                    "OTHER",
                    "SO4_IND",
                    "TROP_O3",
                    "STRAT_O3",
                    "STRAT_H2O",
                    "BMB_AEROS",
                ]
            )
            if em_ref_species and "em_ref_file" in self.cfg:
                ref_file = self.cfg["em_ref_file"]
                units = pd.read_csv(ref_file, sep=r"\s+", index_col=0, nrows=1)
                for key, species in em_ref_species.items():
                    if species in units.columns:
                        if "Unit" not in units.index:
                            raise ValueError(
                                f"Missing Unit row in emissions reference file {ref_file}"
                            )
                        if units.at["Unit", species] != df_gas.at[species, "EM_UNIT"]:
                            raise ValueError(
                                f"Incompatible units for {key} in {ref_file}"
                            )

            if "emissions_file" in self.cfg:
                em_header = pd.read_csv(
                    self.cfg["emissions_file"], sep=r"\s+", index_col=0, nrows=1
                ).drop(columns=["CO2.1"])
                if not set(df_gas.index).issubset(set(em_header.columns)):
                    LOGGER.warning(
                        "The emissions dataset does not contain emissions for all gaspam specied"
                    )
                    LOGGER.info(  # pylint: disable=logging-fstring-interpolation
                        f"Missing species {set(df_gas.index) - set(em_header.columns)}"
                    )
                    return
                em_header_check = em_header[df_gas.index]
                if (
                    em_header_check.loc["Unit", :].to_list()
                    != df_gas["EM_UNIT"].to_list()
                ):
                    raise ValueError(
                        f"Emissions file {self.cfg['emissions_file']} has incompatible units to that of the chosen gaspam file \n Please use compatible emissions"
                    )

            if ("concentrations_file" in self.cfg) and (
                "gaspam_file" in self.cfg or "gaspam_data" in self.cfg
            ):
                conc_header = pd.read_csv(
                    self.cfg["concentrations_file"], sep=r"\s+", index_col=0, nrows=1
                )
                df_gas = df_gas.drop(
                    index=list(set(df_gas.index) - set(conc_header.columns))
                )
                conc_header_check = conc_header[df_gas.index]
                if (
                    conc_header_check.loc["Unit", :].to_list()
                    != df_gas["CONC_UNIT"].to_list()
                ):
                    raise ValueError(
                        f"Concentrations file {self.cfg['concentrations_file']} has incompatible units to that of the chosen gaspam file \n Please use compatible emissions"
                    )

    def get_flat_natural_emissions(self, component):
        """
        Read flat natural emissions from gaspam_file
        if natural emissions are not provided as file or data

        Parameters
        ----------
        component : str
                    String to denote the component, should be
                    N2O or CH4

        Returns
        -------
        pd.Dataframe
                Dataframe of natural emissions for component with years as index
        """
        df_gas = self.get_data("gaspam")
        value = df_gas.at[component, "NAT_EM"]
        years = np.arange(self.cfg["nystart"], self.cfg["nyend"] + 1)
        return pd.DataFrame(data={component: np.ones(len(years)) * value}, index=years)

    def set_sun_volc_luc_defaults(self):
        """
        Set default values for landuse change, solar and
        volcanic data
        """
        if "rf_luc_file" not in self.cfg and "rf_luc_data" not in self.cfg:
            self.cfg["rf_luc_file"] = os.path.join(
                default_data_dir, "IPCC_LUCalbedo.txt"
            )

        if ("sunvolc", 1) in self.cfg.items():
            # Possibly change to allow for other files
            # And for SH to differ from NH
            if "rf_sun_file" not in self.cfg and "rf_sun_data" not in self.cfg:
                self.cfg["rf_sun_file"] = os.path.join(
                    default_data_dir, "solar_IPCC.txt"
                )
            volc_options = [
                "rf_volc_file",
                "rf_volc_data",
                "rf_volc_n_file",
                "rf_volc_s_file",
                "rf_volc_n_data",
                "rf_volc_s_data",
            ]
            intersection = [i for i in volc_options if i in self.cfg]
            if not intersection:
                self.cfg["rf_volc_n_file"] = os.path.join(
                    default_data_dir, "meanVOLCmnd_ipcc_NH.txt"
                )
                self.cfg["rf_volc_s_file"] = os.path.join(
                    default_data_dir, "meanVOLCmnd_ipcc_NH.txt"
                )
            elif "rf_volc_file" in self.cfg:
                self.cfg["rf_volc_n_file"] = self.cfg["rf_volc_file"]
                self.cfg["rf_volc_s_file"] = self.cfg["rf_volc_file"]
            elif "rf_volc_data" in self.cfg:
                self.cfg["rf_volc_n_data"] = self.cfg["rf_volc_data"]
                self.cfg["rf_volc_s_data"] = self.cfg["rf_volc_data"]
        else:
            nrows = self.cfg["nyend"] - self.cfg["nystart"] + 1
            self.cfg["rf_volc_n_data"] = np.zeros((nrows, 12))
            self.cfg["rf_volc_s_data"] = self.cfg["rf_volc_n_data"]
            self.cfg["rf_sun_data"] = np.zeros(nrows)

    def get_rf_type(self):
        """
        Check if this is rf_run

        Checking if an input key with rf_run info
        is contained in the configuration set, i.e.
        the dataset is an rf_run

        Returns
        -------
        bool
            Whether this is rf_run or not
        """
        rf_type = False
        if "forc_file" in self.cfg or "forc_data" in self.cfg:
            rf_type = True
        return rf_type

    def get_data(self, what):
        """
        Get data from file or sent directly as data

        Method that according to what is looked for
        searches the configuration set self.cfg for
        a parameter that has the same name with _file
        at the end, and if so, looks up the correct
        read in method for that file, or if for
        a parameter with the name with _data at the end,
        in which case it returns that dataset.
        If there is no reading method when name_file
        is present, or if there is no name_file or
        name_data in configurations, then a KeyError
        is raised.

        Parameters
        ----------
        what : str
             what is being looked for, such as emissions,
             concentrations, gaspam etc.

        Returns
        -------
               Dataframe or numpyarray

        Raises
        ------
        KeyError
               If data for what is named is not in configurations
               or if there is no read_method for a file to be read
        """
        if f"{what}_file" in self.cfg:
            if what not in self.read_methods:
                raise KeyError(f"No reading method available for {what}_file")
            if isinstance(self.read_methods[f"{what}"], list):
                return self.read_methods[f"{what}"][0](
                    self.cfg[f"{what}_file"], *self.read_methods[f"{what}"][1:]
                )
            return self.read_methods[f"{what}"](self.cfg[f"{what}_file"])
        if f"{what}_data" in self.cfg:
            data = self.cfg[f"{what}_data"]
            # Year-row inputs (rf_sun / rf_luc / rf_volc_n / rf_volc_s) are
            # contracted to return numpy directly; coerce user-supplied
            # DataFrames to match the file-path shape (1D for the single-
            # column solar / LUC series, 2D for the multi-column volcanic
            # data so downstream .mean(axis=1) still works).
            if what in ("rf_sun", "rf_luc"):
                if isinstance(data, pd.DataFrame):
                    # Only the first column holds the series, as before
                    data = data.iloc[:, 0]
                data = np.asarray(data).reshape(-1)
            elif what in ("rf_volc_n", "rf_volc_s"):
                if isinstance(data, pd.DataFrame):
                    data = data.to_numpy()
                arr = np.asarray(data)
                data = arr[:, None] if arr.ndim == 1 else arr
            return data
        raise KeyError(f"No user or default data for {what}")

    def get_reference_values(self, ref_yr=2010, keys=None):
        """Extract reusable references from the handler's run inputs.

        Methane emissions references use 2000; ozone emissions and CH4
        concentration references use ``ref_yr``. Configured emissions
        perturbations are applied to a copy before extracting references.
        ``keys`` optionally restricts the references returned.
        """
        all_keys = (*EMISSION_REFERENCE_KEYS, "CH4_ref_O3")
        if keys is None:
            keys = all_keys
        else:
            keys = tuple(keys)
        unknown = set(keys) - set(all_keys)
        if unknown:
            raise ValueError(f"Unknown references: {sorted(unknown)}")
        result = {}
        emissions_keys = [key for key in keys if key in EMISSION_REFERENCE_KEYS]
        if emissions_keys:
            emissions = self.get_data("emissions")
            if self.optional_pam("perturb_em"):
                emissions = emissions.copy()
                perturb_emissions(self, emissions)
            result.update(
                extract_emissions_references(emissions, ref_yr, emissions_keys)
            )
        if "CH4_ref_O3" in keys:
            result["CH4_ref_O3"] = _ozone_ch4_reference(
                self.get_data("concentrations"), ref_yr
            )
        return result

    def read_emissions(self, filename):
        """
        Read in emission from file

        Method to read in emissions data file by
        calling read_inputfile method and renaming
        CO2 columns

        Parameters
        ----------
        filename : str
             path to emission file to be read in

        Returns
        -------
               pandas.Dataframe
        """
        emis = read_inputfile(
            filename,
            cut_years=True,
            year_start=self.cfg["nystart"],
            year_end=self.cfg["nyend"],
        )
        emis.rename(columns={"CO2": "CO2_FF", "CO2.1": "CO2_AFOLU"}, inplace=True)
        return emis

    def conc_run(self):
        """
        Check if configurations includes conc_run option

        Checking if configurations includes conc_run option
        If included, its value is returned, otherwise False
        is returned

        Returns
        -------
        bool
            Whether this is rf_run or not
        """
        if "conc_run" in self.cfg:
            return self.cfg["conc_run"]
        return False

    def thermal_model(self, cfg):
        """
        Check if thermal model is set

        Check if configurations include a setting for the thermal model
        If they do, return the value, otherwise return False

        Returns
        -------
        str
            'default' if thermal model is not in configurations
            the name of the thermal model if it is
        """
        if "thermal_model" in cfg:
            return cfg["thermal_model"]
        return "default"

    def carbon_model(self, cfg):
        """
        Check if carbon cycle model is set

        Check if configurations include a setting for the carbon cycle model
        If they do, return the value, otherwise return default

        Returns
        -------
        str
            'default' if carbon cycle model model is not in configurations
            The name of the carbon cycle model if it is
        """
        if "carbon_cycle_model" in cfg:
            return cfg["carbon_cycle_model"]
        return "default"

    def optional_pam(self, which):
        """
        Check if data that can be sent optionally is included

        Checking if an input key for an optionally input data
        is found in the configurations either as file or data
        This could be perturb_em, pertub_forc or forc

        Parameters
        ----------
        which : str
               Type of data to be checked for. This could be
               perturb_em, perturb_forc or forc

        Returns
        -------
        bool
            Whether this is rf_run or not
        """
        return bool(f"{which}_file" in self.cfg or f"{which}_data" in self.cfg)

    def read_data_on_year_row(self, volc_datafile):
        """
        Read in data from file with no headers

        Read in data from file with no headers where
        each year is a row. Typically this is the format for
        volcano and solar data. The years are taken to be
        the years from the defined startyear and endyear.

        The result is returned as a numpy array (1D for single-column files
        such as solar / LUC, 2D for multi-column files such as the volcanic
        per-month data) rather than a pandas DataFrame — the consumer
        positionally indexes by ``(yr - nystart)``, so the DataFrame layer
        was only ever immediately discarded by the caller.

        Parameters
        ----------
        volc_datafile : str
                     Path of file to be read

        Returns
        -------
        numpy.ndarray
                        Array containing the data with rows indexed by
                        ``(yr - nystart)``. Shape ``(N,)`` for single-column
                        files, ``(N, ncols)`` otherwise.
        """
        nrows = self.cfg["nyend"] - self.cfg["nystart"] + 1
        skiprows = max(self.cfg["nystart"] - 1750, 0)
        return np.loadtxt(volc_datafile, skiprows=skiprows, max_rows=nrows)
