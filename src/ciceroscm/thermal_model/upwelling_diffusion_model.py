"""
Energy budget upwelling diffusion model
"""

import logging

import numpy as np
from scipy.linalg.lapack import get_lapack_funcs

# TODO Go over and move additional constants to ciceroscm/constants.py
from ..constants import DAY_YEAR, SEC_DAY, WATER_DENSITY, WATER_HEAT_CAPACITY
from ._udm_kernel import NUMBA_DEFAULT, OUT_KEYS, run_years
from .abstract_thermal_model import AbstractThermalModel

LOGGER = logging.getLogger(__name__)

# Bind the LAPACK tridiagonal solver (?gtsv) once; double precision is used
# throughout the ocean energy budget.
_GTSV = get_lapack_funcs("gtsv", (np.empty(1, dtype=np.float64),))


def _band(a_array, b_array, c_array, d_array):
    """
    Calculate band

    Parameters
    ----------
    a_array : np.ndarray
              a_array through ocean layers
    b_array : np.ndarray
              b_array through ocean layers
    c_array : np.ndarray
              c_array through ocean layers
    d_array : np.ndarray
               d_array through ocean layers

    Returns
    -------
    np.ndarray
             band value through ocean layers
    """
    # Tridiagonal (1,1)-banded solve via LAPACK ?gtsv. Faster than
    # scipy.linalg.solve_banded (specialised tridiagonal routine, no
    # array-API validation wrapper) and bit-identical. Diagonals map as
    # sub=a[:-1], main=b, super=c[1:]; ?gtsv returns (du2, d, du, x, info)
    # without overwriting the inputs, so the solution is element [3].
    return _GTSV(a_array[:-1], b_array, c_array[1:], d_array)[3]


def check_pamset(pamset):
    """
    Check that parameterset has necessary values for run

    Check that parameterset has necessary values for run
    Otherwise set to default values which are defined here

    Parameters
    ----------
    pamset : dict
          Dictionary of parameters to define the physics
          of the run

    Returns
    -------
    dict
        Updated pamset with default values used where necessary
    """
    pamset["rakapa"] = 1.0e-4 * pamset["akapa"]
    pamset["rlamda"] = 1.0 / pamset["lambda"]
    pamset["dt"] = 1 / pamset["ldtime"] * SEC_DAY * DAY_YEAR
    rho = 1.03
    htcpty = 0.955
    cnvrt = 0.485
    pamset["c1"] = rho * htcpty * cnvrt * 100.0 * SEC_DAY
    pamset["fnx"] = (
        pamset["rlamda"] + pamset["foan"] * pamset["rlamdo"] + pamset["ebbeta"]
    )
    pamset["fsx"] = (
        pamset["rlamda"] + pamset["foas"] * pamset["rlamdo"] + pamset["ebbeta"]
    )
    pamset["fnso"] = pamset["foan"] / pamset["foas"]
    return pamset


class UpwellingDiffusionModel(
    AbstractThermalModel
):  # pylint: disable=too-many-instance-attributes
    """
    Class to handle energy budget upwelling and downwelling

    Attributes
    ----------
    pamset : dict
             Normalized parameter dictionary for the thermal model,
             including derived coefficients such as ``rlamda`` and
             timestep-related values.
    dz : np.ndarray
           Ocean-layer thicknesses, with the mixed layer in the first
           element and fixed deep-ocean layers below.
    varrying : dict
               Dictionary of per-run and per-substep solver
               coefficients used during the energy-budget updates.
    tn : np.ndarray
           Northern-hemisphere ocean temperature anomaly profile.
    ts : np.ndarray
           Southern-hemisphere ocean temperature anomaly profile.
    prev_values : dict
                Values carried between yearly calls, including the
                previous hemispheric forcings and global mean
                surface-temperature anomaly.
    dtempprev : float
                Global mean surface-temperature anomaly from the
                previous timestep.
    gamn, gams : float
            Hemispheric coupling factors derived from the current
            feedback and ocean-exchange parameters.
     _coeff_c1, _coeff_a0, _coeff_a_mid, _coeff_c2 : float or np.ndarray
            Precomputed tridiagonal coefficient terms used when building
            the implicit ocean solver matrices.
    _coeff_inv_dz0, _coeff_inv_dz1, _coeff_inv_dz_mid,
    _coeff_inv_dz_last : float or np.ndarray
            Cached inverse layer thickness factors used in coefficient
            assembly.
    _eb_deep_fac_n, _eb_deep_fac_s : np.ndarray
            Precomputed deep-ocean diffusion factors for the northern
            and southern hemisphere energy-budget substeps.
    """

    thermal_model_required_pamset = {
        "rlamdo": 15.0,
        "akapa": 0.66,
        "cpi": 0.21,
        "W": 2.2,
        "beto": 6.9,
        "threstemp": 7.0,
        "lambda": 0.61,  # Climate sensitivity parameter (K per W/m^2);
        # the inverse of the Gregory feedback. The internal feedback
        # coefficient that multiplies T in the TOA balance is
        # rlamda = 1.0 / lambda (W m^-2 K^-1).
        "mixed": 107.0,  # Mixed layer depth (m)
        "foan": 0.61,  # Northern hemisphere ocean area fraction
        "foas": 0.81,  # Southern hemisphere ocean area fraction
        "ebbeta": 0.0,
        "lm": 40,  # Number of ocean layers
        "ldtime": 12,  # Number of time steps per year
        "ocean_efficacy": 1.0,  # Efficacy of deep ocean heat uptake
        # Pattern-mediated feedback sensitivity. lambda_eff(t)
        # = lambda_0 + delta_lambda_aero * w_aero(t). Default 0.0 = off.
        "delta_lambda_aero": 0.0,
        "delta_lambda_pdo": 0.0,  # Additional constant feedback shift for PDO pattern
        "pdo_efficacy_scale": 0.0,  # Additional efficacy scaling factor tied to PDO index
    }

    output_dict_default = {
        "RIB_glob": "RIB",
        "RIB_N": "RIBN",
        "RIB_S": "RIBS",
        "dT_glob": "dtemp",
        "dT_NH": "dtempnh",
        "dT_SH": "dtempsh",
        "dT_glob_air": "dtemp_air",
        "dT_NH_air": "dtempnh_air",
        "dT_SH_air": "dtempsh_air",
        "dT_glob_sea": "dtemp_sea",
        "dT_NH_sea": "dtempnh_sea",
        "dT_SHsea": "dtempsh_sea",
        "OHC700": "OHC700",
        "OHCTOT": "OHCTOT",
        "anomalous_radiation": "anomalous_radiation",
        "dynamic_lambda": "dynamic_lambda",
    }

    def __init__(self, params=None):
        """
        Intialise

        Setting up heights first, then starting up empty dict and
        arrays , and some starting values

        Parameters
        ----------
        params : dict
              Physical parameters to define the instance. May also hold
              ``use_numba``: True steps the ocean with the numba kernel,
              False with the numpy implementation. Both give bit-identical
              results; the default is the kernel when numba is installed.
        """
        use_numba = None if params is None else params.get("use_numba")
        self.use_numba = NUMBA_DEFAULT if use_numba is None else bool(use_numba)
        if params is not None:
            params = {k: v for k, v in params.items() if k != "use_numba"}
        super().__init__(params)
        self.pamset = check_pamset(self.pamset)

        self.pdo_index_data = None
        if params is not None and "pdo_index_data" in params:
            self.pdo_index_data = params["pdo_index_data"]
        if self.pdo_index_data is not None and (
            np.ndim(self.pdo_index_data) != 2
            or np.shape(self.pdo_index_data)[1] != self.pamset["ldtime"]
        ):
            raise ValueError(
                f"pdo_index_data must have {self.pamset['ldtime']} columns "
                f"(one per ldtime step), got shape {np.shape(self.pdo_index_data)}"
            )
        self.pdo_index = 0.0  # Initialize PDO index; will be updated in energy_budget if data is provided
        self._applied_feedback_state = (self.pamset["rlamda"], 0.0)
        # Setting up dz height difference between ocean layers
        self.dz = np.ones(self.pamset["lm"]) * 100.0
        self.dz[0] = self.pamset["mixed"]
        self.varrying = {}
        self._precompute_coeff_constants()

        self.setup_ebud()

        # Intialising temperature values
        self.tn = np.zeros(self.pamset["lm"])
        self.ts = np.zeros(self.pamset["lm"])
        # Dict of values to keep from one year to the next
        self.prev_values = {
            "fn": 0.0,
            "fs": 0.0,
            "dtemp": 0.0,
        }
        self.dtempprev = 0.0
        self._kernel = self._kernel_args()

    # ------------------------------------------------------------------
    # Pattern-mediated feedback capability.
    # ``pamset["lambda"]`` is the climate-sensitivity parameter (K per
    # W/m^2); the Gregory feedback that multiplies T in the TOA balance
    # is ``rlamda = 1 / lambda`` (W m^-2 K^-1). The driver works in
    # Gregory units, so the conversion lives here.
    # ------------------------------------------------------------------
    def get_feedback_gregory(self):
        """Return the current feedback coefficient (W m^-2 K^-1)."""
        return self.pamset["rlamda"]

    def set_feedback_gregory(self, w_aero):
        """Update the feedback coefficient and refresh derived quantities.

        Updates ``rlamda`` and the cached ``fnx``/``fsx`` parameters,
        then calls ``setup_ebud`` so that ``gamn``, ``gams`` and the
        per-step solver coefficients in ``self.varrying`` are
        consistent with the new feedback before the next
        ``energy_budget`` call.
        """
        lambda_eff = (
            1.0 / self.pamset["lambda"]
            + w_aero * self.pamset["delta_lambda_aero"]
            + self.pamset["delta_lambda_pdo"] * self.pdo_index
        )
        efficacy_pdo = self.pamset["pdo_efficacy_scale"] * self.pdo_index
        # Only rebuild the solver coefficients if something actually changed,
        # so that returning to a zero PDO index also resets the feedback
        if (lambda_eff, efficacy_pdo) == self._applied_feedback_state:
            return
        self._applied_feedback_state = (lambda_eff, efficacy_pdo)
        self.pamset["rlamda"] = lambda_eff
        self.pamset["fnx"] = (
            lambda_eff
            + self.pamset["foan"] * self.pamset["rlamdo"]
            + self.pamset["ebbeta"]
        )
        self.pamset["fsx"] = (
            lambda_eff
            + self.pamset["foas"] * self.pamset["rlamdo"]
            + self.pamset["ebbeta"]
        )
        self.setup_ebud()

    def get_gam_and_fro_factor_ns(self, northern_hemisphere):
        """
        Get correct gam and fro variables

        Get correct gam and fro variables depending on
        whether Northern or Southern hemisphere is
        considered

        Parameters
        ----------
        northern_hemisphere : bool
                           Whether northern or southern hemisphere
                           is being considered

        Returns
        -------
        float
             The correct gam_fro_factor
        """
        blm = self.pamset["ebbeta"] / self.pamset["rlamdo"]
        if northern_hemisphere:
            gam1 = self.gamn
            gam2 = self.gams
            fro1 = self.pamset["foan"]
        else:
            gam1 = self.gams
            gam2 = self.gamn
            fro1 = self.pamset["foas"]
        factor = (
            self.pamset["rlamdo"]
            * (1.0 - fro1 * gam2 / (gam2 * gam1 - blm * blm))
            * self.pamset["dt"]
            / (self.pamset["c1"] * self.dz[0])
        )
        return factor

    def _precompute_coeff_constants(self):
        """Precompute the wcfac/gam-independent parts of the coeff arrays.

        ``coeff`` is called once per hemisphere per energy-budget substep, so
        the parts of a/b/c that depend only on run-constant geometry
        (``dz``, ``rakapa``, ``dt``) are hoisted here. Only the
        ``wcfac``- and ``gam_fro_fac``-dependent terms are recomputed per call.
        ``dz``, ``rakapa`` and ``dt`` never change after construction, so this
        is safe to compute once.
        """
        lm = self.pamset["lm"]
        dz = self.dz
        rakapafac = 2.0 * self.pamset["rakapa"] * self.pamset["dt"]

        self._coeff_c1 = -rakapafac / (dz[0] * dz[1])
        self._coeff_a0 = -rakapafac / (dz[1] ** 2)
        self._coeff_a_mid = -rakapafac / (dz[2:] * (dz[1 : lm - 1] + dz[2:]))
        self._coeff_c2 = -rakapafac / (dz[1 : lm - 1] * (dz[1 : lm - 1] + dz[2:]))
        self._coeff_inv_dz0 = 1.0 / dz[0]
        self._coeff_inv_dz1 = 1.0 / dz[1]
        self._coeff_inv_dz_mid = 1.0 / dz[1 : lm - 1]
        self._coeff_inv_dz_last = 1.0 / dz[lm - 1]

        # Deep-layer diffusion factors for the energy_budget substep loop.
        # ``beto``/``dt``/``c1``/``fnso`` and ``dz`` are run-constant, so the
        # per-layer factor is hoisted out of the per-substep loop. Kept as the
        # exact expression order from energy_budget so output is bit-identical.
        self._eb_deep_fac_n = (
            self.pamset["beto"]
            * self.pamset["dt"]
            / (self.pamset["c1"] * dz[1 : lm - 1])
        )
        self._eb_deep_fac_s = (
            self.pamset["fnso"]
            * self.pamset["beto"]
            * self.pamset["dt"]
            / (self.pamset["c1"] * dz[1 : lm - 1])
        )

    def coeff(self, wcfac, gam_fro_fac):
        """
        Calculate a, b c coefficient arrays for hemisphere

        This method has been changed since the fortran version
        to have the coefficients a be the coefficients for the
        layer underneath, b be the coefficient for current layer
        and c be the coefficient for the layer above in such a
        way that they can represent a banded matrix and solved for
        as such

        Parameters
        ----------
        wcfac : float
             wc factor is W per fraction of the year
        gam_fro_fac : float
                      Is the factor combo of gam and fro
        Returns
        -------
        list
            Containing the a, b and c coefficients over the ocean layers
        """
        lm = self.pamset["lm"]
        a = np.empty(lm)
        b = np.empty(lm)
        c = np.empty(lm)

        c[0] = 0.0
        c[1] = self._coeff_c1
        c[2:] = self._coeff_c2 - wcfac * self._coeff_inv_dz_mid

        a[0] = self._coeff_a0 + wcfac * self._coeff_inv_dz1
        a[1 : lm - 1] = self._coeff_a_mid
        a[lm - 1] = 0.0

        b[0] = 1.0 - c[1] + gam_fro_fac - wcfac * self._coeff_inv_dz0
        b[1 : lm - 1] = 1.0 - a[: lm - 2] - c[2:]
        b[lm - 1] = 1.0 - a[lm - 2] + wcfac * self._coeff_inv_dz_last
        return a, b, c

    def setup_ebud2(self, temp_1n, temp_1s):
        """
        Set up coefficients and more for the two hemispheres

        Set up coefficients and various parameters
        for the two hemispheres. To be redone every timestep

        Parameters
        ----------
        temp_1n : float
               Northern hemisphere surface temperature
        temp_1s : float
               Southern hemisphere surface temperature
        """
        ocean_efficacy = self.pamset.get("ocean_efficacy", 1.0)
        if self.pdo_index_data is not None:
            ocean_efficacy = (
                ocean_efficacy + self.pamset["pdo_efficacy_scale"] * self.pdo_index
            )
        if self.pamset["threstemp"] == 0:  # pylint: disable=compare-to-zero
            wcfac = self.pamset["W"] / (SEC_DAY * DAY_YEAR) * self.pamset["dt"]
        else:
            wcfac = (
                self.pamset["W"]
                / (SEC_DAY * DAY_YEAR)
                * (1 - 0.3 * temp_1n / self.pamset["threstemp"])
                * self.pamset["dt"]
            )

        ##NEW efficacy logic
        # 1. Get the standard, physical coefficients.
        a_phys, b_phys, c_phys = self.coeff(wcfac, self.get_gam_and_fro_factor_ns(True))

        # 2. Create the EFFECTIVE coefficients for the solver as a copy.
        a_eff, b_eff, c_eff = a_phys.copy(), b_phys.copy(), c_phys.copy()

        # 3. Apply the ASYMMETRIC scaling to the mixed-layer/deep-ocean interface.
        if ocean_efficacy != 1.0:
            # Scale the influence of the deep ocean ON the mixed layer's budget (Row 0).
            c_eff[1] = c_phys[1] * ocean_efficacy

            # Correct the mixed layer's main diagonal for the scaled flux.
            # The influence of the mixed layer ON the deep ocean (a_eff[0]) remains UNCHANGED.
            b_eff[0] = b_phys[0] + c_phys[1] - c_eff[1]

        # 4. Store the effective coefficients for the NH solver.
        self.varrying["acoeffn"], self.varrying["bcoeffn"], self.varrying["ccoeffn"] = (
            a_eff,
            b_eff,
            c_eff,
        )

        # Pre-calculate RHS factors as before.
        self.varrying["dtrm1n"] = (
            1.0
            - self.pamset["cpi"] * wcfac / self.dz[0]
            - self.pamset["beto"] * self.pamset["dt"] / (self.pamset["c1"] * self.dz[0])
        )
        self.varrying["dtmnl2"] = (
            wcfac * self.pamset["cpi"] / self.dz[self.pamset["lm"] - 1]
        )

        # Southern hemisphere:
        if self.pamset["threstemp"] == 0:  # pylint: disable=compare-to-zero
            wcfac = self.pamset["W"] / (SEC_DAY * DAY_YEAR) * self.pamset["dt"]
        else:
            wcfac = (
                self.pamset["W"]
                / (SEC_DAY * DAY_YEAR)
                * (1 - 0.3 * temp_1s / self.pamset["threstemp"])
                * self.pamset["dt"]
            )

        a_phys, b_phys, c_phys = self.coeff(
            wcfac, self.get_gam_and_fro_factor_ns(False)
        )
        a_eff, b_eff, c_eff = a_phys.copy(), b_phys.copy(), c_phys.copy()

        if ocean_efficacy != 1.0:
            c_eff[1] = c_phys[1] * ocean_efficacy
            b_eff[0] = b_phys[0] + c_phys[1] - c_eff[1]

        self.varrying["acoeffs"], self.varrying["bcoeffs"], self.varrying["ccoeffs"] = (
            a_eff,
            b_eff,
            c_eff,
        )

        self.varrying["dtrm1s"] = (
            1.0
            - self.pamset["cpi"] * wcfac / self.dz[0]
            - self.pamset["fnso"]
            * self.pamset["beto"]
            * self.pamset["dt"]
            / (self.pamset["c1"] * self.dz[0])
        )
        self.varrying["dtmsl2"] = (
            wcfac * self.pamset["cpi"] / self.dz[self.pamset["lm"] - 1]
        )

    def setup_ebud(self):
        """
        Set up energy budget before run

        Find various paramaters at the start of the run,
        to get the energy budget ready to run
        """
        fnsa = 1.0  # Can it be something else?
        c1fac = self.pamset["dt"] / (self.pamset["c1"] * self.dz[0])

        blm = self.pamset["ebbeta"] / self.pamset["rlamdo"]
        self.gamn = (
            self.pamset["foan"] + self.pamset["rlamda"] / self.pamset["rlamdo"] + blm
        )
        self.gams = (
            self.pamset["foas"]
            + self.pamset["rlamda"] / self.pamset["rlamdo"]
            + fnsa * blm
        )

        # Northern hemisphere
        self.varrying["dtrm2n"] = (
            self.pamset["beto"]
            + self.pamset["foas"]
            * self.pamset["ebbeta"]
            / (self.gams * self.gamn - fnsa * blm**2)
        ) * c1fac
        self.varrying["dtrm3n"] = (
            self.gams / (self.gams * self.gamn - fnsa * blm**2) * c1fac
        )
        self.varrying["dtrm4n"] = blm / (self.gams * self.gamn - fnsa * blm**2) * c1fac

        # Southern hemisphere
        self.varrying["dtrm2s"] = (
            self.pamset["fnso"] * self.pamset["beto"]
            + self.pamset["foan"]
            * fnsa
            * self.pamset["ebbeta"]
            / (self.gams * self.gamn - fnsa * blm**2)
        ) * c1fac
        self.varrying["dtrm3s"] = (
            self.gamn / (self.gams * self.gamn - fnsa * blm**2) * c1fac
        )
        self.varrying["dtrm4s"] = (
            fnsa * blm / (self.gams * self.gamn - fnsa * blm**2) * c1fac
        )

        self.varrying["dtmnl3"] = (
            self.pamset["dt"]
            * self.pamset["beto"]
            / (self.pamset["c1"] * self.dz[self.pamset["lm"] - 1])
        )
        self.varrying["dtmnl1"] = 1.0 - self.varrying["dtmnl3"]
        self.varrying["dtmsl3"] = self.pamset["fnso"] * self.varrying["dtmnl3"]
        self.varrying["dtmsl1"] = 1.0 - self.varrying["dtmsl3"]
        self.setup_ebud2(0, 0)

    def energy_budget(
        self, forc_list, w_aero=0, year_index=0
    ):  # pylint: disable=too-many-locals, too-many-statements
        """
        Do energy budget calculation for single year

        Parameters
        ----------
        forc_list : list of float
            A list of forcings for the current year. order should be
            [forc_nh, forc_sh, fn_volc, fs_volc]
            forc_nh : float Northern hemispheric forcing (W/m^2)
            forc_sh : float Southern hemispheric forcing (W/m^2)
            fn_volc : float Northern hemispheric volcanic forcing (W/m^2)
            fs_volc : float Northern hemispheric volcanic forcing (W/m^2)
        w_aero : float, optional
            Aerosol pattern weight (unitless), typically in [0, 1].
            Multiplied by ``pamset["delta_lambda_aero"]`` (Gregory units,
            W m^-2 K^-1) and added to the model's baseline feedback.
        year_index : int, optional
            The index of the current year in the simulation. This is used to
            access the correct year of the pdo_index_data if needed. The default is 0.


        Returns
        -------
        dict
            Containing all results including
            Global temperature change dtemp,
            Northern hemisphere temperature change dtempnh,
            Southern hemisphere temperature change dtempsh,
            Global air temperature change dtemp_air,
            Northern hemisphere air temperature change dtempnh_air,
            Southern hemisphere temperature change dtempsh_air,
            Global sea temperature change dtemp_sea,
            Northern hemisphere sea temperature change dtempnh_sea,
            Southern hemisphere sea temperature change dtempsh_sea,
            Northern hemisphere radiative imbalance RIBN,
            Southern hemisphere radiative imbalance RIBS,
            Global radiative imbalance RIB,
            Ocean heat content change down to 700 m OHC700,
            Ocean heat content change total OHCTOT
        """
        if not self.use_numba:
            return self._energy_budget_numpy(forc_list, w_aero, year_index)
        forc_nh, forc_sh, fn_volc, fs_volc = forc_list
        res = self.run_years(
            np.array([[forc_nh, forc_sh]], dtype=float),
            np.asarray(fn_volc, dtype=float).reshape(1, -1),
            np.asarray(fs_volc, dtype=float).reshape(1, -1),
            [w_aero],
            year_index,
        )
        res = {key: value[0] for key, value in res.items()}
        res["tn"], res["ts"] = self.tn, self.ts
        return res

    def _energy_budget_numpy(  # pylint: disable=too-many-locals, too-many-statements
        self, forc_list, w_aero=0, year_index=0
    ):
        """
        ``energy_budget`` in numpy, used when ``use_numba`` is False

        Bit-identical to the kernel. Without numba the kernel runs
        uncompiled and is several times slower than this.
        """
        forc_nh, forc_sh, fn_volc, fs_volc = forc_list
        # --- At the start of the year, store the initial temperature profiles ---
        tn_start = self.tn.copy()
        ts_start = self.ts.copy()
        temp1n = 0.0
        temp1s = 0.0

        tempn = 0.0
        temps = 0.0
        tempn_air = 0.0
        temps_air = 0.0
        tempn_sea = 0.0
        temps_sea = 0.0
        lm = self.pamset["lm"]
        templ = np.zeros(lm)

        dtyear = 1.0 / self.pamset["ldtime"]
        dn = np.zeros(lm)
        ds = np.zeros(lm)

        update_annual = not (
            self.pdo_index_data is not None
            and (
                self.pamset["delta_lambda_pdo"] != 0.0
                or self.pamset["pdo_efficacy_scale"] != 0.0
            )
        )
        rlambda_eff_mean = 0
        if update_annual:
            self.set_feedback_gregory(
                w_aero
            )  # Ensure feedback is set for the first year if pattern-mediated feedback is active
            rlambda_eff_mean = self.pamset["rlamda"]
        for im in range(self.pamset["ldtime"]):
            volc_idx = im % len(fn_volc)
            if not update_annual:
                # Update the feedback at the start of the year if it's tied to the PDO index.
                self.pdo_index = self.pdo_index_data[year_index, im]
                self.set_feedback_gregory(
                    w_aero
                )  # Update feedback based on new PDO index
                rlambda_eff_mean += (
                    self.pamset["rlamda"] / self.pamset["ldtime"]
                )  # Accumulate for intra-annual mean
            if self.pamset["threstemp"] != 0:  # pylint: disable=compare-to-zero
                self.setup_ebud2(temp1n, temp1s)

            dqn = (
                (im + 1) * forc_nh * dtyear
                + (1 - (im + 1) * dtyear) * self.prev_values["fn"]
                + fn_volc[volc_idx]
            )
            dqs = (
                (im + 1) * forc_sh * dtyear
                + (1 - (im + 1) * dtyear) * self.prev_values["fs"]
                + fs_volc[volc_idx]
            )
            dn[0] = (
                self.varrying["dtrm1n"] * self.tn[0]
                + self.varrying["dtrm2n"] * self.ts[0]
                + self.varrying["dtrm3n"] * dqn
                + self.varrying["dtrm4n"] * dqs
            )
            ds[0] = (
                self.varrying["dtrm1s"] * self.ts[0]
                + self.varrying["dtrm2s"] * self.tn[0]
                + self.varrying["dtrm3s"] * dqs
                + self.varrying["dtrm4s"] * dqn
            )
            dn[1 : lm - 1] = self.tn[1 : lm - 1] + self._eb_deep_fac_n * (
                self.ts[1 : lm - 1] - self.tn[1 : lm - 1]
            )
            ds[1 : lm - 1] = self.ts[1 : lm - 1] + self._eb_deep_fac_s * (
                self.tn[1 : lm - 1] - self.ts[1 : lm - 1]
            )

            dn[lm - 1] = (
                self.varrying["dtmnl1"] * self.tn[lm - 1]
                + self.varrying["dtmnl2"] * self.tn[0]
                + self.varrying["dtmnl3"] * self.ts[lm - 1]
            )
            ds[lm - 1] = (
                self.varrying["dtmsl1"] * self.ts[lm - 1]
                + self.varrying["dtmsl2"] * self.ts[0]
                + self.varrying["dtmsl3"] * self.tn[lm - 1]
            )

            # Where are these being initialised? Ok, I think
            self.tn = _band(
                self.varrying["acoeffn"],
                self.varrying["bcoeffn"],
                self.varrying["ccoeffn"],
                dn,
            )
            # Replace _band with _solve_tridiagonal
            self.ts = _band(
                self.varrying["acoeffs"],
                self.varrying["bcoeffs"],
                self.varrying["ccoeffs"],
                ds,
            )
            # print("self.aceoffn: %s self.varrying["bcoeffn"]: %s self.ccoeffn %s"%(self.varrying["acoeffn"], self.varrying["bcoeffn"], self.varrying["ccoeffn"]))
            # print("self.aceoffs: %s self.bcoeffs: %s self.ccoeffs %s"%(self.varrying["acoeffs"], self.bcoeffs, self.ccoeffs))
            temp1n = self.tn[0]
            temp1s = self.ts[0]
            # print("temp1n: %.5e temp1s %.5e"%(temp1n, temp1s))
            templ = (
                templ + 0.5 * (self.tn + self.ts) / self.pamset["ldtime"]  # 12.0
            )  # used to be 12, now ldtime

            tempan = (
                dqn
                + self.pamset["foan"] * self.pamset["rlamdo"] * temp1n
                + self.pamset["ebbeta"]
                * (dqs + self.pamset["foas"] * self.pamset["rlamdo"] * temp1s)
                / self.pamset["fsx"]
            )
            tempan = tempan / (
                self.pamset["fnx"] - self.pamset["ebbeta"] ** 2 / self.pamset["fsx"]
            )
            tempas = (
                dqs
                + self.pamset["foas"] * self.pamset["rlamdo"] * temp1s
                + self.pamset["ebbeta"]
                * (dqn + self.pamset["foan"] * self.pamset["rlamdo"] * temp1n)
                / self.pamset["fnx"]
            )
            tempas = tempas / (
                self.pamset["fsx"] - self.pamset["ebbeta"] ** 2 / self.pamset["fnx"]
            )
            tmpn = self.pamset["foan"] * temp1n + (1.0 - self.pamset["foan"]) * tempan
            tmps = self.pamset["foas"] * temp1s + (1.0 - self.pamset["foas"]) * tempas

            # x1=1638.+float(years_since_start)+float(im-1)/12.

            tempn = tempn + tmpn / self.pamset["ldtime"]  # Previously 12.0
            temps = temps + tmps / self.pamset["ldtime"]  # Previously 12.0

            tempn_air = tempn_air + tempan / self.pamset["ldtime"]  # Previously 12.0
            temps_air = temps_air + tempas / self.pamset["ldtime"]  # Previously12.0

            tempn_sea = tempn_sea + temp1n / self.pamset["ldtime"]  # Previously 12.0
            temps_sea = temps_sea + temp1s / self.pamset["ldtime"]  # Previously 12

        dtemp = (tempn + temps) / 2.0  # Global temp chg)

        # Updating previous values for next year
        self.prev_values["fn"] = forc_nh
        self.prev_values["fs"] = forc_sh
        self.prev_values["dtemp"] = dtemp

        # Getting Ocean temperature:
        ocean_res = self.ocean_temperature()

        # Getting anomalous radiation
        anomalous_radiation = self._calculate_anomalous_radiation(tn_start, ts_start)

        ribn = (
            forc_nh
            + np.mean(fn_volc)
            - self.pamset["rlamda"] * tempn
            - anomalous_radiation
        )
        ribs = (
            forc_sh
            + np.mean(fs_volc)
            - self.pamset["rlamda"] * temps
            - anomalous_radiation
        )

        # Returning results_dict
        return {
            "dtemp": dtemp,
            "dtempnh": tempn,
            "dtempsh": temps,
            "tn": self.tn,
            "ts": self.ts,
            "dtemp_air": (tempn_air + temps_air) / 2.0,
            "dtempnh_air": tempn_air,
            "dtempsh_air": temps_air,
            "dtemp_sea": (tempn_sea + temps_sea) / 2.0,
            "dtempnh_sea": tempn_sea,
            "dtempsh_sea": temps_sea,
            "RIBN": ribn,
            "RIBS": ribs,
            "RIB": (ribn + ribs) / 2.0,
            "OHC700": ocean_res["OHC700"],
            "OHCTOT": ocean_res["OHCTOT"],
            "anomalous_radiation": anomalous_radiation,
            "dynamic_lambda": rlambda_eff_mean,
            "pdo_index": self.pdo_index,
        }

    def _feedback_steps(self, w_aero, year_index):
        """
        Feedback and ocean efficacy at each step of one year

        Follows ``set_feedback_gregory``: once a year, or every step when
        the feedback or efficacy follow the PDO index.
        """
        ldtime = self.pamset["ldtime"]
        if self.pdo_index_data is not None and (
            self.pamset["delta_lambda_pdo"] != 0.0
            or self.pamset["pdo_efficacy_scale"] != 0.0
        ):
            pdo = np.asarray(self.pdo_index_data[year_index], dtype=float)
            rlamda = (
                1.0 / self.pamset["lambda"]
                + w_aero * self.pamset["delta_lambda_aero"]
                + self.pamset["delta_lambda_pdo"] * pdo
            )
            efficacy = (
                self.pamset.get("ocean_efficacy", 1.0)
                + self.pamset["pdo_efficacy_scale"] * pdo
            )
            self.pdo_index = pdo[-1]
            self.set_feedback_gregory(w_aero)
            mean = 0
            for value in rlamda:
                mean += value / ldtime
            return rlamda, efficacy, mean
        self.set_feedback_gregory(w_aero)
        efficacy = self.pamset.get("ocean_efficacy", 1.0)
        if self.pdo_index_data is not None:
            efficacy = efficacy + self.pamset["pdo_efficacy_scale"] * self.pdo_index
        rlamda = self.pamset["rlamda"]
        return np.full(ldtime, rlamda), np.full(ldtime, efficacy), rlamda

    def _kernel_args(self):
        """Run-constant parameters and geometry for ``run_years``."""
        pam = self.pamset
        dz0 = self.dz[0]
        pam_tuple = tuple(
            float(v)
            for v in (
                pam["W"],
                pam["cpi"],
                pam["beto"],
                pam["threstemp"],
                pam["rlamdo"],
                pam["foan"],
                pam["foas"],
                pam["ebbeta"],
                pam["dt"],
                pam["c1"],
                pam["fnso"],
                SEC_DAY * DAY_YEAR,
                pam.get("ocean_efficacy", 1.0),
                WATER_HEAT_CAPACITY * WATER_DENSITY,
                1030.0 * 3.997e-19 * 2.55e14,  # as in ocean_temperature
                (1 + dz0 // 100.0) - dz0 / 100.0,
                int(7 - dz0 // 100.0),
            )
        )
        coeffs = (
            float(self._coeff_c1),
            float(self._coeff_a0),
            float(self._coeff_inv_dz0),
            float(self._coeff_inv_dz1),
            float(self._coeff_inv_dz_last),
            self._coeff_a_mid,
            self._coeff_c2,
            self._coeff_inv_dz_mid,
        )
        geom = (self.dz, self._eb_deep_fac_n, self._eb_deep_fac_s, coeffs)
        return pam_tuple, geom

    def run_years(  # pylint: disable=too-many-arguments,too-many-locals
        self, forc, fn_volc, fs_volc, w_aero=None, year_index=0
    ):
        """
        Energy budget for several consecutive years

        Equivalent to calling ``energy_budget`` once per year, but with
        ``use_numba`` the ocean is stepped by one call to the compiled
        kernel.

        Parameters
        ----------
        forc : np.ndarray
            Northern and southern hemispheric forcing (W/m^2), shape
            (years, 2)
        fn_volc, fs_volc : np.ndarray
            Northern and southern volcanic forcing (W/m^2), shape
            (years, steps per year or fewer)
        w_aero : sequence of float, optional
            Aerosol pattern weight for each year, zero if not given
        year_index : int, optional
            Index of the first year, for the PDO index data

        Returns
        -------
        dict
            Results as from ``energy_budget`` (except the ocean
            temperature profiles), each an array over the years
        """
        nyears = len(forc)
        w_aero = np.zeros(nyears) if w_aero is None else w_aero
        if not self.use_numba:
            res = [
                self._energy_budget_numpy(
                    [forc[i, 0], forc[i, 1], fn_volc[i], fs_volc[i]],
                    w_aero[i],
                    year_index + i,
                )
                for i in range(nyears)
            ]
            return {
                key: np.array([r[key] for r in res])
                for key in res[0]
                if key not in ("tn", "ts")
            }
        rlamda = np.empty((nyears, self.pamset["ldtime"]))
        efficacy = np.empty_like(rlamda)
        dynamic_lambda, pdo_index = np.empty(nyears), np.empty(nyears)
        out = np.empty((nyears, len(OUT_KEYS)))
        prev = np.array([self.prev_values["fn"], self.prev_values["fs"]])
        # new arrays, so profiles returned for earlier years stay unchanged
        self.tn, self.ts = self.tn.copy(), self.ts.copy()
        for i in range(nyears):
            rlamda[i], efficacy[i], dynamic_lambda[i] = self._feedback_steps(
                w_aero[i], year_index + i
            )
            pdo_index[i] = self.pdo_index
        run_years(
            (self.tn, self.ts, prev),
            forc,
            fn_volc,
            fs_volc,
            rlamda,
            efficacy,
            *self._kernel,
            out,
        )
        res = dict(zip(OUT_KEYS, out.T))
        for key in ("dtemp", "dtemp_air", "dtemp_sea"):
            res[key] = (
                res[key[:5] + "nh" + key[5:]] + res[key[:5] + "sh" + key[5:]]
            ) / 2.0
        res["RIB"] = (res["RIBN"] + res["RIBS"]) / 2.0
        res["dynamic_lambda"] = dynamic_lambda
        res["pdo_index"] = pdo_index
        self.prev_values["fn"], self.prev_values["fs"] = prev
        self.prev_values["dtemp"] = res["dtemp"][-1]
        return res

    def _calculate_anomalous_radiation(self, tn_start, ts_start):
        """
        Calculate the anomalous radiation across year

        This should be called at the end of the year, using
        tn_start and ts_start from the beginning of the year

        Parameters
        ----------
        tn_start : np.ndarray
            Temperature in the Northern Hemisphere ocean layers
            start of the year
        ts_start : np.ndarray
            Temperature in the Southern Hemisphere ocean layers
            start of the year

        Returns
        -------
            float
        Anomalous radiation
        """
        # 1. Calculate the temperature change in each layer over the year.
        delta_tn = self.tn - tn_start
        delta_ts = self.ts - ts_start

        # 2. Calculate the change in heat content per unit of ocean area for each layer (in J/m^2).
        #    We use a standard value for the volumetric heat capacity of seawater.
        heat_capacity_volumetric = (
            WATER_HEAT_CAPACITY * WATER_DENSITY
        )  # Joules per m^3 per Kelvin

        # Area-weight the temperature change, then multiply by heat capacity and layer thickness.
        delta_heat_content_profile = (
            heat_capacity_volumetric
            * self.dz
            * (delta_tn * self.pamset["foan"] + delta_ts * self.pamset["foas"])
        )

        # 3. Calculate the annual average heat uptake N (in W/m^2) by summing the
        #    heat content change of the DEEP OCEAN layers and dividing by the seconds in a year.
        year_in_seconds = DAY_YEAR * SEC_DAY
        ann_heat_uptake = np.sum(delta_heat_content_profile[1:]) / year_in_seconds

        # 4. Calculate the TRUE Top-of-Atmosphere Radiative Imbalance (RIB).
        ocean_efficacy = self.pamset.get("ocean_efficacy", 1.0)

        # The anomalous radiation to space is (E-1)*ann_heat_uptake.
        anomalous_radiation = (ocean_efficacy - 1.0) * ann_heat_uptake

        return anomalous_radiation

    def ocean_temperature(self):
        """
        Compute the ocean temperature total and at 700 m depth

        Compute the ocean temperature total and at 700 m depth
        to get ocean heat content for total and down to 700 m

        Returns
        -------
        dict
            Containing the ocean heat content to 700 m and total
            with keys OHC700 and OHCTOT
        """
        area_hemisphere = 2.55e14

        rho = 1030.0
        constant = 3.997e-19
        havtemp = (
            rho
            * constant
            * area_hemisphere
            * self.dz
            * (self.tn * self.pamset["foan"] + self.ts * self.pamset["foas"])
        )

        # Finding the max layer down to 700m
        max_layer = int(7 - self.dz[0] // 100.0)
        frac = (1 + self.dz[0] // 100.0) - self.dz[0] / 100.0

        return {
            "OHC700": np.sum(havtemp[:max_layer]) + frac * havtemp[max_layer],
            "OHCTOT": np.sum(havtemp[:]),
        }
