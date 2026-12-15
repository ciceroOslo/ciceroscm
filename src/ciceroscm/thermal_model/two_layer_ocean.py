"""
2 layer model
"""

import numpy as np

from ..constants import (
    DAY_YEAR,
    OCEAN_AREA,
    SEC_DAY,
    WATER_DENSITY,
    WATER_HEAT_CAPACITY,
)
from .abstract_thermal_model import AbstractThermalModel


class TwoLayerOceanModel(
    AbstractThermalModel
):  # pylint: disable=too-few-public-methods
    """
    Two layer Model with 2 thermal timescales.
    """

    thermal_model_required_pamset = {
        "lambda": 3.74 / 3,  # Climate feedback parameter (W/m^2/K).
        # Note: this two-layer model uses the Gregory convention
        # directly (lambda = feedback), unlike UpwellingDiffusionModel
        # where "lambda" is the inverse (climate sensitivity parameter).
        "mixed": 50,  # Ocean mixed layer depth (m)
        "deep": 1200,  # Deep ocean layer depth (m)
        "k": 0.5,  # Coupling coefficient between layers (W/m^2/K)
        "ocean_efficacy": 1,  # Efficacy of deep ocean heat uptake
        "foan": 0.61,  # Northern hemisphere ocean area fraction
        "foas": 0.81,  # Southern hemisphere ocean area fraction
        # Pattern-mediated feedback sensitivity. lambda_eff(t)
        # = lambda_0 + delta_lambda_aero * w_aero(t). Default 0.0 = off.
        "delta_lambda_aero": 0.0,
    }

    output_dict_default = {
        "RIB_glob": "RIB",
        "dT_glob": "dtemp",
        "OHC_MIXED": "OHC_MIXED",
        "OHC_DEEP": "OHC_DEEP",
        "OHC700": "OHC700",
        "OHCTOT": "OHCTOT",
        "dT_fast": "dtemp_fast",
        "dT_slow": "dtemp_slow",
    }

    def __init__(self, pamset=None):
        """
        Initialize with parameters for multiple thermal timescales.

        Parameters
        ----------
        pamset : dict
            Dictionary containing model parameters:
            - lambda: Climate feedback parameter (W/m^2/K)
            - mixed: Mixed layer depth (m)
            - deep: Deep ocean layer depth (m)
            - k: Coupling coefficient between layers (W/m^2/K)
            - ocean_efficacy: Efficacy of deep ocean heat uptake
            - foan: Northern hemisphere ocean area fraction
            - foas: Southern hemisphere ocean area fraction
        """
        # Call parent constructor which handles parameter validation and
        # filtering
        super().__init__(pamset)

        # Calculate derived parameters and store in pamset
        # Heat capacity per unit area (J/m^2/K) = depth(m) * density(kg/m^3) *
        # specific_heat(J/kg/K) / time_conversion
        self.pamset["c_fast"] = (
            self.pamset["mixed"]
            * WATER_DENSITY
            * WATER_HEAT_CAPACITY
            / (SEC_DAY * DAY_YEAR)
        )
        self.pamset["c_slow"] = (
            self.pamset["deep"]
            * WATER_DENSITY
            * WATER_HEAT_CAPACITY
            / (SEC_DAY * DAY_YEAR)
        )

        # Initialize temperatures for fast and slow layers
        self.temp_fast = 0.0
        self.temp_slow = 0.0
        self.lambda_eff = self.pamset["lambda"]

    # ------------------------------------------------------------------
    # Pattern-mediated feedback capability.
    # In this model ``pamset["lambda"]`` already stores the feedback in
    # Gregory units (W m^-2 K^-1), so the get/set methods are direct.
    # No derived quantities depend on lambda, so no refresh is needed.
    # ------------------------------------------------------------------
    def get_feedback_gregory(self):
        """Return the current feedback coefficient (W m^-2 K^-1)."""
        return self.lambda_eff

    def set_feedback_gregory(self, w_aero):
        """Update the feedback coefficient.

        ``lambda_eff`` is updated based on the pattern-mediated feedback formulation.

        Parameters
        ----------
        w_aero : float
            Aerosol pattern-mediated feedback weight (unitless), typically between 0 and 1.
        """
        self.lambda_eff = (
            self.pamset["lambda"] + w_aero * self.pamset["delta_lambda_aero"]
        )

    def energy_budget(
        self, forc_list, w_aero=0.0, year_index=0
    ):  # pylint: disable=too-many-locals
        """
        Calculate temperature response with multiple thermal timescales for one year.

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
            Dictionary containing temperature changes and diagnostics:
            - dtemp: Global mean temperature (weighted air/sea combination)
            - dtemp_fast: Fast layer (mixed layer) temperature
            - dtemp_slow: Slow layer (deep ocean) temperature
            - dtempnh/dtempsh: Hemispheric total temperatures
            - dtemp_air/dtempnh_air/dtempsh_air: Pure atmospheric temperatures
            - dtemp_sea/dtempnh_sea/dtempsh_sea: Ocean surface temperatures
            - RIB/RIBN/RIBS: Radiative imbalances (global and
              hemisphere-specific)
            - OHCTOT/OHC_MIXED/OHC_DEEP/OHC700: Ocean heat content diagnostics
        """
        forc_nh, forc_sh, fn_volc, fs_volc = forc_list
        self.set_feedback_gregory(
            w_aero
        )  # Update feedback based on current aerosol forcing
        forc = (forc_nh + forc_sh) / 2 + np.mean(fn_volc + fs_volc) / 2

        # Fast layer temperature change
        dtemp_fast = (
            forc
            - self.temp_fast * self.lambda_eff
            - self.pamset["k"]
            * self.pamset["ocean_efficacy"]
            * (self.temp_fast - self.temp_slow)
        ) / self.pamset["c_fast"]

        # Slow layer temperature change
        dtemp_slow = (
            self.pamset["k"] * (self.temp_fast - self.temp_slow) / self.pamset["c_slow"]
        )

        # Update temperatures
        self.temp_fast += dtemp_fast
        self.temp_slow += dtemp_slow

        # TODO: Clean up and just calculate dtemp

        rib_toa = (
            forc
            - self.lambda_eff * self.temp_fast
            - (self.pamset["ocean_efficacy"] - 1)
            * self.pamset["k"]
            * (self.temp_fast - self.temp_slow)
        )
        dtemp = (
            forc
            / self.lambda_eff
            * (1 - (self.pamset["foan"] + self.pamset["foas"]) / 2.0)
            + self.temp_fast * (self.pamset["foan"] + self.pamset["foas"]) / 2
        )  # Approximate global mean temperature change

        # Calculate ocean heat content (10^22 J)
        # OHC = temperature_change * heat_capacity_per_unit_area *
        # ocean_area / 1e22
        # Following UDM convention: convert from J/m² to 10^22 J units

        ohc_mixed = (
            self.temp_fast
            * self.pamset["c_fast"]
            * (SEC_DAY * DAY_YEAR)
            * OCEAN_AREA
            / 1e22
        )  # Convert to 10^22 J
        ohc_deep = (
            self.temp_slow
            * self.pamset["c_slow"]
            * (SEC_DAY * DAY_YEAR)
            * OCEAN_AREA
            / 1e22
        )  # Convert to 10^22 J
        ohc_total = ohc_mixed + ohc_deep

        # Calculate OHC700 (ocean heat content down to 700m)
        # For 2-layer model, we need to estimate how much of each layer
        # contributes to the top 700m
        mixed_depth = self.pamset["mixed"]  # Mixed layer depth (m)
        deep_depth = self.pamset["deep"]  # Deep layer depth (m)

        if mixed_depth >= 700:
            # If mixed layer is deeper than 700m, OHC700 is just a
            # fraction of mixed layer
            ohc700 = ohc_mixed * (700 / mixed_depth)
        else:
            # Mixed layer + part of deep layer contributes to top 700m
            remaining_depth = 700 - mixed_depth
            deep_fraction = min(remaining_depth / deep_depth, 1.0)
            ohc700 = ohc_mixed + ohc_deep * deep_fraction

        # Return outputs: meaningful values for this model structure plus
        # compatibility placeholders for interface consistency
        return {
            "dtemp": dtemp,  # Global mean temperature change
            "dtemp_fast": self.temp_fast,  # Fast layer temperature
            "dtemp_slow": self.temp_slow,  # Slow layer temperature
            "RIB": rib_toa,  # Radiative imbalance at top of atmosphere
            "OHCTOT": ohc_total,  # Total ocean heat content (10^22 J)
            "OHC_MIXED": ohc_mixed,  # Mixed layer ocean heat content (10^22 J)
            "OHC_DEEP": ohc_deep,  # Deep layer ocean heat content (10^22 J)
            "dtemp_sea": self.temp_fast,  # Global sea surface temperature
            "OHC700": ohc700,  # Ocean heat content down to 700m (10^22 J)
        }
