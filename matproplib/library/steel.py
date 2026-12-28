# SPDX-FileCopyrightText: 2025-present The Bluemira Developers <https://github.com/Fusion-Power-Plant-Framework/bluemira>
#
# SPDX-License-Identifier: LGPL-2.1-or-later
"""Steel materials"""

from pydantic import Field

from matproplib.base import References, rebuild
from matproplib.conditions import OpCondT
from matproplib.converters.base import Converters
from matproplib.converters.neutronics import OpenMCNeutronicConfig
from matproplib.library.references import BRINKMAN_1984, CHOONG_1975
from matproplib.material import (
    FullMaterial,
    PropertiesT_co,
    dependentphysicalproperty,
)
from matproplib.nucleides import Elements
from matproplib.properties.dependent import (
    CoefficientThermalExpansion,
    Density,
    SpecificHeatCapacity,
    ThermalConductivity,
)
from matproplib.properties.group import props
from matproplib.tools.tools import annotate_reference


@dependentphysicalproperty(
    SpecificHeatCapacity,
    op_cond_config={"temperature": ("degK", 300, 1170)},
    reference=annotate_reference(CHOONG_1975, "Equation 7"),
)
def _ss316l_specific_heat_capacity(op_cond: OpCondT) -> float:
    """Specific heat capacity of SS316L as a function of temperature."""  # noqa: DOC201
    # Orginal formula given in calories
    return 4.184 * (0.1097 + 3.174e-5 * op_cond.temperature)


@dependentphysicalproperty(
    Density,
    op_cond_config={"temperature": ("degK", 300, 1600)},
    reference=annotate_reference(CHOONG_1975, "Equation 18"),
)
def _ss316l_density(op_cond: OpCondT) -> float:
    """Density of SS316L as a function of temperature."""  # noqa: DOC201
    return 8084.2 - 4.2086e-1 * op_cond.temperature - 3.8942e-5 * op_cond.temperature**2


@dependentphysicalproperty(
    CoefficientThermalExpansion,
    op_cond_config={"temperature": ("degK", 300, 1600)},
    reference=annotate_reference(CHOONG_1975, "Equation 24"),
)
def _ss316l_thermal_expansion_coefficient(op_cond: OpCondT) -> float:
    """Thermal expansion cofficient of SS316L as a function of temperature."""  # noqa: DOC201
    return (
        1.7887e-5 + 2.3977e-9 * op_cond.temperature + 3.2692e-13 * op_cond.temperature**2
    )


@dependentphysicalproperty(
    ThermalConductivity,
    op_cond_config={"temperature": ("degK", 300, 1600)},
    reference=annotate_reference(CHOONG_1975, "Equation 30"),
)
def _ss316l_thermal_conductivity(op_cond: OpCondT) -> float:
    """Thermal conductivity of SS316L as a function of temperature."""  # noqa: DOC201
    return 9.248 + 1.571e-2 * op_cond.temperature


@rebuild
class SS316_L(FullMaterial):
    """
    Stainless Steel 316L material. Properties from publicly available Choong 1975 report.
    """

    name: str = Field(default="SS316L")
    elements: Elements = Field(
        default={
            "Fe": 0.70345,
            "C": 0.0003,
            "Cr": 0.17,
            "Ni": 0.105,
            "Mo": 0.02125,
            "fraction_type": "mass",
        }
    )
    reference: References = CHOONG_1975
    converters: Converters = Field(
        default_factory=lambda: OpenMCNeutronicConfig(
            percent_type="atomic",
        )
    )
    properties: PropertiesT_co = props(
        as_field=True,
        density=_ss316l_density,
        specific_heat_capacity=_ss316l_specific_heat_capacity,
        coefficient_thermal_expansion=_ss316l_thermal_expansion_coefficient,
        thermal_conductivity=_ss316l_thermal_conductivity,
    )


@dependentphysicalproperty(
    Density,
    op_cond_config={"temperature": ("degK", 300, 1600)},
    reference=annotate_reference(CHOONG_1975, "Equation 16"),
)
def _ss304_density(op_cond: OpCondT) -> float:
    """Density of SS304 as a function of temperature.

    The source labels the equation Type 304L. It reproduces the measured densities
    of Type 304 in its Table 6, which set the temperature range. No uncertainty is
    stated.
    """  # noqa: DOC201
    return 7984.1 - 2.6506e-1 * op_cond.temperature - 1.1580e-4 * op_cond.temperature**2


@rebuild
class SS304(FullMaterial):
    """
    Unirradiated, wrought Type 304 stainless steel.

    Notes
    -----
    The composition is nominal, from the limits of the general ASME specification
    given in the referenced report:

    - Chromium and nickel are the midpoints of their ranges.
    - Manganese and silicon only have a maximum, and half of it is used. This is a
      convention, not a measured average.
    - Carbon is also half of its maximum, 0.08 %. The report lists 0.04 to 0.08 %,
      but gives the minimum as a requirement of ASME Code Case N-47, so it is not
      used here as a general limit.
    - Phosphorus and sulfur only have a maximum, and are left out.
    - Iron is the remainder.
    """

    name: str = Field(default="SS304")
    elements: Elements = Field(
        default={
            "Fe": 0.7021,
            "Cr": 0.19,
            "Ni": 0.0925,
            "Mn": 0.01,
            "Si": 0.005,
            "C": 0.0004,
            "fraction_type": "mass",
            "reference": annotate_reference(BRINKMAN_1984, "Table 2, ASME general"),
        }
    )
    reference: References = CHOONG_1975
    converters: Converters = Field(
        default_factory=lambda: OpenMCNeutronicConfig(
            percent_type="atomic",
        )
    )
    properties: PropertiesT_co = props(as_field=True, density=_ss304_density)
