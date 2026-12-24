# SPDX-FileCopyrightText: 2026 matproplib contributors
#
# SPDX-License-Identifier: LGPL-2.1-or-later
"""Uranium materials"""

import math

import numpy as np
import periodictable as pt
from pydantic import Field

from matproplib.base import References, rebuild
from matproplib.conditions import OpCondT
from matproplib.converters.base import Converters
from matproplib.converters.neutronics import OpenMCNeutronicConfig
from matproplib.library.references import MATLIB_2026
from matproplib.material import (
    FullMaterial,
    Material,
    PropertiesT_co,
    dependentphysicalproperty,
)
from matproplib.nucleides import Elements
from matproplib.properties.dependent import (
    Density,
    SpecificHeatCapacity,
    ThermalConductivity,
)
from matproplib.properties.group import props
from matproplib.tools.tools import annotate_reference

UO2_THEORETICAL_DENSITY = 10960.0
"""Density of UO2 without pores at room temperature, in kg/m³ (PNNL-39258,
Section 2.1.6). The density of a pellet is lower."""


def uranium_dioxide_elements(*, u234: float, u235: float, u236: float) -> Elements:
    """Composition of UO2 with given uranium isotopes

    Parameters
    ----------
    u234:
        Weight percent of U-234 in the uranium
    u235:
        Weight percent of U-235 in the uranium
    u236:
        Weight percent of U-236 in the uranium

    Returns
    -------
    :
        Two oxygen atoms for each uranium atom, leaving out isotopes with no atoms

    Raises
    ------
    ValueError
        A percentage is not from 0 to 100, or they add up to more than 100

    Notes
    -----
    The rest of the uranium is U-238. Oxygen has its natural isotopes.
    """
    weights = {234: u234, 235: u235, 236: u236}
    if not all(0 <= weight <= 100 for weight in weights.values()):  # noqa: PLR2004
        raise ValueError("Uranium weight percentages must be from 0 to 100")
    weights[238] = 100 - math.fsum(weights.values())
    if weights[238] < 0:
        raise ValueError("Uranium weight percentages must not add up to more than 100")

    atoms = {a: weight / pt.U[a].mass for a, weight in weights.items() if weight > 0}
    total = math.fsum(atoms.values())
    return Elements.model_validate({
        **{f"U{a}": number / total / 3 for a, number in atoms.items()},
        "O": 2 / 3,
        "fraction_type": "atomic",
    })


@dependentphysicalproperty(
    ThermalConductivity,
    op_cond_config={"temperature": ("degK", 300, 2800)},
    reference=annotate_reference(
        MATLIB_2026, "Section 2.1.1, Equations 2-1 and 2-4, without burnup or gadolinia"
    ),
)
def _uo2_thermal_conductivity(self: Material, op_cond: OpCondT) -> float:
    """Thermal conductivity of UO2 at the density of the material.

    The source gives a relative standard error of 8.3%.
    """  # noqa: DOC201, DOC501
    fraction = self.density.value_as(op_cond, "kg/m^3") / UO2_THEORETICAL_DENSITY
    if not np.all((fraction >= 0.90) & (fraction <= 0.986)):  # noqa: PLR2004
        raise ValueError(
            "The UO2 thermal conductivity model needs a density from 90% to 98.6% of "
            f"{UO2_THEORETICAL_DENSITY} kg/m^3"
        )
    t = op_cond.temperature
    k95 = 1 / (0.0452 + 2.46e-4 * t) + 3.5e9 / t**2 * np.exp(-16361 / t)
    return 1.0789 * k95 * fraction / (1 + 0.5 * (1 - fraction))


@dependentphysicalproperty(
    SpecificHeatCapacity,
    # The upper limit is the melting temperature, from Equation 2-8.
    op_cond_config={"temperature": ("degK", 300, 3113.15)},
    reference=annotate_reference(
        MATLIB_2026, "Section 2.1.2, Equation 2-5 and Table 2-1"
    ),
)
def _uo2_specific_heat_capacity(op_cond: OpCondT) -> float:
    """Specific heat capacity of solid UO2 with two oxygen atoms per uranium atom.

    The source gives a standard error of 26 J/(kg·K). It compares well with the
    source's data up to about 2800 K.
    """  # noqa: DOC201
    t = op_cond.temperature
    einstein = 535.285 / t
    defects = 1.577e5 / (8.3143 * t)
    return (
        296.7 * einstein**2 * np.exp(einstein) / (np.exp(einstein) - 1) ** 2
        + 2.43e-2 * t
        + 8.745e7 * defects / t * np.exp(-defects)
    )


@rebuild
class UO2(FullMaterial):
    """
    Fresh, solid uranium dioxide fuel, with two oxygen atoms per uranium atom.

    Notes
    -----
    The elements and density are required, because both depend on the fuel. Use
    `uranium_dioxide_elements` for the elements.

    Give the density as a constant and as fabricated, not the theoretical density.
    The thermal conductivity depends on it.

    The thermal properties are the MatLib models. Burnup, gadolinia, plutonium,
    melting and thermal expansion are not included.
    """

    name: str = Field(default="Uranium dioxide")
    elements: Elements
    density: Density
    converters: Converters = Field(
        default_factory=lambda: OpenMCNeutronicConfig(
            percent_type="atomic",
        )
    )
    reference: References = MATLIB_2026
    properties: PropertiesT_co = props(
        as_field=True,
        thermal_conductivity=_uo2_thermal_conductivity,
        specific_heat_capacity=_uo2_specific_heat_capacity,
    )
