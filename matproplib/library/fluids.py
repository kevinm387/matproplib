# SPDX-FileCopyrightText: 2025-present The Bluemira Developers <https://github.com/Fusion-Power-Plant-Framework/bluemira>
#
# SPDX-License-Identifier: LGPL-2.1-or-later
"""Fluid materials"""

import periodictable as pt
from CoolProp.CoolProp import PropsSI
from pydantic import Field

from matproplib.converters.base import Converters
from matproplib.converters.neutronics import OpenMCNeutronicConfig
from matproplib.library.references import COOLPROP_7
from matproplib.material import FullMaterial, material
from matproplib.nucleides import Elements
from matproplib.properties.dependent import (
    Density,
    DynamicViscosity,
    SpecificHeatCapacity,
    ThermalConductivity,
)
from matproplib.properties.group import props


class Void(FullMaterial):
    """Material for a void, very low hydrogen concentration"""

    name: str = Field(default="Void")
    elements: Elements = Field(default=["H"], frozen=True)
    density: Density = Field(
        default=Density.from_nuclear_units({"H": 1}, 1),
        frozen=True,
    )
    converters: Converters = Field(
        default_factory=lambda: OpenMCNeutronicConfig(
            percent_type="atomic",
        )
    )


DTPlasma = material(
    "DTPlasma",
    elements={"H2": 0.5, "H3": 0.5},
    properties=props(
        as_field=True,
        density=Density(value=1e-6, unit="g/cm^3"),
        youngs_modulus=0,
        poissons_ratio=0,
    ),
    converters=OpenMCNeutronicConfig(),
)

DDPlasma = material(
    "DDPlasma",
    elements={"H2": 1},
    properties=props(
        as_field=True,
        density=Density(value=1e-6, unit="g/cm^3"),
        youngs_modulus=0,
        poissons_ratio=0,
    ),
    converters=OpenMCNeutronicConfig(),
)

Water = material(
    "Water (liquid to gas)",
    elements="H2O",
    properties=props(
        as_field=True,
        density=Density(
            value=lambda oc: PropsSI(
                "DMASS", "T", oc.temperature.value, "P", oc.pressure.value, "Water"
            ),
            op_cond_config={"temperature": ("K", 273.153)},
        ),
        specific_heat_capacity=SpecificHeatCapacity(
            value=lambda oc: PropsSI(
                "CPMASS", "T", oc.temperature.value, "P", oc.pressure.value, "Water"
            ),
            op_cond_config={"temperature": ("K", 273.153)},
        ),
        thermal_conductivity=ThermalConductivity(
            value=lambda oc: PropsSI(
                "CONDUCTIVITY",
                "T",
                oc.temperature.value,
                "P",
                oc.pressure.value,
                "Water",
            ),
            op_cond_config={"temperature": ("K", 273.153)},
        ),
        dynamic_viscosity=DynamicViscosity(
            value=lambda oc: PropsSI(
                "VISCOSITY",
                "T",
                oc.temperature.value,
                "P",
                oc.pressure.value,
                "Water",
            ),
            op_cond_config={"temperature": ("K", 273.153)},
        ),
        youngs_modulus=0,
        bulk_modulus=0,
        shear_modulus=0,
        poissons_ratio=0,
        minimum_yield_stress=0,
        average_yield_stress=0,
        minimum_ultimate_tensile_stress=0,
        average_ultimate_tensile_stress=0,
    ),
    converters=OpenMCNeutronicConfig(),
    reference=COOLPROP_7,
)


def borated_water_elements(
    mass_ppm_of_solution: float, b10_atom_fraction: float
) -> Elements:
    """Composition of water containing dissolved boron

    Parameters
    ----------
    mass_ppm_of_solution:
        Mass of elemental boron per 10^6 mass of solution
    b10_atom_fraction:
        Fraction of the boron atoms that are B-10. The rest are B-11

    Returns
    -------
    :
        Elements with explicit boron isotopes, leaving out one with no atoms

    Raises
    ------
    ValueError
        An input is outside its physical range

    Notes
    -----
    The mass that is not boron is H2O. Hydrogen and oxygen from the dissolved
    compound, such as boric acid, are not represented.
    """
    if not 0 < mass_ppm_of_solution < 1e6:  # noqa: PLR2004
        raise ValueError("Boron must be above 0 and below 1e6 ppm by mass of solution")
    if not 0 <= b10_atom_fraction <= 1:
        raise ValueError("B-10 atom fraction must be from 0 to 1")

    boron = mass_ppm_of_solution * 1e-6
    water_mass = 2 * pt.H.mass + pt.O.mass
    b10 = b10_atom_fraction * pt.B[10].mass
    b11 = (1 - b10_atom_fraction) * pt.B[11].mass
    masses = {
        "H": (1 - boron) * 2 * pt.H.mass / water_mass,
        "O": (1 - boron) * pt.O.mass / water_mass,
        "B10": boron * b10 / (b10 + b11),
        "B11": boron * b11 / (b10 + b11),
    }
    return Elements.model_validate({
        **{name: mass for name, mass in masses.items() if mass > 0},
        "fraction_type": "mass",
    })


Air = material(
    "Air (gas)",
    elements={
        "N": 2 * 0.78 / 1.99,
        "O": 2 * 0.21 / 1.99,
        "Ar": 0.01 / 1.99,
        "fraction_type": "atomic",
    },
    properties=props(
        as_field=True,
        density=Density(
            value=lambda oc: PropsSI(
                "DMASS", "T", oc.temperature.value, "P", oc.pressure.value, "Air"
            ),
            op_cond_config={"temperature": ("K", 59.75)},
        ),
        specific_heat_capacity=SpecificHeatCapacity(
            value=lambda oc: PropsSI(
                "CPMASS", "T", oc.temperature.value, "P", oc.pressure.value, "Air"
            ),
            op_cond_config={"temperature": ("K", 59.75)},
        ),
        thermal_conductivity=ThermalConductivity(
            value=lambda oc: PropsSI(
                "CONDUCTIVITY",
                "T",
                oc.temperature.value,
                "P",
                oc.pressure.value,
                "Air",
            ),
            op_cond_config={"temperature": ("K", 59.75)},
        ),
        youngs_modulus=0,
        bulk_modulus=0,
        shear_modulus=0,
        poissons_ratio=0,
        minimum_yield_stress=0,
        average_yield_stress=0,
        minimum_ultimate_tensile_stress=0,
        average_ultimate_tensile_stress=0,
    ),
    converters=OpenMCNeutronicConfig(),
    reference=COOLPROP_7,
)

Hydrogen = material(
    "Hydrogen (liquid to gas)",
    elements="H",
    properties=props(
        as_field=True,
        density=Density(
            value=lambda oc: PropsSI(
                "D", "T", oc.temperature.value, "P", oc.pressure.value, "Hydrogen"
            ),
            op_cond_config={"temperature": ("K", 1.66685)},
        ),
        specific_heat_capacity=SpecificHeatCapacity(
            value=lambda oc: PropsSI(
                "CPMASS", "T", oc.temperature.value, "P", oc.pressure.value, "Hydrogen"
            ),
            op_cond_config={"temperature": ("K", 1.66685)},
        ),
        thermal_conductivity=ThermalConductivity(
            value=lambda oc: PropsSI(
                "CONDUCTIVITY",
                "T",
                oc.temperature.value,
                "P",
                oc.pressure.value,
                "Hydrogen",
            ),
            op_cond_config={"temperature": ("K", 1.66685)},
        ),
        youngs_modulus=0,
        bulk_modulus=0,
        shear_modulus=0,
        poissons_ratio=0,
        minimum_yield_stress=0,
        average_yield_stress=0,
        minimum_ultimate_tensile_stress=0,
        average_ultimate_tensile_stress=0,
    ),
    converters=OpenMCNeutronicConfig(),
    reference=COOLPROP_7,
)


Helium = material(
    "Helium (liquid to gas)",
    elements="He",
    properties=props(
        as_field=True,
        density=Density(
            value=lambda oc: PropsSI(
                "D", "T", oc.temperature.value, "P", oc.pressure.value, "Helium"
            ),
            op_cond_config={"temperature": ("K", 1.58842)},
        ),
        specific_heat_capacity=SpecificHeatCapacity(
            value=lambda oc: PropsSI(
                "CPMASS", "T", oc.temperature.value, "P", oc.pressure.value, "Helium"
            ),
            op_cond_config={"temperature": ("K", 1.58842)},
        ),
        thermal_conductivity=ThermalConductivity(
            value=lambda oc: PropsSI(
                "CONDUCTIVITY",
                "T",
                oc.temperature.value,
                "P",
                oc.pressure.value,
                "Helium",
            ),
            op_cond_config={"temperature": ("K", 1.58842)},
        ),
        youngs_modulus=0,
        bulk_modulus=0,
        shear_modulus=0,
        poissons_ratio=0,
        minimum_yield_stress=0,
        average_yield_stress=0,
        minimum_ultimate_tensile_stress=0,
        average_ultimate_tensile_stress=0,
    ),
    converters=OpenMCNeutronicConfig(),
    reference=COOLPROP_7,
)
