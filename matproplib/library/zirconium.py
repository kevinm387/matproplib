# SPDX-FileCopyrightText: 2026 matproplib contributors
#
# SPDX-License-Identifier: LGPL-2.1-or-later
"""Zirconium alloy materials"""

from pydantic import Field

from matproplib.base import References, rebuild
from matproplib.conditions import OpCondT
from matproplib.converters.base import Converters
from matproplib.converters.neutronics import OpenMCNeutronicConfig
from matproplib.library.references import CHAPMAN_1976, MATLIB_2026
from matproplib.material import (
    FullMaterial,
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
from matproplib.tools.tools import From1DData, annotate_reference

# The peak is the change of crystal structure. The source holds the end values
# constant outside the table.
_zr_shc = From1DData(
    [
        290, 300, 400, 640, 1090, 1093, 1113,
        1133, 1153, 1173, 1193, 1213, 1233, 1248,
    ],
    [279, 281, 302, 331, 375, 502, 590, 615, 719, 816, 770, 619, 469, 356],
    "temperature",
)  # fmt: skip


@dependentphysicalproperty(
    ThermalConductivity,
    op_cond_config={"temperature": ("degK", 285, 1770)},
    reference=annotate_reference(MATLIB_2026, "Section 3.1.1, Equation 3-1"),
)
def _zr_thermal_conductivity(op_cond: OpCondT) -> float:
    """Thermal conductivity of zirconium alloy cladding.

    The source gives a standard deviation of 1.9 W/(m·K).
    """  # noqa: DOC201
    t = op_cond.temperature
    return 7.511 + 2.088e-2 * t - 1.45e-5 * t**2 + 7.668e-9 * t**3


@dependentphysicalproperty(
    SpecificHeatCapacity,
    op_cond_config={"temperature": ("degK", 285, 1300)},
    reference=annotate_reference(MATLIB_2026, "Section 3.1.2, Table 3-2"),
)
def _zr_specific_heat_capacity(op_cond: OpCondT) -> float:
    """Specific heat capacity of zirconium alloy cladding.

    The source compares it with data from 348 K. It gives standard deviations of
    10 J/(kg·K) below 1090 K, 25 J/(kg·K) up to 1248 K and 100 J/(kg·K) above.
    """  # noqa: DOC201
    return _zr_shc(op_cond)


@rebuild
class Zircaloy4(FullMaterial):
    """
    Unirradiated Zircaloy-4 tubing.

    Notes
    -----
    The composition is nominal. Tin, iron and chromium are the midpoints of the
    limits in ASTM B353-71, grade RA-2. Oxygen is the midpoint of the 1000 to
    1500 ppm range ordered by ORNL. Both are in the referenced ORNL report.
    Impurities are left out, including hafnium, which slightly lowers neutron
    absorption compared with real tubing.

    The properties are the MatLib models for zirconium alloy fuel cladding. Other
    product forms, such as guide tubes, need their own justification.

    The density is a constant that the source calls theoretical. It states no
    temperature or uncertainty, so do not correct it for thermal expansion.
    """

    name: str = Field(default="Zircaloy-4")
    elements: Elements = Field(
        default={
            "Zr": 0.98115,
            "Sn": 0.0145,
            "Fe": 0.0021,
            "Cr": 0.0010,
            "O": 0.00125,
            "fraction_type": "mass",
            "reference": annotate_reference(
                CHAPMAN_1976, "Table 1 and Appendix A (ASTM B353-71, Table 1)"
            ),
        }
    )
    converters: Converters = Field(
        default_factory=lambda: OpenMCNeutronicConfig(
            percent_type="atomic",
        )
    )
    reference: References = MATLIB_2026
    properties: PropertiesT_co = props(
        as_field=True,
        density=Density(
            value=6520.0,
            unit="kg/m^3",
            reference=annotate_reference(MATLIB_2026, "Section 3.1.6, Equation 3-8"),
        ),
        thermal_conductivity=_zr_thermal_conductivity,
        specific_heat_capacity=_zr_specific_heat_capacity,
    )
