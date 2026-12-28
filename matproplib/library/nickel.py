# SPDX-FileCopyrightText: 2026 matproplib contributors
#
# SPDX-License-Identifier: LGPL-2.1-or-later
"""Nickel alloy materials"""

from pydantic import Field

from matproplib.base import References, rebuild
from matproplib.converters.base import Converters
from matproplib.converters.neutronics import OpenMCNeutronicConfig
from matproplib.library.references import LEVINE_1967, MUZYKA_1975
from matproplib.material import FullMaterial, PropertiesT_co
from matproplib.nucleides import Elements
from matproplib.properties.dependent import Density
from matproplib.properties.group import props
from matproplib.tools.tools import annotate_reference


@rebuild
class Alloy718(FullMaterial):
    """
    Unirradiated, wrought nickel alloy 718 (UNS N07718), annealed and aged.

    Notes
    -----
    The composition is nominal, from the limits of the purchase specification given
    in the referenced report:

    - Nickel, chromium, niobium, molybdenum, titanium and aluminium are the
      midpoints of their ranges. The niobium range includes tantalum, and all of it
      is treated as niobium.
    - Cobalt, manganese, silicon, copper, carbon, phosphorus, sulfur and boron only
      have a maximum, and are left out. Cobalt and boron absorb neutrons, so real
      material can absorb more than this one.
    - Iron is the remainder.

    The density is a constant, converted from 0.297 lb/in³. The source states no
    temperature or uncertainty. It gives 0.296 lb/in³ for annealed material that has
    not been aged.
    """

    name: str = Field(default="Alloy 718")
    elements: Elements = Field(
        default={
            "Ni": 0.525,
            "Cr": 0.19,
            "Fe": 0.18925,
            "Nb": 0.05125,
            "Mo": 0.0305,
            "Ti": 0.009,
            "Al": 0.005,
            "fraction_type": "mass",
            "reference": annotate_reference(LEVINE_1967, "Table 1, WANL PDS 30038-E"),
        }
    )
    converters: Converters = Field(
        default_factory=lambda: OpenMCNeutronicConfig(
            percent_type="atomic",
        )
    )
    reference: References = MUZYKA_1975
    properties: PropertiesT_co = props(
        as_field=True,
        density=Density(
            value=8221.0,
            unit="kg/m^3",
            reference=annotate_reference(
                MUZYKA_1975, "Figure 4, Physical Constants, annealed and aged"
            ),
        ),
    )
