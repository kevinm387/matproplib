# SPDX-FileCopyrightText: 2026 matproplib contributors
#
# SPDX-License-Identifier: LGPL-2.1-or-later

import numpy as np
import periodictable as pt
import pytest

from matproplib import OperationalConditions
from matproplib.library.nickel import Alloy718
from matproplib.library.steel import SS304


def at(temperature):
    return OperationalConditions(temperature=temperature)


# ORNL-6005, Table 2, ASME general. A maximum is a range from zero. The table lists
# 0.04 to 0.08 for carbon, with the minimum from Code Case N-47, which is not used.
SS304_RANGES = {
    "Cr": (18.0, 20.0),
    "Ni": (8.0, 10.5),
    "Mn": (0, 2.0),
    "Si": (0, 1.0),
    "C": (0, 0.08),
}
# WANL-TME-1572, Table 1. The niobium range includes tantalum.
ALLOY718_RANGES = {
    "Ni": (50.0, 55.0),
    "Cr": (17.0, 21.0),
    "Nb": (4.75, 5.5),
    "Mo": (2.8, 3.3),
    "Ti": (0.65, 1.15),
    "Al": (0.2, 0.8),
}


@pytest.mark.parametrize(
    ("material", "ranges", "iron"),
    [(SS304(), SS304_RANGES, 70.21), (Alloy718(), ALLOY718_RANGES, 18.925)],
)
def test_composition(material, ranges, iron):
    expected = {symbol: sum(limits) / 2 for symbol, limits in ranges.items()}
    expected["Fe"] = 100 - sum(expected.values())
    assert expected["Fe"] == pytest.approx(iron)

    # Recover the weights from the stored atomic fractions.
    mass = {s: e.fraction * getattr(pt, s).mass for s, e in material.elements}
    weights = {s: 100 * m / sum(mass.values()) for s, m in mass.items()}
    assert weights == pytest.approx(expected, rel=1e-10)


class TestSS304:
    # ANL-75-55, Table 6, measured densities of Type 304 in g/cm³.
    @pytest.mark.parametrize(
        ("temperature", "measured"),
        [(300, 7.894), (500, 7.823), (800, 7.698), (1200, 7.499), (1600, 7.264)],
    )
    def test_density_against_measurements(self, temperature, measured):
        density = SS304().density.value_as(at(temperature), "g/cm^3")
        assert density == pytest.approx(measured, abs=0.001)

    # Worked out by hand from Equation 16.
    @pytest.mark.parametrize(
        ("temperature", "expected"), [(300, 7894.16), (600, 7783.376), (1000, 7603.24)]
    )
    def test_density(self, temperature, expected):
        assert SS304().density(at(temperature)) == pytest.approx(expected, rel=1e-6)

    @pytest.mark.parametrize("temperature", [299.9, 1600.1, np.array([300.0, 1700.0])])
    def test_density_range(self, temperature):
        with pytest.raises(ValueError, match="bound"):
            SS304().density(at(temperature))


class TestAlloy718:
    @pytest.mark.parametrize("temperature", [300, 1000])
    def test_density(self, temperature):
        density = Alloy718().density
        assert density(at(temperature)) == 8221
        assert density.value_as(at(temperature), "lb/in^3") == pytest.approx(
            0.297, abs=5e-6
        )


@pytest.mark.parametrize(
    ("material", "composition", "density", "location"),
    [
        (SS304(), "brinkman1984", "choong1975", "Equation 16"),
        (Alloy718(), "levine1967", "muzyka1975", "Figure 4"),
    ],
)
def test_references(material, composition, density, location):
    assert composition in str(material.elements.reference)
    assert density in str(material.density.reference)
    assert location in str(material.density.reference)


@pytest.mark.parametrize("material", [SS304(), Alloy718()])
def test_only_density_is_defined(material):
    assert material.list_properties() == ["density"]
