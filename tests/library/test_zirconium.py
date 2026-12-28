# SPDX-FileCopyrightText: 2026 matproplib contributors
#
# SPDX-License-Identifier: LGPL-2.1-or-later

import itertools
import string

import numpy as np
import periodictable as pt
import pytest

from matproplib import OperationalConditions
from matproplib.library.zirconium import Zircaloy4

# PNNL-39258, Table 3-2: temperature (K) and specific heat capacity (J/(kg·K))
SPECIFIC_HEAT = [
    (290, 279), (300, 281), (400, 302), (640, 331), (1090, 375), (1093, 502),
    (1113, 590), (1133, 615), (1153, 719), (1173, 816), (1193, 770), (1213, 619),
    (1233, 469), (1248, 356),
]  # fmt: skip
WEIGHT_PERCENT = {"Zr": 98.115, "Sn": 1.45, "Fe": 0.21, "Cr": 0.10, "O": 0.125}


def at(temperature):
    return OperationalConditions(temperature=temperature)


class TestZircaloy4:
    zr4 = Zircaloy4()

    def test_composition(self):
        elements = dict(self.zr4.elements)
        assert set(elements) == set(WEIGHT_PERCENT)
        assert sum(e.fraction for e in elements.values()) == pytest.approx(1)

        # Recover the weights from the stored atomic fractions.
        mass = {s: e.fraction * getattr(pt, s).mass for s, e in elements.items()}
        weights = {s: 100 * m / sum(mass.values()) for s, m in mass.items()}
        assert weights == pytest.approx(WEIGHT_PERCENT, rel=1e-10)

        # ASTM B353-71 grade RA-2, and the oxygen range ordered by ORNL.
        assert 1.20 <= weights["Sn"] <= 1.70
        assert 0.18 <= weights["Fe"] <= 0.24
        assert 0.07 <= weights["Cr"] <= 0.13
        assert 0.28 <= weights["Fe"] + weights["Cr"] <= 0.37
        assert 0.10 <= weights["O"] <= 0.15

    @pytest.mark.parametrize("temperature", [285, 300, 566.483, 1200])
    def test_density_is_constant(self, temperature):
        assert self.zr4.density(at(temperature)) == 6520

    # Worked out from Equation 3-1 with exact decimal arithmetic.
    @pytest.mark.parametrize(
        ("temperature", "expected"),
        [
            (285, 12.4615449905),
            (300, 12.677036),
            (600, 16.475288),
            (1000, 21.559),
            (1770, 41.562396644),
        ],
    )
    def test_thermal_conductivity(self, temperature, expected):
        k = self.zr4.thermal_conductivity(at(temperature))
        assert k == pytest.approx(expected, rel=1e-10)

    @pytest.mark.parametrize(("temperature", "expected"), SPECIFIC_HEAT)
    def test_specific_heat_table(self, temperature, expected):
        cp = self.zr4.specific_heat_capacity(at(temperature))
        assert cp == pytest.approx(expected, rel=1e-12)

    @pytest.mark.parametrize(("low", "high"), list(itertools.pairwise(SPECIFIC_HEAT)))
    def test_specific_heat_midpoints(self, low, high):
        cp = self.zr4.specific_heat_capacity(at((low[0] + high[0]) / 2))
        assert cp == pytest.approx((low[1] + high[1]) / 2, rel=1e-12)

    def test_specific_heat_is_constant_outside_the_table(self):
        cp = self.zr4.specific_heat_capacity
        assert cp(at(285)) == 279
        assert cp(at(1300)) == 356

    def test_arrays(self):
        t = np.array([300.0, 600.0, 1000.0])
        k = self.zr4.thermal_conductivity(at(t))
        np.testing.assert_allclose(k, [12.677036, 16.475288, 21.559], rtol=1e-10)
        cp = self.zr4.specific_heat_capacity(at(np.array([300.0, 520.0, 1173.0])))
        np.testing.assert_allclose(cp, [281, 316.5, 816], rtol=1e-12)

    @pytest.mark.parametrize(
        ("prop", "temperature"),
        [
            ("thermal_conductivity", 284.9),
            ("thermal_conductivity", 1770.1),
            ("specific_heat_capacity", 284.9),
            ("specific_heat_capacity", 1300.1),
        ],
    )
    def test_out_of_range(self, prop, temperature):
        with pytest.raises(ValueError, match="bound"):
            getattr(self.zr4, prop)(at(temperature))

    @pytest.mark.parametrize("prop", ["thermal_conductivity", "specific_heat_capacity"])
    @pytest.mark.parametrize("bad", [200.0, 2000.0])
    def test_one_bad_array_value(self, prop, bad):
        with pytest.raises(ValueError, match="bound"):
            getattr(self.zr4, prop)(at(np.array([300.0, bad, 600.0])))

    def test_references(self):
        assert "chapman1976" in str(self.zr4.elements.reference)
        for prop, equation in [
            ("density", "Equation 3-8"),
            ("thermal_conductivity", "Equation 3-1"),
            ("specific_heat_capacity", "Table 3-2"),
        ]:
            reference = str(getattr(self.zr4, prop).reference)
            assert "matlib2026" in reference
            assert equation in reference

    def test_omitted_properties_are_undefined(self):
        with pytest.raises(NotImplementedError):
            self.zr4.coefficient_thermal_expansion(at(300))

    def test_openmc(self):
        openmc = pytest.importorskip("openmc")
        native = self.zr4.convert("openmc", at(600), temperature_to_neutronics_code=True)
        assert native.get_mass_density() == pytest.approx(6.52, rel=1e-6)
        assert native.temperature == 600
        total = native.get_mass_density()
        for symbol, percent in WEIGHT_PERCENT.items():
            fraction = sum(
                native.get_mass_density(n)
                for n in native.get_nuclides()
                if n.rstrip(string.digits) == symbol
            )
            # OpenMC sums isotope masses instead of using natural element masses.
            assert 100 * fraction / total == pytest.approx(percent, rel=1e-3)
        assert openmc.Material is type(native)
