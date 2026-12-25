# SPDX-FileCopyrightText: 2026 matproplib contributors
#
# SPDX-License-Identifier: LGPL-2.1-or-later

import math

import numpy as np
import periodictable as pt
import pytest
from pydantic import ValidationError

from matproplib import OperationalConditions
from matproplib.library.uranium import UO2, uranium_dioxide_elements
from matproplib.properties.dependent import Density

URANIUM = {"u234": 0.03, "u235": 3.5, "u236": 0.01}


def at(temperature):
    return OperationalConditions(temperature=temperature)


def fuel(density=10412.0):
    return UO2(elements=uranium_dioxide_elements(**URANIUM), density=density)


def weight_percent(elements):
    """Weight percent of each isotope in the uranium"""  # noqa: DOC201
    mass = {
        name: e.fraction * pt.U[int(name[1:])].mass
        for name, e in elements
        if name != "O"
    }
    return {name: 100 * m / sum(mass.values()) for name, m in mass.items()}


def enthalpy(t):
    """PNNL-39258, Equation 2-6, with two oxygen atoms per uranium atom"""  # noqa: DOC201
    return (
        296.7 * 535.285 / math.expm1(535.285 / t)
        + 2.43e-2 * t**2 / 2
        + 8.745e7 * math.exp(-1.577e5 / (8.3143 * t))
    )


class TestUraniumDioxideElements:
    def test_composition(self):
        elements = uranium_dioxide_elements(**URANIUM)
        assert weight_percent(elements) == pytest.approx(
            {"U234": 0.03, "U235": 3.5, "U236": 0.01, "U238": 96.46}, rel=1e-12
        )
        atoms = {name: e.fraction for name, e in elements}
        oxygen = atoms.pop("O")
        assert oxygen / sum(atoms.values()) == pytest.approx(2, rel=1e-14)

    @pytest.mark.parametrize(
        ("weights", "names"),
        [
            ((0, 0, 0), {"U238"}),
            ((0, 100, 0), {"U235"}),
            ((0, 0.711, 0), {"U235", "U238"}),
            ((10, 80, 10), {"U234", "U235", "U236"}),
        ],
    )
    def test_absent_isotopes_are_left_out(self, weights, names):
        elements = uranium_dioxide_elements(
            u234=weights[0], u235=weights[1], u236=weights[2]
        )
        assert {name for name, _ in elements} == names | {"O"}

    @pytest.mark.parametrize("name", URANIUM)
    @pytest.mark.parametrize("bad", [-0.1, 100.1, math.nan, math.inf])
    def test_invalid_percentage(self, name, bad):
        with pytest.raises(ValueError, match="from 0 to 100"):
            uranium_dioxide_elements(**{**URANIUM, name: bad})

    def test_total_above_100(self):
        with pytest.raises(ValueError, match="more than 100"):
            uranium_dioxide_elements(u234=1, u235=99, u236=0.1)

    @pytest.mark.parametrize("name", URANIUM)
    def test_every_isotope_is_required(self, name):
        weights = {k: v for k, v in URANIUM.items() if k != name}
        with pytest.raises(TypeError, match=name):
            uranium_dioxide_elements(**weights)


class TestUO2:
    @pytest.mark.parametrize("missing", ["elements", "density"])
    def test_required_inputs(self, missing):
        inputs = {"elements": uranium_dioxide_elements(**URANIUM), "density": 10412.0}
        del inputs[missing]
        with pytest.raises(ValidationError, match=missing):
            UO2(**inputs)

    @pytest.mark.parametrize("temperature", [300, 566.483, 3000])
    def test_density_is_as_supplied(self, temperature):
        assert fuel().density(at(temperature)) == 10412

    # Worked out from Equations 2-1, 2-4 and 2-5 with 40-digit arithmetic. The
    # densities are 95%, 90% and about 98.5% of theoretical.
    @pytest.mark.parametrize(
        ("density", "temperature", "expected"),
        [
            (10412, 300, 8.402992416479),
            (10412, 600, 5.186494295927),
            (10412, 1000, 3.434189679430),
            (10412, 1500, 2.442688385593),
            (10412, 2800, 2.656704297537),
            (9864, 600, 4.796532318790),
            (10800, 600, 5.474303189923),
        ],
    )
    def test_thermal_conductivity(self, density, temperature, expected):
        k = fuel(density).thermal_conductivity(at(temperature))
        assert k == pytest.approx(expected, rel=1e-11)

    def test_thermal_conductivity_follows_density(self):
        material = fuel()
        material.density = Density(value=10.8, unit="g/cm^3")
        k = material.thermal_conductivity(at(600))
        assert k == pytest.approx(5.474303189923, rel=1e-11)

    @pytest.mark.parametrize("density", [9863, 10807, 10960])
    def test_thermal_conductivity_density_range(self, density):
        material = fuel(density)
        with pytest.raises(ValueError, match=r"90% to 98\.6%"):
            material.thermal_conductivity(at(600))
        assert material.density(at(600)) == density
        assert material.specific_heat_capacity(at(600)) > 0

    @pytest.mark.parametrize(
        ("temperature", "expected"),
        [
            (300, 236.3809083446),
            (600, 292.3600391535),
            (1000, 314.0254998973),
            (1500, 332.3980388661),
            (2800, 605.6735507483),
            (3113.15, 758.3098019200),
        ],
    )
    def test_specific_heat(self, temperature, expected):
        cp = fuel().specific_heat_capacity(at(temperature))
        assert cp == pytest.approx(expected, rel=1e-11)

    @pytest.mark.parametrize("temperature", [301, 566.483, 900, 1800, 2600, 3100])
    def test_specific_heat_is_the_slope_of_enthalpy(self, temperature):
        step = 0.01
        slope = (enthalpy(temperature + step) - enthalpy(temperature - step)) / 0.02
        cp = fuel().specific_heat_capacity(at(temperature))
        assert cp == pytest.approx(slope, rel=1e-7)

    def test_arrays(self):
        t = at(np.array([300.0, 600.0, 2800.0]))
        np.testing.assert_allclose(
            fuel().thermal_conductivity(t),
            [8.402992416479, 5.186494295927, 2.656704297537],
            rtol=1e-11,
        )
        np.testing.assert_allclose(
            fuel().specific_heat_capacity(t),
            [236.3809083446, 292.3600391535, 605.6735507483],
            rtol=1e-11,
        )

    @pytest.mark.parametrize(
        ("prop", "temperature"),
        [
            ("thermal_conductivity", 299.9),
            ("thermal_conductivity", 2800.1),
            ("specific_heat_capacity", 299.9),
            ("specific_heat_capacity", 3113.2),
        ],
    )
    def test_out_of_range(self, prop, temperature):
        with pytest.raises(ValueError, match="bound"):
            getattr(fuel(), prop)(at(temperature))

    @pytest.mark.parametrize("prop", ["thermal_conductivity", "specific_heat_capacity"])
    @pytest.mark.parametrize("bad", [200.0, 4000.0])
    def test_one_bad_array_value(self, prop, bad):
        with pytest.raises(ValueError, match="bound"):
            getattr(fuel(), prop)(at(np.array([400.0, bad, 600.0])))

    def test_references(self):
        for prop, location in [
            ("thermal_conductivity", "Equations 2-1 and 2-4"),
            ("specific_heat_capacity", "Equation 2-5"),
        ]:
            reference = str(getattr(fuel(), prop).reference)
            assert "matlib2026" in reference
            assert location in reference
        assert fuel().density.reference is None

    def test_omitted_properties_are_undefined(self):
        with pytest.raises(NotImplementedError):
            fuel().coefficient_thermal_expansion(at(300))

    def test_openmc(self):
        openmc = pytest.importorskip("openmc")
        native = fuel().convert("openmc", at(600), temperature_to_neutronics_code=True)
        assert isinstance(native, openmc.Material)
        assert native.get_mass_density() == pytest.approx(10.412, rel=1e-6)
        assert native.temperature == 600

        atoms = native.get_nuclide_atom_densities()
        uranium = {n: d for n, d in atoms.items() if n.startswith("U")}
        oxygen = sum(d for n, d in atoms.items() if n.startswith("O"))
        assert oxygen / sum(uranium.values()) == pytest.approx(2, rel=1e-12)
        mass = {n: d * openmc.data.atomic_mass(n) for n, d in uranium.items()}
        percent = {n: 100 * m / sum(mass.values()) for n, m in mass.items()}
        assert percent == pytest.approx(
            {"U234": 0.03, "U235": 3.5, "U236": 0.01, "U238": 96.46}, rel=1e-6
        )
