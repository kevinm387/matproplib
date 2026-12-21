# SPDX-FileCopyrightText: 2026 matproplib contributors
#
# SPDX-License-Identifier: LGPL-2.1-or-later

import math
import string
import warnings
from collections import Counter

import pytest

from matproplib.converters.geouned import export_materials
from matproplib.library.copper import Bronze
from matproplib.library.steel import SS316_L
from matproplib.library.tungsten import PlanseeTungsten

BRONZE = "copper.Bronze"
STEEL = "steel.SS316_L"
TUNGSTEN = "tungsten.PlanseeTungsten"


def test_paired_export():
    openmc = pytest.importorskip("openmc")
    keys = [STEEL, BRONZE, STEEL, TUNGSTEN]
    records = export_materials(keys, temperature_k=300)
    assert list(records) == [BRONZE, STEEL, TUNGSTEN]

    # Library densities at 300 K, converted from kg/m³ to g/cm³.
    for key, material_id, source, density in [
        (BRONZE, 1, Bronze(), 8.8775),
        (STEEL, 2, SS316_L(), 7.95443722),
        (TUNGSTEN, 3, PlanseeTungsten(), 19.25),
    ]:
        record = records[key]
        native = record.openmc_material
        assert isinstance(native, openmc.Material)
        assert native.name == source.name
        assert native.temperature == 300
        assert native.id == record.material_id == material_id
        assert native.density_units == "g/cm3"
        assert native.density == record.density_g_cm3 == pytest.approx(density)
        assert record.tag == f"_m{material_id}_"
        assert record.geouned_line == f"{material_id} {native.density} {key}\n"

        atoms = Counter()
        for nuclide in native.nuclides:
            assert nuclide.percent_type == "ao"
            atoms[nuclide.name.rstrip(string.digits)] += nuclide.percent
        assert atoms.total() == pytest.approx(1)
        assert atoms == pytest.approx({
            symbol: element.fraction for symbol, element in source.elements
        })


def test_independent_exports():
    openmc = pytest.importorskip("openmc")
    keys = [STEEL, BRONZE]
    with warnings.catch_warnings():
        warnings.simplefilter("error", openmc.mixin.IDWarning)
        first = export_materials(keys, temperature_k=300)
        again = export_materials(reversed(keys), temperature_k=300)
        hot = export_materials([STEEL], temperature_k=600)[STEEL]

    assert [r.geouned_line for r in first.values()] == [
        r.geouned_line for r in again.values()
    ]
    cold = first[STEEL]
    assert cold.openmc_material is not again[STEEL].openmc_material
    assert cold.material_id == 2
    assert hot.material_id == 1
    assert hot.openmc_material.temperature == 600
    assert hot.density_g_cm3 == pytest.approx(7.81766488)
    assert cold.openmc_material.temperature == 300
    assert cold.density_g_cm3 == pytest.approx(7.95443722)


def test_missing_key():
    with pytest.raises(KeyError, match="unknown"):
        export_materials([STEEL, "unknown"], temperature_k=300)
    with pytest.raises(ValueError, match="At least one"):
        export_materials([], temperature_k=300)


@pytest.mark.parametrize("temperature", [0, -1, math.nan, math.inf, True])
def test_invalid_temperature(temperature):
    with pytest.raises(ValueError, match="temperature_k"):
        export_materials([BRONZE], temperature_k=temperature)


@pytest.mark.parametrize("temperature", [299, 1601])
def test_steel_density_bounds(temperature):
    pytest.importorskip("openmc")
    with pytest.raises(ValueError, match="bound"):
        export_materials([STEEL], temperature_k=temperature)
