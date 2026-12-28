# SPDX-FileCopyrightText: 2026 matproplib contributors
#
# SPDX-License-Identifier: LGPL-2.1-or-later

import hashlib
import itertools
import math
import string
import warnings
from collections import Counter
from dataclasses import replace

import numpy as np
import periodictable as pt
import pytest

from matproplib.conditions import OperationalConditions
from matproplib.converters.geouned import (
    ConditionsSI,
    ElementalBoron,
    ElementalComposition,
    FinalDensity,
    MaterialRequest,
    MaterialRequestError,
    UraniumIsotopes,
    export_material_batch,
    export_materials,
)
from matproplib.library.copper import Bronze
from matproplib.library.fluids import borated_water_elements
from matproplib.library.steel import SS316_L
from matproplib.library.tungsten import PlanseeTungsten

BRONZE = "copper.Bronze"
STEEL = "steel.SS316_L"
TUNGSTEN = "tungsten.PlanseeTungsten"
ZIRCALOY = "zirconium.Zircaloy4"
FUEL = "uranium.UO2"
SS304 = "steel.SS304"
ALLOY718 = "nickel.Alloy718"
SUPPLIED = "supplied.Elements"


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


WATER = "fluids.Water"
BORATED = "fluids.BoratedWater"
HELIUM = "fluids.Helium"
RHO = FinalDensity(0.740582068, "g/cm^3", source="density source")
BORON = ElementalBoron(975.0, b10_atom_fraction=0.1982, source="boron source")


def at(temperature, **conditions):
    return OperationalConditions(temperature=temperature, **conditions)


def model(ref, key, temperature):
    return MaterialRequest(ref, key, temperature, at(temperature))


def water(ref, t=566.483, density=RHO, boron=BORON):
    return MaterialRequest(ref, BORATED, t, density, boron=boron)


def ids(batch):
    return {ref: item.record.material_id for ref, item in batch.resolved.items()}


@pytest.fixture
def no_index():
    # Without a cross-section index, OpenMC uses natural abundances.
    openmc = pytest.importorskip("openmc")
    index = openmc.config.pop("cross_sections", None)
    yield openmc
    if index is not None:
        openmc.config["cross_sections"] = index


def test_batch_matches_single_export():
    pytest.importorskip("openmc")
    keys = [STEEL, BRONZE, TUNGSTEN]
    single = export_materials(keys, temperature_k=300)
    batch = export_material_batch([model(key, key, 300) for key in keys])
    assert batch.geouned_text() == "".join(r.geouned_line for r in single.values())
    for record in batch.records:
        native, expected = record.openmc_material, single[record.key].openmc_material
        assert native.nuclides == expected.nuclides
        assert native.temperature == expected.temperature
        assert native.name == expected.name
        assert native.id == expected.id


def test_batch_two_steel_temperatures():
    pytest.importorskip("openmc")
    batch = export_material_batch([model("hot", STEEL, 600), model("cold", STEEL, 300)])
    assert ids(batch) == {"cold": 1, "hot": 2}
    assert [r.density_g_cm3 for r in batch.records] == pytest.approx(
        [7.95443722, 7.81766488], rel=1e-12
    )
    assert [r.openmc_material.temperature for r in batch.records] == [300, 600]
    assert [r.tag for r in batch.records] == ["_m1_", "_m2_"]


def test_batch_water_sharing(no_index):  # noqa: ARG001
    shared = export_material_batch([water("a"), water("b"), water("c")])
    assert ids(shared) == {"a": 1, "b": 1, "c": 1}
    assert shared.geouned_text() == "1 0.740582068 fluids.BoratedWater\n"
    assert len(shared.openmc_materials()) == 1

    split = export_material_batch([water("a"), water("b"), water("c", t=600.0)])
    assert ids(split) == {"a": 1, "b": 1, "c": 2}
    assert split.geouned_text() == (
        "1 0.740582068 fluids.BoratedWater\n2 0.740582068 fluids.BoratedWater\n"
    )
    assert [m.temperature for m in split.openmc_materials()] == [566.483, 600]


def test_batch_borated_water_content(no_index):
    content = export_material_batch([water("a")]).resolved["a"].content
    fractions = {name: fraction for name, fraction, _ in content.nuclides}
    # OpenMC's helper gives an independent composition, which is not normalised
    # and uses slightly different element masses.
    helper = no_index.model.borated_water(975.0, density=0.740582068).nuclides
    total = sum(n.percent for n in helper)
    assert fractions == pytest.approx(
        {n.name: n.percent / total for n in helper}, rel=2e-5
    )
    assert fractions == pytest.approx(
        {
            "B10": 0.000107376827,
            "B11": 0.000434383149,
            "H1": 0.666201722931,
            "H2": 0.000103770418,
            "O16": 0.332360043029,
            "O17": 0.000126264891,
            "O18": 0.000666438754,
        },
        abs=1e-12,
    )
    assert {basis for *_, basis in content.nuclides} == {"ao"}
    assert content.thermal_scattering == (("c_H_in_H2O", 1.0),)
    assert content.density_g_cm3 == 0.740582068
    assert content.transport_temperature_k == 566.483
    expansion = content.nuclide_expansion
    assert expansion.openmc_version == no_index.__version__
    assert expansion.cross_sections is None
    assert expansion.cross_sections_sha256 is None
    assert expansion.missing_isotopes == ()


def test_batch_missing_isotope_reported(no_index, tmp_path):
    index = tmp_path / "cross_sections.xml"
    names = ["H1", "H2", "B10", "B11", "O16", "O17"]
    index.write_text(
        "<cross_sections>"
        + "".join(
            f'<library materials="{n}" path="{n}.h5" type="neutron"/>' for n in names
        )
        + "</cross_sections>",
        encoding="utf-8",
    )
    with no_index.config.patch("cross_sections", index):
        content = export_material_batch([water("a")]).resolved["a"].content
    fractions = {name: fraction for name, fraction, _ in content.nuclides}
    assert fractions["O16"] == pytest.approx(0.333026481783, abs=1e-12)
    assert "O18" not in fractions
    expansion = content.nuclide_expansion
    assert expansion.missing_isotopes == ("O18",)
    assert expansion.cross_sections == str(index.resolve())
    digest = hashlib.sha256(index.read_bytes()).hexdigest()
    assert expansion.cross_sections_sha256 == digest


def test_batch_order_and_repeats():
    pytest.importorskip("openmc")
    requests = [water("w"), water("w2", t=600.0), model("s", STEEL, 300)]
    requests.append(model("b", BRONZE, 300))
    first = export_material_batch(requests)
    text = first.geouned_text()
    for order in itertools.permutations(requests):
        again = export_material_batch(iter(order))
        assert again.geouned_text() == text
        assert ids(again) == ids(first)
        assert {r: i.content for r, i in again.resolved.items()} == {
            r: i.content for r, i in first.resolved.items()
        }

    first.records[0].openmc_material.add_nuclide("Fe56", 0.1)
    assert again.geouned_text() == text
    again.openmc_materials()


@pytest.mark.parametrize(
    "other",
    [
        {"key": WATER, "boron": None},
        {"transport_temperature_k": 566.484},
        {"density": replace(RHO, value=0.740582069)},
        {"density": replace(RHO, source_conditions=at(566.483))},
        {"boron": replace(BORON, mass_ppm_of_solution=975.1)},
        {"boron": replace(BORON, b10_atom_fraction=0.1983)},
    ],
)
def test_batch_identity(other):
    pytest.importorskip("openmc")
    batch = export_material_batch([water("a"), replace(water("b"), **other)])
    assert sorted(ids(batch).values()) == [1, 2]


def test_batch_identity_of_density_basis_and_source():
    pytest.importorskip("openmc")
    # Bronze's library density, supplied as a value instead.
    supplied = FinalDensity(8.8775, "g/cm^3", source="density source")
    prescribed = MaterialRequest("b", BRONZE, 300, supplied)
    batch = export_material_batch([model("a", BRONZE, 300), prescribed])
    assert sorted(ids(batch).values()) == [1, 2]
    assert batch.resolved["a"].density_basis == "library_model"
    assert batch.resolved["b"].density_basis == "prescribed_final"

    pressure = [at(566, pressure=p) for p in (1.5e7, 1.6e7)]
    batch = export_material_batch([
        water(str(i), density=replace(RHO, source_conditions=conditions))
        for i, conditions in enumerate(pressure)
    ])
    assert ids(batch) == {"0": 1, "1": 2}

    # Citations stay with each request but do not split the record.
    batch = export_material_batch([
        water("a"),
        water("b", density=replace(RHO, source="another source")),
    ])
    assert ids(batch) == {"a": 1, "b": 1}
    assert batch.resolved["b"].request.density.source == "another source"
    assert batch.resolved["a"].record is batch.resolved["b"].record


def test_batch_conditions():
    pytest.importorskip("openmc")
    source = OperationalConditions(
        temperature={"value": 560, "unit": "degF"},
        pressure={"value": 2250, "unit": "psi"},
    )
    batch = export_material_batch([
        water("w", density=replace(RHO, source_conditions=source)),
        model("s", STEEL, 300),
        water("none"),
    ])
    item = batch.resolved["w"]
    assert item.evaluated_conditions is None
    assert item.source_conditions.temperature_k == pytest.approx(566.4833333)
    assert item.source_conditions.pressure_pa == pytest.approx(15513203.9)
    assert item.content.transport_temperature_k == 566.483
    assert batch.resolved["s"].evaluated_conditions == ConditionsSI(300.0, None)
    assert batch.resolved["s"].source_conditions is None
    assert batch.resolved["none"].source_conditions is None

    # Later changes to the caller's object do not reach the batch.
    source.pressure = None
    assert item.request.density.source_conditions.pressure is not None
    with pytest.raises(TypeError):
        batch.resolved["new"] = item


def test_batch_supplied_density():
    pytest.importorskip("openmc")
    batch = export_material_batch([
        # The steel density model stops at 300 K, but is not used here.
        MaterialRequest("s", STEEL, 250, FinalDensity(5, "g/cm^3", "source")),
        water("w", density=FinalDensity(0.981002532, "g/cm^3", "source")),
        water("si", density=FinalDensity(981.002532, "kg/m^3", "source")),
    ])
    assert batch.resolved["s"].record.density_g_cm3 == 5
    assert batch.resolved["w"].record.openmc_material.density == 0.981002532
    si = batch.resolved["si"].record.density_g_cm3
    assert si == pytest.approx(0.981002532, rel=1e-14)


GOOD = MaterialRequest("x", STEEL, 300, at(300))


@pytest.mark.parametrize(
    ("bad", "field"),
    [
        (replace(GOOD, ref="good"), "ref"),
        (replace(GOOD, ref=" "), "ref"),
        (replace(GOOD, ref=1), "ref"),
        (replace(GOOD, key="fuel.UO2"), "key"),
        (replace(GOOD, key=["steel"]), "key"),
        *(
            (replace(GOOD, transport_temperature_k=t), "transport_temperature_k")
            for t in (math.nan, math.inf, 0, -1, True, "300", [300.0], None)
        ),
        (replace(GOOD, density=at(301)), "density.temperature"),
        (replace(GOOD, transport_temperature_k=299, density=at(299)), "bound"),
        (replace(GOOD, density=at(math.nan)), "density.temperature"),
        (replace(GOOD, density=at(np.array([300.0, 400.0]))), "density.temperature"),
        (replace(GOOD, density=at(300, pressure=1e5)), "density.pressure"),
        (replace(GOOD, density=at(300, magnetic_field=1)), "density.magnetic_field"),
        (replace(GOOD, density=None), "density"),
        (replace(GOOD, density=8.0), "density"),
        (replace(GOOD, boron=BORON), "boron"),
        (water("x", density=at(566.483)), "density"),
        *(
            (water("x", density=replace(RHO, value=v)), "density.value")
            for v in (math.nan, math.inf, 0, -1, True, "1", np.array([1.0]))
        ),
        *(
            (water("x", density=replace(RHO, unit=u)), "density.unit")
            for u in ("K", "nonsense", "", "g/(cm^3", None)
        ),
        (water("x", density=replace(RHO, source=" ")), "density.source"),
        (
            water("x", density=replace(RHO, source_conditions=at(300, pressure=-1))),
            "density.source_conditions.pressure",
        ),
        (
            water("x", density=replace(RHO, source_conditions=300)),
            "density.source_conditions",
        ),
        (water("x", boron=None), "boron"),
        *(
            (
                water("x", boron=replace(BORON, mass_ppm_of_solution=ppm)),
                "boron.mass_ppm_of_solution",
            )
            for ppm in (0, -1, 1e6, math.nan, True)
        ),
        *(
            (
                water("x", boron=replace(BORON, b10_atom_fraction=b10)),
                "boron.b10_atom_fraction",
            )
            for b10 in (-0.1, 1.1, math.nan, True, "0.2", None)
        ),
        (water("x", boron=replace(BORON, source="")), "boron.source"),
        ("steel", "request"),
    ],
)
def test_batch_rejection(bad, field):
    with pytest.raises(MaterialRequestError) as error:
        export_material_batch([replace(GOOD, ref="good"), bad])
    (problem,) = error.value.problems
    assert problem.index == 1
    if isinstance(bad, MaterialRequest) and isinstance(bad.ref, str):
        assert problem.ref == bad.ref
        assert f"request 1 (ref={bad.ref!r})" in str(error.value)
    if field == "bound":
        assert problem.field == "density.temperature"
        assert "bound" in problem.cause
    else:
        assert problem.field == field


def test_batch_rejects_whole_batch():
    with pytest.raises(MaterialRequestError, match="Use a list"):
        export_material_batch({"a": GOOD})
    with pytest.raises(ValueError, match="At least one"):
        export_material_batch([])
    with pytest.raises(MaterialRequestError) as error:
        export_material_batch([
            replace(GOOD, key="unknown", transport_temperature_k=0),
            water("w", boron=None),
        ])
    assert [(p.index, p.field) for p in error.value.problems] == [
        (0, "transport_temperature_k"),
        (0, "key"),
        (1, "boron"),
    ]


@pytest.mark.filterwarnings("ignore:Another Material instance")
@pytest.mark.parametrize(
    "edit",
    [
        lambda m: setattr(m, "id", 987654),
        lambda m: setattr(m, "name", "other"),
        lambda m: m.set_density("g/cm3", math.nextafter(m.density, 1)),
        lambda m: m.set_density("kg/m3", m.density),
        lambda m: setattr(m, "temperature", 567),
        lambda m: m.nuclides.__setitem__(
            0, m.nuclides[0]._replace(percent=m.nuclides[0].percent * (1 + 1e-14))
        ),
        lambda m: m.nuclides.__setitem__(0, m.nuclides[0]._replace(percent_type="wo")),
        lambda m: m.remove_nuclide("O18"),
        lambda m: m.add_nuclide("Fe56", 0.1),
        lambda m: m.add_s_alpha_beta("c_D_in_D2O"),
        lambda m: m._sab.clear(),  # noqa: SLF001
        lambda m: m._sab.__setitem__(0, ("c_H_in_H2O", 0.5)),  # noqa: SLF001
    ],
)
def test_batch_detects_edits(edit):
    pytest.importorskip("openmc")
    batch = export_material_batch([water("a"), model("s", STEEL, 300)])
    edit(batch.resolved["a"].record.openmc_material)
    with pytest.raises(ValueError, match="changed since export"):
        batch.geouned_text()
    with pytest.raises(ValueError, match="changed since export"):
        batch.openmc_materials()


@pytest.mark.filterwarnings("ignore:Another Material instance")
def test_batch_round_trip(tmp_path):
    openmc = pytest.importorskip("openmc")
    batch = export_material_batch([
        water("a"),
        water("b", t=600),
        MaterialRequest("c", WATER, 566.483, RHO),
        model("d", STEEL, 300),
        model("e", STEEL, 600),
        model("f", BRONZE, 300),
        model("g", TUNGSTEN, 300),
    ])
    batch.openmc_materials().export_to_xml(tmp_path / "materials.xml")
    reloaded = {m.id: m for m in openmc.Materials.from_xml(tmp_path / "materials.xml")}
    rows = [line.split() for line in batch.geouned_text().splitlines()]
    assert [int(row[0]) for row in rows] == sorted(reloaded) == list(range(1, 8))
    for item in batch.resolved.values():
        native, content = reloaded[item.record.material_id], item.content
        assert tuple(map(tuple, native.nuclides)) == content.nuclides
        assert tuple(native._sab) == content.thermal_scattering  # noqa: SLF001
        assert native.density_units == "g/cm3"
        assert native.density == content.density_g_cm3
        assert native.temperature == content.transport_temperature_k
        row = rows[item.record.material_id - 1]
        assert float(row[1]) == content.density_g_cm3
        assert row[2] == item.request.key


def _boron(content, mass):
    # Boron ppm by mass of solution, and B-10 atom fraction.
    atoms = {name: fraction for name, fraction, _ in content.nuclides}
    total = sum(fraction * mass(name) for name, fraction in atoms.items())
    boron = {name: atoms.get(name, 0) for name in ("B10", "B11")}
    ppm = 1e6 * sum(n * mass(name) for name, n in boron.items()) / total
    return ppm, boron["B10"] / sum(boron.values())


@pytest.mark.parametrize("b10", [0, 0.1982, 1])
def test_batch_boron_recalculation(no_index, b10):
    request = water("a", boron=replace(BORON, b10_atom_fraction=b10))
    content = export_material_batch([request]).resolved["a"].content
    names = {name for name, *_ in content.nuclides}
    assert ("B10" in names) == (b10 > 0)
    assert ("B11" in names) == (b10 < 1)

    # The library's natural H and O masses with its isotopic boron masses.
    library = {"H": pt.H.mass, "O": pt.O.mass, "B10": pt.B[10].mass}
    library["B11"] = pt.B[11].mass
    ppm, fraction = _boron(content, lambda n: library.get(n) or library[n[0]])
    assert ppm == pytest.approx(975, rel=1e-9)
    assert fraction == pytest.approx(b10, rel=1e-9)

    # OpenMC's isotope masses throughout.
    ppm, fraction = _boron(content, no_index.data.atomic_mass)
    assert ppm == pytest.approx(975, rel=1e-4)
    assert fraction == pytest.approx(b10, rel=1e-9)


@pytest.mark.parametrize(
    ("ppm", "b10"), [(0, 0.2), (1e6, 0.2), (math.nan, 0.2), (975, -0.1), (975, 1.1)]
)
def test_borated_water_elements_bounds(ppm, b10):
    with pytest.raises(ValueError, match="must be"):
        borated_water_elements(ppm, b10)


@pytest.mark.parametrize("key", [WATER, BORATED, HELIUM])
def test_single_export_still_rejects_fluids(key):
    with pytest.raises(KeyError, match=key):
        export_materials([key], temperature_k=300)


def test_batch_evidence():
    pytest.importorskip("openmc")
    steel = FinalDensity(7.9, "g/cm^3", source="density source")
    batch = export_material_batch([
        model("bronze", BRONZE, 300),
        model("steel", STEEL, 300),
        model("tungsten", TUNGSTEN, 300),
        MaterialRequest("water", WATER, 300, RHO),
        water("borated"),
        MaterialRequest("supplied", STEEL, 300, steel),
    ])
    evidence = {ref: item.evidence for ref, item in batch.resolved.items()}
    assert all(e.composition_reference is None for e in evidence.values())

    assert evidence["bronze"].definition_reference is None
    assert "choong1975" in evidence["steel"].definition_reference
    assert evidence["tungsten"].definition_reference is not None
    assert "coolprop" in evidence["water"].definition_reference
    assert evidence["borated"].definition_reference.startswith("Water only: ")

    assert "Equation 18" in evidence["steel"].density_model_reference
    assert evidence["steel"].density_model_range_k == (300, 1600)
    for ref in ("bronze", "tungsten", "water", "borated", "supplied"):
        assert evidence[ref].density_model_reference is None
        assert evidence[ref].density_model_range_k is None


@pytest.mark.filterwarnings("ignore:Another Material instance")
def test_zircaloy_export(tmp_path):
    openmc = pytest.importorskip("openmc")
    single = export_materials([ZIRCALOY], temperature_k=600)[ZIRCALOY]
    assert single.density_g_cm3 == pytest.approx(6.52, rel=1e-14)

    supplied = FinalDensity(6.55, "g/cm^3", source="density source")
    batch = export_material_batch([
        model("cladding", ZIRCALOY, 600),
        model("tube", ZIRCALOY, 600),
        MaterialRequest("supplied", ZIRCALOY, 600, supplied),
    ])
    assert ids(batch) == {"cladding": 1, "tube": 1, "supplied": 2}
    assert batch.records[0].geouned_line == single.geouned_line
    assert batch.records[1].geouned_line == f"2 6.55 {ZIRCALOY}\n"

    batch.openmc_materials().export_to_xml(tmp_path / "materials.xml")
    reloaded = openmc.Materials.from_xml(tmp_path / "materials.xml")
    for native, density in zip(reloaded, [6.52, 6.55], strict=True):
        assert native.density == pytest.approx(density, rel=1e-14)
        assert native.temperature == 600
        elements = {name.rstrip(string.digits) for name in native.get_nuclides()}
        assert elements == {"Zr", "Sn", "Fe", "Cr", "O"}
        assert not native._sab  # noqa: SLF001

    evidence = batch.resolved["cladding"].evidence
    assert "chapman1976" in evidence.composition_reference
    assert "Equation 3-8" in evidence.density_model_reference
    assert evidence.density_model_range_k is None
    assert batch.resolved["supplied"].evidence.density_model_reference is None


URANIUM = UraniumIsotopes(u234=0.03, u235=3.5, u236=0.01, source="isotope source")
FUEL_RHO = FinalDensity(10.4, "g/cm^3", source="density source")


def fuel(ref, t=600, density=FUEL_RHO, uranium=URANIUM):
    return MaterialRequest(ref, FUEL, t, density, uranium=uranium)


@pytest.mark.filterwarnings("ignore:Another Material instance")
def test_fuel_export(tmp_path):
    openmc = pytest.importorskip("openmc")
    batch = export_material_batch([
        fuel("a", uranium=replace(URANIUM, u235=4.0)),
        fuel("b"),
        fuel("same", uranium=replace(URANIUM, source="another source")),
        fuel("hot", t=900),
        fuel("dense", density=replace(FUEL_RHO, value=10500, unit="kg/m^3")),
        water("water"),
        model("cladding", ZIRCALOY, 600),
    ])
    assert ids(batch) == {
        "water": 1,
        "b": 2,
        "same": 2,
        "a": 3,
        "dense": 4,
        "hot": 5,
        "cladding": 6,
    }
    assert batch.records[1].geouned_line == f"2 10.4 {FUEL}\n"
    assert batch.resolved["same"].request.uranium.source == "another source"

    batch.openmc_materials().export_to_xml(tmp_path / "materials.xml")
    reloaded = {m.id: m for m in openmc.Materials.from_xml(tmp_path / "materials.xml")}
    for ref, u235, density in [("a", 4.0, 10.4), ("b", 3.5, 10.4), ("dense", 3.5, 10.5)]:
        item = batch.resolved[ref]
        native = reloaded[item.record.material_id]
        assert native.density == item.content.density_g_cm3 == pytest.approx(density)
        assert native.temperature == 600
        assert item.content.thermal_scattering == ()
        assert not native._sab  # noqa: SLF001

        atoms = {n.name: n.percent for n in native.nuclides}
        assert {n.percent_type for n in native.nuclides} == {"ao"}
        uranium = {n: atoms[n] for n in ("U234", "U235", "U236", "U238")}
        oxygen = sum(p for n, p in atoms.items() if n.startswith("O"))
        assert set(atoms) - set(uranium) <= {"O16", "O17", "O18"}
        assert oxygen == pytest.approx(2 * sum(uranium.values()), rel=1e-12)
        mass = {n: p * openmc.data.atomic_mass(n) for n, p in uranium.items()}
        assert {n: 100 * m / sum(mass.values()) for n, m in mass.items()} == (
            pytest.approx(
                {"U234": 0.03, "U235": u235, "U236": 0.01, "U238": 99.96 - u235},
                rel=1e-6,
            )
        )


def test_fuel_evidence():
    pytest.importorskip("openmc")
    absent = replace(URANIUM, u234=0, u236=0)
    item = export_material_batch([fuel("a", uranium=absent)]).resolved["a"]
    names = {name for name, *_ in item.content.nuclides}
    assert {n for n in names if n.startswith("U")} == {"U235", "U238"}
    assert item.density_basis == "prescribed_final"
    assert "matlib2026" in item.evidence.definition_reference
    assert item.evidence.composition_reference is None
    assert item.evidence.density_model_reference is None


@pytest.mark.parametrize(
    ("bad", "field"),
    [
        (fuel("x", uranium=None), "uranium"),
        (fuel("x", uranium=3.5), "uranium"),
        (fuel("x", uranium=replace(URANIUM, u235=99.97)), "uranium"),
        (fuel("x", uranium=replace(URANIUM, source=" ")), "uranium.source"),
        *(
            (fuel("x", uranium=replace(URANIUM, **{name: value})), f"uranium.{name}")
            for name in ("u234", "u235", "u236")
            for value in (-0.1, 100.1, math.nan, None, "1", True, np.array([1.0]))
        ),
        (fuel("x", density=at(600)), "density"),
        (replace(fuel("x"), boron=BORON), "boron"),
        (replace(GOOD, uranium=URANIUM), "uranium"),
        (replace(water("x"), uranium=URANIUM), "uranium"),
    ],
)
def test_fuel_rejects(bad, field):
    with pytest.raises(MaterialRequestError) as error:
        export_material_batch([replace(GOOD, ref="good"), bad])
    assert [(p.index, p.field) for p in error.value.problems] == [(1, field)]


def test_fuel_isotopes_have_no_default():
    with pytest.raises(TypeError, match="u236"):
        UraniumIsotopes(u234=0.03, u235=3.5, source="isotope source")


def test_single_export_rejects_fuel():
    with pytest.raises(KeyError, match=FUEL):
        export_materials([FUEL], temperature_k=300)


HELIUM_RHO = FinalDensity(0.0016, "g/cm^3", source="density source")


@pytest.mark.filterwarnings("ignore:Another Material instance")
def test_helium_export(tmp_path):
    openmc = pytest.importorskip("openmc")
    # Conditions of the density source are recorded and have no other effect.
    stated = replace(HELIUM_RHO, source_conditions=at(500, pressure=3e6))
    batch = export_material_batch([
        MaterialRequest("gap", HELIUM, 600, HELIUM_RHO),
        MaterialRequest("same", HELIUM, 600, replace(HELIUM_RHO, source="another")),
        MaterialRequest("stated", HELIUM, 600, stated),
        MaterialRequest("hot", HELIUM, 900, HELIUM_RHO),
        MaterialRequest("si", HELIUM, 600, replace(HELIUM_RHO, value=2, unit="kg/m^3")),
        water("water"),
    ])
    assert ids(batch) == {
        "water": 1,
        "gap": 2,
        "same": 2,
        "stated": 3,
        "si": 4,
        "hot": 5,
    }
    assert batch.records[1].geouned_line == f"2 0.0016 {HELIUM}\n"

    batch.openmc_materials().export_to_xml(tmp_path / "materials.xml")
    reloaded = {m.id: m for m in openmc.Materials.from_xml(tmp_path / "materials.xml")}
    for ref, density, temperature in [
        ("gap", 0.0016, 600),
        ("stated", 0.0016, 600),
        ("si", 0.002, 600),
        ("hot", 0.0016, 900),
    ]:
        item = batch.resolved[ref]
        native = reloaded[item.record.material_id]
        assert native.density == item.content.density_g_cm3 == pytest.approx(density)
        assert native.temperature == temperature
        atoms = {n.name: n.percent for n in native.nuclides}
        assert atoms == pytest.approx({"He3": 2e-6, "He4": 0.999998}, rel=1e-9)
        assert {n.percent_type for n in native.nuclides} == {"ao"}
        assert item.content.thermal_scattering == ()
        assert not native._sab  # noqa: SLF001

    assert batch.resolved["gap"].source_conditions is None
    conditions = batch.resolved["stated"].source_conditions
    assert (conditions.temperature_k, conditions.pressure_pa) == (500, 3e6)
    evidence = batch.resolved["gap"].evidence
    assert "coolprop" in evidence.definition_reference
    assert evidence.density_model_reference is None


@pytest.mark.parametrize(
    ("change", "field"),
    [
        ({"density": at(600)}, "density"),
        ({"density": at(600, pressure=2e6)}, "density"),
        ({"density": None}, "density"),
        ({"boron": BORON}, "boron"),
        ({"uranium": URANIUM}, "uranium"),
    ],
)
def test_helium_rejects(change, field):
    request = replace(MaterialRequest("x", HELIUM, 600, HELIUM_RHO), **change)
    with pytest.raises(MaterialRequestError) as error:
        export_material_batch([request])
    assert [p.field for p in error.value.problems] == [field]


@pytest.mark.parametrize(
    ("key", "density", "symbols", "limits"),
    [
        (SS304, 7.783376, {"Fe", "Cr", "Ni", "Mn", "Si", "C"}, (300, 1600)),
        (ALLOY718, 8.221, {"Ni", "Cr", "Fe", "Nb", "Mo", "Ti", "Al"}, None),
    ],
)
@pytest.mark.filterwarnings("ignore:Another Material instance")
def test_alloy_export(key, density, symbols, limits):
    pytest.importorskip("openmc")
    single = export_materials([key], temperature_k=600)[key]
    assert single.density_g_cm3 == pytest.approx(density, rel=1e-12)

    # A supplied density is used unchanged, even far below that of the solid.
    thin = FinalDensity(0.05, "g/cm^3", source="density source")
    batch = export_material_batch([
        model("solid", key, 600),
        MaterialRequest("thin", key, 600, thin),
    ])
    assert ids(batch) == {"thin": 1, "solid": 2}
    assert batch.geouned_text() == f"1 0.05 {key}\n2 {single.density_g_cm3} {key}\n"
    for item in batch.resolved.values():
        names = {name.rstrip(string.digits) for name, *_ in item.content.nuclides}
        assert names == symbols
        assert item.content.thermal_scattering == ()
        assert item.content.density_g_cm3 == item.record.openmc_material.density
    evidence = batch.resolved["solid"].evidence
    assert evidence.composition_reference is not None
    assert evidence.density_model_reference is not None
    assert evidence.density_model_range_k == limits


MIX = ElementalComposition(
    {"Fe": 70.125, "Cr": 20.0, "Ta": 9.625, "B": 0.25}, source="composition source"
)
MIX_RHO = FinalDensity(7.5, "g/cm^3", source="density source")


def supplied(ref, composition=MIX, density=MIX_RHO, t=600):
    return MaterialRequest(ref, SUPPLIED, t, density, composition=composition)


def _element_weights(native, mass):
    grams = Counter()
    for nuclide in native.nuclides:
        fraction = nuclide.percent
        if nuclide.percent_type == "ao":
            fraction *= mass(nuclide.name)
        grams[nuclide.name.split("_")[0].rstrip(string.digits)] += fraction
    return {name: 100 * g / grams.total() for name, g in grams.items()}


@pytest.mark.filterwarnings("ignore:Another Material instance")
def test_supplied_export(tmp_path):
    openmc = pytest.importorskip("openmc")
    weights = dict(MIX.weight_percent)
    other = {**weights, "Fe": 70.12, "Cr": 20.005}
    batch = export_material_batch([
        supplied("a"),
        supplied("order", replace(MIX, weight_percent=list(weights.items())[::-1])),
        supplied("source", replace(MIX, source="another source")),
        supplied("other", replace(MIX, weight_percent=other)),
        supplied("dense", density=replace(MIX_RHO, value=8000, unit="kg/m^3")),
        supplied("hot", t=900),
        model("steel", STEEL, 600),
    ])
    assert ids(batch) == {
        "steel": 1,
        "a": 2,
        "order": 2,
        "source": 2,
        "other": 3,
        "dense": 4,
        "hot": 5,
    }
    assert batch.records[1].geouned_line == f"2 7.5 {SUPPLIED}\n"

    batch.openmc_materials().export_to_xml(tmp_path / "materials.xml")
    reloaded = {m.id: m for m in openmc.Materials.from_xml(tmp_path / "materials.xml")}
    for ref, expected, density in [
        ("a", weights, 7.5),
        ("other", other, 7.5),
        ("dense", weights, 8.0),
    ]:
        item = batch.resolved[ref]
        native = reloaded[item.record.material_id]
        assert native.density == item.content.density_g_cm3 == pytest.approx(density)
        assert {n.percent_type for n in native.nuclides} == {"wo"}
        found = _element_weights(native, openmc.data.atomic_mass)
        assert found == pytest.approx(expected, rel=1e-12)
        assert item.content.thermal_scattering == ()
        assert not native._sab  # noqa: SLF001

    # Everything that was supplied is kept with the result.
    request = batch.resolved["source"].request
    assert request.composition.weight_percent == tuple(weights.items())
    assert request.composition.source == "another source"
    assert request.density == MIX_RHO
    evidence = batch.resolved["a"].evidence
    assert evidence.definition_reference is None
    assert evidence.composition_reference is None


def test_supplied_matches_openmc():
    openmc = pytest.importorskip("openmc")
    native = export_material_batch([supplied("a")]).records[0].openmc_material
    direct = openmc.Material()
    for symbol, percent in MIX.weight_percent:
        direct.add_element(symbol, percent, "wo")
    direct.set_density("g/cm3", 7.5)
    assert native.get_nuclide_atom_densities() == pytest.approx(
        direct.get_nuclide_atom_densities(), rel=1e-12
    )


def test_supplied_composition_is_a_copy():
    weights = {"Fe": 80.0, "Cr": 20.0}
    composition = ElementalComposition(weights, source="composition source")
    weights["Fe"] = 1.0
    assert composition.weight_percent == (("Fe", 80.0), ("Cr", 20.0))
    pairs = ElementalComposition(iter([["Fe", 100.0]]), source="composition source")
    assert pairs.weight_percent == (("Fe", 100.0),)


@pytest.mark.parametrize(("change", "ok"), [(9e-7, True), (1.1e-6, False)])
@pytest.mark.parametrize("sign", [1, -1])
def test_supplied_total(change, ok, sign):
    weights = {"Fe": 80.0 + sign * change, "Cr": 20.0}
    request = supplied("a", replace(MIX, weight_percent=weights))
    if ok:
        pytest.importorskip("openmc")
        batch = export_material_batch([request])
        assert batch.resolved["a"].request.composition.weight_percent == tuple(
            weights.items()
        )
    else:
        with pytest.raises(MaterialRequestError, match="Adds up to"):
            export_material_batch([request])


WEIGHTS = "composition.weight_percent"


@pytest.mark.parametrize(
    ("bad", "field"),
    [
        (supplied("x", None), "composition"),
        (supplied("x", {"Fe": 100.0}), "composition"),
        (supplied("x", replace(MIX, source=" ")), "composition.source"),
        *(
            (supplied("x", replace(MIX, weight_percent=weights)), WEIGHTS)
            for weights in (
                None,
                {},
                "Fe",
                ["Fe", "Cr"],
                [("Fe", 50.0, 50.0)],
                {"Fe": 99.0},
                {"Fe": 101.0},
                {"Fe": 1e308, "Cr": 1e308},
                {"Fe": 0.8, "Cr": 0.2},
                [("Fe", 50.0), ("Cr", 20.0), ("Fe", 30.0)],
                [("Fe", 30.0), ("Cr", 20.0), ("Fe", 80.0)],
                *({"Fe": 80.0, name: 20.0} for name in ("Xx", "fe", "Fe56", "", 26)),
                *({"Fe": 80.0, name: 20.0} for name in ("U", "Tc", "Pu", "n", "D")),
            )
        ),
        *(
            (supplied("x", replace(MIX, weight_percent={"Fe": v})), f"{WEIGHTS}.Fe")
            for v in (0, -1.0, math.nan, math.inf, "100", True, None)
        ),
        (supplied("x", density=at(600)), "density"),
        (supplied("x", density=None), "density"),
        (supplied("x", density=replace(MIX_RHO, source="")), "density.source"),
        (replace(supplied("x"), boron=BORON), "boron"),
        (replace(supplied("x"), uranium=URANIUM), "uranium"),
        (replace(GOOD, composition=MIX), "composition"),
        (replace(fuel("x"), composition=MIX), "composition"),
    ],
)
def test_supplied_rejects(bad, field):
    with pytest.raises(MaterialRequestError) as error:
        export_material_batch([replace(GOOD, ref="good"), bad])
    assert [(p.index, p.field) for p in error.value.problems] == [(1, field)]


def test_supplied_accepts_every_natural_element():
    openmc = pytest.importorskip("openmc")
    natural = {
        name.split("_")[0].rstrip(string.digits)
        for name in openmc.data.NATURAL_ABUNDANCE
    } - {"U"}
    batch = export_material_batch([
        supplied(name, replace(MIX, weight_percent={name: 100.0})) for name in natural
    ])
    for name in natural:
        nuclides = batch.resolved[name].content.nuclides
        assert math.fsum(fraction for _, fraction, _ in nuclides) == pytest.approx(1)


def test_single_export_rejects_supplied():
    with pytest.raises(KeyError, match=SUPPLIED):
        export_materials([SUPPLIED], temperature_k=300)


@pytest.mark.filterwarnings("ignore:Another Material instance")
def test_supplied_ids_follow_composition():
    pytest.importorskip("openmc")
    # Enough lists that a random order would not match by chance.
    batch = export_material_batch([
        supplied(str(cr), replace(MIX, weight_percent={"Cr": cr, "Fe": 100.0 - cr}))
        for cr in range(12, 0, -1)
    ])
    assert ids(batch) == {str(cr): cr for cr in range(1, 13)}


# A made-up glass, with isotope masses in g/mol from the 2020 Atomic Mass Evaluation.
GLASS = ElementalComposition(
    {"O": 53.0, "Si": 37.0, "Na": 4.0, "B": 6.0},
    source="composition source",
    b10_atom_fraction=0.25,
)
GLASS_RHO = FinalDensity(2.5, "g/cm^3", source="density source")
B10_MASS, B11_MASS = 10.012936862, 11.009305166


def glass(ref, b10=0.25, **kwargs):
    composition = replace(GLASS, b10_atom_fraction=b10)
    return supplied(ref, composition, GLASS_RHO, **kwargs)


@pytest.mark.parametrize("b10", [0, 0.25, 0.9, 1])
def test_supplied_boron_isotopes(no_index, b10):
    # Atoms per barn-cm from density, weight percent and mass alone.
    def atoms(percent, mass):
        return 2.5 * percent / 100 / mass * 0.602214076

    data = no_index.data
    expected = {}
    for symbol, percent in [("O", 53.0), ("Si", 37.0), ("Na", 4.0)]:
        natural = dict(data.isotopes(symbol))
        mass = sum(share * data.atomic_mass(name) for name, share in natural.items())
        for name, share in natural.items():
            expected[name] = share * atoms(percent, mass)
    boron = atoms(6.0, b10 * B10_MASS + (1 - b10) * B11_MASS)
    expected |= {"B10": b10 * boron, "B11": (1 - b10) * boron}
    expected = {name: density for name, density in expected.items() if density > 0}

    item = export_material_batch([glass("a", b10)]).resolved["a"]
    native = item.record.openmc_material
    assert native.get_nuclide_atom_densities() == pytest.approx(expected, rel=1e-7)
    found = {name: fraction for name, fraction, _ in item.content.nuclides}
    assert found.get("B10", 0) + found.get("B11", 0) == pytest.approx(0.06, rel=1e-12)

    # The request holds the value, and nothing calls this boron natural.
    assert item.request.composition.b10_atom_fraction == b10
    assert item.content.nuclide_expansion.missing_isotopes == ()
    assert item.evidence.composition_reference is None


@pytest.mark.filterwarnings("ignore:Another Material instance")
def test_supplied_boron_default_is_natural(no_index):
    from lxml import etree  # noqa: PLC0415

    composition = ElementalComposition({"B": 100.0}, source="composition source")
    assert composition.b10_atom_fraction is None
    batch = export_material_batch([supplied("a", composition, GLASS_RHO)])

    direct = no_index.Material(1, name="Supplied composition", temperature=600.0)
    direct.add_element("B", 1.0, "wo")
    direct.set_density("g/cm3", 2.5)
    exported = batch.records[0].openmc_material
    assert etree.tostring(exported.to_xml_element()) == etree.tostring(
        direct.to_xml_element()
    )


@pytest.mark.filterwarnings("ignore:Another Material instance")
def test_supplied_boron_sharing(no_index):
    natural = dict(no_index.data.isotopes("B"))["B10"]
    batch = export_material_batch([
        glass("high", 0.9),
        glass("a"),
        glass("same"),
        replace(glass("source"), composition=replace(GLASS, source="another source")),
        glass("none", 0),
        glass("default", None),
        glass("natural", natural),
    ])
    # An explicit value is kept apart from the default, even if it is the natural one.
    assert ids(batch) == {
        "default": 1,
        "none": 2,
        "natural": 3,
        "a": 4,
        "same": 4,
        "source": 4,
        "high": 5,
    }
    default, explicit = (
        batch.resolved[ref].record.openmc_material.get_nuclide_atom_densities()
        for ref in ("default", "natural")
    )
    assert explicit == pytest.approx(default, rel=1e-7)


@pytest.mark.parametrize(
    "bad", [-0.1, 1.1, math.nan, math.inf, -math.inf, True, False, "0.2", 0.2j, [0.2]]
)
def test_supplied_boron_rejects(bad):
    with pytest.raises(MaterialRequestError) as error:
        export_material_batch([replace(GOOD, ref="good"), glass("x", bad)])
    assert [(p.index, p.ref, p.field) for p in error.value.problems] == [
        (1, "x", "composition.b10_atom_fraction")
    ]


@pytest.mark.parametrize("b10", [0, 0.25])
def test_supplied_boron_rejects_without_boron(b10):
    composition = ElementalComposition({"Fe": 100.0}, "source", b10_atom_fraction=b10)
    with pytest.raises(MaterialRequestError, match="has no boron") as error:
        export_material_batch([supplied("x", composition)])
    assert [p.field for p in error.value.problems] == ["composition.b10_atom_fraction"]


def test_supplied_boron_reports_every_problem():
    composition = ElementalComposition({"Fe": 50.0, "B": -1.0}, "", b10_atom_fraction=2)
    with pytest.raises(MaterialRequestError) as error:
        export_material_batch([supplied("x", composition)])
    assert [p.field for p in error.value.problems] == [
        "composition.source",
        "composition.b10_atom_fraction",
        f"{WEIGHTS}.B",
    ]
