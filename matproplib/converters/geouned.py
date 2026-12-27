# SPDX-FileCopyrightText: 2026 matproplib contributors
#
# SPDX-License-Identifier: LGPL-2.1-or-later
"""Export matching GEOUNED and OpenMC materials from library records."""

from __future__ import annotations

import copy
import hashlib
import math
import warnings
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from numbers import Real
from pathlib import Path
from tokenize import TokenError
from types import MappingProxyType
from typing import TYPE_CHECKING, Literal

import periodictable as pt
from pint.errors import PintError

from matproplib.base import ureg
from matproplib.conditions import OperationalConditions
from matproplib.converters.neutronics import OpenMCNeutronicConfig
from matproplib.library.copper import Bronze
from matproplib.library.fluids import Helium, Water, borated_water_elements
from matproplib.library.nickel import Alloy718
from matproplib.library.steel import SS304, SS316_L
from matproplib.library.tungsten import PlanseeTungsten
from matproplib.library.uranium import UO2, uranium_dioxide_elements
from matproplib.library.zirconium import Zircaloy4
from matproplib.material import material
from matproplib.nucleides import Elements
from matproplib.properties.dependent import Density

if TYPE_CHECKING:
    import openmc

    from matproplib.base import References
    from matproplib.material import Material

# Keep public keys independent of display names and numeric IDs.
_MATERIALS = {
    "copper.Bronze": Bronze,
    "nickel.Alloy718": Alloy718,
    "steel.SS304": SS304,
    "steel.SS316_L": SS316_L,
    "tungsten.PlanseeTungsten": PlanseeTungsten,
    "zirconium.Zircaloy4": Zircaloy4,
}


@dataclass(frozen=True)
class MaterialExport:
    """One entry in a paired export at a single operating temperature."""

    key: str
    material_id: int
    density_g_cm3: float
    openmc_material: openmc.Material

    @property
    def tag(self) -> str:
        """GEOUNED material token for inclusion in a CAD label."""
        return f"_m{self.material_id}_"

    @property
    def geouned_line(self) -> str:
        """One matFile row with positive mass density in g/cm³."""
        return f"{self.material_id} {self.density_g_cm3} {self.key}\n"


def export_materials(
    keys: Iterable[str], *, temperature_k: float
) -> dict[str, MaterialExport]:
    """Convert each distinct library key once at a temperature in kelvin.

    Returns
    -------
    :
        Records in key order with IDs starting at 1 for this export. Use one
        export for all the regions in a model. Independent exports can reuse IDs.

    Raises
    ------
    KeyError
        A key has no paired export.
    ValueError
        No keys, invalid temperature or invalid mass density.
    """
    if (
        isinstance(temperature_k, bool)
        or not isinstance(temperature_k, Real)
        or not math.isfinite(temperature_k)
        or temperature_k <= 0
    ):
        raise ValueError("temperature_k must be a positive finite scalar in kelvin")

    selected = {key: _MATERIALS[key] for key in keys}
    if not selected:
        raise ValueError("At least one material key is required")

    from openmc.mixin import IDWarning  # noqa: PLC0415

    state = OperationalConditions(
        temperature={"value": float(temperature_k), "unit": "K"}
    )
    records = {}
    for material_id, key in enumerate(sorted(selected), start=1):
        source = selected[key]()
        source.converters.openmc.material_id = material_id
        # OpenMC tracks IDs across models. Allow only the expected reuse of
        # this explicit ID without resetting IDs reserved by other callers.
        with warnings.catch_warnings():
            warnings.filterwarnings(
                "ignore",
                rf"Another Material instance already exists with id={material_id}\.$",
                IDWarning,
            )
            native = source.convert("openmc", state, temperature_to_neutronics_code=True)

        if (
            native.density_units != "g/cm3"
            or not math.isfinite(native.density)
            or native.density <= 0
        ):
            raise ValueError(f"Expected positive finite mass density in g/cm3 for {key}")
        records[key] = MaterialExport(key, material_id, float(native.density), native)
    return records


_BORATED_WATER = "fluids.BoratedWater"
_URANIUM_DIOXIDE = "uranium.UO2"
_SUPPLIED_ELEMENTS = "supplied.Elements"
# Bound hydrogen applies to both water keys. Library conversion does not add it.
_WATER_SCATTERING = (("c_H_in_H2O", 1.0),)
# Keys that need a supplied density, with their thermal scattering tables.
_SUPPLIED_DENSITY = {
    "fluids.Helium": (),
    "fluids.Water": _WATER_SCATTERING,
    _BORATED_WATER: _WATER_SCATTERING,
    _URANIUM_DIOXIDE: (),
    _SUPPLIED_ELEMENTS: (),
}
_FLUIDS = {"fluids.Helium": Helium, "fluids.Water": Water, _BORATED_WATER: Water}
# Allowed difference from 100, for rounding in a supplied composition.
_WEIGHT_PERCENT_TOLERANCE = 1e-6


@dataclass(frozen=True)
class FinalDensity:
    """Density of the material as exported, after every adjustment.

    The exporter converts it to g/cm³ and never corrects it, for example for
    dissolved boron.
    """

    value: float
    unit: str
    source: str
    """Citation or derivation of the value"""
    source_conditions: OperationalConditions | None = None
    """Temperature and pressure the value applies to, if stated"""


@dataclass(frozen=True)
class ElementalBoron:
    """Boron dissolved in water."""

    mass_ppm_of_solution: float
    """Mass of elemental boron per 10^6 mass of solution"""
    b10_atom_fraction: float
    """Fraction of the boron atoms that are B-10"""
    source: str
    """Citation or derivation of the values"""


@dataclass(frozen=True, kw_only=True)
class UraniumIsotopes:
    """Isotopes of uranium, as weight percent of the uranium.

    The rest is U-238. Write 0 for an isotope that is absent.
    """

    u234: float
    u235: float
    u236: float
    source: str
    """Citation or derivation of the values"""


@dataclass(frozen=True)
class ElementalComposition:
    """Composition given as weight percent of elements.

    Elements have their natural isotopes, except boron if ``b10_atom_fraction`` is given.
    A list that does not add up to 100 within 1e-6 is rejected, not rescaled.
    Leave out an element that is absent.
    """

    weight_percent: Mapping[str, float] | Iterable[tuple[str, float]]
    """Weight percent by element symbol. Kept as pairs, in the order given"""
    source: str
    """Citation or derivation of the values, including any B-10 fraction"""
    b10_atom_fraction: float | None = None
    """Fraction of the boron atoms that are B-10, or None for natural boron"""

    def __post_init__(self):
        """Keep an unchangeable copy, including any repeated element"""
        pairs = self.weight_percent
        if isinstance(pairs, Mapping):
            pairs = pairs.items()
        if isinstance(pairs, Iterable) and not isinstance(pairs, str):
            pairs = tuple(tuple(p) if isinstance(p, list) else p for p in pairs)
            object.__setattr__(self, "weight_percent", pairs)


@dataclass(frozen=True)
class MaterialRequest:
    """One material in one state, for use in a batch export."""

    ref: str
    """Caller's own name for this use, unique in the batch"""
    key: str
    transport_temperature_k: float
    """Temperature written to OpenMC, in kelvin"""
    density: OperationalConditions | FinalDensity
    """Conditions at which to evaluate the library density, or a supplied value"""
    boron: ElementalBoron | None = None
    """Required for fluids.BoratedWater and not accepted for other keys"""
    uranium: UraniumIsotopes | None = None
    """Required for uranium.UO2 and not accepted for other keys"""
    composition: ElementalComposition | None = None
    """Required for supplied.Elements and not accepted for other keys"""


@dataclass(frozen=True)
class RequestProblem:
    """One reason that a batch was rejected."""

    index: int | None
    """Position of the request in the batch, or None for the whole batch"""
    ref: str | None
    field: str
    cause: str

    def __str__(self) -> str:
        """Single line naming the request and field"""  # noqa: DOC201
        if self.index is None:
            return f"{self.field}: {self.cause}"
        return f"request {self.index} (ref={self.ref!r}), {self.field}: {self.cause}"


class MaterialRequestError(ValueError):
    """A batch was rejected. Nothing was exported."""

    def __init__(self, problems: Iterable[RequestProblem]):
        self.problems = tuple(problems)
        super().__init__(self.problems)

    def __str__(self) -> str:
        """Every problem on its own line"""  # noqa: DOC201
        return "\n".join(["Material batch rejected:", *map(str, self.problems)])


@dataclass(frozen=True)
class ConditionsSI:
    """Scalar conditions with their units."""

    temperature_k: float
    pressure_pa: float | None
    """Absolute pressure, or None if not given"""


@dataclass(frozen=True)
class NuclideExpansion:
    """What decided the isotopes of each natural element.

    This does not cover isotopes set by the request, such as those of boron with a
    given B-10 fraction.
    """

    openmc_version: str
    cross_sections: str | None
    """Path of the configured cross-section index, or None"""
    cross_sections_sha256: str | None
    missing_isotopes: tuple[str, ...]
    """Natural isotopes that OpenMC replaced or dropped, because the index lacks them"""


@dataclass(frozen=True)
class RecordContent:
    """Material content at export, independent of the OpenMC object."""

    nuclides: tuple[tuple[str, float, Literal["ao", "wo"]], ...]
    """Name, fraction and fraction basis"""
    thermal_scattering: tuple[tuple[str, float], ...]
    """Table name and fraction"""
    density_g_cm3: float
    transport_temperature_k: float
    nuclide_expansion: NuclideExpansion


@dataclass(frozen=True)
class MaterialEvidence:
    """References and limits stated by the library. None means it states none.

    The density model fields are also None for a supplied density, because the
    model was not used.
    """

    definition_reference: str | None
    composition_reference: str | None
    density_model_reference: str | None
    density_model_range_k: tuple[float | None, float | None] | None


@dataclass(frozen=True)
class ResolvedRequest:
    """A request with the record and content that it produced."""

    request: MaterialRequest
    record: MaterialExport
    content: RecordContent
    density_basis: Literal["library_model", "prescribed_final"]
    evaluated_conditions: ConditionsSI | None
    """Conditions used by the library density model"""
    source_conditions: ConditionsSI | None
    """Stated conditions of a supplied density"""
    evidence: MaterialEvidence


@dataclass(frozen=True, eq=False)
class MaterialBatch:
    """Paired records whose IDs are unique within this batch only.

    Requests for the same material in the same state share one record, including
    its OpenMC object. IDs can change when the requests change.
    """

    records: tuple[MaterialExport, ...]
    """One record for each ID, in ID order"""
    resolved: Mapping[str, ResolvedRequest]
    """One entry for each request, by its ref"""
    _exported_xml: tuple[bytes, ...] = field(repr=False)

    def geouned_text(self) -> str:
        """Contents of a GEOUNED matFile.

        Returns
        -------
        :
            One row for each record
        """
        self._check()
        return "".join(record.geouned_line for record in self.records)

    def openmc_materials(self) -> openmc.Materials:
        """Collect the OpenMC materials, which are not copied.

        Returns
        -------
        :
            One material for each record
        """
        import openmc  # noqa: PLC0415

        self._check()
        return openmc.Materials([record.openmc_material for record in self.records])

    def _check(self):
        exported = zip(self.records, self._exported_xml, strict=True)
        for material_id, (record, xml) in enumerate(exported, start=1):
            native = record.openmc_material
            if (
                not record.material_id == native.id == material_id
                or record.density_g_cm3 != native.density
                or _material_xml(native) != xml
            ):
                raise ValueError(
                    f"OpenMC material exported with ID {record.material_id} "
                    f"({record.key}) has changed since export"
                )


@dataclass(frozen=True)
class _State:
    """Checked request. Equal and ordered by what is exported, not by who asked."""

    key: str
    temperature_k: float
    density_g_cm3: float
    density_basis: Literal["library_model", "prescribed_final"]
    conditions: ConditionsSI | None
    boron: tuple[float, float] | None
    uranium: tuple[float, float, float] | None
    composition: tuple[tuple[str, float], ...] | None
    composition_b10: float | None

    def order(self) -> tuple:
        """Sort key that also handles absent values"""  # noqa: DOC201
        conditions = self.conditions
        return (
            self.key,
            self.temperature_k,
            self.density_g_cm3,
            self.density_basis,
            ()
            if conditions is None
            else (conditions.temperature_k, conditions.pressure_pa or 0.0),
            self.boron or (),
            self.uranium or (),
            self.composition or (),
            () if self.composition_b10 is None else (self.composition_b10,),
        )


def export_material_batch(requests: Iterable[MaterialRequest]) -> MaterialBatch:
    """Export several materials and states with one set of IDs.

    Every request is checked before anything is converted. No files are written.

    Parameters
    ----------
    requests:
        Requests with distinct refs. Mappings are not accepted because they hide
        duplicate refs.

    Returns
    -------
    :
        Records with IDs starting at 1, ordered by key, transport temperature and
        density. Request order and refs do not affect the IDs.

    Raises
    ------
    MaterialRequestError
        Any request is invalid. All problems found are listed.
    """
    if isinstance(requests, Mapping):
        raise MaterialRequestError([
            RequestProblem(
                None, None, "requests", "Use a list. A mapping hides duplicate refs"
            )
        ])
    # Copy so that later changes to the caller's conditions have no effect.
    requests = [copy.deepcopy(request) for request in requests]
    if not requests:
        raise MaterialRequestError([
            RequestProblem(None, None, "requests", "At least one request is required")
        ])

    problems, states, seen = [], [], set()
    for index, request in enumerate(requests):
        if not isinstance(request, MaterialRequest):
            problems.append(
                RequestProblem(index, None, "request", "Expected a MaterialRequest")
            )
            continue
        ref = request.ref if isinstance(request.ref, str) else None
        found = []
        if ref is None or not ref.strip():
            found.append(("ref", "Expected text that is not blank"))
        elif ref in seen:
            found.append(("ref", "Duplicate ref"))
        else:
            seen.add(ref)
        states.append(_check_request(request, found))
        problems.extend(RequestProblem(index, ref, *problem) for problem in found)
    if problems:
        raise MaterialRequestError(problems)

    exported = {
        state: _export_state(state, material_id)
        for material_id, state in enumerate(
            sorted(set(states), key=_State.order), start=1
        )
    }
    resolved = {}
    for request, state in zip(requests, states, strict=True):
        record, content, evidence, _ = exported[state]
        from_model = state.density_basis == "library_model"
        resolved[request.ref] = ResolvedRequest(
            request=request,
            record=record,
            content=content,
            density_basis=state.density_basis,
            evaluated_conditions=state.conditions if from_model else None,
            source_conditions=None if from_model else state.conditions,
            evidence=evidence,
        )
    batch = MaterialBatch(
        records=tuple(record for record, *_ in exported.values()),
        resolved=MappingProxyType(resolved),
        _exported_xml=tuple(xml for *_, xml in exported.values()),
    )
    batch._check()  # noqa: SLF001
    return batch


def _check_request(
    request: MaterialRequest, problems: list[tuple[str, str]]
) -> _State | None:
    """Add any problems to the list, else return the state to export."""  # noqa: DOC201
    before = len(problems)
    temperature = _positive(
        request.transport_temperature_k, "transport_temperature_k", problems
    )
    key = request.key
    if not isinstance(key, str) or (
        key not in _MATERIALS and key not in _SUPPLIED_DENSITY
    ):
        # What else is valid depends on the key.
        problems.append(("key", f"No batch export for {key!r}"))
        return None

    boron = _check_boron(request, problems)
    uranium = _check_uranium(request, problems)
    composition, composition_b10 = _check_composition(request, problems)

    if isinstance(request.density, FinalDensity):
        basis = "prescribed_final"
        density, conditions = _check_final_density(request.density, problems)
    elif isinstance(request.density, OperationalConditions):
        basis = "library_model"
        density, conditions = _check_library_density(request, temperature, problems)
    else:
        problems.append((
            "density",
            (
                "Expected OperationalConditions or FinalDensity, "
                f"not {type(request.density).__name__}"
            ),
        ))

    if len(problems) > before:
        return None
    return _State(
        key,
        temperature,
        density,
        basis,
        conditions,
        boron,
        uranium,
        composition,
        composition_b10,
    )


def _positive(value, name: str, problems: list[tuple[str, str]]) -> float | None:
    if (
        isinstance(value, bool)
        or not isinstance(value, Real)
        or not math.isfinite(value)
        or value <= 0
    ):
        problems.append((name, f"Expected a positive finite scalar, not {value!r}"))
        return None
    return float(value)


def _check_source(value, name: str, problems: list[tuple[str, str]]):
    if not isinstance(value, str) or not value.strip():
        problems.append((name, "Expected a citation or derivation"))


def _check_b10(value, name: str, problems: list[tuple[str, str]]) -> float | None:
    if isinstance(value, bool) or not isinstance(value, Real) or not 0 <= value <= 1:
        problems.append((name, f"Expected a scalar from 0 to 1, not {value!r}"))
        return None
    return float(value)


def _check_boron(
    request: MaterialRequest, problems: list[tuple[str, str]]
) -> tuple[float, float] | None:
    boron = request.boron
    if request.key != _BORATED_WATER:
        if boron is not None:
            problems.append(("boron", f"Only accepted for {_BORATED_WATER}"))
        return None
    if not isinstance(boron, ElementalBoron):
        problems.append(("boron", f"ElementalBoron is required for {_BORATED_WATER}"))
        return None

    _check_source(boron.source, "boron.source", problems)
    ppm = _positive(boron.mass_ppm_of_solution, "boron.mass_ppm_of_solution", problems)
    if ppm is not None and ppm >= 1e6:  # noqa: PLR2004
        problems.append((
            "boron.mass_ppm_of_solution",
            f"Expected less than 1e6 ppm, not {ppm!r}",
        ))
    b10 = _check_b10(boron.b10_atom_fraction, "boron.b10_atom_fraction", problems)
    return None if ppm is None or b10 is None else (ppm, b10)


def _check_uranium(
    request: MaterialRequest, problems: list[tuple[str, str]]
) -> tuple[float, float, float] | None:
    uranium = request.uranium
    if request.key != _URANIUM_DIOXIDE:
        if uranium is not None:
            problems.append(("uranium", f"Only accepted for {_URANIUM_DIOXIDE}"))
        return None
    if not isinstance(uranium, UraniumIsotopes):
        problems.append((
            "uranium",
            f"UraniumIsotopes is required for {_URANIUM_DIOXIDE}",
        ))
        return None

    before = len(problems)
    _check_source(uranium.source, "uranium.source", problems)
    weights = {name: getattr(uranium, name) for name in ("u234", "u235", "u236")}
    for name, weight in weights.items():
        if (
            isinstance(weight, bool)
            or not isinstance(weight, Real)
            or not 0 <= weight <= 100  # noqa: PLR2004
        ):
            problems.append((
                f"uranium.{name}",
                f"Expected a scalar from 0 to 100 weight percent, not {weight!r}",
            ))
    if len(problems) > before:
        return None
    weights = {name: float(weight) for name, weight in weights.items()}
    try:
        uranium_dioxide_elements(**weights)
    except ValueError as error:
        problems.append(("uranium", str(error)))
        return None
    return tuple(weights.values())


def _check_composition(
    request: MaterialRequest, problems: list[tuple[str, str]]
) -> tuple[tuple[tuple[str, float], ...] | None, float | None]:
    composition = request.composition
    if request.key != _SUPPLIED_ELEMENTS:
        if composition is not None:
            problems.append(("composition", f"Only accepted for {_SUPPLIED_ELEMENTS}"))
        return None, None
    if not isinstance(composition, ElementalComposition):
        problems.append((
            "composition",
            f"ElementalComposition is required for {_SUPPLIED_ELEMENTS}",
        ))
        return None, None

    before = len(problems)
    _check_source(composition.source, "composition.source", problems)
    b10 = composition.b10_atom_fraction
    if b10 is not None:
        b10 = _check_b10(b10, "composition.b10_atom_fraction", problems)
    name = "composition.weight_percent"
    pairs = composition.weight_percent
    if (
        not isinstance(pairs, tuple)
        or not pairs
        or not all(isinstance(p, tuple) and len(p) == 2 for p in pairs)  # noqa: PLR2004
    ):
        problems.append((name, "Expected element symbols with weight percentages"))
        return None, None

    weights = {}
    for symbol, value in pairs:
        if not isinstance(symbol, str) or symbol not in _natural_elements():
            problems.append((
                name,
                f"{symbol!r} is not an element with fixed natural isotopes",
            ))
            continue
        if symbol in weights:
            problems.append((name, f"Duplicate element {symbol!r}"))
        weights[symbol] = _positive(value, f"{name}.{symbol}", problems)
    if composition.b10_atom_fraction is not None and "B" not in weights:
        problems.append((
            "composition.b10_atom_fraction",
            "Not accepted because the composition has no boron",
        ))
    if len(problems) > before:
        return None, None
    total = sum(weights.values())
    if abs(total - 100) > _WEIGHT_PERCENT_TOLERANCE:
        problems.append((name, f"Adds up to {total!r}, not 100"))
        return None, None
    return tuple(sorted(weights.items())), b10


def _natural_elements() -> set[str]:
    # This leaves out uranium, whose isotopes depend on enrichment.
    return {
        element.symbol
        for element in pt.elements
        if any(isotope.abundance > 0 for isotope in element)
    }


def _check_final_density(
    density: FinalDensity, problems: list[tuple[str, str]]
) -> tuple[float | None, ConditionsSI | None]:
    _check_source(density.source, "density.source", problems)
    conditions = density.source_conditions
    if isinstance(conditions, OperationalConditions):
        conditions = _check_conditions(conditions, "density.source_conditions", problems)
    elif conditions is not None:
        problems.append((
            "density.source_conditions",
            "Expected OperationalConditions or None",
        ))

    value = _positive(density.value, "density.value", problems)
    if not isinstance(density.unit, str) or not density.unit.strip():
        problems.append(("density.unit", "Expected a unit"))
        return None, conditions
    try:
        # Convert once and directly, so that a value in g/cm³ is unchanged.
        factor = ureg.Quantity(1.0, density.unit).to("g/cm^3").magnitude
    except (PintError, SyntaxError, TokenError, TypeError, ValueError) as error:
        problems.append((
            "density.unit",
            f"Cannot convert {density.unit!r} to g/cm^3: {error}",
        ))
        return None, conditions
    if value is not None:
        value = _positive(value * factor, "density.value", problems)
    return value, conditions


def _check_library_density(
    request: MaterialRequest,
    temperature: float | None,
    problems: list[tuple[str, str]],
) -> tuple[float | None, ConditionsSI | None]:
    if request.key in _SUPPLIED_DENSITY:
        problems.append(("density", f"{request.key} requires a FinalDensity"))
        return None, None

    before = len(problems)
    conditions = _check_conditions(request.density, "density", problems)
    if conditions is not None and conditions.pressure_pa is not None:
        problems.append((
            "density.pressure",
            "Not used by the density model of this material",
        ))
    if (
        conditions is not None
        and temperature is not None
        and conditions.temperature_k != temperature
    ):
        problems.append((
            "density.temperature",
            (
                f"{conditions.temperature_k} K differs from transport_temperature_k "
                f"{temperature}. Use a FinalDensity if this is intended"
            ),
        ))
    if len(problems) > before:
        return None, conditions

    try:
        value = _MATERIALS[request.key]().density.value_as(request.density, "g/cm^3")
    except ValueError as error:
        problems.append(("density.temperature", str(error)))
        return None, conditions
    return _positive(value, "density", problems), conditions


def _check_conditions(
    conditions: OperationalConditions, name: str, problems: list[tuple[str, str]]
) -> ConditionsSI | None:
    """Require scalar temperature and pressure and no other condition."""  # noqa: DOC201
    before = len(problems)
    values = {}
    for condition, prop in conditions:
        if prop is None:
            continue
        if condition not in {"temperature", "pressure"}:
            problems.append((f"{name}.{condition}", "Condition is not supported"))
            continue
        values[condition] = _positive(prop.value, f"{name}.{condition}", problems)
    if len(problems) > before:
        return None
    return ConditionsSI(values["temperature"], values.get("pressure"))


def _export_state(
    state: _State, material_id: int
) -> tuple[MaterialExport, RecordContent, MaterialEvidence, bytes]:
    from openmc.mixin import IDWarning  # noqa: PLC0415

    from_model = state.density_basis == "library_model"
    supplied = Density(value=state.density_g_cm3, unit="g/cm^3")
    if state.uranium is not None:
        u234, u235, u236 = state.uranium
        source = UO2(
            elements=uranium_dioxide_elements(u234=u234, u235=u235, u236=u236),
            density=supplied,
        )
    elif state.composition is not None:
        weights = dict(state.composition)
        if state.composition_b10 is not None:
            weights |= _boron_isotopes(weights.pop("B"), state.composition_b10)
        source = material(
            "Supplied composition",
            elements=Elements.model_validate({
                **{name: weight / 100 for name, weight in weights.items()},
                "fraction_type": "mass",
            }),
            # Export weight fractions, so that they can be compared with the request.
            converters=OpenMCNeutronicConfig(percent_type="mass"),
            density=supplied,
        )()
    else:
        source = (_FLUIDS.get(state.key) or _MATERIALS[state.key])()
    if state.boron is not None:
        source.name = "Borated water"
        source.elements = borated_water_elements(*state.boron)
    evidence = _evidence(source, state, from_model=from_model)
    if not from_model:
        source.density = supplied
    source.converters.openmc.material_id = material_id

    # Allow only the expected reuse of this ID, as for export_materials.
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore",
            rf"Another Material instance already exists with id={material_id}\.$",
            IDWarning,
        )
        native = source.convert(
            "openmc",
            OperationalConditions(
                temperature={"value": state.temperature_k, "unit": "K"}
            ),
            temperature_to_neutronics_code=True,
        )
    # Library units are kg/m³. Undo any rounding from that conversion.
    native.set_density("g/cm3", state.density_g_cm3)
    scattering = _SUPPLIED_DENSITY.get(state.key, ())
    for table, fraction in scattering:
        native.add_s_alpha_beta(table, fraction)

    content = RecordContent(
        nuclides=tuple((n.name, n.percent, n.percent_type) for n in native.nuclides),
        thermal_scattering=scattering,
        density_g_cm3=state.density_g_cm3,
        transport_temperature_k=state.temperature_k,
        nuclide_expansion=_nuclide_expansion(source, native),
    )
    record = MaterialExport(state.key, material_id, state.density_g_cm3, native)
    return record, content, evidence, _material_xml(native)


def _boron_isotopes(weight: float, b10_atom_fraction: float) -> dict[str, float]:
    """Split a weight of boron, leaving out an isotope with no atoms."""  # noqa: DOC201
    b10 = b10_atom_fraction * pt.B[10].mass
    b11 = (1 - b10_atom_fraction) * pt.B[11].mass
    weights = {"B10": weight * b10 / (b10 + b11), "B11": weight * b11 / (b10 + b11)}
    return {name: value for name, value in weights.items() if value > 0}


def _evidence(source: Material, state: _State, *, from_model: bool) -> MaterialEvidence:
    def text(reference: References | None) -> str | None:
        return None if reference is None else str(reference)

    definition = text(source.reference)
    if state.boron is not None and definition is not None:
        definition = f"Water only: {definition}"
    limits = None
    if from_model and source.density.op_cond_config is not None:
        temperature = source.density.op_cond_config.temperature
        limits = tuple(
            None
            if bound is None
            else float(ureg.Quantity(bound, temperature.unit).to("K").magnitude)
            for bound in (temperature.lower, temperature.upper)
        )
    return MaterialEvidence(
        definition_reference=definition,
        composition_reference=text(source.elements.reference),
        density_model_reference=text(source.density.reference) if from_model else None,
        density_model_range_k=limits,
    )


def _nuclide_expansion(source: Material, native: openmc.Material) -> NuclideExpansion:
    import openmc  # noqa: PLC0415

    exported = {nuclide.name for nuclide in native.nuclides}
    missing = tuple(
        isotope
        for symbol, item in source.elements
        if not isinstance(item.element.element, pt.core.Isotope)
        for isotope, _ in openmc.data.isotopes(symbol)
        if isotope not in exported
    )
    index = openmc.config.get("cross_sections")
    return NuclideExpansion(
        openmc_version=openmc.__version__,
        cross_sections=None if index is None else str(index),
        cross_sections_sha256=None
        if index is None
        else hashlib.sha256(Path(index).read_bytes()).hexdigest(),
        missing_isotopes=missing,
    )


def _material_xml(material: openmc.Material) -> bytes:
    from lxml import etree  # noqa: PLC0415

    return etree.tostring(material.to_xml_element())
