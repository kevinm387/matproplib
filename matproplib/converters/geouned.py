# SPDX-FileCopyrightText: 2026 matproplib contributors
#
# SPDX-License-Identifier: LGPL-2.1-or-later
"""Export matching GEOUNED and OpenMC materials from library records."""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass
from numbers import Real
from typing import TYPE_CHECKING

from matproplib.conditions import OperationalConditions
from matproplib.library.copper import Bronze
from matproplib.library.steel import SS316_L
from matproplib.library.tungsten import PlanseeTungsten

if TYPE_CHECKING:
    from collections.abc import Iterable

    import openmc

# Keep public keys independent of display names and numeric IDs.
_MATERIALS = {
    "copper.Bronze": Bronze,
    "steel.SS316_L": SS316_L,
    "tungsten.PlanseeTungsten": PlanseeTungsten,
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
