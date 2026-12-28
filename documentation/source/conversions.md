# Format Conversions


Materials are often needed in specific formats for a given code.
We aim to offer a variety of converter to different formats where direct interfacing cannot easily be achieved.

We currently offer coverters to a few select neutronics packages but this area will be expanded as the `matproplib` matures.


## Neutronics Converters

We offer converters to OpenMC, Serpent, Fispact and MCNP6.
The OpenMC converter requires OpenMC installed as it produces an OpenMC python material.
All of the other converters output a text string and can be run without any extra dependencies.

### Usage
To use any converter they need to be added to a material, this can be done at definition or during use.
The individual converters have some configuration options if required.

```python
from matproplib.converters.neutronics import MCNPNeutronicConfig, OpenMCNeutronicConfig
from matproplib.properties.group import props
from matproplib.material import material

Steel = material(
    "Steel",
    elements="C1Fe12",
    properties=props(
        density=5,
        specific_heat_capacity=6
    ),
    converters=MCNPNeutronicConfig(), # alternatively a list of converters
)

my_steel = Steel()
my_steel.converters.add(OpenMCNeutronicConfig())

```

To convert a material to a given format use the `convert` function on the material. The converter name is defined as a variable on the converter class:

```python
from matproplib.conditions import OperationalConditions
from matproplib.converters.neutronics import MCNPNeutronicConfig

op_cond = OperationalConditions(temperature=298)

# converter name equivalent to 'mcnp'
mcnp_mat = my_steel.convert(MCNPNeutronicConfig.name, op_cond)
```

All neutronics converters translate elements to thier natural nucleide abundances. The nucleides are then combined with any other isotopes on the material.

### Paired GEOUNED and OpenMC exports

Use `export_materials` once per model, with the material keys for all your
regions and one temperature in kelvin. The example uses three of the supported
library keys at 300 K. It requires OpenMC. Generating the tags and density
rows requires no CAD software.

```python
from pathlib import Path

import openmc

from matproplib.converters.geouned import export_materials

keys = ["steel.SS316_L", "copper.Bronze", "steel.SS316_L", "tungsten.PlanseeTungsten"]
records = export_materials(keys, temperature_k=300.0)

tags = [records[key].tag for key in keys]  # ["_m2_", "_m1_", "_m2_", "_m3_"]
rows = "".join(record.geouned_line for record in records.values())
Path("materials.txt").write_text(rows, encoding="utf-8")
materials = openmc.Materials([record.openmc_material for record in records.values()])
materials.export_to_xml("materials.xml")
```

Append the corresponding tag to each component label. Set GEOUNED's
`matFile` to `materials.txt`. Each row contains the OpenMC material ID, a
positive mass density in g/cm³, and the key as a comment. [GEOUNED reads and
negates the density](https://geouned-org.github.io/GEOUNED/dev/users_guide/material_allocation.html).
The OpenMC record retains the positive density, composition and temperature.

IDs start at 1 in sorted key order. Repeated keys share a record. Keep the
key for reuse and the ID mapping with the exported model. Independent exports
can reuse an ID for a different material, so avoid combining their records.
Unknown keys raise `KeyError`. The steel density correlation covers 300 to
1600 K. Bronze, Plansee tungsten, Zircaloy-4 (`zirconium.Zircaloy4`) and
alloy 718 (`nickel.Alloy718`) use their library's constant densities.

#### Several states in one export

Use `export_material_batch` when a model needs the same material at more than
one temperature or density, or needs water, helium or fuel. Give each use its own
`ref`.

```python
from matproplib.conditions import OperationalConditions
from matproplib.converters.geouned import (
    ElementalBoron,
    FinalDensity,
    MaterialRequest,
    UraniumIsotopes,
    export_material_batch,
)

density = FinalDensity(0.74, "g/cm^3", source="Your citation")
boron = ElementalBoron(975.0, b10_atom_fraction=0.1982, source="Your citation")
pellet = FinalDensity(10.4, "g/cm^3", source="Your citation")
uranium = UraniumIsotopes(u234=0.03, u235=3.5, u236=0.0, source="Your citation")
batch = export_material_batch([
    MaterialRequest("cold", "steel.SS316_L", 300.0, OperationalConditions(temperature=300)),
    MaterialRequest("hot", "steel.SS316_L", 600.0, OperationalConditions(temperature=600)),
    MaterialRequest("inlet", "fluids.BoratedWater", 566.0, density, boron=boron),
    MaterialRequest("outlet", "fluids.BoratedWater", 566.0, density, boron=boron),
    MaterialRequest("fuel", "uranium.UO2", 900.0, pellet, uranium=uranium),
])

tags = {ref: item.record.tag for ref, item in batch.resolved.items()}
rows = batch.geouned_text()
materials = batch.openmc_materials()
Path("materials.txt").write_text(rows, encoding="utf-8")
materials.export_to_xml("materials.xml")
```

The density is either `OperationalConditions`, at which the library's own model
is evaluated, or a `FinalDensity`. A `FinalDensity` is converted to g/cm³ and
never adjusted, for example for boron. Library models must be evaluated at the
transport temperature. `fluids.Water` and `fluids.BoratedWater` need a
`FinalDensity` and use the `c_H_in_H2O` thermal scattering table. `fluids.Helium`
also needs a `FinalDensity`, because its density depends on pressure.

Boron is given as the mass of elemental boron per 10⁶ mass of solution. The
rest is treated as H2O, without the hydrogen and oxygen of boric acid.

`uranium.UO2` is fresh UO2 with two oxygen atoms per uranium atom. It needs a
`FinalDensity` for the pellet, which is lower than the theoretical density.
`UraniumIsotopes` gives weight percent of the uranium, and the rest is U-238. No
thermal scattering table is added.

Requests share a record only when the material, temperature, density, conditions,
boron, uranium and composition are all equal. Here `inlet` and `outlet` share one.
IDs are unique within a batch and can change when its requests change. Any invalid
request raises `MaterialRequestError`, which lists every problem, and nothing is
exported. Both output methods refuse if an OpenMC material has been edited since
the export. Each entry of `batch.resolved` also holds the nuclides, conditions and
library references. The caller remains responsible for giving each region the
right `ref`.

`steel.SS304` and `nickel.Alloy718` have nominal compositions. Ranges in their
specifications are represented by their midpoints, and iron is the remainder:

| Element | `steel.SS304` | `nickel.Alloy718` |
|---|---|---|
| Midpoint of a range | Cr, Ni | Ni, Cr, Nb with Ta, Mo, Ti, Al |
| Half of a maximum | Mn, Si, C | |
| Maximum only, left out | P, S | Co, Mn, Si, Cu, C, P, S, B |
| Remainder | Fe | Fe |

The limits are in ORNL-6005, Table 2, for SS304 and WANL-TME-1572, Table 1, for
alloy 718. ORNL-6005 lists 0.04 to 0.08 % carbon, but gives the minimum as a
requirement of ASME Code Case N-47, so only the maximum is used. The densities are from ANL-75-55, Equation 16, and DOE/TIC-10240.

Use `supplied.Elements` to export a composition from another source, such as a
published list, exactly as given:

```python
MaterialRequest(
    "plate",
    "supplied.Elements",
    300.0,
    FinalDensity(7.5, "g/cm^3", source="Your citation"),
    composition=ElementalComposition({"Fe": 80.0, "Cr": 20.0}, source="Your citation"),
)
```

The values are weight percent of elements. A list that does not add up to 100
within 1e-6 is rejected, not rescaled. Exported fractions add up to 1, so rounding
within that tolerance changes them by at most one part in 10⁸. Repeated elements are
rejected if the values are given as pairs, such as `[("Fe", 80.0), ("Cr", 20.0)]`.
Python itself drops a repeated key in a dictionary. Uranium is rejected because its
isotopes depend on enrichment. No thermal scattering table is added. The request in
`batch.resolved` keeps the composition, density and their sources.

Boron has its natural isotopes unless `b10_atom_fraction` gives the fraction of its
atoms that are B-10. The rest are then B-11, and the total mass of boron stays as
listed. The `source` must cover this value too:

```python
ElementalComposition(
    {"Fe": 98.0, "B": 2.0}, source="Your citation", b10_atom_fraction=0.9
)
```

OpenMC splits natural elements into isotopes with its own abundances. In OpenMC
0.15.3 they are from the IUPAC Technical Report "Isotopic compositions of the
elements 2013". A configured cross-section index can change which isotopes are used.
`content.nuclide_expansion` records this. It does not cover boron with a given B-10
fraction.
