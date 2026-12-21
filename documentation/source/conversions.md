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
regions and one temperature in kelvin. The example uses all three supported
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
1600 K. Bronze and Plansee tungsten use their library's constant densities.
