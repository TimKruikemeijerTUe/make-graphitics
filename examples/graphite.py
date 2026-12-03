#!/usr/bin/env python3


from math import cos, pi
from pathlib import Path

import yaml

import makegraphitics as mg

with Path("config.yaml").open() as f:
    config = yaml.safe_load(f)
forcefield = "OPLS"

x_length: float = 20.0
y_length: float = 20.0
layers: int = 10

# calculate array of unit cells to make sheet
# unit cell is the orthorhombic unit cell of graphene
unit_cell_x: float = 2.0 * config[forcefield]["CC"] * cos(pi / 6.0)
unit_cell_y: float = 3.0 * config[forcefield]["CC"]
x_cells: int = round(x_length / unit_cell_x)
y_cells: int = round(y_length / unit_cell_y)
layout: list[int] = [
    x_cells,
    y_cells,
    int(layers / 2),
]  # make unit cell array with this dimension

motif = mg.molecules.Graphite()
graphite = mg.Crystal(motif, layout)
vdw_defs: dict = {1: 90}

mg.Parameterise(graphite, vdw_defs)

name = "graphite"
output = mg.Writer(graphite, name)
output.write_xyz(name + ".xyz")
output.write_lammps(name + ".data")
