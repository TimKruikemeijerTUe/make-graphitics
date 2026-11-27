#!/usr/bin/env python3


from pathlib import Path

import numpy as np
import yaml

import makegraphitics as mg

with Path("config.yaml").open() as f:
    config = yaml.safe_load(f)
forcefield = "OPLS"

vdw_defs: dict[int, int] = {1: 90, 2: 91}
R = 25
for i in range(5):
    motif = mg.molecules.Hexagon_Graphene(R)
    new_layer = mg.Crystal(motif, [1, 1, 1])

    new_layer.coords = new_layer.coords + np.array(
        (0, 0, i * config[forcefield]["layer_gap"]),
    )
    new_layer.vdw_defs = {1: 90, 2: 91}
    sim = new_layer if i == 0 else mg.Combine(sim, new_layer)

mg.Parameterise(sim)

name = "graphene_stack"
output = mg.Writer(sim, name)
output.write_xyz(name + ".xyz")
output.write_lammps(name + ".data")
