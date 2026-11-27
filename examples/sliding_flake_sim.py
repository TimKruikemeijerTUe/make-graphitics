#!/usr/bin/env python3


from pathlib import Path

import numpy as np
import yaml

import makegraphitics as mg

with Path("config.yaml").open() as f:
    config = yaml.safe_load(f)

forcefield = "GraFF_5"

graphite = mg.molecules.Graphite()
bulk = mg.Crystal(graphite, [122, 71, 2])


molecule1 = mg.molecules.Hexagon_Graphene(50)
flake1 = mg.Crystal(molecule1, [1, 1, 1])
# make flake carbons different to bulk
# for atom in range(molecule.natoms):
#    if flake.atom_labels[atom] == 1:
#        flake.atom_labels[atom] = 3

flake1.coords = flake1.coords + np.array(
    (
        20 * 2 * (3**0.5) * config[forcefield]["CC"],
        72 * config[forcefield]["CC"],
        3.7 + (4) * config[forcefield]["layer_gap"],
    ),
)
bulk.coords = bulk.coords + np.array((0, 0, 3.7))

bulk.vdw_defs = {1: 90}
flake1.vdw_defs = {1: 90, 2: 91}


sim = mg.Combine(bulk, flake1)
sim.box_dimensions[2] = 30
# output = Shifter(sim,'lammps')
# output.rotate(180,1)
output = mg.Writer(sim, "flake on graphite")
output.write_xyz("graphene.xyz")
output.write_lammps("flake.data")
