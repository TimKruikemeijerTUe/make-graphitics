#!/usr/bin/env python3


from pathlib import Path

import numpy as np
import yaml

from .connector import Connector


class Sim:
    def generate_connections(self):
        try:
            self.atom_labels, self.bonds
        except AttributeError:
            raise Exception("Simulation has not been assigned atom types and bonds yet")

        connect = Connector()
        self.bond_types = connect.find_bond_types(self.atom_labels, self.bonds)
        self.bond_labels = connect.bond_labels(
            self.atom_labels,
            self.bonds,
            self.bond_types,
        )

        self.bond_graph = self.generate_bond_graph(self.bonds)

        self.angles = connect.angles(self.bonds, self.bond_graph)
        self.angle_types = connect.find_angle_types(self.atom_labels, self.angles)
        self.angle_labels = connect.angle_labels(
            self.atom_labels,
            self.angles,
            self.angle_types,
        )

        self.dihedrals = connect.dihedrals(self.bonds, self.bond_graph)
        self.dihedral_types = connect.find_dihedral_types(
            self.atom_labels,
            self.dihedrals,
        )
        self.dihedral_labels = connect.dihedral_labels(
            self.atom_labels,
            self.dihedrals,
            self.dihedral_types,
        )

        self.impropers = connect.impropers(self.bonds, self.bond_graph)
        self.improper_types = connect.find_improper_types(
            self.atom_labels,
            self.impropers,
        )
        self.improper_labels = connect.improper_labels(
            self.atom_labels,
            self.impropers,
            self.improper_types,
        )

    def generate_bond_graph(self, bonds):
        N = int(np.amax(bonds))  # Number of atoms
        bond_graph = dict()
        for i in range(N):
            bond_graph[i] = set()

        for bond in bonds:
            bond_graph[bond[0] - 1].add(bond[1] - 1)
            bond_graph[bond[1] - 1].add(bond[0] - 1)
        return bond_graph

    def bonded_to(self, centre):
        return list(self.bond_graph[centre])

    def validate(self):
        n_atoms = len(self.coords)
        for attr in ["molecule_labels", "atom_charges", "atom_labels"]:
            if hasattr(self, attr):
                assert len(getattr(self, attr)) == n_atoms, attr
        if abs(np.sum(self.atom_charges)) > 0.01:
            print("WARNING: charges do not sum to zero")
            np.sum(self.atom_charges)

    def crystal_params(self) -> dict[str, dict]:
        path: Path = Path(__file__).resolve().parent / "params" / "config.yaml"

        with path.open() as config_file:
            config: dict[str, dict] = yaml.safe_load(config_file)

        return config
