#!/usr/bin/env python3


from math import cos, pi, sin

import numpy as np

from .base import Molecule


class Rectangle_Graphene(Molecule):
    def __init__(self, x_length: float, y_length: float, forcefield: str = "OPLS"):
        # zigzag edges run along the x axis
        # armchair edges run along the y axis
        config = self.crystal_params()

        self.CC: float = config[forcefield]["CC"]
        self.CH: float = config[forcefield]["CH"]
        self.layer_gap: float = config[forcefield]["layer_gap"]

        self.x_length: float = x_length
        self.y_length: float = y_length
        x_unit_length: float = 2.0 * self.CC * cos(pi / 6.0)
        y_unit_length: float = 1.5 * self.CC

        # number of rows of hexagons along each axis
        self.x = int((x_length - self.CC * cos(pi / 6.0)) / x_unit_length)
        self.y = int((y_length - self.CC * sin(pi / 6.0)) / y_unit_length)
        # mandate odd number of rows of hexagons for symmetry
        if not self.y % 2:
            self.y -= 1

        if (self.x <= 0) or (self.y <= 0):
            raise Exception("Dimensions too small")

        carbons_per_row: int = 1 + self.x * 2
        self.n_Cs: int = carbons_per_row * (self.y + 1)

        hydrogens_x: int = 2 * self.x
        hydrogens_y: int = 2 * (self.y + 1)
        self.n_Hs: int = hydrogens_x + hydrogens_y

        self.natoms: int = self.n_Cs + self.n_Hs

    def cell_shape(self) -> list[float]:
        a: float = 100 + self.x_length
        b: float = 100 + self.y_length
        c: float = self.layer_gap
        return [a, b, c]

    def cell_coords(self):
        CC: float = self.CC
        CH: float = self.CH
        cos_CC: float = cos(pi / 6.0) * CC
        sin_CC: float = 0.5 * CC

        coords = np.zeros((self.natoms, 3))

        global atom
        atom = 0

        def add_coord(coord):
            global atom
            coords[atom] = coord
            atom += 1

        # first row of carbons
        add_coord([0, 0, 0])
        for col in range(self.x):
            add_coord([cos_CC + col * (2 * cos_CC), -sin_CC, 0])
            add_coord([2 * cos_CC + col * (2 * cos_CC), 0, 0])

        # other rows of carbons
        for row in range(self.y):
            if not row % 2:  # even (0 is even)
                y_offset: float = CC + (row * 3 / 2) * CC
                add_coord([0, y_offset, 0])
                for col in range(self.x):
                    add_coord([cos_CC + col * (2 * cos_CC), y_offset + sin_CC, 0])
                    add_coord([2 * cos_CC + col * (2 * cos_CC), y_offset, 0])
            else:  # odd
                y_offset = (row + 1) * CC * 3 / 2
                add_coord([0, y_offset, 0])
                for col in range(self.x):
                    add_coord([cos_CC + col * (2 * cos_CC), y_offset - sin_CC, 0])
                    add_coord([2 * cos_CC + col * (2 * cos_CC), y_offset, 0])

        # zig-zag Hs
        for col in range(self.x):
            add_coord([cos_CC + 2 * col * cos_CC, -sin_CC - CH, 0])
        for col in range(self.x):
            add_coord(
                [cos_CC + 2 * col * cos_CC, CC + (row * 3 / 2) * CC + sin_CC + CH, 0],
            )

        # armchair Hs
        cos_CH: float = cos(pi / 6.0) * CH
        sin_CH: float = 0.5 * CH
        for row in range(self.y):
            if row % 2:
                continue  # odd rows of hexagons have no Hs on ends
            y_offset = row * 3 / 2 * CC
            add_coord([-cos_CH, y_offset - sin_CH, 0])
            add_coord([-cos_CH, y_offset + CC + sin_CH, 0])
            add_coord([2 * self.x * cos_CC + cos_CH, y_offset - sin_CH, 0])
            add_coord([2 * self.x * cos_CC + cos_CH, y_offset + CC + sin_CH, 0])

        return coords

    def assign_molecules(self, lattice_dimensions: list[int]) -> list[int]:
        molecule_labels: list[int] = []
        for z in range(lattice_dimensions[2]):
            labels = np.ones(self.natoms, dtype=int)
            molecule_labels.extend(list(labels + z))
        return molecule_labels

    def assign_atom_labels(self, lattice_dimensions: list[int]) -> list[int]:
        atom_labels = np.zeros(self.natoms, dtype=int)
        atom_labels[: self.n_Cs] = 1
        atom_labels[self.n_Cs :] = 2
        return list(atom_labels)

    def assign_atom_charges(
        self,
        lattice_dimensions: list[int],
        q: float,
    ) -> list[float]:
        atom_charges = np.zeros(self.natoms)
        # zigzag carbons
        for col in range(self.x):
            # bottom row
            atom: int = 1 + 2 * col
            atom_charges[atom] = -q
            # top row
            atom = self.n_Cs - 2 - 2 * col
            atom_charges[atom] = -q

        # armchair carbons
        carbons_per_row: int = 1 + self.x * 2
        for row in range(self.y + 1):
            atom = carbons_per_row * row
            atom_charges[atom] = -q
            atom = carbons_per_row * row + carbons_per_row - 1
            atom_charges[atom] = -q

        # hydrogens
        atom_charges[self.n_Cs :] = q

        return list(atom_charges)

    def assign_bonds(self, lattice_dimensions: list[int]):
        firstrow: int = 3 + 4 * self.x
        a: int = 3 + 3 * self.x  # even rows
        b: int = 2 + 3 * self.x  # odd rows
        nbonds: int = firstrow + a * ((self.y - 1) // 2) + b * ((self.y + 1) // 2)
        bonds = np.empty((nbonds, 2), dtype=int)

        global bond
        bond = 0

        def add_bond(a, b):
            global bond
            bonds[bond] = [a + 1, b + 1]
            bond += 1

        # along each row
        carbons_per_row: int = 1 + self.x * 2
        for row in range(self.y + 1):
            for atom in range(self.x * 2):
                atom1: int = carbons_per_row * row + atom
                atom2: int = carbons_per_row * row + atom + 1
                add_bond(atom1, atom2)

        # between rows of carbons
        for row in range(self.y):
            if row % 2:
                for col in range(self.x):
                    atom1 = carbons_per_row * row + col * 2 + 1
                    atom2 = carbons_per_row * (row + 1) + col * 2 + 1
                    add_bond(atom1, atom2)
            else:
                for col in range(self.x + 1):
                    atom1 = carbons_per_row * row + col * 2
                    atom2 = carbons_per_row * (row + 1) + col * 2
                    add_bond(atom1, atom2)

        # hydrogen bonds
        # bottom row
        for col in range(self.x):
            atom_c: int = col * 2 + 1
            atom_h: int = self.n_Cs + col
            add_bond(atom_c, atom_h)
        # top row
        for col in range(self.x):
            atom_c = col * 2 + 1 + self.y * carbons_per_row
            atom_h = self.n_Cs + col + self.x
            add_bond(atom_c, atom_h)
        # armchair hydrogens
        h_offset: int = self.n_Cs + 2 * self.x
        for row in range(self.y + 1):
            if row % 2:
                continue  # odd rows of hexagons have no Hs on ends
            atom_c = carbons_per_row * row
            atom_h = h_offset + row * 2
            add_bond(atom_c, atom_h)

            atom_c = carbons_per_row * (row + 1)
            atom_h = h_offset + 1 + row * 2
            add_bond(atom_c, atom_h)

            atom_c = carbons_per_row * (row + 1) - 1
            atom_h = h_offset + 2 + row * 2
            add_bond(atom_c, atom_h)

            atom_c = carbons_per_row * (row + 2) - 1
            atom_h = h_offset + 3 + row * 2
            add_bond(atom_c, atom_h)
        return bonds

    def connection_types(
        self,
    ) -> tuple[list[list[int]], list[list[int]], list[list[int]], list[list[int]]]:
        bond_types: list[list[int]] = [[1, 1], [1, 2]]
        angle_types: list[list[int]] = [[1, 1, 1], [1, 1, 2]]
        dihedral_types: list[list[int]] = [[1, 1, 1, 1], [1, 1, 1, 2], [2, 1, 1, 2]]
        improper_types: list[list[int]] = [[1, 1, 1, 1], [1, 1, 1, 2]]
        return bond_types, angle_types, dihedral_types, improper_types
