#!/usr/bin/env python3


from math import cos, pi

import numpy as np

from .base import Molecule


class GraphiteStrip(Molecule):
    # Handling AB graphite with orthorhombic unit cell (8 atom)
    # zig zag edges
    def __init__(self, forcefield: str, length: float):
        config = self.crystal_params()

        self.CC: float = config[forcefield]["CC"]
        self.CH: float = config[forcefield]["CH"]
        self.layer_gap: float = config[forcefield]["layer_gap"]
        self.length: float = length

    # orthorhombic unitcell lattice parameters
    def cell_shape(self) -> list[float]:
        a: float = 2.0 * self.CC * cos(pi / 6.0)
        c: float = 2.0 * self.layer_gap

        b: float = 2.0 * self.CC + 2.0 * self.CH
        units_per_cell = 1
        while b < self.length:
            b += 3.0 * self.CC
            units_per_cell += 1

        if units_per_cell < 3:
            raise ValueError("make it bigger")
        self.units_per_cell: int = units_per_cell

        cell_dimensions: list[float] = [a, b, c]
        return cell_dimensions

    def cell_coords(self):
        CC: float = self.CC
        CH: float = self.CH
        layer_gap: float = self.layer_gap
        cos_CC: float = cos(pi / 6.0) * CC
        sin_CC: float = 0.5 * CC

        def simple_unit():
            C1: list[float] = [0, 0, 0]
            C2: list[float] = [0, CC, 0]
            C3: list[float] = [cos_CC, CC + sin_CC, 0]
            C4: list[float] = [cos_CC, 2 * CC + sin_CC, 0]
            C5: list[float] = [0, CC, layer_gap]
            C6: list[float] = [0, CC * 2, layer_gap]
            C7: list[float] = [cos_CC, 2 * CC + sin_CC, layer_gap]
            C8: list[float] = [cos_CC, sin_CC, layer_gap]
            unit_coords = np.array([C1, C2, C3, C4, C5, C6, C7, C8])
            return unit_coords

        def bottom_unit():
            H1: list[float] = [CC - CH, 0, 0]
            C2: list[float] = [0, CC, 0]
            C3: list[float] = [cos_CC, CC + sin_CC, 0]
            C4: list[float] = [cos_CC, 2 * CC + sin_CC, 0]
            H5: list[float] = [0, 2 * CC - CH, layer_gap]
            C6: list[float] = [0, CC * 2, layer_gap]
            C7: list[float] = [cos_CC, 2 * CC + sin_CC, layer_gap]
            unit_coords = np.array([H1, C2, C3, C4, H5, C6, C7])
            return unit_coords

        def top_unit():
            C1: list[float] = [0, 0, 0]
            C2: list[float] = [0, CC, 0]
            C3: list[float] = [cos_CC, CC + sin_CC, 0]
            H4: list[float] = [cos_CC, CH + CC + sin_CC, 0]
            C5: list[float] = [0, CC, layer_gap]
            H6: list[float] = [0, CC + CH, layer_gap]
            C8: list[float] = [cos_CC, sin_CC, layer_gap]  # TODO Mistake?
            unit_coords = np.array([C1, C2, C3, H4, C5, H6, C7])
            return unit_coords

        cell_coords = bottom_unit()
        for i in range(self.units_per_cell - 2):
            unit = simple_unit()
            for j in unit:
                j[2] += (i + 1) * 3 * CC
            cell_coords = np.vstack(cell_cords, unit)  # TODO Mistake?
        cell_coords = np.vstack(cell_coords, top_unit())
        return cell_coords

    def assign_molecules(self, lattice_dimensions: list[int]) -> list[int]:
        l: list[int] = [1, 1, 1, 1, 2, 2, 2]  # bottom
        for i in range(self.units_per_cell - 2):
            l += [1, 1, 1, 1, 2, 2, 2, 2]  # simple
        l += [1, 1, 1, 1, 2, 2, 2]  # top
        unit_cell_molecule_label: list[int] = l

        molecule_labels: list[int] = []
        for x in range(lattice_dimensions[0]):
            for y in range(lattice_dimensions[1]):
                for z in range(lattice_dimensions[2]):
                    labels = np.array(unit_cell_molecule_label) + (z * 2)
                    molecule_labels.extend(list(labels))
        return molecule_labels

    def assign_atom_labels(self, lattice_dimensions: list[int]) -> list[int]:
        l: list[int] = [2, 1, 1, 1, 2, 1, 1]  # bottom
        for i in range(self.units_per_cell - 2):
            l += [1, 1, 1, 1, 1, 1, 1, 1]  # simple
        l += [1, 1, 1, 2, 1, 1, 2]  # top
        cell_label: list[int] = l

        atom_labels: list[int] = []
        for x in range(lattice_dimensions[0]):
            for y in range(lattice_dimensions[1]):
                for z in range(lattice_dimensions[2]):
                    atom_labels.extend(list(cell_labels))  # TODO Error?
        return atom_labels

    def assign_atom_charges(
        self,
        lattice_dimensions: list[int],
        q: float,
    ) -> list[float]:
        l: list[int] = [2, 1, 1, 1, 2, 1, 1]  # bottom
        for i in range(self.units_per_cell - 2):
            l += [1, 1, 1, 1, 1, 1, 1, 1]  # simple
        l += [1, 1, 1, 2, 1, 1, 2]  # top
        cell_label: list[int] = l

        atom_charges: list[float] = []
        cell_charges: list[float] = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
        for x in range(lattice_dimensions[0]):
            for y in range(lattice_dimensions[1]):
                for z in range(lattice_dimensions[2]):
                    atom_charges.extend(list(cell_charges))
        return atom_charges

    def assign_bonds(self, lattice_dimensions: list[int]):
        internal_bonds = np.array([[1, 2], [2, 3], [3, 4], [5, 6], [6, 7], [8, 5]])
        bonds = np.empty((0, 2), dtype=int)
        # loop through all cells
        for x in range(lattice_dimensions[0]):
            for y in range(lattice_dimensions[1]):
                for z in range(lattice_dimensions[2]):
                    cell_position: list[int] = [x, y, z]
                    (
                        xcell_position,
                        ycell_position,
                        xycell_position,
                    ) = find_adjacent_cells(cell_position, lattice_dimensions)

                    # Add bonds within cell
                    i: int = self.index_cell([x, y, z], lattice_dimensions, 8)
                    bonds = np.vstack((bonds, internal_bonds + i))
                    # Add bonds that cross cell boundaries
                    bonds = self.add_cross_bond(
                        lattice_dimensions,
                        xcell_position,
                        [3, 2],
                        bonds,
                        i,
                    )
                    bonds = self.add_cross_bond(
                        lattice_dimensions,
                        xycell_position,
                        [4, 1],
                        bonds,
                        i,
                    )
                    bonds = self.add_cross_bond(
                        lattice_dimensions,
                        ycell_position,
                        [4, 1],
                        bonds,
                        i,
                    )

                    bonds = self.add_cross_bond(
                        lattice_dimensions,
                        xcell_position,
                        [7, 6],
                        bonds,
                        i,
                    )
                    bonds = self.add_cross_bond(
                        lattice_dimensions,
                        xcell_position,
                        [8, 5],
                        bonds,
                        i,
                    )
                    bonds = self.add_cross_bond(
                        lattice_dimensions,
                        ycell_position,
                        [7, 8],
                        bonds,
                        i,
                    )

        return bonds

    def index_cell(
        self,
        cell_position: list[int],
        lattice_dimensions: list[int],
        atoms_per_cell: int,
    ) -> int:
        N: int = atoms_per_cell
        total: int = cell_position[2] * N
        total += cell_position[1] * lattice_dimensions[2] * N
        total += cell_position[0] * lattice_dimensions[2] * lattice_dimensions[1] * N
        return total

    def add_cross_bond(
        self,
        lattice_dimensions: list[int],
        cell_position: list[int],
        atoms,
        bonds,
        i,
    ):
        # cell_position : the adjoining cell
        # atoms [i,j]: ith atom in cell, jth atom in adjoining
        atoms[0] += i
        atoms[1] += self.index_cell(cell_position, lattice_dimensions, 8)
        return np.vstack((bonds, atoms))

    def connection_types(
        self,
    ) -> tuple[list[list[int]], list[list[int]], list[list[int]], list[list[int]]]:
        bond_types: list[list[int]] = [[1, 1]]
        angle_types: list[list[int]] = [[1, 1, 1]]
        dihedral_types: list[list[int]] = [[1, 1, 1, 1]]
        improper_types: list[list[int]] = [[1, 1, 1, 1]]
        return bond_types, angle_types, dihedral_types, improper_types


def find_connections(bonds, centre):
    connections = np.where(bonds == centre)
    connections = np.vstack((connections[0], connections[1]))
    return connections.transpose()


def find_neighbours(bonds, centre):
    connections = find_connections(bonds, centre)
    neighbours = []
    for connection in connections:
        # Find atom connected to centre
        neighbour = bonds[connection[0]][connection[1] - 1]
        neighbours.append(neighbour)
    return neighbours


def find_adjacent_cells(
    cell_position: list[int],
    lattice_dimensions: list[int],
) -> tuple[list[int], list[int], list[int]]:
    x, y, z = cell_position
    # Account for periodic system
    xcell_position: list[int] = (
        [0, y, z] if x == lattice_dimensions[0] - 1 else [x + 1, y, z]
    )

    ycell_position: list[int] = (
        [x, 0, z] if y == lattice_dimensions[1] - 1 else [x, y + 1, z]
    )

    xycell_position: list[int] = [xcell_position[0], ycell_position[1], z]

    return xcell_position, ycell_position, xycell_position
