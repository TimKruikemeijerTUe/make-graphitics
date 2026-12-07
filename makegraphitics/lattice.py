#!/usr/bin/env python3


from pathlib import Path

import numpy as np
import yaml
from numpy import float64
from numpy.typing import NDArray


class Lattice:
    def __init__(self, cell_dimensions: list[float]) -> None:
        self.cell_dimensions: list[float] = cell_dimensions
        self.config_system: dict[str, dict[str, float | int]] = (
            self.load_config_system()
        )
        self.vdw_cutoff: float = self.config_system["system"]["vdw_cutoff"]
        self.N_layers: int = self.config_system["system"]["N_layers"]

    def load_config_system(self) -> dict[str, dict[str, float | int]]:
        path: Path = Path(__file__).parent / "params"
        with (path / "config_system.yaml").open() as f:
            config: dict[str, dict[str, float | int]] = yaml.safe_load(f)
        return config

    def lattice_size_vdw(self) -> list[int]:
        # Will result in a cell at least as big as 2 * vdw_cutoff in all directions
        N_lattice_points: list[int] = []
        for axis in self.cell_dimensions:
            N_points_on_axis = int(np.ceil((2 * self.vdw_cutoff) / axis))
            N_lattice_points.append(N_points_on_axis)
        return N_lattice_points

    def lattice_size_layers(self) -> list[int]:
        # Define a cell as big as 2 * vdw_cutoff in x y direction and a specified number of cells in z
        N_lattice_points: list[int] = []
        N_lattice_points.append(
            int(np.ceil(2 * self.vdw_cutoff / self.cell_dimensions[0])),
        )
        N_lattice_points.append(
            int(np.ceil(2 * self.vdw_cutoff / self.cell_dimensions[1])),
        )
        N_lattice_points.append(self.N_layers)
        return N_lattice_points

    def create_lattice_points(self, N_lattice_points: list[int]):
        a, b, c = self.cell_dimensions
        lattice_points = []
        for x in range(N_lattice_points[0]):
            for y in range(N_lattice_points[1]):
                for z in range(N_lattice_points[2]):
                    point: list[float] = [x * a, y * b, z * c]
                    lattice_points.append(point)
        lattice_points = np.array(lattice_points)
        return lattice_points

    def cell_onto_lattice(self, cell_coords, lattice_points):
        N_atoms: int = len(cell_coords) * len(lattice_points)
        atoms = np.empty([N_atoms, 3], float)
        # counter = 0
        for i, lattice_point in enumerate(lattice_points):
            start: int = i * len(cell_coords)
            end: int = (i + 1) * len(cell_coords)
            atoms[start:end] = np.array(cell_coords) + np.array(lattice_point)
            # for atom in cell_coords:
            #    new_atom = np.array(atom) + np.array(lattice_point)
            #    atoms[counter] = new_atom
            #    counter += 1
        return atoms

    def system_size(self, N_lattice_points: list[int]) -> NDArray[float64]:
        box_vectors = np.array(N_lattice_points) * np.array(self.cell_dimensions)
        box_dimensions: NDArray[float64] = np.vstack(
            (np.zeros(3), box_vectors),
        ).transpose()
        return box_dimensions
