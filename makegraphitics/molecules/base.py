#!/usr/bin/env python3


from pathlib import Path

import yaml


class Molecule:
    """A molecule or motif to be projected onto lattice points.
    Structure and bonding is defined within a derivative of this class.
    """

    def crystal_params(self) -> dict:
        path: Path = Path(__file__).parent.parent / "params"
        with (path / "config.yaml").open() as f:
            config: dict = yaml.safe_load(f)
        return config

    def cell_shape(self) -> list[float]:
        raise NotImplementedError("cell_shape not defined for this motif")

    def cell_coords(self):
        raise NotImplementedError("cell_coords not defined for this motif")

    def assign_molecules(self, lattice_dimensions: list[int]) -> list[int]:
        raise NotImplementedError("assign_molecules not defined for this motif")

    def assign_atom_labels(self, lattice_dimensions: list[int]) -> list[int]:
        """Assign a label in the form of an int to each atom. Signifies type e.g. 1=C, 2=H."""
        raise NotImplementedError("assign_atom_labels not defined for this motif")

    def assign_atom_charges(
        self,
        lattice_dimensions: list[int],
        q: float,
    ) -> list[float]:
        """Assign a charge to each atom."""
        raise NotImplementedError("assign_atom_charges not defined for this motif")

    def assign_bonds(self, lattice_dimensions: list[int]):
        raise NotImplementedError("assign_bonds not defined for this motif")

    def connection_types(self):
        raise NotImplementedError("connection_types not defined for this motif")
