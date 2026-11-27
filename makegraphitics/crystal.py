#!/usr/bin/env python3


from typing import TYPE_CHECKING

from makegraphitics.molecules import Molecule

from .connector import Connector
from .lattice import Lattice
from .sim import Sim

if TYPE_CHECKING:
    from numpy import float64
    from numpy.typing import NDArray


class Crystal(Sim):
    def __init__(
        self,
        molecule: Molecule,
        lattice_dimensions: list[int],
        forcefield: str = "OPLS",
    ) -> None:

        self.molecule: Molecule = molecule
        self.config = self.molecule.crystal_params()
        self.forcefield: str = forcefield
        self.lattice: Lattice = self.init_lattice()
        self.lattice_dimensions: list[int] = self.determine_lattice(lattice_dimensions)
        self.generate_structure()
        self.generate_bonds()
        self.generate_connections()

    def init_lattice(self) -> Lattice:
        self.cell_coords = self.molecule.cell_coords()
        return Lattice(self.molecule.cell_shape())

    def determine_lattice(
        self,
        lattice_dimensions: list[int] | str | None,
    ) -> list[int]:
        # TODO Reason for existence?
        if not lattice_dimensions:
            return [1, 1, 1]
        if lattice_dimensions == "vdw":
            return self.lattice.lattice_size_vdw(self.config["system"]["vdw_cutoff"])
        if lattice_dimensions == "layers":
            return self.lattice.lattice_size_layers(
                self.config["system"]["vdw_cutoff"],
                self.config["system"]["N_layers"],
            )
        return lattice_dimensions

    def generate_structure(self) -> None:
        self.lattice_points = self.lattice.create_lattice_points(
            self.lattice_dimensions,
        )
        self.coords = self.lattice.cell_onto_lattice(
            self.cell_coords,
            self.lattice_points,
        )
        self.box_dimensions: NDArray[float64] = self.lattice.system_size(
            self.lattice_dimensions,
        )
        self.molecule_labels: list[int] = self.molecule.assign_molecules(
            self.lattice_dimensions,
        )
        self.atom_labels: list[int] = self.molecule.assign_atom_labels(
            self.lattice_dimensions,
        )
        self.atom_charges: list[float] = self.molecule.assign_atom_charges(
            self.lattice_dimensions,
            self.config[self.forcefield]["dq"],
        )

    def generate_bonds(self) -> None:
        connect = Connector()
        self.bonds = self.molecule.assign_bonds(self.lattice_dimensions)
