"""
pdb.py
Module with functions to manage the parsing and generation of .pdb files/structures
"""

import sys
import numpy as np
import json
import time
import psutil
import re

from .data.other import CONVERT_RES_NAMES, COORDINATORS, METALS

def _print_pdb(points, filename):
    """
    Writes the given points to a file in PDB format.

    This function takes a list of points, where each point is a list of coordinates,
    and writes them to a file in PDB format. Each point is written as an ATOM record,
    with the atom and residue number incrementing for each point.

    Parameters:
    points (list of list of float): The points to write to the file. Each point is a list of coordinates.
    filename (str): The name of the file to write to.

    Returns:
    None   
    """
    file_pdb = open(filename,"w")
    num_at = 0
    num_res = 0
    for point in points:

        cen_str = ""
        for r in point:
            crd_center = "{:.8s}".format(str(round(float(r),3)))
            if len(crd_center)<8:
                crd_center = " "*(8-len(crd_center)) + crd_center
                cen_str += crd_center
            else:
                cen_str += crd_center

        num_at += 1
        num_res += 1
        file_pdb.write("ATOM" +" "*(7-len(str(num_at))) + "%s  HE  SLN A   1    %s\n" %(num_at, cen_str))
    file_pdb.close()


class CalcData:
    """
    A class used to store and process data for a BioMetAll calculation.

    Attributes
    ----------
    coordinates : dict
        A dictionary to store the coordinates of the protein.
    center : NoneType
        Center of the protein, initially set to None.
    radius : NoneType
        Radius of the search sphere, initially set to None.
    alphas : NoneType
        Coordinates of alpha carbons, initially set to None.
    betas : NoneType
        Coordinates of beta carbons, initially set to None.
    alpha_beta_distances : NoneType
        Distances between alpha and beta carbons, initially set to None.
    oxygen_carbon_distances : NoneType
        Distances between backbone oxygens and backbone carbons, initially set to None.
    carbons : NoneType
        Backbone carbons coordinates, initially set to None.
    nitrogens : NoneType
        Backbone nitrogens coordinates, initially set to None.
    oxygens : NoneType
        Backbone oxygens coordinates, initially set to None.
    column_for_res : dict
        Dictionary to map residues to columns of the numpy array.
    res_for_column : dict
        Dictionary to map columns of the numpy array to residues.
    name_for_res : dict
        Dictionary to map residue names to residue numbers.
    atoms_in_res : dict
        Dictionary to map atoms belonging to a residue.
    side_chains : list
        List to store side chain atoms.
    coordinating_atoms : dict
        Dictionary to store coordinating atoms.
    arguments : Arguments
        The arguments for the calculation.

    Methods
    -------
    parse_pdb():
        Parses the .pdb file and generates the necessary data for the calculation.
    """
    def __init__(self, arguments):
        self.coordinates = {}
        self.center = None
        self.radius = None
        self.alphas = None
        self.betas = None
        self.alpha_beta_distances = None
        self.oxygen_carbon_distances = None
        self.carbons = None
        self.nitrogens = None
        self.oxygens = None
        self.column_for_res = {}
        self.res_for_column = {}
        self.name_for_res = {}
        self.atoms_in_res = {}
        self.side_chains = []
        self.coordinating_atoms = {}

        self.arguments = arguments

    def parse_pdb(self):
        """
        Parses the .pdb file and generates the necessary data for the calculation.

        This method reads the .pdb file line by line and extracts the necessary information for the BioMetAll calculation.
        It identifies atoms of type alpha carbon, beta carbon, backbone carbon, backbone nitrogen and backbone oxygen,
        and stores their coordinates in separate numpy arrays. It also creates dictionaries to map residues to column numbers
        and vice versa. The centroid and distance to the furthest atom of the protein are calculated to facilitate the generation
        of the grid of probes.

        Raises:
            Exception: If invalid or missing coordinates are found in the .pdb file.

        Side Effects:
            Modifies several instance variables including:
            - self.name_for_res: A dictionary mapping residues to their names.
            - self.atoms_in_res: A dictionary mapping residues to their atoms.
            - self.column_for_res: A dictionary mapping residues to column numbers.
            - self.res_for_column: A dictionary mapping column numbers to residues.
            - self.alphas, self.betas, self.carbons, self.nitrogens, self.oxygens: Numpy arrays storing the coordinates of different atom types.
            - self.alpha_beta_distances, self.oxygen_carbon_distances: Numpy arrays storing the distances between different atom types.
            - self.side_chains: A numpy array storing the coordinates of side chain atoms.
            - self.coordinating_atoms: A dictionary mapping residues to their coordinating atoms.
            - self.center: The centroid of the protein.
            - self.radius: The distance to the furthest atom of the protein.
            - self.arguments.chains: The actual chains found in the structure.
        """
        # Extract residue information and assign column
        actual_chains = []
        residues = []
        for line in self.arguments.lines:
            record_type = line[0:6]

            if record_type == "END   " or record_type == "ENDMDL":
                break

            if record_type == "ATOM  ":
                if self.arguments.chains and line[21:22] not in self.arguments.chains:
                    continue
                atom_fullname = line[12:16]
                # get rid of whitespace in atom names
                split_list = atom_fullname.split()
                if len(split_list) != 1:
                    # atom name has internal spaces, e.g. " N B ", so
                    # we do not strip spaces
                    atom_name = atom_fullname
                else:
                    # atom name is like " CA ", so we can strip spaces
                    atom_name = split_list[0]

                if atom_name in ['CA', 'CB', 'C', 'N', 'O']:
                    chainid = line[21]
                    if chainid not in actual_chains:
                        actual_chains.append(chainid)
                    resid = line[22:26].split()[0]
                    res = str(resid) + ":" + str(chainid)
                    resname = line[17:20]
                    if resname in list(CONVERT_RES_NAMES):
                        resname = CONVERT_RES_NAMES[resname]
                    if res not in residues:
                        residues.append(res)
                        self.name_for_res[res] = resname
                        self.atoms_in_res[res] = set()

                    self.atoms_in_res[res].add(atom_name)

        i = 0
        for res in residues:
            self.column_for_res[res] = i
            self.res_for_column[i] = res
            i += 1

        # Extract coordinates and atoms information
        self.alphas = [[0.0, 0.0, 0.0] for i in range(0, len(list(self.column_for_res)))]
        self.betas = [[0.0, 0.0, 0.0] for i in range(0, len(list(self.column_for_res)))]
        self.carbons = [[0.0, 0.0, 0.0] for i in range(0, len(list(self.column_for_res)))]
        self.nitrogens = [[0.0, 0.0, 0.0] for i in range(0, len(list(self.column_for_res)))]
        self.oxygens = [[0.0, 0.0, 0.0] for i in range(0, len(list(self.column_for_res)))]
        coords_array = []  # For calculate grid size

        for line in self.arguments.lines:
            record_type = line[0:6]

            if record_type == "END   " or record_type == "ENDMDL":
                break

            if record_type == "ATOM  ":
                if self.arguments.chains and line[21:22] not in self.arguments.chains:
                    continue
                atom_fullname = line[12:16]
                # get rid of whitespace in atom names
                split_list = atom_fullname.split()
                if len(split_list) != 1:
                    # atom name has internal spaces, e.g. " N B ", so
                    # we do not strip spaces
                    atom_name = atom_fullname
                else:
                    # atom name is like " CA ", so we can strip spaces
                    atom_name = split_list[0]

                chainid = line[21]
                resid = line[22:26].split()[0]
                res = str(resid) + ":" + str(chainid)
                if res not in self.column_for_res:
                    continue

                # atomic coordinates
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                except Exception:
                    raise Exception("Invalid or missing coordinate(s) at \
                                            residue %s, atom %s" % (res, name))
                coord = [x, y, z]

                if atom_name == "CA":
                    # Coordinates for the grid
                    coords_array.append(coord)
                    # Coordinates for searching sites
                    self.alphas[self.column_for_res[res]] = coord
                elif atom_name == "CB":
                    # Coordinates for searching sites
                    self.betas[self.column_for_res[res]] = coord
                elif atom_name == "C":
                    # Coordinates for searching sites
                    self.carbons[self.column_for_res[res]] = coord
                elif atom_name == "N":
                    # Coordinates for searching sites
                    self.nitrogens[self.column_for_res[res]] = coord
                elif atom_name == "O":
                    # Coordinates for searching sites
                    self.oxygens[self.column_for_res[res]] = coord
                else:  # Atom belongs to a side-chain
                    # Coordinates for discarding clashes
                    self.side_chains.append(coord)
                    # Check if it is a potential coordinator
                    resname = line[17:20]
                    if (resname in COORDINATORS and
                        atom_name in COORDINATORS[resname]):
                        if res not in self.coordinating_atoms:
                            self.coordinating_atoms[res] = [coord]
                        else:
                            self.coordinating_atoms[res].append(coord)

        coords_array = np.array(coords_array, dtype=np.float32)
        self.center = np.mean(coords_array, axis=0)
        self.radius = np.float32(np.max(np.linalg.norm(coords_array - self.center, axis=1)) + 7.0)
        # Added 7.0 A to the radius to avoid missing coordinations at the surface

        self.alphas = np.array(self.alphas, dtype=np.float32)
        self.betas = np.array(self.betas, dtype=np.float32)
        self.carbons = np.array(self.carbons, dtype=np.float32)
        self.nitrogens = np.array(self.nitrogens, dtype=np.float32)
        self.oxygens = np.array(self.oxygens, dtype=np.float32)
        self.alpha_beta_distances = np.sqrt((np.square(self.betas - self.alphas).sum(axis=1)))
        self.oxygen_carbon_distances = np.sqrt((np.square(self.carbons - self.oxygens).sum(axis=1)))
        self.side_chains = np.array(self.side_chains, dtype=np.float32)

        # Actualize chains with actual chains found in the structure
        self.arguments.chains = actual_chains
