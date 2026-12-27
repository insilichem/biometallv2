"""
arguments.py
Module with Arguments class to parse, check and store the arguments of BioMetAll
"""

import psutil
import os
import re
import numpy as np
import urllib.request
import requests

# BioMetAll
from .data.other import AAs, COORDINATORS, METALS, ALLOWED_FILE_TYPES, TOLERANCE_TO_THRESHOLD_AB, TOLERANCE_TO_THRESHOLD_AB_FS


class Arguments:
    """
    Class to parse, check and store BioMetAll arguments
    """
    def __init__(self, input, output_name, alphafold, chains, custom_center, custom_radius,
                metal, min_coordinators, residues, motif, descriptors, backbone_clashes_threshold,
                sidechain_clashes_threshold, tolerance, cores_number, cmd_str, score, verbose,
                error_codes=[]):
        """
        Initialize Arguments class

        Parameters
        ----------
        input : str
            Path to the input file
        output_name : str
            String that will be added to results and probes files.
        alphafold : bool
            True if the input is an AlphaFold predicted structure
        chains : str
            Chains to be considered
        custom_center : list of float
            Coordinates of the center of the sphere
        custom_radius : float
            Radius of the sphere
        metal : str
            Metal element to be considered
        min_coordinators : int
            Minimum number of coordinators to be considered a MBS
        residues : list of str
            Residues to be considered
        motif : str
            Motif to be considered
        descriptors : list of str
            Descriptors to be considered for the scoring
        backbone_clashes_threshold : float
            Threshold of distance probe-backbone atoms to be considered a clash
        sidechain_clashes_threshold : float
            Threshold of distance probe-sidechain atoms to be considered a clash
        tolerance : str
            Level of tolerance determines the threshold of BioMetAll score to be considered
        score : float
            Custom score threshold
        verbose : bool
            If True, all probes will be output in the pdb file. If False, only the best probe will be output.
        cores_number : int
            Number of cores to be used
        cmd_str : str
            Command line string
        error_codes : list of int
            List of error codes occurred during the parsing of the arguments

        Notes
        -----
        Error codes:
        1 - Metal element in metal argument not available
        3 - Invalid chain name in argument chains
        4 - Invalid format of custom_center. It should be [float,float,float]
        5 - Arguments custom_center and custom_radius should be used together
        6 - Argument min_coordinators should be >= 1
        7 - Argument residues is invalid
        8 - Argument custom_radius should be >= 0
        9 - Argument backbone_clashes_threshold should be >= 0
        10 - Argument sidechain_clashes_threshold should be >= 0
        11 - Argument tolerance is invalid. Should be: LOW, MEDIUM, or MAX
        12 - Argument motif is invalid
        13 - The specified UniProt code does not exist in AlphaFold DB
        14 - Structure could not be downloaded from AlphaFold DB
        15 - Structure could not be downloaded from PDB
        16 - Input is not a valid PDB/AlphaFold DB code nor a file of a valid type
        17 - Descriptor parameter should contain at least the AB descriptor
        18 - Descriptor parameter should contain only valid descriptors (AB, FS or O)
        19 - Argument score should be higher than 0 and lower than 1
        20 - Argument refinement is invalid. Should be: HIGH, MEDIUM, or NONE
        """
        self.input = input
        self.output_name = output_name
        self.lines = None
        self.alphafold = alphafold
        self.chains = chains
        self.custom_center = custom_center
        self.custom_radius = custom_radius
        self.metal = metal
        self.min_coordinators = min_coordinators
        self.residues = residues
        if motif:
            self.motif_str = "_".join(motif)
            self.motifs = motif
        else:
            self.motif_str = None
            self.motifs = None
        self.descriptors = descriptors
        self.backbone_clashes_threshold = np.float32(backbone_clashes_threshold)
        self.sidechain_clashes_threshold = np.float32(sidechain_clashes_threshold)
        self.tolerance = tolerance
        self.refinement_grid_step = 0.0
        self.score_threshold = 0.0
        self.verbose = verbose
        self.cores_number = cores_number
        self.cmd_str = cmd_str
        self.error_codes = error_codes

        self.score = score

    def check_arguments(self):
        """
        Check the arguments introduced by the user

        Notes
        -----
        - Each argument has its own check method
        - The error codes are stored in the error_codes attribute
        """
        checks = [self.check_cores, self.check_metal, self.check_chains,
                self.check_center, self.check_radius, self.check_center_and_radius, self.check_min_coordinators,
                self.check_residues, self.check_backbone_clashes_threshold, self.check_sidechain_clashes_threshold,
                self.check_descriptors, self.check_tolerance, self.check_motif]

        for check in checks:
            error = check()
            self.error_codes += error
        self.error_codes = list(set(self.error_codes)) # Remove duplicates

    def check_cores(self):
        max_cores = psutil.cpu_count(logical=False)
        if (not self.cores_number or not isinstance(self.cores_number, int) or self.cores_number > max_cores):
            self.cores_number = max_cores
        return []

    def check_metal(self):
        self.metal = self.metal.upper()
        if self.metal in METALS:
            return []
        else:
            return [1]

    def check_chains(self):
        if not self.chains:
            self.chains = None
        else:
            if not all(len(chain) == 1 for chain in self.chains):
                return [3] # Invalid chain name
        return []

    def check_center(self):
        try:
            if self.custom_center:
                self.custom_center = np.array(list(map(float, self.custom_center.strip('[]').split(','))))
                if len(self.custom_center) != 3:
                    return [4]
        except:
            return [4]
        return []

    def check_radius(self):
        if self.custom_radius:
            if self.custom_radius < 0:
                return [8]
        return []

    def check_center_and_radius(self):
        if ((self.custom_radius and len(self.custom_center) == 0) or
            (not self.custom_radius and len(self.custom_center) == 3)) :
            return [5]
        else:
            return []

    def check_min_coordinators(self):
        if self.min_coordinators < 1:
            return [6]
        else:
            return []

    def check_residues(self):
        if not self.residues and not self.motif_str:
            return [7] # Residues or motif should be provided
        elif not self.residues and self.motif_str:
            return []  # Motif will be checked later and override residues

        self.residues = [res.upper().strip() for res in self.residues]

        for res in self.residues:
            if res not in AAs:
                return [7]
        return []

    def check_descriptors(self):
        valid_descriptors = ["AB", "FS", "O"]
        if not self.descriptors:
            return [17]
        else:
            self.descriptors = [descriptor.upper().strip() for descriptor in self.descriptors]
            if "AB" not in self.descriptors:
                return [17]
            if not all(descriptor in valid_descriptors for descriptor in self.descriptors):
                return [18]  # Invalid descriptor

        if "O" in self.descriptors and self.motifs:
            self.descriptors.remove("O") # Backbone oxygen coordinations are not allowed with motifs

        return []

    def check_backbone_clashes_threshold(self):
        if self.backbone_clashes_threshold < 0:
            return [9]
        else:
            return []

    def check_sidechain_clashes_threshold(self):
        if self.sidechain_clashes_threshold < 0:
            return [10]
        else:
            return []

    def check_tolerance(self):
        try:
            self.tolerance = self.tolerance.upper()
            if self.tolerance not in ["LOW", "MEDIUM", "MAX"]:
                return [11]
            else:
                if "FS" in self.descriptors:
                    self.score_threshold = np.float32(TOLERANCE_TO_THRESHOLD_AB_FS[self.metal][self.tolerance])
                else:
                    self.score_threshold = np.float32(TOLERANCE_TO_THRESHOLD_AB[self.metal][self.tolerance])

            if self.score is not None:
                if self.score < 0.0 or self.score > 1.0:
                    return [19]
                self.score_threshold = np.float32(self.score)
        except:
            return [1]
        return []

    def check_motif(self):
        if self.motifs:
            self.motifs = [mot.strip().upper() for mot in self.motifs]
            motifs_list = []
            for mot in self.motifs:
                motifs_list.append(list(map(str, mot.split('/'))))
            self.motifs = motifs_list
            self.motifs.sort(key=len) # Motif is stored as an ordered list
            self.residues = list(set(x for l in self.motifs for x in l)) # Residues are overriden by the motif

            for res in self.residues:
                if res not in AAs:
                    return [12]
        return []

    def check_parse_input(self):
        self.file_name, self.file_extension = os.path.splitext(self.input)
        # Parse input to obtain atom coords
        if self.file_extension in ALLOWED_FILE_TYPES: # Input is a file
            with open(self.input, "r") as f:
                lines = f.read().splitlines()

        elif self.file_extension == "" and self.alphafold:  # Download predicted structure from AlphaFold DB
            try:
                uniprot_id = self.file_name
                fmt = "pdb"
                api_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"

                response = requests.get(api_url)
                if response.status_code != 200:
                    print(f"Failed to fetch metadata for {uniprot_id} (HTTP {response.status_code})")
                    return None

                predictions = response.json()
                if not predictions:
                    print(f"No AlphaFold prediction found for {uniprot_id}")
                    return None

                # Select the file URL based on requested format ('pdbUrl', 'cifUrl', or 'paeDocUrl')
                url_key = f"{fmt.lower()}Url"
                file_url = predictions[0].get(url_key)
                
                if not file_url:
                    print(f"Format '{fmt}' not available for {uniprot_id}")
                    return None

                # Download and save the file
                file_response = requests.get(file_url)
                file_response.raise_for_status()
                
                self.file_name = os.path.basename(file_url)
                
                with open(self.file_name, "wb") as f:
                    f.write(file_response.content)

                with open(self.file_name) as f:
                    file_content = f.read()
                    if "<Code>NoSuchKey</Code>" in file_content:  # Download failed
                        self.error_codes += [13]
                        return None
                    else:  # Download OK
                        print("*****Downloaded UniProt ID %s from AlphaFold Database" % self.file_name)
                        lines = file_content.splitlines()
            except:
                self.error_codes += [14]
                return None

        elif self.file_extension == "":  # Retrieve from the PDB
            try:
                response = urllib.request.urlretrieve('http://files.rcsb.org/download/%s.pdb' % (self.file_name),
                                                      '%s.pdb' % (self.file_name))
                self.file_extension = ".pdb"
                with open(self.file_name + self.file_extension, "r") as f:
                    lines = f.read().splitlines()
            except:
                self.error_codes += [15]
                return None
        else:
            self.error_codes += [16]
            return None

        self.lines = lines
