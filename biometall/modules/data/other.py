"""
other.py
Module to store the different values used in BioMetAll calculations
"""


# Type of files allowed in BioMetAll calculations
ALLOWED_FILE_TYPES = ('.pdb'),

# Error codes and messages in argument parsing
ERROR_MSGS = {
    1: "Metal element in metal argument not available",
    2: "AlphaFold version should be in the format v1, v2, v3...",
    3: "Invalid chain name in argument chains",
    4: "Invalid format of custom_center. It should be [float,float,float]",
    5: "Arguments custom_center and custom_radius should be used together",
    6: "Argument min_coordinators should be >= 1",
    7: "Argument residues is invalid",
    8: "Argument custom_radius should be >= 0",
    9: "Argument backbone_clashes_threshold should be >= 0",
    10: "Argument sidechain_clashes_threshold should be >= 0",
    11: "Argument tolerance is invalid. Should be: LOW, MEDIUM, or MAX",
    12: "Argument motif is invalid",
    13: "The specified UniProt code does not exist in AlphaFold DB",
    14: "Structure could not be downloaded from AlphaFold DB",
    15: "Structure could not be downloaded from PDB",
    16: "Input is not a valid PDB/AlphaFold DB code nor a file of a valid type",
    17: "Descriptor parameter should contain at least the AB descriptor",
    18: "Descriptor parameter should contain only valid descriptors (AB, FS or O)",
    19: "Argument score should be higher than 0 and lower than 1",
}

# List of amino acids
AAs = ["ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
       "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"]

# Conversion of some particular amino acid names to standard ones
CONVERT_RES_NAMES = {
    'CYX': 'CYS',
    'CYM': 'CYS',
    'ASH': 'ASN',
    'GLH': 'GLN',
    'HIE': 'HIS',
    'HID': 'HIS',
    'HIP': 'HIS',
    'HYP': 'PRO',
    'LYN': 'LYS'
}


# Atom names that can act as donor for every residue
COORDINATORS = {
    'ASP': ["OD1", "OD2"],
    'HIS': ["ND1", "NE2"],
    'GLU': ["OE1", "OE2"],
    'CYS': ["SG"],
    'ASN': ["OD1", "ND2"],
    'THR': ["OG1"],
    'SER': ["OG"],
    'GLN': ["OE1", "NE2"],
    'MET': ["SD"],
    'TYR': ["OH"],
    'LYS': ["NZ"],
    'ARG': ["NE", "NH1", "NH2"],
    'TRP': ["NE1"],
}


# Metals and groups available in BioMetAll calculations
METALS =  ["ZN", "FE", "MN", "CU", "CD", "NI", "CO", "HG", "CA", "MG", "NA", "K", "SR", "TRANSITION", "ALKALI", "EARTH", "GENERIC"]

# For reference, metals included into each group
# TRANSITION = ["ZN", "FE", "MN", "CU", "CD", "NI", "CO", "HG"]
# ALKALI = ["NA", "K"]
# EARTH = ["CA", "MG", "SR"]
# GENERIC = ["ZN", "FE", "MN", "CU", "CD", "NI", "CO", "HG", "CA", "MG", "NA", "K", "SR"]

# Levels of precision for each metal
# Done: CA, CO, CU, FE, K, NI
TOLERANCE_TO_THRESHOLD_AB = {
    "ZN": {"LOW": 0.60,
           "MEDIUM": 0.56,
           "MAX": 0},
    "FE": {"LOW": 0.70,
           "MEDIUM": 0.64,
           "MAX": 0},
    "MN": {"LOW": 0.80,
           "MEDIUM": 0.73,
           "MAX": 0},
    "CU": {"LOW": 0.74,
           "MEDIUM": 0.69,
           "MAX": 0},
    "CD": {"LOW": 0.62,
           "MEDIUM": 0.53,
           "MAX": 0},
    "NI": {"LOW": 0.69,
           "MEDIUM": 0.65,
           "MAX": 0},
    "CO": {"LOW": 0.72,
           "MEDIUM": 0.65,
           "MAX": 0},
    "HG": {"LOW": 0.66,
           "MEDIUM": 0.58,
           "MAX": 0},
    "CA": {"LOW": 0.72,
           "MEDIUM": 0.62,
           "MAX": 0},
    "MG": {"LOW": 0.81,
           "MEDIUM": 0.71,
           "MAX": 0},
    "NA": {"LOW": 0.80,
           "MEDIUM": 0.77,
           "MAX": 0},
    "K": {"LOW": 0.90,
           "MEDIUM": 0.87,
           "MAX": 0},
    "SR": {"LOW": 0.78,
           "MEDIUM": 0.69,
           "MAX": 0},
    "TRANSITION": {"LOW": 0.37,
           "MEDIUM": 0.34,
           "MAX": 0},
    # TEMPORARY VALUES
    "ALKALI": {"LOW": 0.80,
           "MEDIUM": 0.50,
           "MAX": 0},
    # TEMPORARY VALUES
    "EARTH": {"LOW": 0.47,
           "MEDIUM": 0.36,
           "MAX": 0},
    "GENERIC": {"LOW": 0.25,
           "MEDIUM": 0.23,
           "MAX": 0}
}

TOLERANCE_TO_THRESHOLD_AB_FS = {
    "ZN": {"LOW": 0.39,
           "MEDIUM": 0.39,
           "MAX": 0},
    "FE": {"LOW": 0.45,
           "MEDIUM": 0.41,
           "MAX": 0},
    "MN": {"LOW": 0.49,
           "MEDIUM": 0.49,
           "MAX": 0},
    "CU": {"LOW": 0.61,
           "MEDIUM": 0.47,
           "MAX": 0},
    "CD": {"LOW": 0.57,
           "MEDIUM": 0.40,
           "MAX": 0},
    "NI": {"LOW": 0.47,
           "MEDIUM": 0.42,
           "MAX": 0},
    "CO": {"LOW": 0.48,
           "MEDIUM": 0.48,
           "MAX": 0},
    "HG": {"LOW": 0.60,
           "MEDIUM": 0.47,
           "MAX": 0},
    "CA": {"LOW": 0.53,
           "MEDIUM": 0.47,
           "MAX": 0},
    "MG": {"LOW": 0.55,
           "MEDIUM": 0.48,
           "MAX": 0},
    "NA": {"LOW": 0.76,
           "MEDIUM": 0.72,
           "MAX": 0},
    "K": {"LOW": 0.93,
           "MEDIUM": 0.86,
           "MAX": 0},
    "SR": {"LOW": 0.73,
           "MEDIUM": 0.64,
           "MAX": 0},
    "TRANSITION": {"LOW": 0.23,
           "MEDIUM": 0.23,
           "MAX": 0},
    "ALKALI": {"LOW": 0.81,
           "MEDIUM": 0.76,
           "MAX": 0},
    "EARTH": {"LOW": 0.53,
           "MEDIUM": 0.45,
           "MAX": 0},
    "GENERIC": {"LOW": 0.25,
           "MEDIUM": 0.21,
           "MAX": 0}
}