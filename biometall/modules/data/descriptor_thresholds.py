"""
DESCRIPTOR_THRESHOLDS
---------------------
Dictionary with the thresholds for the geometric descriptors used to assess metal
coordination.

The keys are the metal names, the values are dictionaries with the descriptor
thresholds for each amino acid. The values of the amino acid dictionaries are
lists with the thresholds for each descriptor.

The thresholds included are:
    - dist_alpha: min and max value of the distance between the metal and the Alpha Carbon
    - dist_beta: min and max value of the distance between the metal and the Beta Carbon
    - dist_atom: min and max value of the distance between the metal and the donor atom
    - angle_MAB: min and max value of the angle between the metal, Alpha and Beta Carbons
"""
DESCRIPTOR_THRESHOLDS = {
    "ALKALI": {
        "ARG": {
            "angle_MAB": [
                0.0,
                2.23
            ],
            "dist_alpha": [
                1.0,
                11.0
            ],
            "dist_atom": [
                1.88,
                3.35
            ],
            "dist_beta": [
                1.37,
                10.45
            ]
        },
        "ASN": {
            "angle_MAB": [
                0.36,
                2.03
            ],
            "dist_alpha": [
                3.02,
                6.82
            ],
            "dist_atom": [
                1.99,
                3.35
            ],
            "dist_beta": [
                3.26,
                5.67
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                2.27
            ],
            "dist_alpha": [
                3.4,
                6.54
            ],
            "dist_atom": [
                1.89,
                3.3
            ],
            "dist_beta": [
                3.26,
                5.26
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.31
            ],
            "dist_alpha": [
                2.89,
                8.15
            ],
            "dist_atom": [
                1.86,
                3.26
            ],
            "dist_beta": [
                2.98,
                7.03
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.47
            ],
            "dist_alpha": [
                2.95,
                8.54
            ],
            "dist_atom": [
                1.79,
                3.31
            ],
            "dist_beta": [
                3.39,
                6.93
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.5
            ],
            "dist_alpha": [
                2.35,
                8.88
            ],
            "dist_atom": [
                1.58,
                3.35
            ],
            "dist_beta": [
                2.79,
                6.79
            ]
        },
        "LYS": {
            "angle_MAB": [
                0.0,
                2.42
            ],
            "dist_alpha": [
                3.02,
                10.58
            ],
            "dist_atom": [
                1.35,
                3.58
            ],
            "dist_beta": [
                2.22,
                9.49
            ]
        },
        "SER": {
            "angle_MAB": [
                0.0,
                1.81
            ],
            "dist_alpha": [
                2.78,
                5.87
            ],
            "dist_atom": [
                1.87,
                3.28
            ],
            "dist_beta": [
                2.35,
                4.68
            ]
        },
        "THR": {
            "angle_MAB": [
                0.0,
                2.06
            ],
            "dist_alpha": [
                2.89,
                5.52
            ],
            "dist_atom": [
                1.97,
                3.32
            ],
            "dist_beta": [
                2.38,
                4.61
            ]
        },
        "TYR": {
            "angle_MAB": [
                0.38,
                1.57
            ],
            "dist_alpha": [
                6.62,
                9.67
            ],
            "dist_atom": [
                1.98,
                3.35
            ],
            "dist_beta": [
                6.45,
                8.36
            ]
        },
        "angle_MOC": [
            1.53,
            3.5
        ],
        "dist_oxygen": [
            1.99,
            3.33
        ]
    },
    "CA": {
        "ASN": {
            "angle_MAB": [
                0.48,
                1.92
            ],
            "dist_alpha": [
                3.24,
                6.55
            ],
            "dist_atom": [
                1.69,
                3.27
            ],
            "dist_beta": [
                3.46,
                5.19
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                2.43
            ],
            "dist_alpha": [
                3.38,
                6.35
            ],
            "dist_atom": [
                1.77,
                3.29
            ],
            "dist_beta": [
                3.5,
                5.41
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.2
            ],
            "dist_alpha": [
                3.73,
                7.63
            ],
            "dist_atom": [
                1.72,
                3.33
            ],
            "dist_beta": [
                3.25,
                6.5
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.35
            ],
            "dist_alpha": [
                2.99,
                8.37
            ],
            "dist_atom": [
                1.93,
                3.25
            ],
            "dist_beta": [
                3.51,
                6.81
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.73
            ],
            "dist_alpha": [
                1.57,
                8.89
            ],
            "dist_atom": [
                1.6,
                3.31
            ],
            "dist_beta": [
                2.55,
                7.28
            ]
        },
        "SER": {
            "angle_MAB": [
                0.33,
                1.55
            ],
            "dist_alpha": [
                2.72,
                5.83
            ],
            "dist_atom": [
                1.99,
                3.26
            ],
            "dist_beta": [
                2.92,
                4.26
            ]
        },
        "THR": {
            "angle_MAB": [
                0.38,
                1.68
            ],
            "dist_alpha": [
                3.26,
                5.12
            ],
            "dist_atom": [
                1.89,
                3.33
            ],
            "dist_beta": [
                2.91,
                4.28
            ]
        },
        "angle_MOC": [
            1.66,
            3.42
        ],
        "dist_oxygen": [
            1.8,
            3.17
        ]
    },
    "CD": {
        "ARG": {
            "angle_MAB": [
                0.0,
                2.05
            ],
            "dist_alpha": [
                4.87,
                10.67
            ],
            "dist_atom": [
                1.58,
                3.69
            ],
            "dist_beta": [
                4.06,
                9.59
            ]
        },
        "ASN": {
            "angle_MAB": [
                0.0,
                1.92
            ],
            "dist_alpha": [
                3.91,
                6.22
            ],
            "dist_atom": [
                1.46,
                3.64
            ],
            "dist_beta": [
                2.89,
                6.13
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                1.79
            ],
            "dist_alpha": [
                4.11,
                6.62
            ],
            "dist_atom": [
                1.71,
                3.26
            ],
            "dist_beta": [
                3.61,
                5.22
            ]
        },
        "CYS": {
            "angle_MAB": [
                0.0,
                1.48
            ],
            "dist_alpha": [
                3.08,
                5.48
            ],
            "dist_atom": [
                1.88,
                3.15
            ],
            "dist_beta": [
                2.61,
                4.37
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.48
            ],
            "dist_alpha": [
                3.08,
                8.49
            ],
            "dist_atom": [
                1.62,
                3.32
            ],
            "dist_beta": [
                2.62,
                6.85
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.07
            ],
            "dist_alpha": [
                4.13,
                7.41
            ],
            "dist_atom": [
                1.66,
                3.27
            ],
            "dist_beta": [
                4.17,
                6.36
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.68
            ],
            "dist_alpha": [
                2.28,
                7.84
            ],
            "dist_atom": [
                1.74,
                3.14
            ],
            "dist_beta": [
                2.6,
                6.91
            ]
        },
        "LYS": {
            "angle_MAB": [
                0.0,
                2.71
            ],
            "dist_alpha": [
                4.42,
                10.49
            ],
            "dist_atom": [
                1.59,
                3.44
            ],
            "dist_beta": [
                3.46,
                9.06
            ]
        },
        "MET": {
            "angle_MAB": [
                0.0,
                1.56
            ],
            "dist_alpha": [
                4.64,
                6.7
            ],
            "dist_atom": [
                1.96,
                3.42
            ],
            "dist_beta": [
                2.9,
                6.29
            ]
        },
        "SER": {
            "angle_MAB": [
                0.0,
                1.61
            ],
            "dist_alpha": [
                1.8,
                6.89
            ],
            "dist_atom": [
                1.55,
                3.48
            ],
            "dist_beta": [
                2.52,
                4.3
            ]
        },
        "THR": {
            "angle_MAB": [
                0.12,
                1.67
            ],
            "dist_alpha": [
                3.09,
                5.57
            ],
            "dist_atom": [
                1.85,
                3.19
            ],
            "dist_beta": [
                2.7,
                4.47
            ]
        },
        "angle_MOC": [
            0.81,
            3.5
        ],
        "dist_oxygen": [
            1.88,
            3.31
        ]
    },
    "CO": {
        "ASN": {
            "angle_MAB": [
                0.54,
                1.75
            ],
            "dist_alpha": [
                3.57,
                6.46
            ],
            "dist_atom": [
                1.6,
                3.29
            ],
            "dist_beta": [
                3.11,
                5.24
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                1.79
            ],
            "dist_alpha": [
                4.26,
                6.03
            ],
            "dist_atom": [
                1.48,
                3.5
            ],
            "dist_beta": [
                3.02,
                5.02
            ]
        },
        "CYS": {
            "angle_MAB": [
                0.0,
                1.87
            ],
            "dist_alpha": [
                2.33,
                5.64
            ],
            "dist_atom": [
                1.89,
                3.16
            ],
            "dist_beta": [
                2.39,
                4.24
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.01
            ],
            "dist_alpha": [
                4.91,
                8.24
            ],
            "dist_atom": [
                1.25,
                3.8
            ],
            "dist_beta": [
                3.36,
                6.91
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                1.88
            ],
            "dist_alpha": [
                3.82,
                7.73
            ],
            "dist_atom": [
                1.49,
                3.63
            ],
            "dist_beta": [
                3.69,
                6.56
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.52
            ],
            "dist_alpha": [
                2.72,
                7.55
            ],
            "dist_atom": [
                1.46,
                3.02
            ],
            "dist_beta": [
                2.75,
                6.54
            ]
        },
        "MET": {
            "angle_MAB": [
                0.18,
                1.65
            ],
            "dist_alpha": [
                4.79,
                6.4
            ],
            "dist_atom": [
                1.69,
                3.21
            ],
            "dist_beta": [
                3.72,
                5.39
            ]
        },
        "SER": {
            "angle_MAB": [
                0.0,
                1.96
            ],
            "dist_alpha": [
                1.83,
                6.5
            ],
            "dist_atom": [
                1.25,
                3.5
            ],
            "dist_beta": [
                2.07,
                4.32
            ]
        },
        "THR": {
            "angle_MAB": [
                0.0,
                1.7
            ],
            "dist_alpha": [
                2.05,
                6.44
            ],
            "dist_atom": [
                1.36,
                3.66
            ],
            "dist_beta": [
                1.87,
                5.11
            ]
        },
        "TYR": {
            "angle_MAB": [
                0.26,
                1.7
            ],
            "dist_alpha": [
                7.04,
                9.4
            ],
            "dist_atom": [
                1.6,
                3.38
            ],
            "dist_beta": [
                6.17,
                8.34
            ]
        },
        "angle_MOC": [
            1.53,
            3.5
        ],
        "dist_oxygen": [
            1.49,
            3.32
        ]
    },
    "CU": {
        "ASP": {
            "angle_MAB": [
                0.0,
                1.91
            ],
            "dist_alpha": [
                2.28,
                6.31
            ],
            "dist_atom": [
                1.3,
                3.6
            ],
            "dist_beta": [
                2.54,
                4.95
            ]
        },
        "CYS": {
            "angle_MAB": [
                0.0,
                1.74
            ],
            "dist_alpha": [
                2.78,
                5.8
            ],
            "dist_atom": [
                1.81,
                2.69
            ],
            "dist_beta": [
                2.77,
                3.8
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                1.38
            ],
            "dist_alpha": [
                5.5,
                7.16
            ],
            "dist_atom": [
                1.49,
                3.64
            ],
            "dist_beta": [
                3.36,
                6.82
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.23
            ],
            "dist_alpha": [
                2.82,
                8.76
            ],
            "dist_atom": [
                1.25,
                3.47
            ],
            "dist_beta": [
                2.84,
                6.62
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.77
            ],
            "dist_alpha": [
                1.99,
                7.44
            ],
            "dist_atom": [
                1.58,
                2.65
            ],
            "dist_beta": [
                2.62,
                6.42
            ]
        },
        "MET": {
            "angle_MAB": [
                0.0,
                1.08
            ],
            "dist_alpha": [
                4.09,
                6.96
            ],
            "dist_atom": [
                1.91,
                3.25
            ],
            "dist_beta": [
                3.19,
                5.69
            ]
        },
        "TYR": {
            "angle_MAB": [
                0.48,
                1.5
            ],
            "dist_alpha": [
                5.99,
                9.76
            ],
            "dist_atom": [
                1.28,
                3.39
            ],
            "dist_beta": [
                6.29,
                8.4
            ]
        },
        "angle_MOC": [
            1.48,
            3.26
        ],
        "dist_oxygen": [
            1.25,
            4.0
        ]
    },
    "EARTH": {
        "ARG": {
            "angle_MAB": [
                0.0,
                2.29
            ],
            "dist_alpha": [
                1.1,
                11.0
            ],
            "dist_atom": [
                1.41,
                3.51
            ],
            "dist_beta": [
                1.35,
                10.38
            ]
        },
        "ASN": {
            "angle_MAB": [
                0.47,
                1.91
            ],
            "dist_alpha": [
                3.32,
                6.49
            ],
            "dist_atom": [
                1.5,
                3.25
            ],
            "dist_beta": [
                3.31,
                5.54
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                2.25
            ],
            "dist_alpha": [
                2.65,
                7.24
            ],
            "dist_atom": [
                1.57,
                3.35
            ],
            "dist_beta": [
                2.97,
                5.81
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.24
            ],
            "dist_alpha": [
                3.27,
                8.03
            ],
            "dist_atom": [
                1.69,
                3.26
            ],
            "dist_beta": [
                2.96,
                6.9
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.47
            ],
            "dist_alpha": [
                2.98,
                8.54
            ],
            "dist_atom": [
                1.39,
                3.46
            ],
            "dist_beta": [
                3.45,
                6.87
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.49
            ],
            "dist_alpha": [
                2.48,
                8.85
            ],
            "dist_atom": [
                1.76,
                3.47
            ],
            "dist_beta": [
                2.78,
                6.76
            ]
        },
        "LYS": {
            "angle_MAB": [
                0.0,
                2.25
            ],
            "dist_alpha": [
                2.16,
                10.54
            ],
            "dist_atom": [
                1.39,
                3.6
            ],
            "dist_beta": [
                2.14,
                9.44
            ]
        },
        "SER": {
            "angle_MAB": [
                0.23,
                1.6
            ],
            "dist_alpha": [
                3.01,
                5.64
            ],
            "dist_atom": [
                1.4,
                3.41
            ],
            "dist_beta": [
                2.41,
                4.54
            ]
        },
        "THR": {
            "angle_MAB": [
                0.35,
                1.62
            ],
            "dist_alpha": [
                2.94,
                5.17
            ],
            "dist_atom": [
                1.43,
                3.42
            ],
            "dist_beta": [
                2.42,
                4.49
            ]
        },
        "TYR": {
            "angle_MAB": [
                0.21,
                1.78
            ],
            "dist_alpha": [
                6.23,
                9.77
            ],
            "dist_atom": [
                1.63,
                3.49
            ],
            "dist_beta": [
                6.17,
                8.69
            ]
        },
        "angle_MOC": [
            1.72,
            3.46
        ],
        "dist_oxygen": [
            1.57,
            3.4
        ]
    },
    "FE": {
        "ASN": {
            "angle_MAB": [
                0.0,
                2.18
            ],
            "dist_alpha": [
                4.23,
                6.19
            ],
            "dist_atom": [
                1.54,
                3.61
            ],
            "dist_beta": [
                3.25,
                5.37
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                1.7
            ],
            "dist_alpha": [
                4.04,
                6.17
            ],
            "dist_atom": [
                1.38,
                3.42
            ],
            "dist_beta": [
                2.75,
                5.55
            ]
        },
        "CYS": {
            "angle_MAB": [
                0.0,
                1.49
            ],
            "dist_alpha": [
                3.29,
                5.15
            ],
            "dist_atom": [
                1.88,
                2.8
            ],
            "dist_beta": [
                2.69,
                3.96
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.23
            ],
            "dist_alpha": [
                3.06,
                8.36
            ],
            "dist_atom": [
                1.57,
                3.55
            ],
            "dist_beta": [
                3.54,
                7.49
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                1.98
            ],
            "dist_alpha": [
                2.74,
                8.05
            ],
            "dist_atom": [
                1.51,
                3.56
            ],
            "dist_beta": [
                3.24,
                6.92
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.46
            ],
            "dist_alpha": [
                3.46,
                7.72
            ],
            "dist_atom": [
                1.6,
                2.99
            ],
            "dist_beta": [
                3.03,
                6.27
            ]
        },
        "LYS": {
            "angle_MAB": [
                0.0,
                2.05
            ],
            "dist_alpha": [
                5.11,
                9.56
            ],
            "dist_atom": [
                1.53,
                2.63
            ],
            "dist_beta": [
                5.99,
                7.51
            ]
        },
        "MET": {
            "angle_MAB": [
                0.0,
                1.51
            ],
            "dist_alpha": [
                4.28,
                6.48
            ],
            "dist_atom": [
                1.82,
                2.77
            ],
            "dist_beta": [
                3.42,
                5.26
            ]
        },
        "TYR": {
            "angle_MAB": [
                0.48,
                1.39
            ],
            "dist_alpha": [
                6.95,
                8.82
            ],
            "dist_atom": [
                1.56,
                2.52
            ],
            "dist_beta": [
                6.37,
                8.07
            ]
        },
        "angle_MOC": [
            1.12,
            3.5
        ],
        "dist_oxygen": [
            1.25,
            3.75
        ]
    },
    "GENERIC": {
        "ARG": {
            "angle_MAB": [
                0.0,
                2.11
            ],
            "dist_alpha": [
                1.0,
                11.0
            ],
            "dist_atom": [
                1.63,
                3.53
            ],
            "dist_beta": [
                1.18,
                10.38
            ]
        },
        "ASN": {
            "angle_MAB": [
                0.41,
                1.97
            ],
            "dist_alpha": [
                3.05,
                6.83
            ],
            "dist_atom": [
                1.77,
                3.2
            ],
            "dist_beta": [
                3.24,
                5.66
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                2.15
            ],
            "dist_alpha": [
                3.41,
                6.55
            ],
            "dist_atom": [
                1.4,
                3.26
            ],
            "dist_beta": [
                2.77,
                5.84
            ]
        },
        "CYS": {
            "angle_MAB": [
                0.0,
                1.5
            ],
            "dist_alpha": [
                3.19,
                5.17
            ],
            "dist_atom": [
                1.8,
                2.88
            ],
            "dist_beta": [
                2.09,
                4.7
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.34
            ],
            "dist_alpha": [
                2.87,
                8.23
            ],
            "dist_atom": [
                1.64,
                3.24
            ],
            "dist_beta": [
                3.04,
                6.99
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.16
            ],
            "dist_alpha": [
                3.02,
                8.17
            ],
            "dist_atom": [
                1.28,
                3.36
            ],
            "dist_beta": [
                3.27,
                6.91
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.55
            ],
            "dist_alpha": [
                2.92,
                7.38
            ],
            "dist_atom": [
                1.64,
                2.75
            ],
            "dist_beta": [
                2.85,
                6.3
            ]
        },
        "LYS": {
            "angle_MAB": [
                0.0,
                1.7
            ],
            "dist_alpha": [
                4.43,
                10.24
            ],
            "dist_atom": [
                1.32,
                3.39
            ],
            "dist_beta": [
                3.07,
                9.25
            ]
        },
        "MET": {
            "angle_MAB": [
                0.0,
                1.59
            ],
            "dist_alpha": [
                3.65,
                7.16
            ],
            "dist_atom": [
                1.92,
                3.32
            ],
            "dist_beta": [
                3.3,
                5.73
            ]
        },
        "SER": {
            "angle_MAB": [
                0.0,
                1.81
            ],
            "dist_alpha": [
                2.7,
                5.94
            ],
            "dist_atom": [
                1.34,
                3.48
            ],
            "dist_beta": [
                2.32,
                4.69
            ]
        },
        "THR": {
            "angle_MAB": [
                0.0,
                2.06
            ],
            "dist_alpha": [
                2.68,
                5.82
            ],
            "dist_atom": [
                1.35,
                3.64
            ],
            "dist_beta": [
                2.35,
                4.64
            ]
        },
        "TYR": {
            "angle_MAB": [
                0.47,
                1.45
            ],
            "dist_alpha": [
                6.63,
                9.36
            ],
            "dist_atom": [
                1.42,
                3.58
            ],
            "dist_beta": [
                6.2,
                8.53
            ]
        },
        "angle_MOC": [
            1.45,
            3.49
        ],
        "dist_oxygen": [
            1.95,
            3.31
        ]
    },
    "HG": {
        "ARG": {
            "angle_MAB": [
                0.0,
                2.22
            ],
            "dist_alpha": [
                2.56,
                11.0
            ],
            "dist_atom": [
                1.25,
                4.0
            ],
            "dist_beta": [
                1.0,
                11.0
            ]
        },
        "ASN": {
            "angle_MAB": [
                0.01,
                2.34
            ],
            "dist_alpha": [
                2.38,
                7.42
            ],
            "dist_atom": [
                1.58,
                3.54
            ],
            "dist_beta": [
                2.75,
                6.12
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                2.12
            ],
            "dist_alpha": [
                3.96,
                7.37
            ],
            "dist_atom": [
                1.25,
                3.67
            ],
            "dist_beta": [
                3.22,
                5.82
            ]
        },
        "CYS": {
            "angle_MAB": [
                0.0,
                1.99
            ],
            "dist_alpha": [
                2.48,
                6.05
            ],
            "dist_atom": [
                1.28,
                3.36
            ],
            "dist_beta": [
                2.02,
                4.7
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                1.6
            ],
            "dist_alpha": [
                1.2,
                9.5
            ],
            "dist_atom": [
                1.25,
                3.66
            ],
            "dist_beta": [
                1.0,
                8.16
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.45
            ],
            "dist_alpha": [
                1.92,
                9.82
            ],
            "dist_atom": [
                1.29,
                3.6
            ],
            "dist_beta": [
                2.62,
                6.88
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.77
            ],
            "dist_alpha": [
                1.77,
                8.55
            ],
            "dist_atom": [
                1.4,
                3.35
            ],
            "dist_beta": [
                1.83,
                7.52
            ]
        },
        "LYS": {
            "angle_MAB": [
                0.0,
                2.23
            ],
            "dist_alpha": [
                2.38,
                10.26
            ],
            "dist_atom": [
                1.83,
                3.53
            ],
            "dist_beta": [
                1.0,
                10.41
            ]
        },
        "MET": {
            "angle_MAB": [
                0.0,
                2.85
            ],
            "dist_alpha": [
                1.0,
                7.95
            ],
            "dist_atom": [
                1.67,
                3.49
            ],
            "dist_beta": [
                1.0,
                7.48
            ]
        },
        "SER": {
            "angle_MAB": [
                0.0,
                2.2
            ],
            "dist_alpha": [
                1.55,
                6.28
            ],
            "dist_atom": [
                2.38,
                3.24
            ],
            "dist_beta": [
                2.98,
                4.47
            ]
        },
        "THR": {
            "angle_MAB": [
                0.0,
                2.29
            ],
            "dist_alpha": [
                2.6,
                6.23
            ],
            "dist_atom": [
                2.07,
                3.19
            ],
            "dist_beta": [
                2.89,
                4.67
            ]
        },
        "TRP": {
            "angle_MAB": [
                0.26,
                1.72
            ],
            "dist_alpha": [
                3.12,
                9.23
            ],
            "dist_atom": [
                1.52,
                3.39
            ],
            "dist_beta": [
                2.33,
                8.45
            ]
        },
        "TYR": {
            "angle_MAB": [
                0.25,
                1.81
            ],
            "dist_alpha": [
                3.9,
                10.14
            ],
            "dist_atom": [
                2.17,
                3.25
            ],
            "dist_beta": [
                3.97,
                9.03
            ]
        },
        "angle_MOC": [
            0.98,
            3.5
        ],
        "dist_oxygen": [
            2.13,
            3.31
        ]
    },
    "K": {
        "ASN": {
            "angle_MAB": [
                0.0,
                1.97
            ],
            "dist_alpha": [
                2.64,
                7.09
            ],
            "dist_atom": [
                2.1,
                3.33
            ],
            "dist_beta": [
                3.12,
                6.0
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                2.74
            ],
            "dist_alpha": [
                3.46,
                6.7
            ],
            "dist_atom": [
                2.12,
                3.34
            ],
            "dist_beta": [
                3.15,
                5.72
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.07
            ],
            "dist_alpha": [
                3.24,
                8.58
            ],
            "dist_atom": [
                2.12,
                3.2
            ],
            "dist_beta": [
                3.36,
                6.66
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.76
            ],
            "dist_alpha": [
                2.74,
                8.08
            ],
            "dist_atom": [
                1.87,
                3.33
            ],
            "dist_beta": [
                2.6,
                6.62
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.96
            ],
            "dist_alpha": [
                3.07,
                8.08
            ],
            "dist_atom": [
                1.84,
                3.37
            ],
            "dist_beta": [
                2.03,
                7.5
            ]
        },
        "SER": {
            "angle_MAB": [
                0.0,
                1.76
            ],
            "dist_alpha": [
                3.51,
                5.66
            ],
            "dist_atom": [
                2.36,
                3.3
            ],
            "dist_beta": [
                2.91,
                4.64
            ]
        },
        "THR": {
            "angle_MAB": [
                0.0,
                1.84
            ],
            "dist_alpha": [
                3.54,
                5.82
            ],
            "dist_atom": [
                2.37,
                3.24
            ],
            "dist_beta": [
                2.87,
                4.61
            ]
        },
        "TYR": {
            "angle_MAB": [
                0.38,
                1.66
            ],
            "dist_alpha": [
                6.9,
                9.78
            ],
            "dist_atom": [
                2.4,
                3.19
            ],
            "dist_beta": [
                5.53,
                9.61
            ]
        },
        "angle_MOC": [
            1.47,
            3.5
        ],
        "dist_oxygen": [
            2.2,
            3.3
        ]
    },
    "MG": {
        "ARG": {
            "angle_MAB": [
                0.0,
                2.3
            ],
            "dist_alpha": [
                1.1,
                11.0
            ],
            "dist_atom": [
                1.35,
                3.51
            ],
            "dist_beta": [
                1.18,
                10.4
            ]
        },
        "ASN": {
            "angle_MAB": [
                0.25,
                2.06
            ],
            "dist_alpha": [
                3.33,
                6.5
            ],
            "dist_atom": [
                1.5,
                3.54
            ],
            "dist_beta": [
                3.46,
                5.63
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                2.12
            ],
            "dist_alpha": [
                3.38,
                6.82
            ],
            "dist_atom": [
                1.36,
                3.55
            ],
            "dist_beta": [
                2.56,
                5.95
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.46
            ],
            "dist_alpha": [
                2.79,
                8.89
            ],
            "dist_atom": [
                1.56,
                3.35
            ],
            "dist_beta": [
                2.58,
                7.19
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                1.88
            ],
            "dist_alpha": [
                3.61,
                8.36
            ],
            "dist_atom": [
                1.39,
                3.52
            ],
            "dist_beta": [
                3.14,
                7.0
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.49
            ],
            "dist_alpha": [
                2.6,
                8.87
            ],
            "dist_atom": [
                1.76,
                3.43
            ],
            "dist_beta": [
                2.81,
                6.72
            ]
        },
        "LYS": {
            "angle_MAB": [
                0.0,
                2.4
            ],
            "dist_alpha": [
                1.78,
                10.64
            ],
            "dist_atom": [
                1.28,
                3.6
            ],
            "dist_beta": [
                1.9,
                9.56
            ]
        },
        "SER": {
            "angle_MAB": [
                0.0,
                1.56
            ],
            "dist_alpha": [
                3.14,
                5.49
            ],
            "dist_atom": [
                1.32,
                3.44
            ],
            "dist_beta": [
                2.27,
                4.5
            ]
        },
        "THR": {
            "angle_MAB": [
                0.0,
                1.69
            ],
            "dist_alpha": [
                3.29,
                5.25
            ],
            "dist_atom": [
                1.34,
                3.53
            ],
            "dist_beta": [
                2.38,
                4.35
            ]
        },
        "TYR": {
            "angle_MAB": [
                0.45,
                1.62
            ],
            "dist_alpha": [
                6.85,
                9.46
            ],
            "dist_atom": [
                1.28,
                3.6
            ],
            "dist_beta": [
                5.89,
                8.55
            ]
        },
        "angle_MOC": [
            1.42,
            3.45
        ],
        "dist_oxygen": [
            1.69,
            3.39
        ]
    },
    "MN": {
        "ARG": {
            "angle_MAB": [
                0.3,
                1.37
            ],
            "dist_alpha": [
                5.05,
                10.67
            ],
            "dist_atom": [
                2.26,
                3.17
            ],
            "dist_beta": [
                4.65,
                9.13
            ]
        },
        "ASN": {
            "angle_MAB": [
                0.0,
                1.73
            ],
            "dist_alpha": [
                3.94,
                5.88
            ],
            "dist_atom": [
                1.48,
                3.21
            ],
            "dist_beta": [
                3.48,
                5.36
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                2.07
            ],
            "dist_alpha": [
                3.98,
                6.1
            ],
            "dist_atom": [
                1.42,
                3.19
            ],
            "dist_beta": [
                2.89,
                5.09
            ]
        },
        "CYS": {
            "angle_MAB": [
                0.0,
                1.81
            ],
            "dist_alpha": [
                2.95,
                5.6
            ],
            "dist_atom": [
                1.69,
                3.29
            ],
            "dist_beta": [
                2.19,
                4.59
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.27
            ],
            "dist_alpha": [
                3.9,
                8.12
            ],
            "dist_atom": [
                1.51,
                3.48
            ],
            "dist_beta": [
                3.41,
                6.4
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.12
            ],
            "dist_alpha": [
                3.25,
                8.07
            ],
            "dist_atom": [
                1.65,
                3.46
            ],
            "dist_beta": [
                3.8,
                6.15
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.51
            ],
            "dist_alpha": [
                3.37,
                7.5
            ],
            "dist_atom": [
                1.66,
                3.01
            ],
            "dist_beta": [
                2.88,
                6.57
            ]
        },
        "LYS": {
            "angle_MAB": [
                0.3,
                1.54
            ],
            "dist_alpha": [
                5.79,
                9.16
            ],
            "dist_atom": [
                1.28,
                3.36
            ],
            "dist_beta": [
                5.41,
                7.9
            ]
        },
        "SER": {
            "angle_MAB": [
                0.0,
                1.45
            ],
            "dist_alpha": [
                2.8,
                5.15
            ],
            "dist_atom": [
                1.53,
                3.27
            ],
            "dist_beta": [
                1.83,
                4.99
            ]
        },
        "THR": {
            "angle_MAB": [
                0.0,
                1.7
            ],
            "dist_alpha": [
                3.11,
                4.95
            ],
            "dist_atom": [
                1.61,
                3.36
            ],
            "dist_beta": [
                2.79,
                4.26
            ]
        },
        "TYR": {
            "angle_MAB": [
                0.37,
                1.54
            ],
            "dist_alpha": [
                6.11,
                10.11
            ],
            "dist_atom": [
                1.25,
                3.83
            ],
            "dist_beta": [
                5.76,
                9.32
            ]
        },
        "angle_MOC": [
            1.52,
            3.43
        ],
        "dist_oxygen": [
            1.51,
            3.47
        ]
    },
    "NA": {
        "ARG": {
            "angle_MAB": [
                0.0,
                2.77
            ],
            "dist_alpha": [
                1.0,
                11.0
            ],
            "dist_atom": [
                1.86,
                3.36
            ],
            "dist_beta": [
                1.14,
                10.84
            ]
        },
        "ASN": {
            "angle_MAB": [
                0.2,
                2.3
            ],
            "dist_alpha": [
                2.61,
                7.05
            ],
            "dist_atom": [
                1.74,
                3.45
            ],
            "dist_beta": [
                3.12,
                5.9
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                2.21
            ],
            "dist_alpha": [
                2.9,
                6.99
            ],
            "dist_atom": [
                1.9,
                3.28
            ],
            "dist_beta": [
                3.27,
                5.69
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.85
            ],
            "dist_alpha": [
                2.31,
                8.27
            ],
            "dist_atom": [
                1.89,
                3.4
            ],
            "dist_beta": [
                2.77,
                6.49
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.41
            ],
            "dist_alpha": [
                2.63,
                8.71
            ],
            "dist_atom": [
                1.79,
                3.29
            ],
            "dist_beta": [
                2.04,
                7.95
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.62
            ],
            "dist_alpha": [
                2.1,
                8.76
            ],
            "dist_atom": [
                1.49,
                3.37
            ],
            "dist_beta": [
                2.39,
                7.66
            ]
        },
        "LYS": {
            "angle_MAB": [
                0.0,
                2.81
            ],
            "dist_alpha": [
                3.36,
                10.75
            ],
            "dist_atom": [
                1.51,
                3.5
            ],
            "dist_beta": [
                2.3,
                10.03
            ]
        },
        "SER": {
            "angle_MAB": [
                0.0,
                2.16
            ],
            "dist_alpha": [
                2.71,
                5.78
            ],
            "dist_atom": [
                1.89,
                3.29
            ],
            "dist_beta": [
                2.57,
                4.56
            ]
        },
        "THR": {
            "angle_MAB": [
                0.0,
                1.89
            ],
            "dist_alpha": [
                2.4,
                5.97
            ],
            "dist_atom": [
                1.94,
                3.37
            ],
            "dist_beta": [
                2.66,
                4.52
            ]
        },
        "TYR": {
            "angle_MAB": [
                0.34,
                1.52
            ],
            "dist_alpha": [
                6.96,
                9.28
            ],
            "dist_atom": [
                2.0,
                3.37
            ],
            "dist_beta": [
                6.35,
                8.25
            ]
        },
        "angle_MOC": [
            1.56,
            3.49
        ],
        "dist_oxygen": [
            1.97,
            3.35
        ]
    },
    "NI": {
        "ASN": {
            "angle_MAB": [
                0.0,
                1.99
            ],
            "dist_alpha": [
                3.97,
                6.25
            ],
            "dist_atom": [
                1.37,
                3.26
            ],
            "dist_beta": [
                2.64,
                5.65
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                2.04
            ],
            "dist_alpha": [
                3.72,
                6.55
            ],
            "dist_atom": [
                1.58,
                3.54
            ],
            "dist_beta": [
                2.88,
                5.7
            ]
        },
        "CYS": {
            "angle_MAB": [
                0.0,
                1.76
            ],
            "dist_alpha": [
                1.41,
                5.61
            ],
            "dist_atom": [
                1.85,
                2.98
            ],
            "dist_beta": [
                2.5,
                4.26
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.35
            ],
            "dist_alpha": [
                4.64,
                8.48
            ],
            "dist_atom": [
                1.8,
                3.36
            ],
            "dist_beta": [
                3.96,
                6.56
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.07
            ],
            "dist_alpha": [
                4.66,
                7.76
            ],
            "dist_atom": [
                1.27,
                3.53
            ],
            "dist_beta": [
                4.05,
                5.9
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.44,
                1.46
            ],
            "dist_alpha": [
                1.1,
                8.76
            ],
            "dist_atom": [
                1.5,
                3.06
            ],
            "dist_beta": [
                2.8,
                6.42
            ]
        },
        "LYS": {
            "angle_MAB": [
                0.0,
                2.15
            ],
            "dist_alpha": [
                2.89,
                10.26
            ],
            "dist_atom": [
                1.25,
                3.47
            ],
            "dist_beta": [
                3.93,
                9.49
            ]
        },
        "MET": {
            "angle_MAB": [
                0.0,
                2.84
            ],
            "dist_alpha": [
                2.04,
                6.76
            ],
            "dist_atom": [
                1.65,
                3.14
            ],
            "dist_beta": [
                2.22,
                5.66
            ]
        },
        "SER": {
            "angle_MAB": [
                0.0,
                2.11
            ],
            "dist_alpha": [
                2.77,
                5.61
            ],
            "dist_atom": [
                1.25,
                3.5
            ],
            "dist_beta": [
                1.43,
                4.91
            ]
        },
        "THR": {
            "angle_MAB": [
                0.0,
                2.22
            ],
            "dist_alpha": [
                1.0,
                6.23
            ],
            "dist_atom": [
                1.65,
                2.79
            ],
            "dist_beta": [
                1.93,
                4.18
            ]
        },
        "angle_MOC": [
            1.41,
            3.43
        ],
        "dist_oxygen": [
            1.44,
            3.46
        ]
    },
    "SR": {
        "ARG": {
            "angle_MAB": [
                0.02,
                0.34
            ],
            "dist_alpha": [
                6.11,
                11.0
            ],
            "dist_atom": [
                1.83,
                3.21
            ],
            "dist_beta": [
                4.53,
                10.06
            ]
        },
        "ASN": {
            "angle_MAB": [
                0.71,
                1.8
            ],
            "dist_alpha": [
                4.04,
                6.34
            ],
            "dist_atom": [
                2.02,
                3.28
            ],
            "dist_beta": [
                4.17,
                5.61
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                2.28
            ],
            "dist_alpha": [
                3.11,
                6.83
            ],
            "dist_atom": [
                1.95,
                3.28
            ],
            "dist_beta": [
                3.73,
                5.65
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                1.62
            ],
            "dist_alpha": [
                3.22,
                7.54
            ],
            "dist_atom": [
                1.97,
                3.31
            ],
            "dist_beta": [
                2.96,
                5.97
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                1.62
            ],
            "dist_alpha": [
                4.52,
                7.56
            ],
            "dist_atom": [
                1.91,
                3.35
            ],
            "dist_beta": [
                4.48,
                6.22
            ]
        },
        "SER": {
            "angle_MAB": [
                0.01,
                2.0
            ],
            "dist_alpha": [
                3.85,
                5.83
            ],
            "dist_atom": [
                2.24,
                3.36
            ],
            "dist_beta": [
                3.19,
                4.35
            ]
        },
        "THR": {
            "angle_MAB": [
                0.17,
                1.45
            ],
            "dist_alpha": [
                4.04,
                5.05
            ],
            "dist_atom": [
                2.18,
                2.92
            ],
            "dist_beta": [
                2.93,
                4.46
            ]
        },
        "angle_MOC": [
            1.25,
            3.48
        ],
        "dist_oxygen": [
            2.12,
            3.28
        ]
    },
    "TRANSITION": {
        "ASN": {
            "angle_MAB": [
                0.0,
                2.51
            ],
            "dist_alpha": [
                3.61,
                6.51
            ],
            "dist_atom": [
                1.47,
                3.56
            ],
            "dist_beta": [
                3.06,
                5.8
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                1.9
            ],
            "dist_alpha": [
                3.23,
                6.52
            ],
            "dist_atom": [
                1.5,
                3.57
            ],
            "dist_beta": [
                2.48,
                5.69
            ]
        },
        "CYS": {
            "angle_MAB": [
                0.0,
                1.5
            ],
            "dist_alpha": [
                3.19,
                5.17
            ],
            "dist_atom": [
                1.8,
                2.88
            ],
            "dist_beta": [
                2.09,
                4.7
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.18
            ],
            "dist_alpha": [
                4.01,
                8.5
            ],
            "dist_atom": [
                1.44,
                3.4
            ],
            "dist_beta": [
                1.54,
                6.9
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.06
            ],
            "dist_alpha": [
                3.15,
                7.77
            ],
            "dist_atom": [
                1.52,
                3.56
            ],
            "dist_beta": [
                3.94,
                6.11
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.55
            ],
            "dist_alpha": [
                2.92,
                7.36
            ],
            "dist_atom": [
                1.64,
                2.72
            ],
            "dist_beta": [
                2.86,
                6.28
            ]
        },
        "LYS": {
            "angle_MAB": [
                0.14,
                1.67
            ],
            "dist_alpha": [
                4.82,
                9.75
            ],
            "dist_atom": [
                1.39,
                3.35
            ],
            "dist_beta": [
                3.46,
                8.86
            ]
        },
        "MET": {
            "angle_MAB": [
                0.0,
                1.58
            ],
            "dist_alpha": [
                3.66,
                7.16
            ],
            "dist_atom": [
                1.53,
                3.44
            ],
            "dist_beta": [
                3.31,
                5.73
            ]
        },
        "SER": {
            "angle_MAB": [
                0.0,
                1.84
            ],
            "dist_alpha": [
                2.46,
                5.93
            ],
            "dist_atom": [
                1.43,
                3.46
            ],
            "dist_beta": [
                2.05,
                4.79
            ]
        },
        "THR": {
            "angle_MAB": [
                0.0,
                2.01
            ],
            "dist_alpha": [
                1.62,
                7.3
            ],
            "dist_atom": [
                1.26,
                3.35
            ],
            "dist_beta": [
                2.3,
                4.41
            ]
        },
        "TYR": {
            "angle_MAB": [
                0.48,
                1.41
            ],
            "dist_alpha": [
                6.92,
                9.06
            ],
            "dist_atom": [
                1.29,
                3.61
            ],
            "dist_beta": [
                6.2,
                8.39
            ]
        },
        "angle_MOC": [
            0.85,
            3.5
        ],
        "dist_oxygen": [
            1.51,
            3.38
        ]
    },
    "ZN": {
        "ASN": {
            "angle_MAB": [
                0.0,
                2.0
            ],
            "dist_alpha": [
                3.75,
                6.46
            ],
            "dist_atom": [
                1.57,
                3.53
            ],
            "dist_beta": [
                2.83,
                6.13
            ]
        },
        "ASP": {
            "angle_MAB": [
                0.0,
                1.93
            ],
            "dist_alpha": [
                4.09,
                6.09
            ],
            "dist_atom": [
                1.54,
                3.67
            ],
            "dist_beta": [
                2.83,
                5.57
            ]
        },
        "CYS": {
            "angle_MAB": [
                0.0,
                1.47
            ],
            "dist_alpha": [
                3.0,
                5.54
            ],
            "dist_atom": [
                1.84,
                2.82
            ],
            "dist_beta": [
                2.06,
                4.72
            ]
        },
        "GLN": {
            "angle_MAB": [
                0.0,
                2.08
            ],
            "dist_alpha": [
                2.85,
                9.13
            ],
            "dist_atom": [
                1.33,
                3.56
            ],
            "dist_beta": [
                2.3,
                8.15
            ]
        },
        "GLU": {
            "angle_MAB": [
                0.0,
                2.08
            ],
            "dist_alpha": [
                3.26,
                7.57
            ],
            "dist_atom": [
                1.52,
                3.62
            ],
            "dist_beta": [
                3.5,
                6.21
            ]
        },
        "HIS": {
            "angle_MAB": [
                0.0,
                1.59
            ],
            "dist_alpha": [
                3.1,
                7.34
            ],
            "dist_atom": [
                1.66,
                2.66
            ],
            "dist_beta": [
                2.86,
                6.25
            ]
        },
        "LYS": {
            "angle_MAB": [
                0.0,
                2.3
            ],
            "dist_alpha": [
                4.23,
                10.03
            ],
            "dist_atom": [
                1.58,
                3.44
            ],
            "dist_beta": [
                3.17,
                8.64
            ]
        },
        "SER": {
            "angle_MAB": [
                0.0,
                1.8
            ],
            "dist_alpha": [
                1.97,
                6.1
            ],
            "dist_atom": [
                1.32,
                3.59
            ],
            "dist_beta": [
                2.08,
                4.65
            ]
        },
        "THR": {
            "angle_MAB": [
                0.11,
                1.56
            ],
            "dist_alpha": [
                2.43,
                5.89
            ],
            "dist_atom": [
                1.25,
                3.46
            ],
            "dist_beta": [
                1.9,
                5.04
            ]
        },
        "angle_MOC": [
            1.04,
            3.44
        ],
        "dist_oxygen": [
            1.49,
            3.36
        ]
    }
}