"""
This module provides functions for clustering coordinations based on motifs or minimum coordinators.

The main function in this module is `clustering`, which performs the clustering of coordinations. 
It also includes helper functions like `_calculate_radius` for calculating the distance from a given 
point to the furthest point of a list, and `_counterSubset` for checking if one counter is a subset of another.

This module uses functions from the `box` and `scoring` modules.
"""

import itertools
import numpy as np

from .box import _counterSubset
from .scoring import _score_binding_site


def _calculate_radius(probes, central_probe):
    """
    Calculates the distance from a given point of to the furthest point of a list.
    
    Parameters
    ----------
    probes : list of array_like
        List of 3-float arrays containing coordinates
    central_probe : 3-float array
    
    Returns
    -------
    float
        radius of the sphere which is necessary to embed all points
    """
    probes = np.array(probes)
    central_probe = np.array(central_probe)

    # Euclidean distance from central probe to all probes
    distance_matrix = np.linalg.norm(probes - central_probe, axis=-1)

    return max(distance_matrix)


def _check_actual_motif(calc_data, motif_possibilities, probe_coordinators):
    """
    Checks if the coordinators of a probe match the motif requested by the user.

    A motif is matched when the possible amino acids that coordinate a probe
    include all the contained in the motif. Only the actual amino acids present
    in the structure provided by the user are considered. For example, a motif
    [HIS,HIS,ASP/GLU] would be accomplished if the coordinators of the probe
    contains, at least, either (HIS,HIS,ASP) or (HIS,HIS,GLU).

    The function returns all the possible combinations of amino acids that match
    the motif for the given probe.

    Parameters
    ----------
    calc_data : object
        An object that contains the calculation data and arguments.
    motif_possibilities : list of lists
        A list of possible motifs. Each motif is a list of amino acids.
    probe_coordinators : list of tuples
        A list of tuples where each tuple represents a coordinator of the probe. 
        Each tuple contains the residue number and the score for the site.

    Returns
    -------
    set of tuples
        Each tuple represents a sequence of the amino acids that match the motif for the queried probe.
    """
    c = [tuple([calc_data.name_for_res[i[0]], i[0]]) for i in probe_coordinators]

    solutions = set()
    for m in list(itertools.combinations(c, len(motif_possibilities[0]))):
        for possible_motif in motif_possibilities:
            if(_counterSubset(possible_motif, [m_tuple[0] for m_tuple in m])):
                solutions.add(tuple(m_tuple[1] for m_tuple in m))

    return solutions

def clustering(calc_data, coordinations, refinement=False):
    """
    Performs clustering of coordinations based on motifs or minimum coordinators.

    This function clusters coordinations based on the motifs provided by the user or 
    the minimum number of coordinators. The function calculates scores for each cluster 
    and returns a dictionary where the keys are tuples representing the coordinators and 
    the values are lists of tuples, where each tuple contains the probe and its score.

    Parameters
    ----------
    calc_data : object
        An object that contains the calculation data and arguments.
    coordinations : dict
        A dictionary where the keys are probes and the values are lists of tuples. 
        Each tuple represents a coordinator and contains the residue number and the score for the site.
    refinement : bool, optional
        A flag indicating whether to perform refinement. If True, the minimum number of coordinators 
        is set to the value provided by the user. If False, the minimum number of coordinators is set 
        to the minimum of the value provided by the user and 3. Default is False.

    Returns
    -------
    dict
        A dictionary where the keys are tuples representing the coordinators and the values are lists 
        of tuples, where each tuple contains the probe and its score.
    """
    dict_cluster = {}
    if refinement:
        min_coords = calc_data.arguments.min_coordinators
    else:
        min_coords = min(calc_data.arguments.min_coordinators, 3)

    if calc_data.arguments.motifs:
        motif_possibilities = list(itertools.product(*calc_data.arguments.motifs))

        for probe in coordinations:
            actual_motif_solutions = _check_actual_motif(calc_data, motif_possibilities, coordinations[probe])

            for actual_motif_solution in actual_motif_solutions:
                scores = []
                for c in coordinations[probe]:
                    if c[0] in actual_motif_solution:
                        scores.append(c[1])

                scores = sorted(scores, reverse=True)
                score = sum(scores[:len(actual_motif_solution)]) / len(actual_motif_solution)

                item = [probe, tuple(sorted(list(actual_motif_solution))), score]
                if item[1] not in list(dict_cluster):
                    dict_cluster[item[1]] = [(item[0], score)]
                else:
                    dict_cluster[item[1]] += [(item[0], score)]
    else:
        for probe in coordinations:
            if len(coordinations[probe]) >= min_coords:
                scores = [i[1] for i in coordinations[probe]]
                scores = sorted(scores, reverse=True)
                score = sum(scores[:min_coords]) / min_coords

                c = tuple(sorted([i[0] for i in coordinations[probe]]))

                if c not in dict_cluster:
                    dict_cluster[c] = [(probe, score)]
                else:
                    dict_cluster[c] += [(probe, score)]
    return dict_cluster

def construct_MBS(calc_data, dict_cluster):
    """
    Constructs Metal-Binding Sites (MBS) from a cluster of coordinations.

    This function constructs MBSs from a cluster of coordinations. It calculates the score for each MBS, 
    the coordinates of the best-scored probe, the radius of the MBS, and the coordinates and scores of all probes. 
    The function returns a list of MBSs, where each MBS is represented by a list containing the residues forming 
    the MBS, the coordinates of the best-scored probe, the number of probes in the MBS, the radius of the MBS, 
    the coordinates of all probes, the scores of all probes, and the score of the MBS.

    Parameters
    ----------
    calc_data : object
        An object that contains the calculation data and arguments.
    dict_cluster : dict
        A dictionary where the keys are tuples representing the coordinators and the values are lists of tuples. 
        Each tuple contains the probe and its score.

    Returns
    -------
    list
        A list of MBSs, where each MBS is represented by a list containing the residues forming the MBS, 
        the coordinates of the best-scored probe, the number of probes in the MBS, the radius of the MBS, 
        the coordinates of all probes, the scores of all probes, and the score of the MBS.
    """
    MBSs = []
    for coord_residues in dict_cluster:
        MBS_score = _score_binding_site(dict_cluster[coord_residues])

        probes_coords = [p[0] for p in dict_cluster[coord_residues]]
        probes_scores = [p[1] for p in dict_cluster[coord_residues]]
        best_coords = probes_coords[probes_scores.index(max(probes_scores))]
        MBS_radius = _calculate_radius(probes_coords, best_coords)
        MBSs.append([coord_residues,                     # Residues forming the MBS
                    best_coords,                         # Coordinates of the best-scored probe
                    len(dict_cluster[coord_residues]),  # Number of probes of the MBS
                    MBS_radius,                         # Radius from the geometric center of the MBS
                    probes_coords,                      # List of x,y,z coords for every probe
                    probes_scores,                      # List of scores for every probe
                    round(MBS_score, 3)]                          # Score of the MBS
        )

    MBSs = sorted(MBSs, key=lambda x: (x[6], x[2]), reverse=True) # Sort MBSs by score and, in case of tie, by number of probes
    return MBSs

def remove_redundant_MBSs(MBSs):
    """
    Removes redundant Metal-Binding Sites (MBSs) from a list of MBSs.

    This function removes MBSs that are subsets of other MBSs and have a lower or equal score. 
    An MBS is considered a subset of another MBS if all its residues are contained in the other MBS. 
    The function returns a list of non-redundant MBSs.

    Parameters
    ----------
    MBSs : list
        A list of MBSs, where each MBS is represented by a list containing the residues forming the MBS, 
        the coordinates of the best-scored probe, the number of probes in the MBS, the radius of the MBS, 
        the coordinates of all probes, the scores of all probes, and the score of the MBS.

    Returns
    -------
    list
        A list of non-redundant MBSs.
    """
    MBSs_to_remove = []
    for i in range(len(MBSs)):
        for j in range(0, len(MBSs)):
            if set(MBSs[i][0]).issubset(set(MBSs[j][0])) and set(MBSs[i][0]) != set(MBSs[j][0]) and MBSs[j][6] >= MBSs[i][6]:
                MBSs_to_remove.append(i)
                break

    MBSs = [MBSs[i] for i in range(len(MBSs)) if i not in MBSs_to_remove]
    return MBSs