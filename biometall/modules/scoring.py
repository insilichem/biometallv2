import math
import numpy as np
import sys
from time import time
import warnings

from .data.descriptor_statistics import DESCRIPTOR_DISTRIBUTIONS
from .data.descriptor_thresholds import DESCRIPTOR_THRESHOLDS
from .data.fitnesses import AB_FITNESSES, O_FITNESSES
from .data.score_limits import MAXIMUM_SCORES, MINIMUM_SCORES

def _chunk_size(len_grid, len_protein, n_cores, optimize_to=2147483648):
    """
    Calculates the number of probes per chunk.

    To split the calculation in several cores (processors), the grid of probes
    is divided in chunks. This method takes into account the memory and the
    number of cores to find a good balanced size for the chunks.

    Parameters
    ----------
    len_grid : int
        Number of probes of the grid
    len_protein : int
        Number of amino acids of the protein
    n_cores : int
        Number of cores that will be used in the calculation
    optimize_to : int, optional
        Maximum memory (in bytes) that will be used in the calculation. Defaults
        to 2GB

    Returns
    -------
    int
        Number of probes per chunk

    Notes
    -----
    The maximum memory employed by the calculation could in fact be higher than
    the requested in the `optimize_to`. Before starting the actual biometall
    calculation, there is a process to load in memory the .pdb, so if that .pdb
    is bigger than `optimize_to`, the maximum memory employed will be the size
    of the .pdb instead of the size of the chunks.
    """
    number_of_chunks = math.ceil((56 * len_grid * len_protein * n_cores)/optimize_to)
    if number_of_chunks < n_cores:
        return int(len_grid/n_cores) + 1
    else:
        return int(len_grid/number_of_chunks) + 1

def _test_chunk(grid_chunk, calc_data):
    """
    Tests a chunk of the grid for potential metal-binding probes.

    This function calculates distances and angles between atoms in the grid chunk and atoms in the protein.
    It then checks these values against predefined thresholds to identify potential metal-binding sites.
    The function also calculates a score for each potential coordinating probe based on various descriptors.

    Parameters
    ----------
    grid_chunk : ndarray
        A 3D array representing a chunk of the grid.
    calc_data : object
        An object containing data and parameters for the calculations.

    Returns
    -------
    dict
        A dictionary where the keys are tuples representing the coordinates of potential metal-binding probes,
        and the values are lists of lists, where each inner list contains the residue number and the score for the probe.
    """
    warnings.filterwarnings('ignore') #Ignore warnings about invalid values in calculations
    """
    print(grid_chunk.shape)
    print(grid_chunk)
    sys.exit()
    """
    # If there is a clash (distance < backbone_clashes_threshold or sidechain_clashes_threshold)
    # with a backbone atom (or sidechain, optionally), no coordination is possible for that probe
    alpha_distances = np.sqrt((np.square(grid_chunk[:,np.newaxis]-calc_data.alphas).sum(axis=2)))
    carbon_distances = np.sqrt((np.square(grid_chunk[:,np.newaxis]-calc_data.carbons).sum(axis=2)))
    nitrogen_distances = np.sqrt((np.square(grid_chunk[:,np.newaxis]-calc_data.nitrogens).sum(axis=2)))
    oxygen_distances = np.sqrt((np.square(grid_chunk[:,np.newaxis]-calc_data.oxygens).sum(axis=2)))

    discarded = set(np.where((oxygen_distances < calc_data.arguments.backbone_clashes_threshold) |
                             (carbon_distances < calc_data.arguments.backbone_clashes_threshold) |
                             (nitrogen_distances < calc_data.arguments.backbone_clashes_threshold) |
                             (alpha_distances < calc_data.arguments.backbone_clashes_threshold))[0])

    if calc_data.arguments.sidechain_clashes_threshold > 0:
        for sc_atom in calc_data.side_chains:
            sidechain_distances = np.sqrt((np.square(grid_chunk[:, np.newaxis] - sc_atom).sum(axis=2)))
            discarded = discarded.union(set(np.where(sidechain_distances < calc_data.arguments.sidechain_clashes_threshold)[0]))

    coordinations = {}
    metal = calc_data.arguments.metal

    # Calculate descriptors "AB" and "FS"
    beta_distances = np.sqrt((np.square(grid_chunk[:, np.newaxis] - calc_data.betas).sum(axis=2)))
    PAB_angles = np.arccos(
        (np.square(alpha_distances) + np.square(calc_data.alpha_beta_distances) - np.square(beta_distances)) / (
                2 * alpha_distances * calc_data.alpha_beta_distances))

    # Calculate MOC angles (if "O" in descriptors)
    if "O" in calc_data.arguments.descriptors:
        POC_angles = np.arccos(
            (np.square(oxygen_distances) + np.square(calc_data.oxygen_carbon_distances) - np.square(
                carbon_distances)) / (
                    2 * oxygen_distances * calc_data.oxygen_carbon_distances))

    for res in calc_data.res_for_column:
        res_name = calc_data.name_for_res[calc_data.res_for_column[res]]
        if res_name in calc_data.arguments.residues and res_name in AB_FITNESSES[metal]:
            a_min = np.float32(DESCRIPTOR_THRESHOLDS[metal][res_name]["dist_alpha"][0])
            a_max = np.float32(DESCRIPTOR_THRESHOLDS[metal][res_name]["dist_alpha"][1])
            b_min = np.float32(DESCRIPTOR_THRESHOLDS[metal][res_name]["dist_beta"][0])
            b_max = np.float32(DESCRIPTOR_THRESHOLDS[metal][res_name]["dist_beta"][1])
            ab_min = np.float32(DESCRIPTOR_THRESHOLDS[metal][res_name]["angle_MAB"][0])
            ab_max = np.float32(DESCRIPTOR_THRESHOLDS[metal][res_name]["angle_MAB"][1])
            d_min = np.float32(DESCRIPTOR_THRESHOLDS[metal][res_name]["dist_atom"][0])
            d_max = np.float32(DESCRIPTOR_THRESHOLDS[metal][res_name]["dist_atom"][1])

            result_probes = np.where(
                (a_min <= alpha_distances[:,res]) & (alpha_distances[:,res] <= a_max) &
                (b_min <= beta_distances[:,res]) & (beta_distances[:,res] <= b_max) &
                (ab_min <= PAB_angles[:,res]) & (PAB_angles[:,res] <= ab_max))[0]
            for probe in result_probes:
                coords_probe = tuple(grid_chunk[probe])
                if probe not in discarded:
                    # Check that first sphere of coordination is suitable
                    valid_probe = True
                    if "FS" in calc_data.arguments.descriptors:
                        if calc_data.res_for_column[res] in calc_data.coordinating_atoms:
                            first_sphere_atom_coords = np.array(calc_data.coordinating_atoms[calc_data.res_for_column[res]], dtype=np.float32)
                            probe_coords_np = np.array(coords_probe, dtype=np.float32)
                            first_sphere_distances = np.sqrt((np.square(first_sphere_atom_coords-probe_coords_np).sum(axis=1)))
                            atom_coordinants = np.where((first_sphere_distances >= d_min) & (first_sphere_distances <= d_max), True, False)
                            first_sphere_distances = first_sphere_distances[atom_coordinants]
                            if not atom_coordinants.any():
                                valid_probe = False
                        else:
                            valid_probe = False
                    else:
                        first_sphere_distances = None


                    if valid_probe:
                        # Calculate probe score
                        if first_sphere_distances is not None:
                            max_score = MAXIMUM_SCORES["FS"][metal]
                            min_score = MINIMUM_SCORES["FS"][metal]
                        else:
                            max_score = MAXIMUM_SCORES["AB"][metal]
                            min_score = MINIMUM_SCORES["AB"][metal]

                        probe_score = sidechain_score(alpha_distances[probe,res], beta_distances[probe,res],
                                                      PAB_angles[probe,res], first_sphere_distances,
                                                      res_name, AB_FITNESSES[metal],
                                                      DESCRIPTOR_DISTRIBUTIONS[metal],
                                                      max_score)
                        if probe_score < min_score: # Discard probes with very low score
                            continue

                        # Store probe score in valid coordinations
                        if coords_probe not in coordinations:
                            coordinations[coords_probe] = [[calc_data.res_for_column[res], probe_score]]
                        else:
                            coordinations[coords_probe].append([calc_data.res_for_column[res], probe_score])

        # Case of backbone oxygen coordinations
        if ("O" in calc_data.arguments.descriptors and
                res_name in calc_data.arguments.residues and
                metal in O_FITNESSES):
            o_min = DESCRIPTOR_THRESHOLDS[metal]["dist_oxygen"][0]
            o_max = DESCRIPTOR_THRESHOLDS[metal]["dist_oxygen"][1]
            oc_min = DESCRIPTOR_THRESHOLDS[metal]["angle_MOC"][0]
            oc_max = DESCRIPTOR_THRESHOLDS[metal]["angle_MOC"][1]

            max_score = MAXIMUM_SCORES["O"] # Maximum score for O descriptor for all metals
            min_score = MINIMUM_SCORES["O"] # Discard probes with very low score

            result_probes = np.where(
                (o_min <= oxygen_distances[:, res]) & (oxygen_distances[:, res] <= o_max) &
                (oc_min <= POC_angles[:, res]) & (POC_angles[:, res] <= oc_max))[0]

            for probe in result_probes:
                coords_probe = tuple(grid_chunk[probe])
                if probe not in discarded:
                    probe_score = O_score(oxygen_distances[probe,res],
                                                POC_angles[probe,res],
                                                O_FITNESSES[metal],
                                                DESCRIPTOR_DISTRIBUTIONS[metal],
                                                max_score
                                                )

                    if probe_score < min_score: # Discard probes with very low score
                        continue

                    if coords_probe not in coordinations:
                        coordinations[coords_probe] = [[calc_data.res_for_column[res] + "_O", probe_score]]
                    else:
                        coordinating_residues = [coord[0] for coord in coordinations[coords_probe]]
                        if calc_data.res_for_column[res] not in coordinating_residues:
                            coordinations[coords_probe].append([calc_data.res_for_column[res] + "_O", probe_score])

    return coordinations

def _normpdf(x, chi, mu, std):
    """
    Computes the Probability Density Function (PDF) of a Gaussian distribution.

    This helper function for `double_gaussian` calculates the PDF of a Gaussian distribution 
    given a set of input values, the height, the mean, and the standard deviation of the Gaussian.

    Parameters
    ----------
    x : np.array or float
        The set of input values to evaluate.
    chi : float
        The height of the Gaussian distribution.
    mu : float
        The mean of the Gaussian distribution.
    std : float
        The standard deviation of the Gaussian distribution.

    Returns
    -------
    float
        The computed PDF value.
    """
    var = std ** 2
    num = np.exp(- (x - mu) ** 2 / (2 * var))
    return chi * num

def bimodal(x, chi1, mu1, sigma1, chi2, mu2, sigma2):
    """
    Computes the sum of two Gaussian Probability Density Functions (PDFs).

    This function calculates the sum of two Gaussian PDFs, each defined by its height, mean, and standard deviation. 
    This is useful for modeling and fitting bimodal (double-peaked) distributions.

    Parameters
    ----------
    x : np.array or float
        The set of input values to evaluate.
    chi1 : float
        The height of the first Gaussian distribution.
    mu1 : float
        The mean of the first Gaussian distribution.
    sigma1 : float
        The standard deviation of the first Gaussian distribution.
    chi2 : float
        The height of the second Gaussian distribution.
    mu2 : float
        The mean of the second Gaussian distribution.
    sigma2 : float
        The standard deviation of the second Gaussian distribution.

    Returns
    -------
    float
        The sum of the two computed Gaussian PDFs.
    """    
    first_gaussian = _normpdf(x, chi1, mu1, sigma1)
    second_gaussian = _normpdf(x, chi2, mu2, sigma2)
    return first_gaussian + second_gaussian

def sidechain_score(alpha_dist, beta_dist, alpha_beta_angle,
                    coordination_dist, residue, residue_stats,
                    gaussian_stats, max_score):
    """
    Computes the fitness score for a possible sidechain coordination with a given residue.

    This function calculates the fitness score for a possible coordination with the side-chain
    of a given residue. The scoring is based on various parameters including distances to C-alpha 
    and C-beta, probe-alpha-beta angle, and coordination distance. The scores are computed using 
    a bimodal Gaussian distribution. The final fitness score is normalized and weighted by the 
    relative abundance of the residue.

    Parameters
    ----------
    alpha_dist : float
        The probe-alpha distance for the residue.
    beta_dist : float
        The probe-beta distance for the residue.
    alpha_beta_angle : float
        The probe-alpha-beta angle for the residue.
    coordination_dist : list or None
        The distance between the probe and the donor atom of the residue. If None, only backbone descriptors are considered.
    residue : str
        The residue to compute the score for (e.g. "HIS").
    residue_stats : dict
        A dictionary containing the relative abundance of each residue.
    gaussian_stats : dict
        A dictionary containing the parameters of the Gaussian distributions for each residue.
    max_score : float
        The maximum possible score. Used for normalization.

    Returns
    -------
    float
        The computed fitness score for the residue.
    """
    try:
        score_1 = bimodal(alpha_dist, *gaussian_stats[residue]['dist_alpha'])
        score_2 = bimodal(beta_dist, *gaussian_stats[residue]['dist_beta'])
        score_3 = bimodal(alpha_beta_angle, *gaussian_stats[residue]['angle_MAB'])

        fitness = float(score_1 + score_2 + score_3) / 3 # Average of the three backbone descriptors

        if coordination_dist is not None:
            scores = [bimodal(d, *gaussian_stats[residue]["dist_atom"]) for d in coordination_dist]
            fitness_FS = float(max(scores))  # Pick the donor with highest score (a residue could have multiple donors)
            fitness += fitness_FS
            fitness /= 2 # Average of backbone and FS

        fitness *= residue_stats[residue] # Weight by relative abundance of the residue
        fitness /= max_score # Normalize score

    except:
        fitness = 0.0

    return fitness

def O_score(oxygen_dist, oxygen_carbon_angle, residue_stats, gaussian_stats, max_score):
    """
    Computes the fitness score for a possible coordination with a given backbone oxygen atom in a residue.

    This function calculates the fitness score for a given oxygen atom based on the probe-oxygen distance, 
    the angle between the probe, oxygen, and carbon atoms, and the relative abundance of the residue. 
    The scores are computed using a bimodal Gaussian distribution. The final fitness score is normalized 
    and weighted by the relative abundance of the residue.

    Parameters
    ----------
    oxygen_dist : float
        The distance from the oxygen atom to the probe.
    oxygen_carbon_angle : float
        The angle between the probe, oxygen, and carbon atoms.
    residue_stats : float
        The relative abundance of the residue.
    gaussian_stats : dict
        A dictionary containing the parameters of the Gaussian distributions for each descriptor.
    max_score : float
        The maximum possible score, used for normalization.

    Returns
    -------
    float
        The computed fitness score for the oxygen atom in the residue.
    """
    try:
        score_1 = bimodal(oxygen_dist, *gaussian_stats['dist_oxygen'])
        score_2 = bimodal(oxygen_carbon_angle, *gaussian_stats['angle_MOC'])

        fitness = float((score_1 + score_2) / 2) # Average of the two descriptors
        fitness *= residue_stats # Weight by relative abundance of the residue

        fitness /= max_score  # Normalize score

    except:
        fitness = 0.0

    return fitness

def _score_binding_site(mbs):
    """
    Computes the score for a given metal-binding site (MBS).

    This function calculates the score for a given MBS by extracting the scores of all probes in the MBS 
    and returning the maximum score.

    Parameters
    ----------
    mbs : list
        A list of tuples, where each tuple represents a probe and its score.

    Returns
    -------
    float
        The maximum score among all probes in the MBS.
    """
    probe_scores = [probe[1] for probe in mbs]
    MBS_score = max(probe_scores)
    return MBS_score
