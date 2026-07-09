# Python
import os
import time
import sys
import multiprocessing
from functools import partial

# External
import numpy as np

# BioMetAll
from ._version import __version__
from .modules.arguments import Arguments
from .modules.parsing import CalcData
from .modules.grid import Grid
from .modules.scoring import _test_chunk
from .modules.clustering import clustering, construct_MBS, remove_redundant_MBSs
from .modules.output import print_write_summary, print_pdb

from .modules.data.other import ERROR_MSGS

def run(input, output_name="", chains="[]", metal="TRANSITION",
        min_coordinators=3, motif=None,
        residues='[ASP,HIS,GLU,CYS,ASN,THR,SER,GLY,GLN,VAL,TYR,LEU,ALA,ILE,LYS,MET,ARG]',
        grid_step=1.0, refinement_grid_step=0.1, custom_radius=None, custom_center="",
        cores_number=None, descriptors="[AB,FS,O]", backbone_clashes_threshold=1.4,
        sidechain_clashes_threshold=1.4,
        tolerance='MEDIUM', cmd_str="", alphafold=False, alphafold_version='v4',
        score=None, verbose=False, **kwargs):
    """
    Runs the BioMetAll program for identifying metal-binding sites in a protein structure.

    This function takes a protein structure and identifies potential metal-binding sites based on 
    a variety of parameters. It generates a grid of probes, evaluates potential metal-binding sites, 
    clusters these sites, refines the clusters, and outputs the information.

    Parameters
    ----------
    input : str
        The path to the input file containing the protein structure.
    output_name : str
        String that will be added to results and probes files.
    chains : str, optional
        The chains to consider in the protein structure. Default is "[]".
    metal : str, optional
        The type of metal to consider. Default is "TRANSITION".
    min_coordinators : int, optional
        The minimum number of coordinators to consider. Default is 3.
    motif : str, optional
        The motif to consider. Default is None.
    residues : str, optional
        The residues to consider. Default is '[ASP,HIS,GLU,CYS,ASN,THR,SER,GLY,GLN,VAL,TYR,LEU,ALA,ILE,LYS,MET,ARG]'.
    grid_step : float, optional
        The step size for the grid. Default is 1.0.
    refinement_grid_step : float, optional
        The step size for the grid refinement. Default is 0.1.
    custom_radius : float, optional
        The custom radius to consider. Default is None.
    custom_center : str, optional
        The custom center to consider. Default is "".
    cores_number : int, optional
        The number of cores to use for multiprocessing. Default is None.
    descriptors : str, optional
        The descriptors to consider. Default is "[AB,FS,O]".
    backbone_clashes_threshold : float, optional
        The threshold for backbone clashes, in Angstroms. Default is 1.4.
    sidechain_clashes_threshold : float, optional
        The threshold for sidechain clashes, in Angstroms. Default is 1.4.
    tolerance : str, optional
        The tolerance to use. Default is 'MEDIUM'.
    cmd_str : str, optional
        The command string to use. Default is "".
    alphafold : bool, optional
        Whether to use AlphaFold. Default is False.
    alphafold_version : str, optional
        The version of AlphaFold to use (only in case of alphafold parameter set to True). Default is 'v4'.
    score : float, optional
        The score threshold to consider. Default is None.
    verbose : bool, optional
        Whether to output all probes information in the pdb output file. Default is False.
    kwargs : dict, optional
        Additional keyword arguments.

    Returns
    -------
    None
        This function doesn't return anything. It writes the results to the output files.
    """

    # Print header
    # Version hystory:
    # v2.0.alpha: Release version used in the preparation of the preprint

    str_header = "You are running BioMetAll {}".format(__version__)
    print(str_header)
    print("*" * len(str_header))

    # Parse and check arguments
    arguments = Arguments(input, output_name, alphafold, alphafold_version, chains, custom_center, custom_radius,
                                metal, min_coordinators, residues, motif, descriptors, backbone_clashes_threshold,
                                sidechain_clashes_threshold, tolerance, cores_number, cmd_str, 
                                score, verbose)
    arguments.check_arguments()
    arguments.check_parse_input() # Parse input structure/file

    # Exit the program if there are errors
    if arguments.error_codes:
        print("ERROR", str(arguments.error_codes[0]) + ".-", ERROR_MSGS[arguments.error_codes[0]])
        sys.exit(arguments.error_codes[0])

    # Create CalcData object
    calc_data = CalcData(arguments)
    calc_data.parse_pdb()
    calc_data.t0 = time.time()
    print("*****Calculating Metal Binding Sites...")
    print("Score threshold: ", calc_data.arguments.score_threshold)

    # 1. GENERATE GRID OF PROBES
    if len(calc_data.arguments.custom_center) == 3 and calc_data.arguments.custom_radius:
        # There is a custom center and radius. Override the values generated in .pdb parsing
        calc_data.center = calc_data.arguments.custom_center
        calc_data.radius = calc_data.arguments.custom_radius
    grid = Grid()
    grid.generate_grid(calc_data.center, calc_data.radius, grid_step)
    grid.generate_chunks(len(calc_data.alphas), calc_data.arguments.cores_number)
    
    # 2. EVALUATION OF METAL BINDING SITES
    pool = multiprocessing.Pool(calc_data.arguments.cores_number)   # Create pool of multiprocessing
    coordination_chunks = pool.map(partial(_test_chunk, calc_data=calc_data), grid.chunks)
    # Merge all the results into a single dictionary
    coordinations = {k: v for d in coordination_chunks for k, v in d.items()}

    # 3. CLUSTERING OF METAL BINDING SITES
    clusters = clustering(calc_data, coordinations)
    unfiltered_MBSs = construct_MBS(calc_data, clusters)
    #unfiltered_MBSs = remove_redundant_MBSs(unfiltered_MBSs)

    # Filter MBSs by score (select only those with score >= score_threshold, with a margin of 0.15)
    MBSs = []
    for unfiltered_MBS in unfiltered_MBSs:
        if unfiltered_MBS[6] >= (calc_data.arguments.score_threshold - 0.15):
            MBSs.append(unfiltered_MBS)
    MBSs = remove_redundant_MBSs(MBSs)

    if MBSs:
        # 4. REFINEMENT OF METAL BINDING SITES
        print("*****Refining Metal Binding Sites...")
        calc_data.t1 = time.time()

        final_MBSs = []
        grid_refinement = None

        for i, MBS in enumerate(MBSs):
            # Prepare a finer grid around the MBS
            center = MBS[1]
            radius = np.float32(grid_step)

            grid.generate_grid(center, radius, refinement_grid_step)

            if grid_refinement is None:
                grid_refinement = grid.grid
            else:
                grid_refinement = np.concatenate((grid_refinement, grid.grid))
        grid.grid = grid_refinement

        grid.generate_chunks(len(calc_data.alphas), calc_data.arguments.cores_number)

        # Evaluate the finer grid
        coordination_chunks = pool.map(partial(_test_chunk, calc_data=calc_data), grid.chunks)
        # Merge all the results into a single dictionary
        coordinations = {k: v for d in coordination_chunks for k, v in d.items()}
        clusters = clustering(calc_data, coordinations, refinement=True)
        refined_MBSs = construct_MBS(calc_data, clusters)
        refined_MBSs = remove_redundant_MBSs(refined_MBSs)

        # Filter MBSs by score (select only those with score >= score_threshold)
        for refined_MBS in refined_MBSs:
            if refined_MBS[6] >= calc_data.arguments.score_threshold:
                final_MBSs.append(refined_MBS)
        final_MBSs = sorted(final_MBSs, key=lambda x: (x[6], x[2]),
                            reverse=True)  # Sort MBSs by score and, in case of tie, by number of probes
    else: # MBSs not found
        final_MBSs = []

    # 5. OUTPUT THE INFORMATION
    print_write_summary(calc_data, final_MBSs, os.path.dirname(input), calc_data.arguments.file_name)
    print_pdb(calc_data, final_MBSs, os.path.dirname(input), calc_data.arguments.file_name, calc_data.arguments.verbose)
    print("Calculation: ", calc_data.t1 - calc_data.t0, "seconds")
    print("Refinement: ", time.time() - calc_data.t1, "seconds")
