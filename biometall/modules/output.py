import time
import os
import sys
from .._version import __version__

def generate_filename_addendum(base_name, calc_data):
    chain_str = ""
    for chain in calc_data.arguments.chains:
        chain_str += "_" + chain
    file_name_addendum = chain_str + "_" + calc_data.arguments.metal
    if calc_data.arguments.motif_str:
        file_name_addendum += "_" + calc_data.arguments.motif_str.replace("[", "").replace("]", "").replace( ",", "_").replace("/", "-")

    return base_name + file_name_addendum

def print_write_summary(calc_data, MBSs, dirname, filename):
    """
    Prints and writes a summary of the calculation data.

    This function generates a summary of the calculation data, prints it to the console, 
    and writes it to a text file. The summary includes information about the metal-binding 
    sites found, the best-scored probe, the radius, the number of probes, and the score. 
    If no metal-binding sites are found, a message is printed and written to the file.

    Parameters
    ----------
    calc_data : object
        An object that contains the calculation data and arguments.
    MBSs : list
        List of metal-binding sites.
    dirname : str
        Directory where the output file will be saved.
    filename : str
        Name of the output file.

    Returns
    -------
    None
    """
    if not calc_data.arguments.output_name:
        calc_data.arguments.output_name = generate_filename_addendum(os.path.basename(filename), calc_data)
    text_filename = "results_biometall_%s.txt" % (calc_data.arguments.output_name)
    text_filename = os.path.join(dirname, text_filename)

    if not MBSs:
        print("*****None metal-binding sites have been found. Try again with other parameters or check/change the input file.")
        print("*****Calculation of MBS took {0:.2f} seconds".format(time.time() - calc_data.t0))
        # Write summary results file
        f = open(text_filename, "w")
        str_header = "*****BioMetAll {}".format(__version__)
        f.write(str_header)
        f.write('\n')
        f.write(calc_data.arguments.cmd_str)
        f.write('\n')
        f.write("*****None metal-binding sites have been found. Try again with other parameters or check/change the input file.\n")
        f.write("*****Calculation of MBS took {0:.2f} seconds".format(time.time() - calc_data.t0))
        f.close()
        sys.exit()

    pos_width = 1
    residues_width = len("Coordinating residues")
    center_width = len("Best-scored probe")
    radius_width = len("Radius")
    probes_width = len("# Probes")
    score_width = len("Score")

    lines = []
    for pos, MBS in enumerate(MBSs, 1):
        pos_str = str(pos)
        residues = []
        for res in MBS[0]:
            if not "_O" in res:
                residues.append(str(calc_data.name_for_res[res]) + ":" + res)
            else:
                res_bck = res.split("_")[0]
                residues.append(str(calc_data.name_for_res[res_bck]) + ":" + res_bck + "_O")
                continue
        residues_str = ' '.join(res for res in residues)
        center_str = ' '.join([str(format(r, '.3f')) for r in MBS[1]])
        radius_str = str(format(MBS[3], '.3f'))
        probes_str = str(MBS[2])
        score_str = str(format(MBS[6], '.3f'))

        if len(pos_str) > pos_width:
            pos_width = len(pos_str)
        if len(residues_str) > residues_width:
            residues_width = len(residues_str)
        if len(center_str) > center_width:
            center_width = len(center_str)
        if len(radius_str) > radius_width:
            radius_width = len(radius_str)
        if len(probes_str) > probes_width:
            probes_width = len(probes_str)
        if len(score_str) > score_width:
            score_width = len(score_str)
        lines.append((pos_str,
                      residues_str,
                      center_str,
                      radius_str,
                      probes_str,
                      score_str))

    # Print summary results on the screen
    print(calc_data.arguments.cmd_str)
    print(
        ' {:>{pos_width}} | {:^{residues_width}} | {:{center_width}} | {:{radius_width}} | {:{probes_width}} | {:{score_width}}'.format(
            '#', 'Coordinating residues', 'Best-scored probe', 'Radius', '# Probes', 'Score',
            pos_width=pos_width, residues_width=residues_width, center_width=center_width,
            radius_width=radius_width, probes_width=probes_width, score_width=score_width))

    print('-{}-+-{}-+-{}-+-{}-+-{}-+-{}-'.format('-' * pos_width, '-' * residues_width, '-' * center_width,
                                                 '-' * radius_width, '-' * probes_width, '-' * score_width))
    for line in lines:
        print(
            ' {:>{pos_width}} | {:<{residues_width}} | {:^{center_width}} | {:>{radius_width}} | {:<{probes_width}} | {:<{score_width}} '.format(
                line[0], line[1], line[2], line[3], line[4], line[5], pos_width=pos_width,
                residues_width=residues_width, center_width=center_width, radius_width=radius_width,
                probes_width=probes_width, score_width=score_width))
    print("*****Calculation of MBS took {0:.2f} seconds".format(time.time() - calc_data.t0))

    # Write summary results file
    f = open(text_filename, "w")
    str_header = "*****BioMetAll {}".format(__version__)
    f.write(str_header)
    f.write('\n')
    f.write(calc_data.arguments.cmd_str)
    f.write('\n')
    f.write(
        ' {:>{pos_width}} | {:^{residues_width}} | {:{center_width}} | {:{radius_width}} | {:{probes_width}} | {:{score_width}}\n'.format(
            '#', 'Coordinating residues', 'Best-scored probe', 'Radius', '# Probes', 'Score',
            pos_width=pos_width, residues_width=residues_width, center_width=center_width,
            radius_width=radius_width, probes_width=probes_width, score_width=score_width))
    f.write('-{}-+-{}-+-{}-+-{}-+-{}-+-{}-\n'.format('-' * pos_width, '-' * residues_width, '-' * center_width,
                                                 '-' * radius_width, '-' * probes_width, '-' * score_width))
    for line in lines:
        f.write(
            ' {:>{pos_width}} | {:<{residues_width}} | {:^{center_width}} | {:>{radius_width}} | {:<{probes_width}} | {:<{score_width}}\n'.format(
                line[0], line[1], line[2], line[3], line[4], line[5], pos_width=pos_width,
                residues_width=residues_width, center_width=center_width, radius_width=radius_width,
                probes_width=probes_width, score_width=score_width))
    f.write("*****Calculation of MBS took {0:.2f} seconds".format(time.time() - calc_data.t0))
    f.close()

def print_pdb(calc_data, MBSs, dirname, filename, verbose):
    """
    Generates a .pdb file containing the probes of the BioMetAll calculation.

    Each coordinating environment obtained from the BioMetAll calculation is stored as a different residue, 
    with the probes represented as Xenon atoms. The .pdb file is named using the base name of the input file, 
    the chains involved, the metal, and the motif string (if provided). The file is saved in the specified directory.

    Parameters
    ----------
    calc_data : object
        An object that contains the calculation data and arguments.
    MBSs : list
        A list of metal-binding sites. Each site is a list where the fifth element is the coordinates of the probes 
        and the sixth element is the score of the probes.
    dirname : str
        The directory where the output .pdb file will be saved.
    filename : str
        The base name of the output .pdb file.
    verbose : bool
        If True, all probes are output. If False, only the best probe is output.


    Returns
    -------
    None
    """
    if not calc_data.arguments.output_name:
        calc_data.arguments.output_name = generate_filename_addendum(os.path.basename(filename), calc_data)
    pdb_filename = "probes_%s.pdb" % (calc_data.arguments.output_name)
    pdb_filename = os.path.join(dirname, pdb_filename)
    file_pdb = open(pdb_filename,"w")
    num_at = 0
    num_res = 0
    for MBS in MBSs:
        num_res += 1
        # Pick the chain of the first MBS residue
        r = MBS[0][0].replace("_O", "")
        chain = r.split(":")[1]
        if verbose:
            # One line per probe in the .pdb file
            for i, probe_coords in enumerate(MBS[4]):
                num_at += 1
                prb_str = ""
                for c in probe_coords:
                    prb_c = "{:.8s}".format(str(round(float(c),3)))
                    prb_c = " "*(8-len(prb_c)) + prb_c
                    prb_str += prb_c

                score_str = "{:.6s}".format(str(round(float(MBS[5][i]),2)))
                score_str = " "*(6-len(score_str)) + score_str

                file_pdb.write("HETATM" +" "*(5-len(str(num_at))) + "%s  XE  MBS %s" %(num_at, chain))
                file_pdb.write(" "*(4-len(str(num_res))) + "%s    %s  1.00%s          XE\n" %(num_res, prb_str, score_str))
        else:
            # Only the best probe is output
            num_at += 1
            prb_str = ""
            for c in MBS[1]:
                prb_c = "{:.8s}".format(str(round(float(c),3)))
                prb_c = " "*(8-len(prb_c)) + prb_c
                prb_str += prb_c
            
            score_str = "{:.6s}".format(str(round(float(MBS[6]),2)))
            score_str = " "*(6-len(score_str)) + score_str
            
            file_pdb.write("HETATM" +" "*(5-len(str(num_at))) + "%s  XE  MBS %s" %(num_at, chain))
            file_pdb.write(" "*(4-len(str(num_res))) + "%s    %s  1.00%s          XE\n" %(num_res, prb_str, score_str))  
            
    file_pdb.close()
