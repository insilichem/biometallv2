import argparse
import multiprocessing
from .biometall import run
import sys

def parse_cli():
    parser = argparse.ArgumentParser()
    # Mandatory parameter is the protein structure
    parser.add_argument('--input', dest='input', type=str, required=True,
        help='You should enter one of the following: protein .pdb file to be analysed, protein PDB code (4 digits) or, '
             'in the case of using `alphafold` parameter, UniProt ID to download the predicted structure from the '
             'AlphaFold Database')

    group_naming = parser.add_argument_group("optional arguments to customize the output")
    group_naming.add_argument('--output', type=str, dest='output_name', default='',
        help='String that will be added to the results and probes file names. Default: The output name will contain the input, chains, metal and motif information')
    group_naming.add_argument("--verbose", action=argparse.BooleanOptionalAction, help='If true, all probes will be output in the pdb file. If false, only the best probe will be output. Default: False')

    group_AF = parser.add_argument_group("optional arguments to download a structure from AlphaFold DB")
    group_AF.add_argument('--alphafold', action='store_true', default=False,
                   help='Download a predicted structure from the AlphaFold Database. UniProt ID should be used to '
                        'identify the protein')
    group_AF.add_argument('--alphafold_version', type=str, default='v4',
                   help='Version of the AlphaFold Database in the case of using `alphafold` parameter. Default: v4')

    group_zone = parser.add_argument_group("optional arguments to define the search zone")
    group_zone.add_argument('--chains', nargs="*", default=None,
        help='Chains of the protein structure that will be sampled. Requires a list of chain letters separated by '
            'spaces (e.g. --chains A B C). Default: All chains will be sampled')
    group_zone.add_argument('--center', type=str, dest='custom_center', default='',
                   help='Center of the search sphere. Use it, together with `radius`, only if you want to sample a '
                        'specific area of the protein. Default: None')
    group_zone.add_argument('--radius', type=float, dest='custom_radius', default=None,
                   help='Radius of the search sphere. Use it, together with `center`, only if you want to sample a '
                        'specific area of the protein. Default: None')

    group_search = parser.add_argument_group("optional arguments to define the search constraints")
    group_search.add_argument('--metal', type=str, default='TRANSITION',
        help='Element of the metal ion. Requires the symbol of the metal (e.g. ZN) or one of the following names: '
             'GENERIC, TRANSITION, ALKALI, EARTH. Default: TRANSITION')
    group_search.add_argument('--min_coordinators', type=int, default=3,
        help='Minimum number of coordinating residues of a given grid probe for that probe to be considered as '
             'potentially coordinating. Default: 3')
    group_search.add_argument('--residues', nargs="*",
        default=["ASP","HIS","GLU","CYS","ASN","THR","SER","GLY","GLN","VAL","TYR","LEU","ALA","ILE","LYS","MET","ARG"],
        help='Limits the potentially coordinating residues to this list. Requires a list of 3-letter aa code separated '
             'by space (e.g. --residues ASP HIS GLU CYS). '
             'Default: ASP HIS GLU CYS ASN THR SER GLY GLN VAL TYR LEU ALA ILE LYS MET ARG')
    group_search.add_argument('--motif', nargs="*", default=None,
        help='Limits the potentially coordinating residues to a specific motif. Overrides `residues` parameter. '
             'Check the manual for syntax (e.g. --motif HIS HIS GLU/ASP). Default: None')

    group_scoring = parser.add_argument_group("optional arguments to configure scoring and refinement")
    group_scoring.add_argument('--descriptors', nargs="*", default=["AB","FS","O"],
                        dest='descriptors', help='Descriptors used to score the grid probes. Requires a list of '
                        'descriptors separated by space (e.g. --descriptors AB FS). Descriptors can be: '
                        'AB -> Alpha and Beta carbons, FS -> First coordination Sphere (distance metal-donor), '
                        'O -> backbone Oxygen coordination. Default: AB FS O')
    group_scoring.add_argument('--tolerance', type=str, dest='tolerance', default='MEDIUM',
        help='Level of tolerance that determines the score threshold of the binding sites obtained. Levels available: LOW, MEDIUM, MAX. Default: MEDIUM')
    group_scoring.add_argument('--score', type=float,
                               dest='score', default=None,
                               help='Defines a custom score threshold. Overrides tolerance. Default: None')
    group_scoring.add_argument('--backbone_clashes', type=float,
                        dest='backbone_clashes_threshold', default=1.4,
                        help='Distance from a grid probe to a backbone atom that defines a clash. The probes at less distance from any backbone atom will be discarded. For example, if set to 1.0, all probes nearer than 1.0 Angstroms from any backbone atom of the protein will be discarded. Default: 1.4')
    group_scoring.add_argument('--sidechain_clashes', type=float,
                        dest='sidechain_clashes_threshold', default=1.4,
                        help='Distance from a grid probe to a sidechain atom that defines a clash. The probes at less distance from any sidechain atom will be discarded. For example, if set to 1.0, all probes nearer than 1.0 Angstroms from any sidechain atom of the protein will be discarded. Default: 1.4')


    parser.add_argument('--cores', type=int, dest='cores_number', default=0,
        help='Set how many cores to use (if not set, all physical cores of the CPU will be used). Default: all physical cores')

    cmd_str = "*****biometall " + " ".join(sys.argv[1:])

    return parser.parse_args(), cmd_str

def main():
    args, cmd_str = parse_cli()
    run(**vars(args), cmd_str=cmd_str)

if __name__ == '__main__':
    multiprocessing.freeze_support()
    main()
