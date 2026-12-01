import sys
sys.path.append("../preprocess")
sys.path.append("../boltz")
from build_fasta import fetch_sequence
from qbiolip import load_db, aa_3to1
import json
import argparse
from rdkit import Chem
from rdkit.Chem import AllChem
import glob
import os
from repo import pdb_to_ccd_mmcif

arg_parser = argparse.ArgumentParser(description="""
Builds the .json file containing inputs for alphafold3.
Use this file to compute MSA for single chains that later will be combined.
""")
arg_parser.add_argument(
    "--rec-path",
    help="Path to the receptor folder. Default: ../../databases/QBioLiP/nr_rec",
    default="../../databases/QBioLiP/nr_rec",
)
arg_parser.add_argument(
    "--rec-trimed-path",
    help="Path to the receptor folder. Default: ../../databases/QBioLiP/nr_rec_trimed",
    default="../../databases/QBioLiP/nr_rec_trimed",
)
arg_parser.add_argument(
    "--output-path",
    help="Path where the json files will be saved.",
    default="../../databases/alphafold3/inputs_stiched"
)
arg_parser.add_argument(
    "--lig-path",
    help="Path to the ligand folder. Default: ../../databases/QBioLiP/nr_lig",
    default="../../databases/QBioLiP/nr_lig",
)
arg_parser.add_argument(
    "--cif-path",
    help="Path to custom CCD MMCIF files (ligand format with precise xyz coordinates).",
    default="../../databases/alphafold3/cif"
)
a = arg_parser.parse_args()

df = load_db("../../databases/QBioLiP/qbiolip.csv", "../../databases/ec_uniprot_ids.txt")
df = df.loc[
    (df.target) &
    (df.stoichiometry.str.contains("Monomer -A1"))
]

skip_cases = [
    "8avy_1_Y01_J".upper(), "8avy_1_Y01_J_trimed".upper(),
    "4ayx_1_ACP_D1".upper(), "4ayx_1_ACP_D1_trimed".upper(),
    "5och_4_Y01_BA".upper(), "5och_4_Y01_BA_trimed".upper()
]

all_sequences = []
all_cases = 0
all_names = []
for i in range(df.shape[0]):
    row = df.iloc[i]
    smiles = row.lig_canon_smiles
    # check if ligand can be loaded:
    options = AllChem.ETKDGv3()
    options.clearConfs = False
    conf_id = -1
    try:
        mol = Chem.MolFromSmiles(row.lig_canon_smiles)
        mol = Chem.AddHs(mol)
        canonical_order = AllChem.CanonicalRankAtoms(mol)
        for atom, can_idx in zip(mol.GetAtoms(), canonical_order):
            atom.SetProp("name", atom.GetSymbol().upper() + str(can_idx + 1))
        conf_id = AllChem.EmbedMolecule(mol, options)
        AllChem.UFFOptimizeMolecule(mol, confId=conf_id)
        mol = Chem.AddHs(mol)
        if mol is None:
            continue
        if conf_id != -1:
            conformer = mol.GetConformer(conf_id)
    except:
        continue
    # get sequence for untrimed receptor:
    u_chain_seq_dict = fetch_sequence(row.pdb_id)
    a3m_path = f"../../databases/alphafold3/msa/{row.assembly_id}-A.a3m"
    if not os.path.exists(a3m_path):
        continue
    with open(a3m_path, "r") as a3m_f:
        a3m_str = a3m_f.read()
    name = row.ligand_detail
    all_names.append(name)
    modelSeeds = [0]
    sequences = [{
        "protein": {
            "id": chain,
            "sequence": sequence,
            "unpairedMsa": a3m_str,
            "pairedMsa": "",
            "templates": ""
        } 
    } for chain, sequence in u_chain_seq_dict.items() if sequence not in all_sequences]
    if len(sequences) == 0 or any(len(s["protein"]["sequence"]) > 900 for s in sequences):
        continue
    if len(sequences) > 1:
        continue
    if sequences[0]["protein"]["sequence"] != a3m_str.split("\n")[2]:
        continue
    all_sequences.extend([s["protein"]["sequence"] for s in sequences])
    # convert pdb to ccd mmcif:
    lig_path = f"{a.lig_path}/{row.ligand_detail}_randconf.pdb"
    print(lig_path)
    mccif_file = f"{a.cif_path}/{name}.cif"
    pdb_to_ccd_mmcif(lig_path, mccif_file, "MY_LIG")
    with open(mccif_file) as mf:
        mccif_output = "\n".join([l for l in mf])

    sequences.append({
        "ligand": {
            "id": "Z",
            "ccdCodes": ["MY_LIG"]
        }
    })

    entry = dict(
        name=name,
        modelSeeds = modelSeeds,
        sequences = sequences,
        dialect="alphafold3",
        version=1,
        userCCD=mccif_output
    )
    if name.upper() not in skip_cases:
        dest_f = f"{a.output_path}/{name}.json"
        json.dump(entry, open(dest_f,"w"))
        print(dest_f)
        all_cases += 1
print("all cases: ", all_cases)