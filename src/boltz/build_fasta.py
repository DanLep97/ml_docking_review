import sys
sys.path.append("../preprocess")
from qbiolip import load_db, aa_3to1
import argparse
import requests
from typing import Optional, Dict
import tqdm
import pickle


def fetch_sequence(
    pdb_id: str,
    timeout: float = 30,
) -> Optional[Dict[str, str]]:
    """
    Query RCSB GraphQL for one PDB ID.
    Returns a dict mapping auth_asym_id -> sequence, or None if the entry is not found.
    """
    QUERY = """
    query ChainSequences($pdb_id: String!) {
    entry(entry_id: $pdb_id) {
        polymer_entities {
        entity_poly {
            pdbx_seq_one_letter_code_can
        }
        polymer_entity_instances {
            rcsb_polymer_entity_instance_container_identifiers {
            auth_asym_id
            }
        }
        }
    }
    }
    """
    GRAPHQL_URL = "https://data.rcsb.org/graphql"
    payload = {"query": QUERY, "variables": {"pdb_id": pdb_id.upper()}}

    r = requests.post(GRAPHQL_URL, json=payload, timeout=timeout)
    if r.status_code == 404:
        return None
    r.raise_for_status()

    data = r.json().get("data", {})
    entry = data.get("entry")
    if not entry:
        return None

    chain_seqs = {}
    for entity in entry.get("polymer_entities", []):
        seq = entity.get("entity_poly", {}).get(
            "pdbx_seq_one_letter_code_can"
        )
        if not seq:
            continue
        for inst in entity.get("polymer_entity_instances", []):
            chain = (
                inst.get(
                    "rcsb_polymer_entity_instance_container_identifiers", {}
                ).get("auth_asym_id")
            )
            if chain:
                chain_seqs[chain] = seq
    return chain_seqs

if __name__ == "__main__":
    arg_parser = argparse.ArgumentParser(description="""
    Build sequence inputs for Boltz-2 predictor for MSA pre-computing.
    Use this file to compute MSA.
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
        default="../../databases/alphafold3/inputs"
    )
    a = arg_parser.parse_args()

    df = load_db("../../databases/QBioLiP/qbiolip.csv", "../../databases/ec_uniprot_ids.txt")
    df = df.loc[
        (df.target) &
        (df.stoichiometry.str.contains("Monomer -A1"))
    ]



    # Example usage
    pdb_id = "4HHB"
    chain_sequences = fetch_sequence(pdb_id)

    all_fastas = ""
    diff_lengths = {
        "A": [],
        "B": [],
        "C": []
    }
    inconsistent_chain_pdb = []
    processed_sequences = []
    for i in tqdm.tqdm(range(df.shape[0])):
        row = df.iloc[i]
        pdb_id = row.pdb_id
        enz_class = row.group
        name = row.ligand_detail

        with open(f"{a.rec_path}/{row.assembly_id}.pdb") as rec_f:
            res_data = [(
                aa_3to1[r[17:20].strip()], #residue
                r[21] # chain
            ) for r in rec_f if r[:6].strip() == "ATOM" and r[12:16].strip() == "CA"]
        chain_seq_dict = {chain:"" for _,chain in res_data} # initialize all chains as empty sequences
        for res,chain in res_data: # fill the chain's sequence
            chain_seq_dict[chain] = chain_seq_dict[chain] + res
        pdb_chain_seq = fetch_sequence(pdb_id)
        assert pdb_chain_seq is not None, "pdb_chain seq is none"

        for chain, struct_seq in chain_seq_dict.items():
            try:
                pdb_seq = pdb_chain_seq[chain]
            except KeyError:
                inconsistent_chain_pdb.append(pdb_id)
                continue
            assert len(struct_seq) > 0 and len(pdb_seq)> 0,\
                "PDB and/or Q-BioLiP sequence length(s) are 0"
            if len(pdb_seq) != len(struct_seq):
                diff_lengths[enz_class].append(pdb_id)
                print("pdb_seq:", pdb_seq)
                print("struct_seq:", struct_seq)
                print("chain:", chain)
            if pdb_seq in processed_sequences:
                continue
            processed_sequences.append(pdb_seq)
            all_fastas += f">{row.assembly_id}-{chain}\n"
            all_fastas += pdb_seq + "\n"
    pickle.dump(diff_lengths, open("./stiched_pdbs.pkl", "wb"))
    diff_lengths = {c:len(set(n)) for c,n in diff_lengths.items()}
    print("diff lengths:", diff_lengths)
    print("total number:", sum([v for v in diff_lengths.values()]))
    print("number of inconsistent Q-BioLiP/PDB chain naming:", len(inconsistent_chain_pdb))

    with open("./all_fastas.fasta", "w") as fasta_f:
        fasta_f.write(all_fastas)