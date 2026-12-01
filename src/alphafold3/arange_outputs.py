import argparse
import glob
import shutil
import pickle
import os

arg_parser = argparse.ArgumentParser(
    description="Arange stiched outputs: add trimed and move to other outputs."
)
arg_parser.add_argument(
    "--af3-outputs",
    help="Path to predicted stiched AF3.",
    default="../../databases/alphafold3/outputs_stiched/"
)
a = arg_parser.parse_args()

stiched_pdbs = pickle.load(open("../boltz/stiched_pdbs.pkl", "rb"))
all_stiched_pdbs = [p for all_p in stiched_pdbs.values() for p in all_p]
print(all_stiched_pdbs)
predicted_paths = glob.glob(f"{a.af3_outputs}/*")

for p_folder in predicted_paths:
    complex_name = p_folder.split("/")[-1]
    if complex_name[:4] in all_stiched_pdbs:
        print(p_folder)
        try:
            os.mkdir(p_folder + "_trimed")
            shutil.copy(
                f"{p_folder}/{complex_name}_model.cif",
                f"{p_folder}_trimed/{complex_name}_trimed_model.cif"
            )
        except:
            continue