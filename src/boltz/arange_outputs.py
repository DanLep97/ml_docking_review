import argparse
import glob
import shutil
import pickle
import os

arg_parser = argparse.ArgumentParser(
    description="Arange stiched outputs: add trimed and move to other outputs."
)
arg_parser.add_argument(
    "--boltz-outputs",
    help="Path to predicted Boltz-2.",
    default="../../databases/boltz2/outputs_nostiches/boltz_results_inputs_nostiches"
)
a = arg_parser.parse_args()

stiched_pdbs = pickle.load(open("./stiched_pdbs.pkl", "rb"))
all_stiched_pdbs = [p for all_p in stiched_pdbs.values() for p in all_p]
predicted_paths = glob.glob(f"{a.boltz_outputs}/predictions/*")

for p_folder in predicted_paths:
    complex_name = p_folder.split("/")[-1]
    if complex_name[:4] in all_stiched_pdbs:
        print(p_folder)
        os.mkdir(p_folder + "_trimed")
        shutil.copy(
            f"{p_folder}/{complex_name}_model_0.pdb",
            f"{p_folder}_trimed/{complex_name}_trimed_model_0.pdb"
        )