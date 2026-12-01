import glob
import argparse
import os
import tqdm

arg_parser = argparse.ArgumentParser(
    description="Make the difference between input as output"
)
arg_parser.add_argument(
    "--input-folder",
    help="Path to the input folder.",
    default="../../databases/alphafold3/inputs_stiched"
)
arg_parser.add_argument(
    "--output-folder",
    help="Paht to the output folder.",
    default="../../databases/alphafold3/outputs_stiched"
)
a = arg_parser.parse_args()

output_paths = glob.glob(f"{a.output_folder}/*")
output_names = [p.split("/")[-1] for p in output_paths]
input_paths = glob.glob(f"{a.input_folder}/*")
input_paths_delete = [
    p for p in input_paths
    if p.split("/")[-1].replace(".json","").lower() in output_names
]
print(f"removing {len(input_paths_delete)} files.")
for p in tqdm.tqdm(input_paths_delete):
    os.remove(p)