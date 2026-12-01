#!/bin/bash

docker run -it -e JAX_TRACEBACK_FILTERING=off \
    --volume /home/daniil/Desktop/Ph.D/ml_docking_review/databases/alphafold3/inputs_test/:/root/af_input/ \
    --volume /home/daniil/Desktop/Ph.D/ml_docking_review/databases/alphafold3/outputs_test:/root/af_output \
    --volume /home/daniil/Desktop/Ph.D/ml_docking_review/databases/alphafold3/models:/root/models \
    --volume /archives/af3/databases:/root/public_databases \
    --gpus all \
    alphafold3 \
    python -u run_alphafold.py \
    --input_dir=/root/af_input/ \
    --output_dir=/root/af_output \
    --run_inference=True \