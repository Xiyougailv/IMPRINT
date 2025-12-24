#!/bin/bash
# This script performs the 50-run ensemble training and testing procedure
# ("All-test" setting) used in the IMPRINT manuscript.

source $environment.sh
imprint_root=$dir_to_imprint
imprint_source=$imprint_root/source
export PYTHONPATH=$PYTHONPATH:$imprint_source

for ((i=1; i<=50; i++))
do
  echo "=== Ensemble run ${i} / 50 ==="
  echo "Step 1: Preparing training and test data"
  python3 \
    $imprint_source/deep_network_40-7_pepcut4_all-test/makedata_40-7_pepcut4_all-test.py $i

  echo "Step 2: Training model and saving checkpoint"
  python3 \
    $imprint_source/deep_network_40-7_pepcut4_all-test/trainmodel_40-7_pepcut4_all-test.py $i

  echo "Step 3: Evaluating model and saving predictions"
  python3 \
    $imprint_source/deep_network_40-7_pepcut4_all-test/testmodel_40-7_pepcut4_all-test.py $i

  echo "Ensemble run ${i} completed."
done



