#!/bin/bash
# This script performs surface-based feature generation for the
# HLA-A*02:01 (A2) pMHC structural dataset used in IMPRINT.

imprint_root=$dir_to_imprint
imprint_source=$imprint_root/source
export PYTHONPATH=$PYTHONPATH:$imprint_source

list_file="hlaa2_info_list.txt"
i=1
if [ -f "$list_file" ]; then
  while IFS= read -r line; do
    echo "$line"
    pdb_info="$line"
    python3 -W ignore::FutureWarning \
      $imprint_source/data_preparation_pmhc/00c-save_TCR_coords.py $pdb_info
    python3 -W ignore::FutureWarning \
      $imprint_source/data_preparation_pmhc/01-pdb_extract_and_triangulate.py $pdb_info
    python3 -W ignore::FutureWarning \
      $imprint_source/data_preparation_pmhc/04sc-masif_precompute.py $pdb_info masif_pmhc
    python3 -W ignore::FutureWarning \
      $imprint_source/data_preparation_pmhc/00d-save_pep_coords.py $pdb_info
    echo " $i: $pdb_info done :)"
    ((i=i+1))
  done < "$list_file"
fi



