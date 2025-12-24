# IMPRINT reproducibility package

This folder provides scripts and reference files to reproduce the IMPRINT
ensemble experiments reported in the manuscript.

The full IMPRINT pipeline consists of two major stages:

1. Generation of immunological fingerprints for the
   HLA-A\*02:01 (A2) structural dataset.
2. "All-test" ensemble training and cross-validation of the
   IMPRINT discriminator.

Due to the heavy computational cost of full reproduction, we provide
multiple levels of reproducibility.

## Levels of reproducibility

- **Level 1 (Recommended)**  
  Reproduce ensemble evaluation, summary statistics, and manuscript figures
  using the provided ensemble splits (`ensemble_splits/`) and prediction
  results (`ensemble_results/`).  
  This level does **not** require feature generation or model training.

- **Level 2 (Full reproduction)**  
  Reproduce the complete pipeline including surface-based feature generation
  and ensemble model training/testing using the provided workflow scripts
  (`featurization_workflow.sh`, `ensemble_workflow.sh`).  
  This level requires additional external dependencies and GPU resources.

## Folder overview

- `featurization_workflow.sh`  
  Script for generating immunological fingerprint features from A2 pMHC
  structures. This step requires external software (e.g. Reduce, MSMS, APBS)
  and may take several hours.

- `ensemble_workflow.sh`  
  Script for performing the 50-run ensemble training and testing procedure
  used in the manuscript.

- `hlaa2_info_list.txt`  
  List of the 40 HLA-A\*02:01 complex structures used in the manuscript.

- `ensemble_splits/`  
  Example ensemble train/test splits used in the "all-test" evaluation.

- `ensemble_models/`  
  Example trained model checkpoint from one ensemble run (provided for
  reference; not required for reproduction of reported statistics).

- `ensemble_results/`  
  Processed ensemble prediction results, summary tables, and analysis scripts
  for reproducing manuscript figures.


