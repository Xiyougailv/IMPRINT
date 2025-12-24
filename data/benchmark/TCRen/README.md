# TCRen reproducibility package

This folder provides scripts, reference inputs, and example results to
reproduce the TCRen ensemble benchmarking experiments reported in the
manuscript.

TCRen is evaluated as a baseline statistical potential–based method for
TCR–pMHC discrimination, using the same HLA-A\*02:01 (A2) structural dataset
as IMPRINT.

The TCRen benchmark consists of two core stages:
1. Deriving TCRen statistical potentials from training structures.
2. Evaluating held-out structures under a fixed ensemble split scheme.

## How to run

Run the following commands:
```bash
cd scripts/
bash run_ensemble.sh
```

## Folder overview

- scripts/
  Scripts used to run the TCRen ensemble benchmark, including the main
  ensemble workflow and auxiliary R scripts for potential derivation and
  ranking.

- info_references/
  Fixed reference inputs used consistently across all ensemble runs,
  including ensemble split definitions, contact maps, structure metadata,
  and the A2 structural dataset.

- results/
  Processed outputs used to reproduce manuscript figures. Example raw
  outputs from a single ensemble iteration are provided for reference.


