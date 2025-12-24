# TEIM-Seq reproducibility package

This folder provides scripts, reference inputs, and processed outputs to
reproduce the TEIM-Seq benchmarking experiments reported in the manuscript.

TEIM-Seq is evaluated as a baseline sequence-based pretrained method for
TCR–pMHC discrimination, using the same HLA-A\*02:01 (A2) dataset.

The TEIM-Seq benchmark focuses on reproducing model predictions and the
corresponding ranking results for a fixed set of peptide–TCR pairs, using
the authors’ released pretrained model.

## How to run

Run the following command:
```bash
python inference_seq.py
```

## Folder overview
- inference_seq.py
  The main inference script used for the TEIM-Seq benchmark. This script
  has been adapted to standardize input formats and file paths for
  reproducibility.

- input/
  Reference input files used for prediction, including a CSV file
  specifying peptide–TCR pairs derived from the A2 dataset (32 peptides
  paired with seven categorical TCRs per peptide).

- results/
  Processed prediction outputs and ranking summaries used to reproduce the
  benchmarking results reported in the manuscript.
