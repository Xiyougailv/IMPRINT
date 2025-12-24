# TEINet reproducibility package

This folder provides scripts, reference inputs, and processed outputs to
reproduce the TEINet benchmarking experiments reported in the manuscript.

TEINet is evaluated as a baseline sequence-based pretrained method for
TCR–pMHC discrimination, using the same HLA-A\*02:01 (A2) dataset.

The TEINet benchmark focuses on reproducing model predictions and the
corresponding ranking results for a fixed set of peptide–TCR pairs, using
the authors’ released pretrained model.

## How to run

Run the following command:
```bash
python predict.py \
  --dset_path ./input_references/a02_allpairs.csv \
  --model_path ./teinet_data.pth \
  --use_column CDR3.beta \
  --save_prediction_path results/a02_allpairs_preds.txt
```

## Folder overview
- predict.py
  The main prediction script used for the TEINet benchmark. This script
  has been adapted to standardize input formats and file paths for
  reproducibility.

- teinet_data.pth
  The pretrained TEINet model parameters released by the original authors
  and used directly for benchmarking.

- input_references/
  Reference input files used for prediction, including a CSV file
  specifying peptide–TCR pairs derived from the A2 dataset (32 peptides
  paired with seven categoried TCRs per peptide).

- results/
  Processed prediction outputs and ranking summaries used to reproduce the
  benchmarking results reported in the manuscript.

