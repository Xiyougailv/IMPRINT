#!/usr/bin/env bash
# run_ensemble.sh
# Minimal changes to run ensemble (50 iterations) using a precomputed ensemble_record.csv (40 x 50 flags).
# For each iteration gnX:
#   - take training set = pdbs with flag==0 -> derive potential (one CSV per iteration)
#   - for each pdb with flag==1 (test set), run rank script using that potential
#
# Assumes derive_TCRen_ranktcr.R normalizes .pdb suffix (it does), and run_TCRen_rankTCR.R accepts -s (single pdb file or dir)

set -euo pipefail

PIPELINE_ROOT=$(pwd)   ## rank_tcr
CONTACTS="$PIPELINE_ROOT/../info_references/contact_maps_PDB.csv"
ENSEMBLE_RECORD="$PIPELINE_ROOT/../info_references/ensemble_record.csv"   # <- 你需要事先准备好（see format above）
A2LIST="$PIPELINE_ROOT/../info_references/A2_list.txt"                   # 40 pdb list (one per line) - optional (used for ordering)
IMGT_MAP="$PIPELINE_ROOT/../info_references/IMGT_map.csv"
PDB2TCR="$PIPELINE_ROOT/../info_references/pdb_to_TCRtype.csv"
STRUCTURES_DIR="$PIPELINE_ROOT/../info_references/input_structures"

OUTDIR="$PIPELINE_ROOT/ensemble_outputs"
DERIVE_SCRIPT="$PIPELINE_ROOT/derive_potential.R"
RANK_SCRIPT="$PIPELINE_ROOT/run_ranktcr.R"

PSEUDOCOUNT=1
BETA=4
MEMORY=1G

# number of ensemble rounds (will be inferred from header of ensemble_record.csv if not set)
N_ENSEMBLE=0

mkdir -p "$OUTDIR"
mkdir -p "$OUTDIR/potentials"

# ---- helper: strip .pdb suffix and whitespace ----
norm_id() {
  echo "$1" | tr -d '\r' | sed -E 's/\.pdb$//I' | tr '[:upper:]' '[:lower:]'
}

# ---- sanity checks ----
if [ ! -f "$ENSEMBLE_RECORD" ]; then
  echo "Error: ensemble record CSV not found at: $ENSEMBLE_RECORD"
  exit 1
fi

# infer gn columns from header
header_line=$(head -n 1 "$ENSEMBLE_RECORD")
IFS=',' read -r -a header_cols <<< "$header_line"

# find indices of gn columns (columns named gn1..gnN). First col expected to be pdb.id
# build an array of gn column names
gn_cols=()
for col in "${header_cols[@]}"; do
  if [[ "$col" =~ ^gn[0-9]+$ ]]; then
    gn_cols+=("$col")
  fi
done

if [ ${#gn_cols[@]} -eq 0 ]; then
  echo "Error: no gn* columns detected in ensemble_record.csv header. Expected columns gn1..gn50"
  exit 1
fi

N_ENSEMBLE=${#gn_cols[@]}
echo "Detected ${N_ENSEMBLE} ensemble rounds: ${gn_cols[*]}"

# Load ensemble_record into an associative map (bash-friendly temporary directory of include lists)
TMPDIR="$OUTDIR/tmp_include_lists"
rm -rf "$TMPDIR"
mkdir -p "$TMPDIR"

# create for each iter a training include file (list of pdb ids used for training)
# We'll iterate lines skipping header
tail -n +2 "$ENSEMBLE_RECORD" | while IFS=',' read -r -a rowcols; do
  rawid="${rowcols[0]}"
  pid=$(norm_id "$rawid")
  # for each gn column index j, append pid to that iter's TRAIN list if flag==0
  for idx in "${!header_cols[@]}"; do
    colname="${header_cols[$idx]}"
    if [[ "$colname" =~ ^gn[0-9]+$ ]]; then
      # rowcols is 0-based; header_cols too. compute same index
      val="${rowcols[$idx]}"
      # normalize val (strip spaces)
      val=$(echo "$val" | tr -d '[:space:]')
      # if val == 0 => training; if val == 1 => test
      if [ "$val" = "0" ] || [ "$val" = "0.0" ]; then
        echo "$pid" >> "$TMPDIR/train_${colname}.txt"
      fi
      if [ "$val" = "1" ] || [ "$val" = "1.0" ]; then
        echo "$pid" >> "$TMPDIR/test_${colname}.txt"
      fi
    fi
  done
done

# ensure files exist even if empty
for gn in "${gn_cols[@]}"; do
  touch "$TMPDIR/train_${gn}.txt"
  touch "$TMPDIR/test_${gn}.txt"
done

# ===== main loop over ensemble rounds =====
for gn in "${gn_cols[@]}"; do
  echo "=== ENSEMBLE ROUND: $gn ==="

  train_file="$TMPDIR/train_${gn}.txt"
  test_file="$TMPDIR/test_${gn}.txt"

  # derive potential from training set (train_file contains one pdb id per line, without .pdb)
  potfile="$OUTDIR/potentials/TCRen_${gn}.csv"
  echo "[${gn}] deriving potential -> $potfile (training count: $(wc -l < "$train_file"))"

  Rscript "$DERIVE_SCRIPT" --contacts "$CONTACTS" \
      --include_list "$train_file" --exclude_list "" \
      --pseudocount $PSEUDOCOUNT --beta $BETA --out "$potfile"

  if [ $? -ne 0 ]; then
    echo "Error: derive_TCRen failed for $gn"
    exit 1
  fi

  # iterate over test set of this round
  while read -r raw_testid || [ -n "$raw_testid" ]; do
    testid=$(norm_id "$raw_testid")
    echo "[${gn}] ranking test pdb: $testid"

    pdb_path_candidate="$STRUCTURES_DIR/${testid}.pdb"
    if [ -f "$pdb_path_candidate" ]; then
      STRUCT_ARG="$pdb_path_candidate"
    else
      STRUCT_ARG="$STRUCTURES_DIR"
    fi

    result_outdir="$OUTDIR/predictions/${testid}/${gn}"
    mkdir -p "$result_outdir"

    Rscript "$RANK_SCRIPT" -s "$STRUCT_ARG" --imgt_map "$IMGT_MAP" --pdb2tcr "$PDB2TCR" -p "$potfile" -o "$result_outdir" -m $MEMORY
    if [ $? -ne 0 ]; then
      echo "Error: ranking failed for $testid at ${gn}"
      exit 1
    fi
  done < "$test_file"

done

echo "ALL ensemble rounds finished. Results under: $OUTDIR"
