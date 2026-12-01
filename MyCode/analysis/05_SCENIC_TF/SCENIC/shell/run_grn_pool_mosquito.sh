#!/bin/bash
# GRNBoost2 for the mosquito pySCENIC run through the fork pool.
# Run after:  Rscript code/R/runners/run_scenic_mosquito.R --prep-only
# Then:       Rscript code/R/runners/run_scenic_mosquito.R
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$HERE/../.." && pwd)"
cd "$ROOT"

PY=/home/wjiang/miniconda3/envs/pyscenic_env/bin/python
OUT=${1:-output_mosquito}
mkdir -p logs

if [ ! -s "$OUT/expression_mtx.loom" ]; then
  echo "Missing $OUT/expression_mtx.loom - run: Rscript code/R/runners/run_scenic_mosquito.R --prep-only" >&2
  exit 1
fi

echo "[$(date)] converting loom -> h5"
OMP_NUM_THREADS=4 $PY "$HERE/../python/loom_to_h5.py" \
  --loom   $OUT/expression_mtx.loom \
  --h5     $OUT/grn_input.h5 \
  --genes  $OUT/grn_genes.txt \
  --cells  $OUT/grn_cells.txt

echo "[$(date)] running GRNBoost2 fork pool"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 $PY \
  /data/home/shimw/SIBE/cleanedup_version/06.Regulon/py/run_grnboost2_sync.py \
  --h5        $OUT/grn_input.h5 \
  --genes     $OUT/grn_genes.txt \
  --cells     $OUT/grn_cells.txt \
  --tfs       $OUT/tf_list_canonical.txt \
  --out       $OUT/expression_mtx.adjacencies.tsv \
  --meta-out  $OUT/grn_pool_meta.csv \
  --workers 96 --trees 1000 --seed 717

echo "[$(date)] GRN done"
