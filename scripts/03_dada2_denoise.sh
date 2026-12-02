#!/bin/bash
#SBATCH --job-name=03_dada2_denoise
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=150G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out

# Step 3: QIIME 2 import + DADA2 denoise-ccs (PacBio HiFi full-length 16S).
# Settings follow the reference re-analysis (the paper gives no DADA2 parameters):
#   primers 27F/1492R, length 1,000-1,600 bp, maxEE 2, consensus chimera removal.
# Memory: 32 CPUs ran out of memory at 88 GB; 24 CPUs with 150 GB worked (peak 68 GB).
#
# Usage, from the project folder:
#   sbatch --account=<account> --partition=<partition> scripts/03_dada2_denoise.sh
# Optional: --export=ALL,CONDA_MODULE=<module> if conda must be loaded as a module.
set -euo pipefail

PROJ=${PROJ:-${SLURM_SUBMIT_DIR:-$PWD}}
export PROJ
CONDA_MODULE=${CONDA_MODULE:-}
ENV=$PROJ/envs/qiime2-2024.10
OUT=$PROJ/results/03_dada2
THREADS=${SLURM_CPUS_PER_TASK:-32}
export TMPDIR=$PROJ/tmp/qiime_${SLURM_JOB_ID:-local}
mkdir -p "$OUT" "$TMPDIR"

echo "host: $(hostname)  job: ${SLURM_JOB_ID:-none}  start: $(date)"

# --- environment -----------------------------------------------------------------
[[ -n $CONDA_MODULE ]] && module load "$CONDA_MODULE"
if [[ ! -x $ENV/bin/qiime ]]; then
    MAMBA=$(command -v mamba || command -v conda) || { echo "mamba/conda not found; set CONDA_MODULE" >&2; exit 1; }
    curl -sfL --retry 5 -o "$TMPDIR/qiime2.yml" \
        https://data.qiime2.org/distro/amplicon/qiime2-amplicon-2024.10-py310-linux-conda.yml
    "$MAMBA" env create -y -p "$ENV" --file "$TMPDIR/qiime2.yml"
    echo "qiime2 env built: $(date)"
fi
export PATH=$ENV/bin:$PATH
qiime info

# --- import ----------------------------------------------------------------------
if [[ ! -s $OUT/demux.qza ]]; then
    qiime tools import \
        --type 'SampleData[SequencesWithQuality]' \
        --input-path "$PROJ/metadata/manifest.tsv" \
        --input-format SingleEndFastqManifestPhred33V2 \
        --output-path "$OUT/demux.qza"
    echo "import done: $(date)"
fi

# --- denoise ---------------------------------------------------------------------
if [[ ! -s $OUT/table.qza ]]; then
    qiime dada2 denoise-ccs \
        --i-demultiplexed-seqs "$OUT/demux.qza" \
        --p-front AGRGTTYGATYMTGGCTCAG \
        --p-adapter RGYTACCTTGTTACGACTT \
        --p-min-len 1000 --p-max-len 1600 \
        --p-max-ee 2 \
        --p-chimera-method consensus \
        --p-n-threads "$THREADS" \
        --o-table "$OUT/table.qza" \
        --o-representative-sequences "$OUT/rep-seqs.qza" \
        --o-denoising-stats "$OUT/denoising-stats.qza" \
        --verbose
    echo "denoise done: $(date)"
fi

# --- summaries -------------------------------------------------------------------
bash "$PROJ/scripts/03b_dada2_summary.sh"

rm -rf "$TMPDIR"
echo "done: $(date)"
