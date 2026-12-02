#!/bin/bash
#SBATCH --job-name=04_taxonomy_tree
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=120G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out

# Step 4: SILVA 138 taxonomy, phylogenetic tree, and a bacteria-only table.
# Chloroplast handling follows the reference re-analysis, "both, paper-style first":
#   paper-style  = results/03_dada2/table.qza (unfiltered)
#   filtered     = results/04_taxonomy/table_bacteria.qza (d__Bacteria, no chloroplast/mitochondria)
# Needs the qiime2-2024.10 env from step 3 and the fb_r env from step 2.
#
# Usage, from the project folder:
#   sbatch --account=<account> --partition=<partition> scripts/04_taxonomy_tree.sh
set -euo pipefail

PROJ=${PROJ:-${SLURM_SUBMIT_DIR:-$PWD}}
D3=$PROJ/results/03_dada2
OUT=$PROJ/results/04_taxonomy
CLF=$PROJ/ref/silva-138-99-nb-classifier.qza
THREADS=${SLURM_CPUS_PER_TASK:-16}
export PATH=$PROJ/envs/qiime2-2024.10/bin:$PATH
export TMPDIR=$PROJ/tmp/qiime_${SLURM_JOB_ID:-local}
mkdir -p "$OUT/export" "$TMPDIR" "$PROJ/ref" "$PROJ/results/pdf"

echo "host: $(hostname)  job: ${SLURM_JOB_ID:-none}  start: $(date)"

# --- classifier (QIIME 2 pre-trained, full-length SILVA 138 99%, sklearn 1.4.2) ---
if [[ ! -s $CLF ]]; then
    curl -sfL --retry 5 -o "$CLF" \
        https://data.qiime2.org/classifiers/sklearn-1.4.2/silva/silva-138-99-nb-classifier.qza
fi
md5sum "$CLF"

# --- taxonomy ----------------------------------------------------------------------
# Each job holds its own copy of the classifier in memory, so keep n-jobs small.
if [[ ! -s $OUT/taxonomy.qza ]]; then
    qiime feature-classifier classify-sklearn \
        --i-classifier "$CLF" --i-reads "$D3/rep-seqs.qza" \
        --p-n-jobs 4 --p-reads-per-batch 200 \
        --o-classification "$OUT/taxonomy.qza"
    echo "classify done: $(date)"
fi
qiime metadata tabulate --m-input-file "$OUT/taxonomy.qza" --o-visualization "$OUT/taxonomy.qzv"
qiime taxa barplot --i-table "$D3/table.qza" --i-taxonomy "$OUT/taxonomy.qza" \
    --m-metadata-file "$PROJ/metadata/metadata.tsv" --o-visualization "$OUT/taxa_barplot_unfiltered.qzv"

# --- phylogenetic tree -------------------------------------------------------------
if [[ ! -s $OUT/rooted-tree.qza ]]; then
    qiime phylogeny align-to-tree-mafft-fasttree \
        --i-sequences "$D3/rep-seqs.qza" --p-n-threads "$THREADS" \
        --o-alignment "$OUT/aligned-rep-seqs.qza" --o-masked-alignment "$OUT/masked-aligned-rep-seqs.qza" \
        --o-tree "$OUT/unrooted-tree.qza" --o-rooted-tree "$OUT/rooted-tree.qza"
    echo "tree done: $(date)"
fi

# --- bacteria-only table (chloroplast + mitochondria removed) ------------------------
qiime taxa filter-table --i-table "$D3/table.qza" --i-taxonomy "$OUT/taxonomy.qza" \
    --p-include d__Bacteria --p-exclude mitochondria,chloroplast \
    --o-filtered-table "$OUT/table_bacteria.qza"
qiime feature-table filter-seqs --i-data "$D3/rep-seqs.qza" --i-table "$OUT/table_bacteria.qza" \
    --o-filtered-data "$OUT/rep-seqs_bacteria.qza"
qiime feature-table summarize --i-table "$OUT/table_bacteria.qza" \
    --m-sample-metadata-file "$PROJ/metadata/metadata.tsv" --o-visualization "$OUT/table_bacteria.qzv"
qiime taxa barplot --i-table "$OUT/table_bacteria.qza" --i-taxonomy "$OUT/taxonomy.qza" \
    --m-metadata-file "$PROJ/metadata/metadata.tsv" --o-visualization "$OUT/taxa_barplot_bacteria.qzv"

# --- exports + plots -----------------------------------------------------------------
qiime tools export --input-path "$OUT/taxonomy.qza" --output-path "$OUT/export"
qiime tools export --input-path "$OUT/rooted-tree.qza" --output-path "$OUT/export"
"$PROJ/envs/fb_r/bin/Rscript" "$PROJ/scripts/04_taxonomy_plots.R" "$PROJ"

rm -rf "$TMPDIR"
echo "done: $(date)"
