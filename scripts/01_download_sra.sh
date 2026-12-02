#!/bin/bash
#SBATCH --job-name=01_download_sra
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/%x_%j.out

# Step 1: create the sra env, fetch RunInfo for PRJNA1348523, download all
# runs, convert to gzipped FASTQ, and check read counts against SRA.
#
# Usage, from the project folder (needs scripts/ and an empty logs/ folder):
#   sbatch --account=<account> --partition=<partition> scripts/01_download_sra.sh
# Optional: --export=ALL,CONDA_MODULE=<module> if conda must be loaded as a module.
set -euo pipefail

PROJ=${PROJ:-${SLURM_SUBMIT_DIR:-$PWD}}
CONDA_MODULE=${CONDA_MODULE:-}
ENV=$PROJ/envs/sra
OUT=$PROJ/results/01_download
FQ=$PROJ/raw_data/fastq
SRA=$PROJ/raw_data/sra
TMP=${TMPDIR:-$PROJ/tmp}
THREADS=${SLURM_CPUS_PER_TASK:-8}
mkdir -p "$OUT" "$FQ" "$SRA" "$TMP" "$PROJ/metadata"

echo "host: $(hostname)  job: ${SLURM_JOB_ID:-none}  start: $(date)"

# --- environment -----------------------------------------------------------
[[ -n $CONDA_MODULE ]] && module load "$CONDA_MODULE"
MAMBA=$(command -v mamba || command -v conda) || { echo "mamba/conda not found; set CONDA_MODULE" >&2; exit 1; }
if [[ ! -x $ENV/bin/fasterq-dump ]]; then
    "$MAMBA" create -y -p "$ENV" -c conda-forge -c bioconda \
        "sra-tools>=3.1" seqkit pigz python=3.12
fi
export PATH=$ENV/bin:$PATH
fasterq-dump --version | head -2
seqkit version

# --- metadata ----------------------------------------------------------------
curl -sfL --retry 5 -o "$PROJ/metadata/runinfo.csv" \
    "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=PRJNA1348523"
python "$PROJ/scripts/00_make_metadata.py" "$PROJ"

# --- download + convert ------------------------------------------------------
cut -f2 "$PROJ/metadata/metadata.tsv" | tail -n +2 > "$OUT/runs.txt"
while read -r RUN; do
    if [[ -s $FQ/$RUN.fastq.gz ]]; then
        echo "$RUN already done"; continue
    fi
    prefetch --max-size 5G -O "$SRA" "$RUN"
    vdb-validate "$SRA/$RUN" 2>&1 | tail -1
    fasterq-dump --threads "$THREADS" --temp "$TMP" -O "$FQ" "$SRA/$RUN"
    pigz -p "$THREADS" "$FQ/$RUN.fastq"
done < "$OUT/runs.txt"

# --- checks ------------------------------------------------------------------
( cd "$FQ" && md5sum SRR*.fastq.gz > ../md5sums.txt )
seqkit stats -j "$THREADS" -T -a "$FQ"/SRR*.fastq.gz > "$OUT/seqkit_stats.tsv"

python - "$PROJ" <<'EOF'
import csv, os, sys
proj = sys.argv[1]
meta = {r["run"]: int(r["sra_reads"]) for r in
        csv.DictReader(open(f"{proj}/metadata/metadata.tsv"), delimiter="\t")}
got = {os.path.basename(r["file"]).split(".")[0]: int(r["num_seqs"]) for r in
       csv.DictReader(open(f"{proj}/results/01_download/seqkit_stats.tsv"), delimiter="\t")}
bad = [k for k in meta if got.get(k) != meta[k]]
size = sum(os.path.getsize(f"{proj}/raw_data/fastq/{k}.fastq.gz") for k in got)
print(f"runs downloaded: {len(got)}/{len(meta)}")
print(f"reads: {sum(got.values()):,} (SRA: {sum(meta.values()):,})")
print(f"FASTQ size: {size/1e9:.2f} GB")
print("read-count mismatches:", bad or "none")
sys.exit(1 if bad or len(got) != len(meta) else 0)
EOF

# .sra files are no longer needed once counts match
rm -rf "$SRA"
echo "done: $(date)"
