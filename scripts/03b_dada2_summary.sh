#!/bin/bash
# Step 3b: summarize DADA2 output (run inside 03_dada2_denoise.sh, or alone via sbatch --wrap).
# Writes QIIME 2 visualizations plus plain TSVs and the summary numbers.
set -euo pipefail

PROJ=${PROJ:-${SLURM_SUBMIT_DIR:-$PWD}}
OUT=$PROJ/results/03_dada2
export PATH=$PROJ/envs/qiime2-2024.10/bin:$PATH
export TMPDIR=${TMPDIR:-$PROJ/tmp}
mkdir -p "$TMPDIR" "$OUT/export"

qiime feature-table summarize --i-table "$OUT/table.qza" \
    --m-sample-metadata-file "$PROJ/metadata/metadata.tsv" --o-visualization "$OUT/table.qzv"
qiime feature-table tabulate-seqs --i-data "$OUT/rep-seqs.qza" --o-visualization "$OUT/rep-seqs.qzv"
qiime metadata tabulate --m-input-file "$OUT/denoising-stats.qza" --o-visualization "$OUT/denoising-stats.qzv"

qiime tools export --input-path "$OUT/table.qza" --output-path "$OUT/export"
qiime tools export --input-path "$OUT/rep-seqs.qza" --output-path "$OUT/export"
qiime tools export --input-path "$OUT/denoising-stats.qza" --output-path "$OUT/export"
biom convert -i "$OUT/export/feature-table.biom" -o "$OUT/export/feature-table.tsv" --to-tsv

python - "$PROJ" <<'EOF'
import csv, sys
import biom
proj = sys.argv[1]
out = f"{proj}/results/03_dada2"
meta = {r["sample-id"]: r for r in csv.DictReader(open(f"{proj}/metadata/metadata.tsv"), delimiter="\t")}
t = biom.load_table(f"{out}/export/feature-table.biom")

rows = []
for sid in t.ids("sample"):
    v = t.data(sid, axis="sample", dense=True)
    rows.append((sid, meta[sid]["health_status"], int(v.sum()), int((v > 0).sum())))
with open(f"{out}/asvs_per_sample.tsv", "w") as fh:
    fh.write("sample-id\thealth_status\treads\tasvs\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")

lines = [f"samples in table: {len(rows)}/48",
         f"ASVs: {t.shape[0]:,}",
         f"non-chimeric reads: {int(t.sum()):,}"]
for st in ("Canker", "Healthy"):
    a = [r[3] for r in rows if r[1] == st]
    lines.append(f"{st} ASVs/sample: {min(a)}-{max(a)} (mean {sum(a)/len(a):.0f}, n={len(a)})")
missing = sorted(set(meta) - set(t.ids("sample")))
lines.append(f"samples with no reads after denoising: {missing or 'none'}")

stats = list(csv.DictReader((l for l in open(f"{out}/export/stats.tsv") if not l.startswith("#q2")), delimiter="\t"))
for col in ("input", "primer-removed", "filtered", "denoised", "non-chimeric"):
    if col in stats[0]:
        lines.append(f"stats total {col}: {sum(int(float(s[col])) for s in stats):,}")
open(f"{out}/dada2_summary.txt", "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
EOF
