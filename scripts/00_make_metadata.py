#!/usr/bin/env python3
"""Step 1a: build sample metadata and a QIIME 2 manifest from the SRA RunInfo table.

SampleName in SRA looks like "Aztec Fuji_1_Canker_HiFi.fastq".
Output sample IDs drop spaces/apostrophes, e.g. "AztecFuji_1_Canker".

Usage: 00_make_metadata.py <project_dir>
"""
import csv
import os
import re
import sys

proj = sys.argv[1]
runinfo = os.path.join(proj, "metadata", "runinfo.csv")
fastq_dir = os.path.join(proj, "raw_data", "fastq")

# SRA submission typo
CULTIVAR_FIX = {"Unknown cultiovar": "Unknown cultivar"}

rows = []
with open(runinfo, newline="") as fh:
    for r in csv.DictReader(fh):
        if not r["Run"].startswith("SRR"):
            continue
        m = re.match(r"^(.+)_(\d+)_(Canker|Healthy)_HiFi\.fastq$", r["SampleName"])
        if not m:
            sys.exit(f"Unexpected SampleName: {r['SampleName']!r}")
        cultivar, rep, status = m.groups()
        cultivar = CULTIVAR_FIX.get(cultivar, cultivar)
        cv_id = re.sub(r"[^A-Za-z0-9]", "", cultivar)
        rows.append({
            "sample-id": f"{cv_id}_{rep}_{status}",
            "run": r["Run"],
            "biosample": r["BioSample"],
            "cultivar": cultivar,
            "health_status": status,
            "replicate": rep,
            "sra_reads": r["spots"],
            "sra_sample_name": r["SampleName"],
        })

rows.sort(key=lambda r: (r["cultivar"], r["health_status"], int(r["replicate"])))
ids = [r["sample-id"] for r in rows]
if len(set(ids)) != len(ids):
    sys.exit("Duplicate sample IDs")

with open(os.path.join(proj, "metadata", "metadata.tsv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)

# QIIME 2 single-end manifest (PacBio HiFi)
with open(os.path.join(proj, "metadata", "manifest.tsv"), "w") as fh:
    fh.write("sample-id\tabsolute-filepath\n")
    for r in rows:
        fh.write(f"{r['sample-id']}\t{os.path.join(fastq_dir, r['run'] + '.fastq.gz')}\n")

n_c = sum(r["health_status"] == "Canker" for r in rows)
print(f"samples: {len(rows)} (canker {n_c}, healthy {len(rows) - n_c})")
print(f"cultivars: {len({r['cultivar'] for r in rows})} -> {sorted({r['cultivar'] for r in rows})}")
print(f"SRA total reads: {sum(int(r['sra_reads']) for r in rows):,}")
