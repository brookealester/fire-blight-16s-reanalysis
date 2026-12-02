# Fire blight canker microbiome: 16S re-analysis from raw reads

A reproducible re-analysis of PacBio HiFi full-length 16S rRNA data from apple bark, starting from the raw reads on NCBI SRA and running on a Slurm HPC cluster.

- **Paper:** BakhshiGanje et al. (2026). Fire Blight Canker Microbiome: Insights into the Key Ecological Niche for *Erwinia amylovora*. *Phytobiomes Journal* 10:277–292. https://doi.org/10.1094/PBIOMES-10-25-0086-R
- **Data:** NCBI BioProject [PRJNA1348523](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1348523): 48 samples (32 fire blight cankers, 16 healthy bark), 6 apple cultivars, 3.5M reads
- **Context:** a course project in Genomic Data Science at Virginia Tech (2026). Results are checked against the course instructor's reference re-analysis of the same data and, where possible, against the paper.

## Analysis steps

| Step | What | Methods |
|---|---|---|
| 01 | Download reads and build the sample sheet | All 48 runs downloaded from NCBI SRA; read counts checked against the SRA totals; sample sheet (cultivar, health status) and QIIME 2 manifest built from the SRA RunInfo table |
| 02 | Read quality control | FastQC/MultiQC and seqkit statistics per sample; read length and quality plots; primer orientation check (27F/1492R); in-silico PCR to identify off-target read-length peaks |
| 03 | Denoising (reads to ASVs) | QIIME 2 DADA2 `denoise-ccs` for PacBio HiFi reads: primer removal, length filter, error modeling and chimera removal |
| 04 | Taxonomy and phylogenetic tree | SILVA 138 naive Bayes classification; MAFFT alignment and FastTree tree; host (chloroplast and mitochondria) fraction per sample; a bacteria-only table alongside the unfiltered one |
| 05 | Alpha diversity | Rarefied table; Observed ASVs, Chao1, Shannon, Simpson and Faith's phylogenetic diversity; one-way ANOVA with Tukey groupings, two-way ANOVA (cultivar × health status), and Wilcoxon tests of canker vs healthy bark |
| 06 | Beta diversity | Bray–Curtis PCoA, PERMANOVA (`adonis2`) and a dispersion test (`betadisper`); compared versions of the table (with or without chloroplast, rarefied or not) to find which one matches the paper |
| 07 | Most abundant genera in cankers | Heatmap of the top 20 genera by relative abundance across canker samples, grouped by cultivar (paper Fig. 4A) |
| 08 | Random Forest | Classified canker samples by cultivar from genus abundances; ranked genera by Mean Decrease Gini and reported the out-of-bag error |
| 09 | Differential abundance (LEfSe) | Genus-level LEfSe (Kruskal–Wallis test plus LDA effect size) to find genera that distinguish cankers from healthy bark |
| 10 | *Erwinia amylovora* and community types | BLAST of ASVs against NCBI 16S type strains to identify *E. amylovora* ASVs; Dirichlet-multinomial mixture (DMM) clustering of canker communities, with the number of clusters chosen by Laplace fit |
| 11 | Functional prediction (FAPROTAX) | Species names added from BLAST, then FAPROTAX functional groups compared between cankers and healthy bark (Wilcoxon tests, Benjamini–Hochberg correction) |
| 12 | Co-occurrence networks | SparCC networks (FastSpar) with bootstrap P values; network topology and hub roles (within-module and among-module connectivity) in igraph; *E. amylovora* partner taxa |

**Note:** this repository currently includes the scripts and results for steps 01–04. Steps 05–12 describe the planned analysis; their code, results and figures will be added here as each step is run.

## Results (steps 01–04)

| | This analysis | Reference re-analysis | Paper |
|---|---|---|---|
| Reads downloaded | 3,529,407 (equals SRA total) | 3,529,407 | |
| Median read length | 1,456 bp | 1,456 bp | |
| Reads after denoising (non-chimeric) | 1,839,176 | 1,839,144 | 1,817,968 |
| ASVs | 2,333 | 2,334 | 2,322 |
| Canker ASVs per sample | 19–471 (mean 138) | 19–472 (mean 138) | 16–470 (mean 130) |
| Healthy bark reads that are chloroplast | 99.8% | 99.8% | |
| Healthy samples with no bacterial reads | 8 of 16 | 8 of 16 | |
| Gammaproteobacteria in cankers (bacteria only) | 69% | 69% | 69% |

Main findings:
- **Read QC:** about 18% of reads form a ~1,819 bp peak, outside the expected 16S size. In-silico PCR with the 27F/1492R primers predicts exactly 1,819 bp for apple mitochondrial rRNA, so these reads are most likely host DNA. DADA2's 1,000–1,600 bp length filter removes them.
- **Healthy bark** yields almost no bacterial DNA: 99.8% of its reads are apple chloroplast 16S, and half the healthy samples have zero bacterial reads.
- **Cankers** are dominated by Gammaproteobacteria (the class that includes the fire blight pathogen *Erwinia amylovora*).

## Sample figures

**Read length distribution (step 02).** Most reads fall at the expected full-length 16S size inside the 1,000–1,600 bp window DADA2 keeps. A second peak at ~1,819 bp matches the in-silico PCR prediction for apple mitochondrial rRNA.

![Read length distribution for canker and healthy samples](figures/02_read_length_distribution.png)

**Host vs bacterial reads (step 04).** Share of each sample's reads classified as bacteria, chloroplast or mitochondria. Healthy bark is almost entirely apple chloroplast; cankers vary widely.

![Host vs bacterial reads per sample](figures/04_host_fraction.png)

**Bacterial class composition (step 04).** After removing chloroplast and mitochondria, Gammaproteobacteria (the class that includes *Erwinia amylovora*) dominate most cankers. Only the 8 healthy samples with any bacterial reads are shown.

![Class composition, bacteria only](figures/04_class_barplot_bacteria.png)

All figures are in [figures/](figures/), with PDF versions in `figures/pdf/`.

## Pipeline (steps 01–04)

```
01_download_sra.sh    SRA download, FASTQ conversion, read-count check against SRA
  └─ 00_make_metadata.py      sample sheet + QIIME 2 manifest from SRA RunInfo
02_read_qc.sh         FastQC/MultiQC, per-read length and quality (seqkit)
  ├─ 02a_prepare_samples.py   validates the sample sheet and FASTQ files
  ├─ 02_primer_check.py       read orientation (27F / 1492R)
  ├─ 02_read_qc_plots.R       summary tables, Wilcoxon test, figures
  └─ 02d_insilico_pcr.py      predicted amplicon sizes in reference genomes (run separately)
03_dada2_denoise.sh   QIIME 2 import + DADA2 denoise-ccs
  └─ 03b_dada2_summary.sh     exports, ASV and read summaries
04_taxonomy_tree.sh   SILVA 138 classification, MAFFT/FastTree tree, bacteria-only table
  └─ 04_taxonomy_plots.R      host (chloroplast/mitochondria) fraction, class composition
```

Each `.sh` script is a Slurm batch job that builds its own conda environment on the first run, so the whole analysis can be rerun from scratch. Bash, Python and R pass data to each other only through plain TSV files.

## Running it

From an empty project folder on a Slurm cluster, with this repository's `scripts/` folder copied in:

```bash
mkdir -p logs
S="--account=<your_account> --partition=<partition> --export=ALL,CONDA_MODULE=<conda_module>"
sbatch $S scripts/01_download_sra.sh      # ~10 min
sbatch $S scripts/02_read_qc.sh           # ~20 min first time
sbatch $S scripts/03_dada2_denoise.sh     # ~3.5 h, needs ~70 GB memory
sbatch $S scripts/04_taxonomy_tree.sh     # ~10 min
```

Run the steps in order and wait for each to finish. Drop `CONDA_MODULE` if `conda` already works in your terminal. Outputs go to `results/<step>/`, figures to `results/pdf/` and `results/png/`.

Software used for the results above: sra-tools 3.4.1, seqkit 2.14.0, FastQC 0.13.0, MultiQC 1.35, QIIME 2 2024.10 (DADA2 1.30.0), SILVA 138 99% classifier, R 4.4.3, Python 3.12.

Note: the results were produced on Virginia Tech's ARC cluster. The scripts here are the same analysis with the cluster-specific paths and account settings replaced by variables; this generic version has not yet been rerun end to end.

## Key settings

- Primers: 27F `AGRGTTYGATYMTGGCTCAG`, 1492R `RGYTACCTTGTTACGACTT`
- DADA2 `denoise-ccs`: length 1,000–1,600 bp, maxEE 2, consensus chimera removal (the paper does not report its DADA2 parameters; these follow the reference re-analysis)
- Chloroplast handling: two tables are kept. The unfiltered table matches the paper; the bacteria-only table removes chloroplast and mitochondria.

## More detail

- [docs/02_read_qc.md](docs/02_read_qc.md): step 2 settings, inputs and results
- [docs/02_figures.md](docs/02_figures.md): how to read each QC figure
- [figures/](figures/): all figures (PNG; `figures/pdf/` has the originals)

Raw data and large intermediate files are not included; the scripts download and recreate them.
