# SPACE-Tag-HD Snakemake pipeline

FASTQ → spatial-chromatin **fragment files** for SPACE-Tag-HD (spatial CUT&Tag on 10x Visium HD),
at 2 µm, at a chosen bin size (40 µm by default) and, with a nucleus mask, per cell. A thin
Snakemake wrapper around **Space Ranger** plus read trimming, per-spot deduplication,
fragment-file generation, library complexity, and a fragments-per-spot QC map.

Nucleus segmentation is not part of this pipeline (see [Nucleus segmentation](#nucleus-segmentation)):
Space Ranger's built-in method is used, or a mask you supply.

Works for both **Illumina** and **Ultima V120** data (both delivered as R1 = spatial barcode,
R2 = genomic read). Optional in-pipeline trimming picks the correct adapter set per platform.

> Tools are taken from `PATH` unless set in a site config (see [Site tools](#site-tools)); nothing
> in this repository points at a particular cluster.

## Repository layout

```
Snakefile                 the workflow
config_template.yaml      copy per sample and fill in
run_pipeline.sh           SLURM wrapper for the main pipeline (CPU node)
scripts/
  qc_fragspot.py                  fragments-per-spot statistics and map
envs/
  pipeline.yaml           conda environment for the pipeline rules
```

---

## What it produces

Per sample, under `<results root>/<spaceranger_id>_<binstr>/` (e.g. `.../sample1_040um/`).
The results root and the trimmed-FASTQ folder are set by `output_dir`:

| `output_dir` | trimmed FASTQs (`trim: true`) | results root |
|---|---|---|
| set | `<output_dir>/trimmed_fastq/` | `<output_dir>/` |
| empty (`""`) | `<fastq_folder>/trimmed_fastq/` | the folder the pipeline runs in (`run_pipeline.sh` uses the config's folder) |
| key absent (configs written before this option) | `fastq_folder` (raw FASTQs in `raw_fastq_folder`) | `fastq_folder` (old layout, kept so finished runs are found in place) |

`fastq_folder` is the input: raw FASTQs with `trim: true`, already-trimmed FASTQs with `trim: false`.


| Output | Description |
|---|---|
| `outs/possorted_genome_bam.bam` | Space Ranger alignment (STAR) + `barcode_mappings.parquet` |
| `possorted_genome_bam_deduplicated.bam` + `markdup_stats.txt` | per-spot dedup (`samtools markdup --barcode-tag CB`) |
| `possorted_genome_bam_deduplicated_fragments2.bed.gz` (+ `.tbi`) | **2 µm** fragment file |
| `possorted_genome_bam_deduplicated_fragments_040um.bed.gz` (+ `.tbi`) | **40 µm binned** fragment file *(main downstream input)* |
| `possorted_genome_bam_deduplicated_fragments_CELLS.bed.gz` | cell-level fragments *(only if `run_cells: true`)* |
| `50M_complexity_curve.txt` | preseq `lc_extrap` on a 50 M-read subsample |
| `qc_fragspot_stats.txt` + `qc_fragspot_040um.pdf/.png` | fragments-per-spot summary + spatial map |

## Rules (DAG)

```
[trim*] → spaceranger → deduplicate → fragments_2um → convert_bin → qc_fragspot
                     ↘ complexity                   ↘ convert_to_cells*
```
`*` optional. `trim` runs only when `trim: true`; `convert_to_cells` only when `run_cells: true`.

- **trim** *(optional)* — cutadapt on every raw lane FASTQ (handles lane-split input), writing
  trimmed FASTQs into `fastq_folder` with lane names preserved. **R1 (barcode + UMI) is never
  trimmed**: R2 is trimmed alone in a first pass, then pairs are filtered by length only. Adapter
  set is chosen by `platform` (see below).
- **spaceranger** — `spaceranger count` (Visium HD, `--custom-bin-size`, `--create-bam`; with a
  mask, `--custom-segmentation-file` and `--nucleus-expansion-distance-micron`).
- **complexity** — subsample BAM to 50 M reads (all reads are used when there are fewer than
  50 M) → `preseq lc_extrap`.
- **deduplicate** — name-sort → `fixmate -m` → coord-sort → `markdup -r --barcode-tag CB`
  (same coordinate + different spot barcode is kept; = per-spot dedup).
- **fragments_2um** — `samtools view -q 30 -d CB | awk` → BED (chrom, start, start+readlen, CB, 1).
- **convert_bin** — remap 2 µm barcodes → square bins of `bin_size` via `barcode_mappings.parquet`.
- **convert_to_cells** *(optional)* — remap 2 µm barcodes → cells, keeping barcodes inside a cell.
- **qc_fragspot** — fragments per in-tissue 40 µm spot: stats + spatial map (`qc_fragspot.py`).

## Requirements

- **Space Ranger 4.0.1** (10x Genomics; not installable with conda) and a 10x reference package
  (mm10 `refdata-gex-mm10-2020-A` was used).
- `envs/pipeline.yaml`: snakemake, cutadapt 5.2, fastqc, samtools 1.20 (≥1.17 is required for
  `markdup --barcode-tag`), bgzip/tabix, preseq 2.0.1, python ≥3.10 with pandas, pyarrow,
  matplotlib, and bc.

```bash
conda env create -f envs/pipeline.yaml
```

### Site tools

Each tool can be set in the config: `cutadapt`, `fastqc`, `spaceranger_setup` (a command that
puts `spaceranger` on `PATH`, e.g. `module load spaceranger/4.0.1`), `qc_python`. Without a
setting, the tool is taken from `PATH`. Put these in one site config shared by all samples and pass
it with `SITE_CONFIG=<yaml>` (it is read before the sample config, which can override it).

## Configure

One `config.yaml` per sample (copy `config_template.yaml`):

```yaml
sample: "LIB1"                 # FASTQ sample prefix (spaceranger --sample); comma-separated to pool libraries
spaceranger_id: "sample1"      # run id / output-dir stem
slide: "H1-XXXXXXX"
area:  "A1"
# --- input FASTQs ---
output_dir: ".../sample1"      # trimmed_fastq/ and sample1_040um/ are made here; "" = see "What it produces"
fastq_folder: ".../fastqs/raw"  # your FASTQs: raw if trim: true, trimmed if trim: false
# --- optional in-pipeline trimming ---
trim: true                     # false = FASTQs are already trimmed (skip cutadapt)
platform: "illumina"           # illumina | ultima  (selects the cutadapt adapters)
trim_mode: "r2_only"           # r2_only (default) | legacy_paired (only to reproduce pre-2026-08 libraries)
r2_min_length: 30              # minimum R2 length after trimming (r2_only mode)
# r1_min_length: 43            # default 43 for illumina (R1 is exactly 43 nt), 28 for ultima
# --- images / reference ---
cytaimage: ".../<CytAssist image>.tif"
image: ".../<H&E image>.jpg"
transcriptome: ".../refdata-gex-mm10-2020-A"
# --- cell segmentation: Space Ranger's built-in unless a mask is given ---
segmentation_file: ""          # a mask made elsewhere; `image` must be the image it was made on
nucleus_expansion_um: 20       # barcode-to-nucleus assignment distance
run_cells: false               # true also emits cell-level fragments
bin_size: 40
```

**Trimming / platform.** Set `trim: true` to trim inside the pipeline; `platform` picks the R2 3′
adapter set:
- `illumina` → `CTGTCTCTTATACACATCT`, `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT`, poly-A
- `ultima`   → `AGATGTGTATAAGAGACAG`, `ACACTCTTTCCCTACACGACGCTCTTCCGATCT`, poly-T

**Default recipe, `trim_mode: r2_only`.** Two cutadapt passes, so that no trimming option ever
sees R1:

1. R2 alone: `-m 0 -q 0,15 -a <adapters>`, plus `--nextseq-trim=20` on Illumina only.
2. raw R1 + trimmed R2: `-m <r1_min_length>:<r2_min_length>` (default `43:30`), length filter only.

Why two passes: in a paired cutadapt call, `-q` is applied to both reads and `--nextseq-trim` acts
on each read, so a one-pass recipe 3′-trims R1. Visium HD R1 carries the UMI and the spatial
barcode, and a shortened R1 is rejected by Space Ranger as an invalid barcode (8.15% of R1 came
out under 43 nt on a NovaSeq X library with the one-pass recipe). `--nextseq-trim` corrects the
dark-G artefact of 2-channel Illumina chemistry and is not applied to Ultima reads.

**`trim_mode: legacy_paired`** is the original one-pass recipe
(`--minimum-length 28:50 --nextseq-trim=20 -q 0,15`, paired). It is kept only to reproduce
libraries processed before 2026-08 and should not be used for new data.

The Ultima branch of `r2_only` has not been validated on real data; its R1 minimum defaults to 28.
If your FASTQs are already trimmed, set `trim: false` (default) and point `fastq_folder` at them.
Lane-split FASTQs (e.g. `<sample>_S1_L001..L016_R{1,2}_001.fastq.gz`) are handled automatically.

## Nucleus segmentation

This pipeline does not segment nuclei, because a good recipe depends strongly on the tissue.
- **Default:** Space Ranger runs its built-in nucleus segmentation on the H&E `image`
  (`spaceranger count --nucleus-segmentation`, default true).
- **Your own mask:** make it with a method checked on your tissue, for example with the companion
  repository **SPACETag_HD-mouse-brain-segmentation** for mouse brain, and set `segmentation_file: <mask>` and
  `image: <the exact image the mask was made on>`. Space Ranger then uses the mask instead of its
  built-in method, and assigns each 2 µm barcode to the closest nucleus within
  `nucleus_expansion_um` (default 20 µm), so cells are non-overlapping territories with one nucleus
  each.

## Run

```bash
# from the repository folder, with the pipeline env active (or PIPELINE_ENV=<env> set)
SITE_CONFIG=/path/to/site.yaml sbatch run_pipeline.sh <ABS/path/to/config.yaml>
```

`run_pipeline.sh` runs `snakemake --cores 16 --rerun-incomplete` in the config's folder in one
16-core / 200 GB / 48 h SLURM allocation (200 GB is the deduplication step's request). Dry-run
first if you like:

```bash
snakemake --snakefile Snakefile --configfile [site.yaml] <config.yaml> --cores 16 -n
```

## Several samples

The repository is installed once and never copied per run. Each sample needs only its own
`config.yaml`, in its own folder, and is submitted as its own SLURM job, so samples run in
parallel on separate nodes:

```bash
for c in /path/to/run/*/config.yaml; do
    sbatch run_pipeline.sh "$c"
done
```

- **One config per folder.** Snakemake runs in the config's folder and locks it, so two configs in
  one folder cannot run at the same time.
- Samples may share `output_dir` or `fastq_folder`: each gets its own results folder
  (`<spaceranger_id>_<bin>um/`) and its own trimming marker, and the trimmed FASTQs keep their
  sample names.
- Give every config a different `spaceranger_id`. Do not let two configs trim the same library at
  once: trim it in one, and give the other `trim: false` with `fastq_folder` pointing at the first
  one's `trimmed_fastq/`.

## What is not in this repository

Downstream analysis: building the per-cell chromatin matrix from the cell-level fragments,
clustering, cell typing and spatial smoothing. This repository ends at fragment files.

## Notes

- The pipeline does **not** branch on single- vs paired-end: Space Ranger always ingests
  R1 = barcode / R2 = genomic. Only R2 is genomic, so fragment/insert size is **not** measurable
  (NucleosomeSignal / FragmentHistogram N/A) regardless of instrument.
- `deduplicate` runs `fixmate -m` unconditionally (needed for PE BAMs; a no-op otherwise).
