# SPACE-Tag-HD pipeline

Turns SPACE-Tag-HD sequencing data (spatial CUT&Tag on 10x Visium HD) into **fragment files**:
one at 2 µm, one at a bin size you choose, and optionally one per cell. It is a Snakemake workflow
around **Space Ranger**, with read trimming, deduplication per spatial barcode, fragment-file
generation, a library complexity curve and a fragments-per-bin QC map.

- Works for **Illumina** and **Ultima** data (R1 = spatial barcode, R2 = genomic read).
- Does **not** segment nuclei: Space Ranger's built-in segmentation is used, or a mask you supply
  (see [Nucleus segmentation](#nucleus-segmentation)).
- Ends at fragment files. Clustering, cell typing and other analysis are not included. The nucleus
  segmentation and cell typing of mouse brain sections used in the manuscript are in
  [SPACE-Tag-HD-Brain_typing](https://github.com/chaoyan115/SPACE-Tag-HD-Brain_typing).

---

## Quick start

```bash
# 1. once: get the code and the environment
git clone https://github.com/chaoyan115/SPACETag_HD-pipeline.git
conda env create -f SPACETag_HD-pipeline/envs/pipeline.yaml
conda activate spacetag_hd_pipeline          # Space Ranger 4.0.1 must also be installed

# 2. per sample: a folder with a filled-in config
mkdir -p /path/to/runs/sample1
cp SPACETag_HD-pipeline/config_template.yaml /path/to/runs/sample1/config.yaml
#    edit config.yaml (see "Before you start" and "Configure")

# 3. check (from the sample folder), then submit (from the repository folder)
cd /path/to/runs/sample1
snakemake --snakefile /path/to/SPACETag_HD-pipeline/Snakefile --configfile config.yaml --cores 1 -n
cd /path/to/SPACETag_HD-pipeline
sbatch run_pipeline.sh /path/to/runs/sample1/config.yaml
```

The dry run (`-n`) lists every step and file without running anything. Fix any error it reports
before submitting.

**First time on a new system:** run the end-to-end test on the small test data set first
(`test/README.md`).

---

## Before you start: what you need

| Item | Notes |
|---|---|
| FASTQs (R1 + R2) | Illumina-style names, see [FASTQ requirements](#fastq-requirements) |
| CytAssist image (`.tif`) | written by the CytAssist instrument for this capture area |
| H&E microscope image | full resolution, of the same section |
| Slide serial and capture area | e.g. `H1-XXXXXXX`, `A1`. Take them from the CytAssist image file name and its `run-info.csv` |
| 10x reference package | e.g. `refdata-gex-mm10-2020-A` (mouse), `refdata-gex-GRCh38-2020-A` (human). Use the full genome, not a masked one |
| Space Ranger **4.0.1** | from 10x Genomics (not on conda). 3.x refuses Visium HD without a probe set |
| Software in `envs/pipeline.yaml` | snakemake, cutadapt 5.2, fastqc, samtools ≥1.17, htslib, preseq 2.0.1, python with pandas, pyarrow, matplotlib |
| Disk space | about **300 GB free** next to the results during deduplication (temporary files), plus the outputs |
| Optional: nucleus mask | see [Nucleus segmentation](#nucleus-segmentation) |

### FASTQ requirements

- Names: `<sample>_S<n>_L00<lane>_R1_001.fastq.gz` and `..._R2_001.fastq.gz`. The lane part may be
  absent (`<sample>_S1_R1_001.fastq.gz`). Several lanes per library are fine. Index reads (I1/I2)
  are not needed.
- `<sample>` is what you put in `sample:`. Avoid underscores inside it.
- **R1 must be complete: exactly 43 nt on Illumina** (spatial barcode + UMI). For example, demultiplex
  with `OverrideCycles Y43;I8;Y<n>`. A shortened R1 is rejected by Space Ranger as an invalid
  barcode, and nothing else warns you.
- Keep the FASTQ folder flat (no FASTQs in subfolders), and keep old or renamed copies out of it.

---

## Configure

Copy `config_template.yaml`, the full reference: every setting is commented and tagged
`[FROM DATA]` (must match your data), `[PATH]`, `[CHOOSE]` or `[DEFAULT]` (change only with a
reason). A minimal config:

```yaml
sample: "LIB1"                    # FASTQ name prefix; comma-separated to pool libraries
spaceranger_id: "sample1"         # any name; must differ between samples
slide: "H1-XXXXXXX"
area: "A1"
output_dir: "/path/to/runs/sample1"
fastq_folder: "/path/to/fastqs"   # raw FASTQs if trim: true, already trimmed if trim: false
trim: true
platform: "illumina"              # illumina | ultima
cytaimage: "/path/to/cytassist.tif"
image: "/path/to/he_image.jpg"
transcriptome: "/path/to/refdata-gex-mm10-2020-A"
bin_size: 40
```

### Where files go

| `output_dir` | trimmed FASTQs (`trim: true`) | results |
|---|---|---|
| set | `<output_dir>/trimmed_fastq/` | `<output_dir>/<spaceranger_id>_<bin_size>um/` |
| empty `""` | `<fastq_folder>/trimmed_fastq/` (must be writable) | `<config folder>/<spaceranger_id>_<bin_size>um/` |

`<bin_size>` is written with 3 digits, e.g. `sample1_040um/`.

### Site tools

Tools are taken from `PATH`. If your cluster keeps them elsewhere, write one **site config**
shared by all samples, for example:

```yaml
# site.yaml
cutadapt: "/opt/envs/trim/bin/cutadapt"
fastqc: "/opt/envs/trim/bin/fastqc"
qc_python: "/opt/envs/plot/bin/python"           # python with pandas, pyarrow, matplotlib
spaceranger_setup: "module load spaceranger/4.0.1" # command that puts spaceranger on PATH
```

and pass it with `SITE_CONFIG=/path/to/site.yaml`. It is read before the sample config, which can
override any value.

---

## Run

```bash
cd SPACETag_HD-pipeline
SITE_CONFIG=/path/to/site.yaml sbatch run_pipeline.sh /path/to/runs/sample1/config.yaml
```

`run_pipeline.sh` runs Snakemake in the config's folder, in one SLURM job (16 cores, 200 GB,
48 h). It needs `snakemake` on `PATH`: activate the environment before `sbatch`, or set
`PIPELINE_ENV=<env name or path>`. Extra Snakemake options go in `SNAKEMAKE_EXTRA`, e.g.
`SNAKEMAKE_EXTRA="--rerun-triggers mtime"`. Without SLURM, run the same `snakemake` command as the
dry run, in the sample folder, without `-n` and with `--cores 16`.

**Time and memory, roughly:** Space Ranger about 7 h for 2.5 billion reads on 28 cores, peaking near
37 GB at any depth; deduplication several hours, requesting 200 GB, with ~300 GB of temporary files.

### Several samples at once

Install the repository once; never copy it per run. Give each sample its own folder with its own
`config.yaml`, and submit one job per config. The jobs run in parallel:

```bash
for c in /path/to/runs/*/config.yaml; do
    SITE_CONFIG=/path/to/site.yaml sbatch run_pipeline.sh "$c"
done
```

- **One config per folder**: Snakemake locks the folder it runs in.
- **A different `spaceranger_id` per config.**
- Samples may share `output_dir` or `fastq_folder`; each has its own results folder and its own
  trimming marker.
- Do not let two configs trim the same library at the same time. Trim it in one; in the other set
  `trim: false` and point `fastq_folder` at the first one's `trimmed_fastq/`. (For example, one run
  with Space Ranger's segmentation and one with your own mask.)

### If something goes wrong

- **Logs:** `snakemake_<jobid>.out/.err` in the folder you submitted from; per-step detail in
  `<config folder>/.snakemake/log/`.
- **Resume:** submit the same config again. Finished steps are skipped and incomplete ones redone.
- **"Directory cannot be locked":** a previous run was killed. If nothing is running on that
  folder, run the dry-run command there with `--unlock` instead of `-n`, then resubmit.
- **After updating this pipeline**, Snakemake may want to redo finished runs because the code
  changed. To rerun only what is missing, submit with `SNAKEMAKE_EXTRA="--rerun-triggers mtime"`.

---

## Outputs

In `<results>/` (see [Where files go](#where-files-go)):

| File | What it is |
|---|---|
| `outs/` | the standard Space Ranger output (BAM, `barcode_mappings.parquet`, binned outputs, web summary) |
| `possorted_genome_bam_deduplicated.bam` | BAM after removing duplicates within each 2 µm barcode |
| `markdup_stats.txt` | duplicate statistics from `samtools markdup` |
| `possorted_genome_bam_deduplicated_fragments2.bed.gz` (+ `.tbi`) | **2 µm** fragment file |
| `possorted_genome_bam_deduplicated_fragments_<bin_size>um.bed.gz` (+ `.tbi`) | fragments re-labelled to `bin_size` bins |
| `possorted_genome_bam_deduplicated_fragments_CELLS.bed.gz` (+ `.tbi`) | fragments re-labelled to cells (only with `run_cells: true`) |
| `qc_fragspot_stats.txt`, `qc_fragspot_<bin_size>um.pdf/.png` | fragments per in-tissue bin: summary and spatial map |
| `50M_complexity_curve.txt` | preseq complexity curve (see below) |

**Fragment files** have five tab-separated columns: chromosome, start, end, barcode (2 µm barcode,
bin or cell), count (always 1). Only reads with MAPQ ≥ 30 and a spatial barcode are kept; no
blacklist is applied. `start` is the read's leftmost position as reported in the BAM (1-based) and
`end` is start + read length. R2 is the only genomic read, so true fragment length is not known.

**Read the numbers with care:**
- The fragment totals differ between the deduplicated BAM, the 2 µm file (MAPQ ≥ 30) and the binned
  or in-tissue counts. Say which one you report.
- `50M_complexity_curve.txt` runs preseq on the raw BAM, which ignores spatial barcodes. Reads from
  different spots at the same position count as duplicates there, so it **underestimates**
  complexity.

---

## Nucleus segmentation

This pipeline does not segment nuclei, because a good recipe depends strongly on the tissue.

- **Default:** Space Ranger runs its built-in nucleus segmentation on the H&E `image`.
- **Your own mask:** make it with a method checked on your tissue and set
  `segmentation_file: <mask>` and `image: <the exact image the mask was made on>`. For mouse brain,
  `segmentation/` in [SPACE-Tag-HD-Brain_typing](https://github.com/chaoyan115/SPACE-Tag-HD-Brain_typing)
  writes both files.

Either way, Space Ranger assigns each 2 µm barcode to the closest nucleus within
`nucleus_expansion_um` (default 20 µm; with the built-in segmentation Space Ranger uses its own
default), so cells are non-overlapping territories with one nucleus each. Space Ranger's
`segmented_outputs` matrix is gene-expression style; for per-cell chromatin use the `CELLS`
fragment file (`run_cells: true`).

---

## Details

### Steps

```
[trim] → spaceranger → deduplicate → fragments_2um → convert_bin → qc_fragspot
                    ↘ complexity                   ↘ convert_to_cells
```
`trim` runs only with `trim: true`; `convert_to_cells` only with `run_cells: true`.

- **trim**: cutadapt on each raw lane FASTQ of the sample, written to `trimmed_fastq/` with the
  same names (recipe below).
- **spaceranger**: `spaceranger count` with `--custom-bin-size <bin_size>` and `--create-bam`;
  with a mask, also `--custom-segmentation-file` and `--nucleus-expansion-distance-micron`.
- **complexity**: BAM subsampled to 50 M reads (all reads if fewer), then `preseq lc_extrap`.
- **deduplicate**: name-sort → `samtools fixmate -m` → coordinate-sort →
  `samtools markdup -r --barcode-tag CB`. Reads at the same position with different spatial
  barcodes are both kept. The first three steps are kept on purpose: running `markdup` directly on
  the coordinate-sorted BAM gives the same duplicate count but a slightly different set of
  surviving reads.
- **fragments_2um**: `samtools view -q 30 -d CB` → fragment file.
- **convert_bin / convert_to_cells**: re-label 2 µm barcodes to `bin_size` bins or to cells using
  `barcode_mappings.parquet` (reads outside any cell are dropped from the CELLS file).
- **qc_fragspot**: fragments per in-tissue bin, summary and map (`scripts/qc_fragspot.py`).

### Trimming recipe

R1 is the spatial barcode + UMI and is **never trimmed**. A single paired cutadapt call cannot
guarantee that: `-q` applies to both reads and `--nextseq-trim` to each read, and in one test that
recipe left 8.15% of R1 shorter than 43 nt. So trimming runs in two passes:

1. R2 alone: adapters + `-q 0,15` (+ `--nextseq-trim=20` on Illumina), keeping every read (`-m 0`)
   so R1 and R2 stay in step.
2. Raw R1 + trimmed R2: length filter only, `-m <r1_min_length>:<r2_min_length>` (default
   `43:30`). Reads shorter than about 25 nt map poorly; there is no upper limit because the longest
   reads map best.

| `platform` | R2 adapters | `--nextseq-trim` | R1 minimum |
|---|---|---|---|
| `illumina` | `CTGTCTCTTATACACATCT`, `AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT`, poly-A | yes (2-colour dark-G correction) | 43 |
| `ultima` | `AGATGTGTATAAGAGACAG`, `ACACTCTTTCCCTACACGACGCTCTTCCGATCT`, poly-T | no (flow-based, no dark-G) | 28 |

In-pipeline trimming of Ultima data has not been validated on real data yet: check your R1 length
and set `r1_min_length` to match. `trim_mode: legacy_paired` reproduces the old one-pass recipe for
libraries processed with it; do not use it for new data.

### Configs written before `output_dir` existed

A config with no `output_dir` line keeps the old layout: trimmed FASTQs and results both under
`fastq_folder`, raw FASTQs in `raw_fastq_folder`. This keeps finished runs where they are. New
configs should use `output_dir`.

---

## Contact

Chao Yan, New York Genome Center (chaoyan115@gmail.com). Questions and problems: open a GitHub
issue or email.

## Citation

Manuscript in preparation. Until then, please cite this repository.

## License

MIT, see [LICENSE](LICENSE).
