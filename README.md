# SPACE-Tag-HD Snakemake pipeline

FASTQ → spatial-chromatin **fragment files** for SPACE-Tag-HD (spatial CUT&Tag on 10x Visium HD),
at 2 µm, at a chosen bin size (40 µm by default) and, with a nucleus mask, per cell. A thin
Snakemake wrapper around **Space Ranger** plus read trimming, per-spot deduplication,
fragment-file generation, library complexity, and a fragments-per-spot QC map.

An optional rule segments nuclei on the H&E image with Cellpose-SAM. **That rule is specific to
mouse brain** (see [Nucleus segmentation](#nucleus-segmentation-mouse-brain-only)).

Works for both **Illumina** and **Ultima V120** data (both delivered as R1 = spatial barcode,
R2 = genomic read). Optional in-pipeline trimming picks the correct adapter set per platform.

> The defaults point at the **NYGC cluster** (micromamba environments under
> `/gpfs/commons/home/cyan/...`, Space Ranger via `module load`, mm10 reference). Elsewhere, tools
> are taken from `PATH` unless set in the config (see [Site tools](#site-tools)), and the two
> `run_*.sh` SLURM wrappers need their environment lines edited.

## Repository layout

```
Snakefile                 the workflow
config_template.yaml      copy per sample and fill in
run_pipeline.sh           SLURM wrapper for the main pipeline (CPU node)
run_segmentation.sh       SLURM wrapper for the segmentation rule (GPU node)
scripts/
  segment_nuclei_mouse_brain.py   Cellpose-SAM nucleus mask + matching Space Ranger image
  qc_fragspot.py                  fragments-per-spot statistics and map
envs/
  pipeline.yaml           conda environment for the pipeline rules
  cellpose.yaml           conda environment for segmentation
```

---

## What it produces

Per sample, under `<fastq_folder>/<spaceranger_id>_<binstr>/` (e.g. `.../2604il_27ac_040um/`):

| Output | Description |
|---|---|
| `<spaceranger_id>_nuclei_segmentation/nuclei_mask.npy`, `spaceranger-ready.jpg`, `qc_montage.jpg`, `run_metadata.json` | nucleus mask, the image it was made on, QC montage and parameters *(only if `segment: true`; written beside the run directory)* |
| `outs/possorted_genome_bam.bam` | Space Ranger alignment (STAR) + `barcode_mappings.parquet` |
| `possorted_genome_bam_deduplicated.bam` + `markdup_stats.txt` | per-spot dedup (`samtools markdup --barcode-tag CB`) |
| `possorted_genome_bam_deduplicated_fragments2.bed.gz` (+ `.tbi`) | **2 µm** fragment file |
| `possorted_genome_bam_deduplicated_fragments_040um.bed.gz` (+ `.tbi`) | **40 µm binned** fragment file *(main downstream input)* |
| `possorted_genome_bam_deduplicated_fragments_CELLS.bed.gz` | cell-level fragments *(only if `run_cells: true`)* |
| `50M_complexity_curve.txt` | preseq `lc_extrap` on a 50 M-read subsample |
| `qc_fragspot_stats.txt` + `qc_fragspot_040um.pdf/.png` | fragments-per-spot summary + spatial map |

## Rules (DAG)

```
[trim*] ─────────────────────┐
[segment_nuclei_mouse_brain*] ┴→ spaceranger → deduplicate → fragments_2um → convert_bin → qc_fragspot
                                            ↘ complexity                   ↘ convert_to_cells*
```
`*` optional. `trim` runs only when `trim: true`; `segment_nuclei_mouse_brain` only when
`segment: true`; `convert_to_cells` only when `run_cells: true`.

- **trim** *(optional)* — cutadapt on every raw lane FASTQ (handles lane-split input), writing
  trimmed FASTQs into `fastq_folder` with lane names preserved. **R1 (barcode + UMI) is never
  trimmed**: R2 is trimmed alone in a first pass, then pairs are filtered by length only. Adapter
  set is chosen by `platform` (see below).
- **segment_nuclei_mouse_brain** *(optional, mouse brain only)* — Cellpose-SAM nucleus mask and the
  matching image for Space Ranger. Needs a GPU.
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
- `envs/cellpose.yaml`, only for segmentation: cellpose 4.0.8 with a CUDA build of torch, h5py,
  pillow, matplotlib.

```bash
conda env create -f envs/pipeline.yaml
conda env create -f envs/cellpose.yaml     # only if you use segment: true
```

On the NYGC cluster the same tools come from the micromamba environments `spacetag_hd_analysis`
(snakemake, samtools, preseq), `spatial_multiome` (cutadapt, fastqc), `sctm` (QC plotting) and
`cellpose` (segmentation), and Space Ranger from `module load spaceranger/4.0.1`.

### Site tools

Each tool can be set in the config: `cutadapt`, `fastqc`, `spaceranger_setup` (a command that
puts `spaceranger` on `PATH`), `qc_python`, `cellpose_python`. Without a setting, the NYGC
location is used when it exists, and otherwise the tool is taken from `PATH`.

## Configure

One `config.yaml` per sample (copy `config_template.yaml`):

```yaml
sample: "2604il_27ac"          # FASTQ sample prefix (spaceranger --sample); comma-separated to pool libraries
spaceranger_id: "2604il_27ac"  # run id / output-dir stem
slide: "H1-Y3Z2ZNH"
area:  "A1"
# --- input FASTQs ---
fastq_folder: ".../2604il_27ac/fastqs/trimmed"   # SpaceRanger reads here (trim writes here)
# --- optional in-pipeline trimming ---
trim: true                     # false = FASTQs are already trimmed (skip cutadapt)
platform: "illumina"           # illumina | ultima  (selects the cutadapt adapters)
trim_mode: "r2_only"           # r2_only (default) | legacy_paired (only to reproduce pre-2026-08 libraries)
r2_min_length: 30              # minimum R2 length after trimming (r2_only mode)
# r1_min_length: 43            # default 43 for illumina (R1 is exactly 43 nt), 28 for ultima
raw_fastq_folder: ".../2604il_27ac/fastqs/raw"   # raw lane FASTQs; only needed when trim: true
# --- images / reference ---
cytaimage: ".../..._A1_27ac.tif"
image: ".../...27ac-Spot000002.jpg"
transcriptome: "/gpfs/commons/home/cyan/genome/refdata-gex-mm10-2020-A"
# --- cell segmentation: ONE of the two, or neither ---
segmentation_file: ""          # a nucleus mask you already have; `image` must be the image it was made on
segment: false                 # true = make the mask here (MOUSE BRAIN ONLY, needs a GPU)
segmentation:
  preset: "mouse_brain"
  he_image: ".../...Spot000002.ims"   # .ims pyramid, or a full-resolution .jpg/.png/.tif
  ims_level: 1                 # .ims: pyramid level (1 = half resolution)
  downsample: 2                # other formats: integer downsampling before segmentation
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

## Nucleus segmentation (mouse brain only)

`segment: true` runs `scripts/segment_nuclei_mouse_brain.py`: Cellpose-SAM (`cpsam`, Cellpose 4)
on the RGB H&E image at about 0.34 µm per pixel, with `cellprob_threshold = 0.0`,
`flow_threshold = 0.4`, `tile_norm_blocksize = 256`, `min_size = 25` px, `tile_overlap = 0.25`,
`bsize = 256`, and no diameter rescaling.

**Scope.** These settings were chosen on H&E-stained mouse brain sections and are the recipe
behind the published mouse brain data. They are not a general recipe. On human colorectal
tissue from the same slide, this model missed nuclei that StarDist found, so another tissue needs
its own evaluation. For any other tissue, make a mask with a method validated for it and pass it
with `segmentation_file`. Asking for another `preset` stops the workflow with an error.

**Why the rule also writes the image.** Space Ranger requires the mask coordinates to match the
microscope image it is given. The rule reads one image array and writes both
`spaceranger-ready.jpg` and `nuclei_mask.npy` from it, so they share size, orientation and origin.
With `segment: true` the pipeline passes that image to Space Ranger and ignores `image:`.

**Input.** An Imaris `.ims` pyramid (level `ims_level`, default 1 = half resolution), or a
full-resolution `.jpg`/`.png`/`.tif` that is downsampled by `downsample` (default 2). `min_size`
and the tile sizes are in pixels, so the image must reach the model at about 0.25 to 0.45 µm per
pixel; the script warns outside that range when it knows the pixel size.

**Resources.** One GPU. A 24,064 × 27,648 px image took about 6.5 min of segmentation and peaked
at 81 GB of memory (it failed at 64 GB), so `run_segmentation.sh` requests 150 GB.

**Check the result.** `qc_montage.jpg` shows H&E, boundaries and labels for windows from sparse to
dense tissue. Look at it before running Space Ranger: a missed nucleus is silent downstream,
because its chromatin is assigned to the neighbouring cells.

Each 2 µm barcode is then assigned by Space Ranger to the closest nucleus within
`nucleus_expansion_um` (default 20 µm), so cells are non-overlapping territories with one nucleus
each.

## Run

With `segment: true`, make the mask first on a GPU node. The main pipeline then finds it:

```bash
sbatch --chdir=<sample_dir> /path/to/run_segmentation.sh <ABS/path/to/config.yaml>
```

Then the main pipeline:

```bash
sbatch --chdir=<sample_dir> /path/to/run_pipeline.sh <ABS/path/to/config.yaml>
```

`run_pipeline.sh` activates the `spacetag_hd_analysis` env and runs
`snakemake --cores 16 --rerun-incomplete` in one 16-core / 256 GB / 48 h SLURM allocation.
Dry-run first if you like:

```bash
micromamba run -n spacetag_hd_analysis \
  snakemake --snakefile Snakefile --configfile <config.yaml> --cores 16 -n
```

## What is not in this repository

Downstream analysis: building the per-cell chromatin matrix from the cell-level fragments,
clustering, cell typing and spatial smoothing. This repository ends at fragment files.

## Notes

- The pipeline does **not** branch on single- vs paired-end: Space Ranger always ingests
  R1 = barcode / R2 = genomic. Only R2 is genomic, so fragment/insert size is **not** measurable
  (NucleosomeSignal / FragmentHistogram N/A) regardless of instrument.
- `deduplicate` runs `fixmate -m` unconditionally (needed for PE BAMs; a no-op otherwise).
