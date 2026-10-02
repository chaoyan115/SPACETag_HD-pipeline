import os

# ── Setup ──────────────────────────────────────────────────────────────────────
BIN_SIZE = config["bin_size"]
BIN_STR  = f"{int(BIN_SIZE):03d}um"
FULL_ID  = f"{config['spaceranger_id']}_{BIN_STR}"
SPACERANGER_OUTS = os.path.join(config["fastq_folder"], FULL_ID)

SCRIPTS = os.path.join(workflow.basedir, "scripts")

# ── Site tools ─────────────────────────────────────────────────────────────────
# Every tool can be set in the config. Without a setting, the NYGC cluster location is used when it
# exists, and otherwise the tool is taken from PATH, so the same Snakefile runs unchanged elsewhere.
def _site(key, nygc, fallback):
    return config.get(key) or (nygc if os.path.exists(nygc.split()[0]) else fallback)

_MM = "/gpfs/commons/home/cyan/.local/bin/micromamba"
_MM_RUN = f"MAMBA_ROOT_PREFIX=/gpfs/commons/home/cyan/miniconda3 {_MM} run -n"
CUTADAPT = _site("cutadapt", "/gpfs/commons/home/cyan/miniconda3/envs/spatial_multiome/bin/cutadapt", "cutadapt")
FASTQC   = _site("fastqc",   "/gpfs/commons/home/cyan/miniconda3/envs/spatial_multiome/bin/fastqc",   "fastqc")
# Command that puts `spaceranger` on PATH (empty = it already is). Space Ranger 4.0.1 was used.
SPACERANGER_SETUP = config.get("spaceranger_setup",
    "source /etc/profile.d/modules.sh; module load spaceranger/4.0.1" if os.path.exists("/etc/profile.d/modules.sh") else "true")
QC_PYTHON       = config.get("qc_python")       or (f"{_MM_RUN} sctm python"     if os.path.exists(_MM) else "python3")
CELLPOSE_PYTHON = config.get("cellpose_python") or (f"{_MM_RUN} cellpose python" if os.path.exists(_MM) else "python3")

# ── Nucleus segmentation ───────────────────────────────────────────────────────
# Two ways to give Space Ranger a nucleus mask:
#   segmentation_file: <mask>   a mask you already have (image: must be the image it was made on)
#   segment: true               make one here with the MOUSE BRAIN Cellpose-SAM preset. The rule also
#                               writes the matching Space Ranger image, so `image:` is ignored.
# With neither, Space Ranger runs without cell segmentation.
DO_SEG  = bool(config.get("segment", False))
SEG_CFG = config.get("segmentation") or {}
if DO_SEG:
    if SEG_CFG.get("preset", "mouse_brain") != "mouse_brain":
        raise ValueError("segmentation.preset: only 'mouse_brain' exists. The parameters were chosen on mouse "
                         "brain H&E and are not validated for other tissues; supply your own mask with "
                         "segmentation_file instead.")
    if not SEG_CFG.get("he_image"):
        raise ValueError("segment: true needs segmentation.he_image (the .ims pyramid or full-resolution H&E image)")
    SEG_DIR   = SEG_CFG.get("outdir") or os.path.join(config["fastq_folder"], f"{config['spaceranger_id']}_nuclei_segmentation")
    SEG_MASK  = os.path.join(SEG_DIR, "nuclei_mask.npy")
    SEG_IMAGE = os.path.join(SEG_DIR, "spaceranger-ready.jpg")
    seg_path, SR_IMAGE = SEG_MASK, SEG_IMAGE
else:
    seg_path, SR_IMAGE = config.get("segmentation_file"), config["image"]
# Each 2 um barcode is assigned to the closest nucleus up to this distance (um).
EXPANSION  = config.get("nucleus_expansion_um", 20)
SEG_PARAMS = f"--custom-segmentation-file={seg_path} --nucleus-expansion-distance-micron={EXPANSION}" if seg_path else ""

# ── Optional in-pipeline trimming (Illumina now / Ultima option retained) ───────
# Backward-compatible: configs without these keys default to no-trim, so existing
# (already-trimmed) Ultima/Illumina sample dirs are unaffected.
PLATFORM         = config.get("platform", "illumina")
DO_TRIM          = bool(config.get("trim", False))
RAW_FASTQ_FOLDER = config.get("raw_fastq_folder", "")
TRIM_SENTINEL    = os.path.join(config["fastq_folder"], ".trim_complete")

# ── Trimming recipe ────────────────────────────────────────────────────────────
# R1 is the spatial barcode + UMI and must NEVER be trimmed: a 3'-trimmed R1 loses the UMI and then
# the barcode, and Space Ranger rejects the read as an invalid barcode.
#
# trim_mode: "r2_only" (default). Two cutadapt passes, so that no trimming option ever sees R1:
#     pass 1  R2 alone, single-end: adapters + quality trimming, -m 0 so no read is dropped and
#             R2 stays in the same order as R1.
#     pass 2  raw R1 + trimmed R2: length filter only (r1_min_length:r2_min_length).
#   A single paired call cannot do this. Per cutadapt's help, `-q` is "applied to both reads if
#   data is paired" and `--nextseq-trim` acts on each read, so the one-pass recipe below
#   3'-trimmed R1 (8.15% of R1 came out shorter than 43 nt on a NovaSeq X library).
#
# trim_mode: "legacy_paired". The original one-pass recipe (--minimum-length 28:50, paired
#   -q 0,15 --nextseq-trim=20), kept verbatim ONLY to reproduce libraries processed before
#   2026-08. Do not use it for new data.
#
# --nextseq-trim=20 corrects the dark-G artefact of 2-channel Illumina chemistry (NovaSeq,
# NextSeq, MiSeq i100). It is NOT applied to Ultima reads in r2_only mode: Ultima is flow-based
# and has no dark-G mode.
TRIM_MODE = config.get("trim_mode", "r2_only")
if TRIM_MODE not in ("r2_only", "legacy_paired"):
    raise ValueError(f"trim_mode must be 'r2_only' or 'legacy_paired', got {TRIM_MODE!r}")
# Illumina Visium HD R1 is exactly 43 nt, so 43 acts as a tripwire. The Ultima R1 length has not
# been validated with this recipe, so the earlier floor of 28 is kept as its default.
R1_MIN = int(config.get("r1_min_length", 28 if PLATFORM == "ultima" else 43))
R2_MIN = int(config.get("r2_min_length", 30))
NEXTSEQ = "" if PLATFORM == "ultima" else "--nextseq-trim=20"

# 3' adapters of R2 (the genomic read). poly-A/T written as literal 9-mers (== cutadapt 'A{9}')
# to avoid any brace ambiguity in the shell.
ILLUMINA_SEQS = ["CTGTCTCTTATACACATCT;o=6", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT;o=6", "AAAAAAAAA"]
ULTIMA_SEQS   = ["AGATGTGTATAAGAGACAG;o=6", "ACACTCTTTCCCTACACGACGCTCTTCCGATCT;o=6", "TTTTTTTTT"]
_SEQS = ULTIMA_SEQS if PLATFORM == "ultima" else ILLUMINA_SEQS
ADAPTER_ARGS_SE = " ".join(f"-a '{x}'" for x in _SEQS)   # r2_only pass 1: R2 is read alone, so -a
ADAPTER_ARGS_PE = " ".join(f"-A '{x}'" for x in _SEQS)   # legacy_paired: R2 is the second read, so -A

# ── Targets ────────────────────────────────────────────────────────────────────
TARGETS = [
    os.path.join(SPACERANGER_OUTS, "outs", "possorted_genome_bam.bam"),
    os.path.join(SPACERANGER_OUTS, "possorted_genome_bam_deduplicated.bam"),
    os.path.join(SPACERANGER_OUTS, "markdup_stats.txt"),
    os.path.join(SPACERANGER_OUTS, "possorted_genome_bam_deduplicated_fragments2.bed.gz"),
    os.path.join(SPACERANGER_OUTS, "possorted_genome_bam_deduplicated_fragments2.bed.gz.tbi"),
    os.path.join(SPACERANGER_OUTS, f"possorted_genome_bam_deduplicated_fragments_{BIN_STR}.bed.gz"),
    os.path.join(SPACERANGER_OUTS, f"possorted_genome_bam_deduplicated_fragments_{BIN_STR}.bed.gz.tbi"),
    os.path.join(SPACERANGER_OUTS, "50M_complexity_curve.txt"),
    os.path.join(SPACERANGER_OUTS, "qc_fragspot_stats.txt"),
    os.path.join(SPACERANGER_OUTS, f"qc_fragspot_{BIN_STR}.pdf"),
]
if config.get("run_cells", False):
    TARGETS += [
        os.path.join(SPACERANGER_OUTS, "possorted_genome_bam_deduplicated_fragments_CELLS.bed.gz"),
        os.path.join(SPACERANGER_OUTS, "possorted_genome_bam_deduplicated_fragments_CELLS.bed.gz.tbi"),
    ]

rule all:
    input: TARGETS


# ── Rule 0: Trim (optional, in-pipeline) ───────────────────────────────────────
# Runs cutadapt on every raw lane FASTQ of this sample (handles lane-split input; R1 is never
# trimmed in the default r2_only mode, see "Trimming recipe" above),
# writing trimmed FASTQs into fastq_folder with names preserved so SpaceRanger
# globs all lanes. Only wired in when config `trim: true`. Adapter set chosen by
# `platform` (illumina|ultima). Emits a sentinel so downstream rules can depend on it.
rule trim:
    output:
        sentinel = TRIM_SENTINEL
    threads: 16
    resources:
        mem_mb = 32000
    shell:
        r"""
        set -euo pipefail
        mkdir -p {config[fastq_folder]}
        cd {RAW_FASTQ_FOLDER}
        shopt -s nullglob
        # `sample` may be a comma-separated list, exactly as spaceranger --sample accepts, so that
        # several libraries (e.g. the 0.6x/1x SPRI fractions of one section) can be pooled into one
        # SpaceRanger run. A single name is just a list of one, so old configs behave identically.
        for s in $(echo "{config[sample]}" | tr ',' ' '); do
          found=0
          for r1 in ${{s}}_*_R1_001.fastq.gz; do
            [[ $r1 == Undetermined* ]] && continue
            found=1
            r2="${{r1/_R1_001.fastq.gz/_R2_001.fastq.gz}}"
            base=$(basename "$r1" _R1_001.fastq.gz)
            echo "[trim] $base  (platform={PLATFORM}, mode={TRIM_MODE})"
            if [ "{TRIM_MODE}" = "legacy_paired" ]; then
                {CUTADAPT} --cores={threads} \
                    --minimum-length 28:50 \
                    --nextseq-trim=20 \
                    -q 0,15 \
                    {ADAPTER_ARGS_PE} \
                    -o "{config[fastq_folder]}/${{base}}_R1_001.fastq.gz" \
                    -p "{config[fastq_folder]}/${{base}}_R2_001.fastq.gz" \
                    "$r1" "$r2" > "{config[fastq_folder]}/${{base}}_cutadapt.log" 2>&1
            else
                tmp="{config[fastq_folder]}/tmp_trim_${{base}}"
                mkdir -p "$tmp"
                # pass 1: R2 alone. -m 0 keeps every record, so pairing with R1 stays positional.
                {CUTADAPT} --cores={threads} \
                    -m 0 {NEXTSEQ} -q 0,15 \
                    {ADAPTER_ARGS_SE} \
                    -o "$tmp/R2.trim.fastq.gz" "$r2" \
                    > "{config[fastq_folder]}/${{base}}_cutadapt_pass1_R2.log" 2>&1
                # pass 2: length filter only. No trimming option here, so R1 is untouched.
                {CUTADAPT} --cores={threads} \
                    -m {R1_MIN}:{R2_MIN} \
                    -o "{config[fastq_folder]}/${{base}}_R1_001.fastq.gz" \
                    -p "{config[fastq_folder]}/${{base}}_R2_001.fastq.gz" \
                    "$r1" "$tmp/R2.trim.fastq.gz" \
                    > "{config[fastq_folder]}/${{base}}_cutadapt_pass2_pair.log" 2>&1
                rm -rf "$tmp"
            fi
          done
          # A typo in `sample` would otherwise glob to nothing and quietly produce an empty
          # fastq_folder, which SpaceRanger reports much later as an obscure error.
          if [ "$found" -eq 0 ]; then
            echo "ERROR: no ${{s}}_*_R1_001.fastq.gz in {RAW_FASTQ_FOLDER}" >&2
            exit 1
          fi
        done
        mkdir -p {config[fastq_folder]}/fastqc_trimmed
        {FASTQC} -t {threads} -o {config[fastq_folder]}/fastqc_trimmed {config[fastq_folder]}/*_R[12]_001.fastq.gz || true
        touch {output.sentinel}
        """


# ── Rule 0b: Nucleus segmentation, MOUSE BRAIN ONLY (optional) ──────────────────
# Cellpose-SAM on the H&E image with the preset in scripts/segment_nuclei_mouse_brain.py. Writes the
# mask and the image Space Ranger must be given with it, from one array, so the two always align.
# Needs a GPU and ~150 GB RAM for a full slide (81 GB measured peak on a 24,064 x 27,648 px image):
# run this rule on a GPU node first (run_segmentation.sh), then run the rest of the pipeline.
if DO_SEG:
    rule segment_nuclei_mouse_brain:
        input:
            he = SEG_CFG["he_image"]
        output:
            mask  = SEG_MASK,
            image = SEG_IMAGE,
            meta  = os.path.join(SEG_DIR, "run_metadata.json"),
            qc    = os.path.join(SEG_DIR, "qc_montage.jpg")
        params:
            level      = SEG_CFG.get("ims_level", 1),
            downsample = SEG_CFG.get("downsample", 2),
            mpp        = (f"--mpp {SEG_CFG['mpp_um']}" if SEG_CFG.get("mpp_um") else ""),
            cpu        = ("--allow-cpu" if SEG_CFG.get("allow_cpu", False) else "")
        threads: 4
        resources:
            mem_mb = 150000,
            gpu = 1
        shell:
            r"""
            {CELLPOSE_PYTHON} {SCRIPTS}/segment_nuclei_mouse_brain.py \
                --image {input.he} --outdir {SEG_DIR} \
                --level {params.level} --downsample {params.downsample} {params.mpp} {params.cpu}
            """


# ── Rule 1: SpaceRanger ────────────────────────────────────────────────────────
rule spaceranger:
    input:
        ([TRIM_SENTINEL] if DO_TRIM else []) + ([SEG_MASK, SEG_IMAGE] if DO_SEG else [])
    output:
        bam     = os.path.join(SPACERANGER_OUTS, "outs", "possorted_genome_bam.bam"),
        bai     = os.path.join(SPACERANGER_OUTS, "outs", "possorted_genome_bam.bam.bai"),
        parquet = os.path.join(SPACERANGER_OUTS, "outs", "barcode_mappings.parquet")
    threads: 16
    shell:
        """
        {SPACERANGER_SETUP}

        # Restart guard: skip if already complete
        if [ -f {output.bam} ]; then
            echo "SpaceRanger output already exists — skipping."
            exit 0
        fi

        rm -rf {SPACERANGER_OUTS}

        spaceranger count --id={FULL_ID} \
            --transcriptome={config[transcriptome]} \
            --fastqs={config[fastq_folder]} \
            --sample={config[sample]} \
            --image={SR_IMAGE} \
            --cytaimage={config[cytaimage]} \
            --slide={config[slide]} \
            --area={config[area]} \
            --custom-bin-size={BIN_SIZE} \
            --output-dir={SPACERANGER_OUTS} \
            --create-bam=true \
            --localcores={threads} \
            --localmem=114 \
            {SEG_PARAMS}
        """


# ── Rule 2: Complexity curve ───────────────────────────────────────────────────
rule complexity:
    input:
        bam = rules.spaceranger.output.bam,
        bai = rules.spaceranger.output.bai
    output:
        subsampled_bam = temp(os.path.join(SPACERANGER_OUTS, "subsampled_50M.bam")),
        sorted_bam     = temp(os.path.join(SPACERANGER_OUTS, "subsampled_50M.sorted.bam")),
        complexity     = os.path.join(SPACERANGER_OUTS, "50M_complexity_curve.txt")
    threads: 16
    resources:
        mem_mb = 64000
    shell:
        """

        TOTAL=$(samtools idxstats {input.bam} | awk '{{s+=$3+$4}} END {{print s}}')

        # Subsample to 50M so the curve is comparable across runs, but ONLY if there are more
        # than 50M reads to begin with.
        #
        # samtools -s takes a single float whose INTEGER part is the seed and DECIMAL part is the
        # fraction. When TOTAL < 50M the fraction exceeds 1 (e.g. a 6M-read MiSeq QC run gives
        # 8.333333), so "-s 42$FRACTION" becomes "-s 428.333333", which samtools reads as
        # seed=428, fraction=0.333: it silently keeps a THIRD of an already-shallow library and
        # reports no error. This rule had only ever seen NovaSeq BAMs where the fraction is
        # legitimately < 1, so the bug never surfaced.
        if [ "$TOTAL" -le 50000000 ]; then
            echo "complexity: $TOTAL reads <= 50M, using all reads (no subsampling)"
            cp {input.bam} {output.subsampled_bam}
        else
            FRACTION=$(echo "scale=6; 50000000 / $TOTAL" | bc)
            echo "complexity: $TOTAL reads, subsampling fraction $FRACTION to reach ~50M"
            samtools view -@ {threads} -b -s 42$FRACTION {input.bam} > {output.subsampled_bam}
        fi

        samtools sort  -@ {threads} {output.subsampled_bam} -o {output.sorted_bam}
        preseq lc_extrap -B -o {output.complexity} {output.sorted_bam}
        """


# ── Rule 3: Deduplicate ────────────────────────────────────────────────────────
# Uses samtools markdup ≥1.17 --barcode-tag CB for per-spot deduplication.
# Reads at the same coordinate but different CB barcodes are NOT flagged as
# duplicates — equivalent to umi_tools dedup --per-cell but ~10x faster and
# without the chr-splitting loop.
#
# Paired-end BAMs require fixmate -m (adds mate-score tag) before markdup.
# Pipeline: name-sort → fixmate → coord-sort → markdup --barcode-tag CB
rule deduplicate:
    input:  rules.spaceranger.output.bam
    output:
        bam   = os.path.join(SPACERANGER_OUTS, "possorted_genome_bam_deduplicated.bam"),
        stats = os.path.join(SPACERANGER_OUTS, "markdup_stats.txt")
    threads: 16
    resources:
        mem_mb = 200000
    shell:
        """
        TMPDIR=$(dirname {output.bam})
        TMP_NSORT=$TMPDIR/tmp_namesorted.bam
        TMP_FIX=$TMPDIR/tmp_fixmate.bam
        TMP_CSORT=$TMPDIR/tmp_coordsorted.bam

        echo "[dedup] Step 1: name-sort"
        samtools sort -n -m 1G -@ {threads} {input} -o $TMP_NSORT

        echo "[dedup] Step 2: fixmate"
        samtools fixmate -m -@ {threads} $TMP_NSORT $TMP_FIX
        rm -f $TMP_NSORT

        echo "[dedup] Step 3: coord-sort"
        samtools sort -m 1G -@ {threads} $TMP_FIX -o $TMP_CSORT
        rm -f $TMP_FIX

        echo "[dedup] Step 4: markdup"
        samtools markdup -r --barcode-tag CB -f {output.stats} -@ {threads} $TMP_CSORT {output.bam}
        rm -f $TMP_CSORT

        echo "[dedup] Indexing"
        samtools index -@ {threads} {output.bam}
        """


# ── Rule 4: Generate 2 µm base fragments ──────────────────────────────────────
# Key improvements vs original:
#   -d CB  : pre-filters to reads with CB tag (avoids awk guard check)
#   match(): single regex on the full line is faster than looping fields 12..NF
#   bgzip -@ : multi-threaded compression
rule fragments_2um:
    input:  rules.deduplicate.output.bam
    output:
        bed = os.path.join(SPACERANGER_OUTS, "possorted_genome_bam_deduplicated_fragments2.bed.gz"),
        tbi = os.path.join(SPACERANGER_OUTS, "possorted_genome_bam_deduplicated_fragments2.bed.gz.tbi")
    threads: 8
    resources:
        mem_mb = 40000
    shell:
        """

        mkdir -p {SPACERANGER_OUTS}/tmp_sort_2um
        samtools view -@ {threads} -q 30 -d CB {input} | \
        awk 'BEGIN{{OFS="\\t"}} {{
            if (match($0, /CB:Z:[^\\t]+/)) {{
                bc = substr($0, RSTART+5, RLENGTH-5)
                print $3, $4, $4+length($10), bc, "1"
            }}
        }}' | \
        sort -k1,1 -k2,2n -k3,3n -S 30G --parallel={threads} -T {SPACERANGER_OUTS}/tmp_sort_2um | \
        bgzip -@ {threads} > {output.bed}
        rm -rf {SPACERANGER_OUTS}/tmp_sort_2um

        tabix -p bed {output.bed}
        """


# ── Rule 5: Bin-level fragments ────────────────────────────────────────────────
rule convert_bin:
    input:
        frag    = rules.fragments_2um.output.bed,
        mapping = rules.spaceranger.output.parquet
    output:
        frag_bin = os.path.join(SPACERANGER_OUTS, f"possorted_genome_bam_deduplicated_fragments_{BIN_STR}.bed.gz"),
        tbi      = os.path.join(SPACERANGER_OUTS, f"possorted_genome_bam_deduplicated_fragments_{BIN_STR}.bed.gz.tbi")
    params:
        bin_col = f"square_{BIN_STR}"
    threads: 5
    resources:
        mem_mb = 32000
    shell:
        """
mkdir -p {SPACERANGER_OUTS}/tmp_sort_bin
python3 - <<'EOF' | sort -k1,1 -k2,2n -S 50G --parallel={threads} -T {SPACERANGER_OUTS}/tmp_sort_bin | bgzip -@ {threads} > {output.frag_bin}
import pandas as pd
import gzip, sys, io

mappings = pd.read_parquet("{input.mapping}", columns=["square_002um", "{params.bin_col}"])
mappings = mappings.dropna(subset=["{params.bin_col}"])
translate = dict(zip(mappings["square_002um"], mappings["{params.bin_col}"]))

out = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", write_through=True)
with gzip.open("{input.frag}", "rt") as f:
    for line in f:
        parts = line.rstrip("\\n").split("\\t")
        if len(parts) >= 4:
            new_bc = translate.get(parts[3])
            if new_bc:
                parts[3] = new_bc
                out.write("\\t".join(parts) + "\\n")
EOF
        rm -rf {SPACERANGER_OUTS}/tmp_sort_bin
        tabix -p bed {output.frag_bin}
        """


# ── Rule 6: Cell-level fragments ───────────────────────────────────────────────
rule convert_to_cells:
    input:
        frag    = rules.fragments_2um.output.bed,
        mapping = rules.spaceranger.output.parquet
    output:
        frag_cells = os.path.join(SPACERANGER_OUTS, "possorted_genome_bam_deduplicated_fragments_CELLS.bed.gz"),
        tbi        = os.path.join(SPACERANGER_OUTS, "possorted_genome_bam_deduplicated_fragments_CELLS.bed.gz.tbi")
    threads: 5
    resources:
        mem_mb = 32000
    shell:
        """
mkdir -p {SPACERANGER_OUTS}/tmp_sort_cells
python3 - <<'EOF' | sort -k1,1 -k2,2n -S 50G --parallel={threads} -T {SPACERANGER_OUTS}/tmp_sort_cells | bgzip -@ {threads} > {output.frag_cells}
import pandas as pd
import gzip, sys, io

mappings = pd.read_parquet("{input.mapping}", columns=["square_002um", "cell_id", "in_cell"])
mappings = mappings[mappings["in_cell"] == True]
translate = dict(zip(mappings["square_002um"], mappings["cell_id"]))

out = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", write_through=True)
with gzip.open("{input.frag}", "rt") as f:
    for line in f:
        parts = line.rstrip("\\n").split("\\t")
        if len(parts) >= 4:
            new_bc = translate.get(parts[3])
            if new_bc:
                parts[3] = new_bc
                out.write("\\t".join(parts) + "\\n")
EOF
        rm -rf {SPACERANGER_OUTS}/tmp_sort_cells
        tabix -p bed {output.frag_cells}
        """


# ── Rule 7: Fragments-per-spot QC (40 µm) ──────────────────────────────────────
# Reads the binned fragments + the SpaceRanger tissue_positions.parquet, keeps
# in_tissue spots, and writes summary stats + a spatial map coloured by fragments
# per capturing spot. Depends on convert_bin so the SpaceRanger outs (parquet) exist.
rule qc_fragspot:
    input:
        frag = rules.convert_bin.output.frag_bin
    output:
        stats = os.path.join(SPACERANGER_OUTS, "qc_fragspot_stats.txt"),
        pdf   = os.path.join(SPACERANGER_OUTS, f"qc_fragspot_{BIN_STR}.pdf")
    params:
        positions = os.path.join(SPACERANGER_OUTS, "outs", "binned_outputs", f"square_{BIN_STR}", "spatial", "tissue_positions.parquet"),
        outprefix = os.path.join(SPACERANGER_OUTS, f"qc_fragspot_{BIN_STR}"),
        sample    = config["spaceranger_id"]
    threads: 4
    resources:
        mem_mb = 32000
    shell:
        r"""
        {QC_PYTHON} {SCRIPTS}/qc_fragspot.py \
            --frag {input.frag} \
            --positions {params.positions} \
            --outprefix {params.outprefix} \
            --stats {output.stats} \
            --sample {params.sample}
        """
