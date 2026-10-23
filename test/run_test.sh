#!/bin/bash
# End-to-end test of SPACETag_HD-pipeline on the v1 test data (2M read pairs, mouse brain, chr19 reference).
#
#   bash test/run_test.sh prepare <testdata_dir> <work_dir>   # check data, write two configs
#   (submit both configs: the command is printed)
#   bash test/run_test.sh check   <work_dir>                  # compare results with test/expected.tsv
#
# Two runs: "builtin" (Space Ranger's own nucleus segmentation) and "mask" (supplied nucleus mask).
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cmd="${1:-}"; shift || true

prepare() {
    local DATA WORK
    DATA="$(realpath "${1:?testdata_dir}")"; WORK="$(realpath -m "${2:?work_dir}")"
    for f in fastqs/hdtest_S1_L001_R1_001.fastq.gz fastqs/hdtest_S1_L001_R2_001.fastq.gz \
             images/cytassist_A1.tif images/he_halfres.jpg reference/mm10_chr19/reference.json mask/nuclei_mask.npy.gz; do
        [[ -s "$DATA/$f" ]] || { echo "ERROR: missing $DATA/$f" >&2; exit 1; }
    done
    if [[ -s "$DATA/MANIFEST.md5" && "${SKIP_MD5:-0}" != 1 ]]; then
        echo "checking MANIFEST.md5 (set SKIP_MD5=1 to skip) ..."
        ( cd "$DATA" && md5sum --quiet -c MANIFEST.md5 ) || { echo "ERROR: test data corrupted" >&2; exit 1; }
    fi
    mkdir -p "$WORK/builtin" "$WORK/mask" "$WORK/mask_input"
    if [[ ! -s "$WORK/mask_input/nuclei_mask.npy" ]]; then
        echo "unpacking mask ..."; gunzip -c "$DATA/mask/nuclei_mask.npy.gz" > "$WORK/mask_input/nuclei_mask.npy"
    fi
    for id in builtin mask; do
        local mask=""; [[ $id == mask ]] && mask="$WORK/mask_input/nuclei_mask.npy"
        sed -e "s#@DATA@#$DATA#g" -e "s#@WORK@#$WORK#g" -e "s#@ID@#$id#g" -e "s#@MASK@#$mask#g" \
            "$HERE/config_test.yaml.in" > "$WORK/$id/config.yaml"
    done
    echo "configs written:"; ls "$WORK"/*/config.yaml
    echo
    echo "submit from the repository folder (add SITE_CONFIG=... / PIPELINE_ENV=... as for a real run):"
    echo "  sbatch run_pipeline.sh $WORK/builtin/config.yaml"
    echo "  sbatch run_pipeline.sh $WORK/mask/config.yaml"
    echo "then: bash test/run_test.sh check $WORK"
}

measure() {   # print "metric<TAB>value" for one finished run
    local id="$1" d="$2/$1/$1_040um" t="$2/$1/trimmed_fastq"
    printf "%s\tR1_not_43nt\t%s\n" "$id" "$(zcat "$t"/hdtest_*_R1_001.fastq.gz | awk 'NR%4==2 && length($0)!=43' | wc -l)"
    printf "%s\tpairs_after_trim\t%s\n" "$id" "$(zcat "$t"/hdtest_*_R1_001.fastq.gz | awk 'END{print NR/4}')"
    printf "%s\tdedup_written\t%s\n" "$id" "$(awk -F': ' '/^WRITTEN/{print $2}' "$d/markdup_stats.txt")"
    for f in fragments2 fragments_040um fragments_CELLS; do
        printf "%s\t%s_lines\t%s\n" "$id" "$f" "$(zcat "$d/possorted_genome_bam_deduplicated_$f.bed.gz" | wc -l)"
    done
    printf "%s\tcells_with_fragments\t%s\n" "$id" "$(zcat "$d/possorted_genome_bam_deduplicated_fragments_CELLS.bed.gz" | cut -f4 | sort -u | wc -l)"
    for f in outs/web_summary.html qc_fragspot_040um.pdf 50M_complexity_curve.txt; do
        printf "%s\texists_%s\t%s\n" "$id" "$(basename "$f")" "$([[ -s "$d/$f" ]] && echo 1 || echo 0)"
    done
}

check() {
    local WORK; WORK="$(realpath "${1:?work_dir}")"
    local got="$WORK/measured.tsv"; : > "$got"
    for id in builtin mask; do
        [[ -d "$WORK/$id/${id}_040um" ]] || { echo "ERROR: $WORK/$id/${id}_040um not found; did the run finish?" >&2; exit 1; }
        measure "$id" "$WORK" >> "$got"
    done
    echo "measured -> $got"
    if ! grep -qv '^#' "$HERE/expected.tsv" 2>/dev/null; then
        echo "ERROR: test/expected.tsv has no expected values yet; nothing to compare against." >&2
        exit 1
    fi
    # exact for counts that must be fixed (R1 length, files present); within TOL (default 1%) otherwise
    awk -F'\t' -v tol="${TOL:-0.01}" '
        NR==FNR { if ($0 !~ /^#/) want[$1"\t"$2]=$3; next }
        { k=$1"\t"$2; e=want[k]; v=$3
          if (e=="") { printf "  ?    %-34s %s (no expected value)\n", k, v; next }
          ok = ($2 ~ /^(R1_not_43nt|exists_)/) ? (v==e) : (e==0 ? v==0 : (v-e<0?e-v:v-e)/e <= tol)
          printf "  %s %-34s got %s, expected %s\n", ok?"PASS":"FAIL", k, v, e; if (!ok) bad++ }
        END { if (bad) { print bad " check(s) failed"; exit 1 } else print "all checks passed" }' \
        "$HERE/expected.tsv" "$got"
}

case "$cmd" in
    prepare) prepare "$@" ;;
    check)   check "$@" ;;
    *) sed -n '2,9p' "$0"; exit 1 ;;
esac
