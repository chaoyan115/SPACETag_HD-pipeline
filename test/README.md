# End-to-end test

Runs the whole pipeline on a small real data set, so you can check your installation before
running your own samples, and tell "the pipeline does not work here" apart from "my data has a
problem".

## Test data (v1)

**Download:** the test data will be published on Zenodo; the link will be added here. Until then it
is available on request (see Contact in the main README).

Mouse brain (P28), H3K27ac SPACE-Tag-HD, Visium HD 6.5 mm slide, capture area A1:

| Folder | Contents |
|---|---|
| `fastqs/` | 2,000,000 raw (untrimmed) read pairs, sample name `hdtest` |
| `reference/mm10_chr19/` | 10x reference for mouse chr19 only (built with `spaceranger mkref` 4.0.1) |
| `images/` | CytAssist image (`cytassist_A1.tif`) and the H&E image at half resolution (`he_halfres.jpg`) |
| `mask/` | a nucleus mask made on `he_halfres.jpg` (gzipped `.npy`) |
| `MANIFEST.md5` | checksums of every file |

Only chr19 is in the reference, so only a few percent of reads align. That is expected and keeps
the run short.

## Run it

```bash
cd SPACETag_HD-pipeline
bash test/run_test.sh prepare /path/to/spacetag_hd_testdata_v1 /path/to/test_work
sbatch run_pipeline.sh /path/to/test_work/builtin/config.yaml   # Space Ranger's own segmentation
sbatch run_pipeline.sh /path/to/test_work/mask/config.yaml      # supplied nucleus mask
# when both jobs have finished:
bash test/run_test.sh check /path/to/test_work
```

Add `SITE_CONFIG=...` and `PIPELINE_ENV=...` exactly as for a real run. Each run needs the same
node size as a real sample (Space Ranger's memory does not shrink with read count).
On our cluster (16 CPU, 200G) the runs took 55 min (builtin) and 17 min (mask).

`check` compares the results with `test/expected.tsv`: every trimmed R1 must be 43 nt, every
output file must exist, and the counts must be within 1% of the expected values (`TOL=0.02` to
loosen). It prints PASS or FAIL per check and writes the measured values to
`<test_work>/measured.tsv`.
