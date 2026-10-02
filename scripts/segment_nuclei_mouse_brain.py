#!/usr/bin/env python3
"""Nucleus segmentation of a MOUSE BRAIN H&E image for SPACE-Tag-HD, with Cellpose-SAM.

    ***  MOUSE BRAIN ONLY  ***
    The parameters below were chosen on H&E-stained fresh-frozen mouse brain sections imaged at
    ~0.17 um/px and segmented at half resolution (~0.34 um/px). They are NOT a general recipe:
    on human colorectal tissue from the same slide this model missed nuclei that StarDist found,
    so another tissue needs its own evaluation. Ground-truth scoring is still pending even for
    brain, so treat the preset as the working recipe behind the published sections, not as an
    optimum.

One image array is read once. Both outputs are written from that same array, so the image given
to Space Ranger (--image) and the mask (--custom-segmentation-file) share dimensions, orientation
and origin by construction, and no registration step exists to get wrong.

Outputs in --outdir
    spaceranger-ready.jpg   RGB image at the segmentation resolution; pass as `spaceranger --image`
    nuclei_mask.npy         uint32 instance mask, 0 = background; pass as --custom-segmentation-file
    qc_montage.jpg, qc_windows/, qc_windows.json   H&E | boundaries | labels across nucleus densities
    run_metadata.json       input, shapes, pixel size, parameters, object count, timings

Input
    .ims (Imaris HDF5 pyramid): read pyramid level --level (default 1 = half resolution).
    .jpg/.jpeg/.png/.tif/.tiff: read in full, then box-downsampled by --downsample (default 2).

Requires a GPU unless --allow-cpu is given (a full slide on CPU takes many hours).
"""
import argparse, json, sys, time
from pathlib import Path
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None

# The mouse-brain preset. Changing any value means the result is no longer the published recipe.
MOUSE_BRAIN_CPSAM = dict(flow_threshold=0.4, cellprob_threshold=0.0, normalize={"tile_norm_blocksize": 256},
                         invert=False, min_size=25, tile_overlap=0.25, bsize=256)


# ── Imaris readers (pure h5py) ─────────────────────────────────────────────────
def _attr(group, key):
    v = group.attrs.get(key)
    if v is None:
        return None
    return "".join(c.decode() if isinstance(c, (bytes, bytearray)) else str(c) for c in v)

def ims_levels(path):
    import h5py
    with h5py.File(path, "r") as f:
        out = []
        for name in f["DataSet"].keys():
            tp = f["DataSet"][name]["TimePoint 0"]; chans = sorted(tp.keys())
            out.append((int(name.split()[-1]), tuple(int(v) for v in tp[chans[0]]["Data"].shape[-2:]), len(chans)))
    return sorted(out)

def ims_mpp(path):
    """Pixel size at level 0 as (mpp_y, mpp_x), read from the file, never assumed."""
    import h5py
    with h5py.File(path, "r") as f:
        img = f["DataSetInfo"]["Image"]
        X, Y = float(_attr(img, "X")), float(_attr(img, "Y"))
        ex = float(_attr(img, "ExtMax0")) - float(_attr(img, "ExtMin0"))
        ey = float(_attr(img, "ExtMax1")) - float(_attr(img, "ExtMin1"))
    return ey / Y, ex / X

def ims_true_shape(path):
    import h5py
    with h5py.File(path, "r") as f:
        img = f["DataSetInfo"]["Image"]
        return int(float(_attr(img, "Y"))), int(float(_attr(img, "X")))

def ims_read_level(path, level):
    """Whole pyramid level as uint8 (h, w, 3); channels in sorted order = R, G, B."""
    import h5py
    with h5py.File(path, "r") as f:
        tp = f["DataSet"][f"ResolutionLevel {level}"]["TimePoint 0"]; chans = sorted(tp.keys())
        planes = [tp[c]["Data"][0, :, :] for c in chans]
    return np.stack(planes, axis=-1).astype(np.uint8)


# ── Segmentation ───────────────────────────────────────────────────────────────
def segment_cpsam(rgb, batch_size, allow_cpu):
    import torch
    from cellpose import models
    gpu = torch.cuda.is_available()
    if not gpu and not allow_cpu:
        raise SystemExit("No GPU visible. Run on a GPU node, or pass --allow-cpu to accept a very slow CPU run.")
    print(f"[seg] device = {'GPU ' + torch.cuda.get_device_name(0) if gpu else 'CPU'}", flush=True)
    model = models.CellposeModel(gpu=gpu)
    masks, _flows, _styles = model.eval(rgb, batch_size=batch_size, **MOUSE_BRAIN_CPSAM)
    return np.asarray(masks, dtype=np.uint32)


# ── QC montage ─────────────────────────────────────────────────────────────────
def label_boundary(labels):
    edge = np.zeros(labels.shape, dtype=bool)
    edge[1:, :] |= labels[1:, :] != labels[:-1, :]
    edge[:-1, :] |= labels[:-1, :] != labels[1:, :]
    edge[:, 1:] |= labels[:, 1:] != labels[:, :-1]
    edge[:, :-1] |= labels[:, :-1] != labels[:, 1:]
    return edge & (labels > 0)

def colored_labels(labels):
    out = np.zeros(labels.shape + (3,), dtype=np.uint8); nz = labels > 0; ids = labels[nz].astype(np.uint64)
    out[..., 0][nz] = ((ids * 37 + 53) % 205 + 35).astype(np.uint8)
    out[..., 1][nz] = ((ids * 73 + 29) % 205 + 35).astype(np.uint8)
    out[..., 2][nz] = ((ids * 109 + 11) % 205 + 35).astype(np.uint8)
    return out

def candidate_windows(rgb, labels, size=1024, number=8):
    """Tissue windows spanning the observed nucleus-density distribution (sparse to dense)."""
    ny, nx = labels.shape; rows = []
    for y0 in range(0, max(ny - size + 1, 1), size):
        for x0 in range(0, max(nx - size + 1, 1), size):
            y1, x1 = min(y0 + size, ny), min(x0 + size, nx)
            if y1 - y0 < size // 2 or x1 - x0 < size // 2:
                continue
            tissue_fraction = float(np.mean(np.mean(rgb[y0:y1, x0:x1], axis=2) < 235))
            if tissue_fraction < 0.10:
                continue
            ids = np.unique(labels[y0:y1, x0:x1])
            rows.append((int(np.count_nonzero(ids)) - int(ids[0] == 0), tissue_fraction, y0, x0, y1, x1))
    if not rows:
        raise RuntimeError("No tissue windows passed the automatic foreground check")
    rows.sort(key=lambda x: x[0])
    ranks = np.linspace(0, len(rows) - 1, min(number, len(rows))).round().astype(int)
    return [rows[i] for i in np.unique(ranks)]

def write_qc(rgb, labels, outdir, mpp):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    qcdir = outdir / "qc_windows"; qcdir.mkdir(parents=True, exist_ok=True)
    picks = candidate_windows(rgb, labels); manifest = []
    fig, axes = plt.subplots(len(picks), 3, figsize=(12, 4 * len(picks)), squeeze=False)
    for i, (nobj, tissue_fraction, y0, x0, y1, x1) in enumerate(picks, start=1):
        crop = rgb[y0:y1, x0:x1]; lab = labels[y0:y1, x0:x1]
        overlay = crop.copy(); overlay[label_boundary(lab)] = np.array([255, 230, 0], dtype=np.uint8)
        panels = (crop, overlay, colored_labels(lab)); names = ("H&E", "H&E + boundaries", "instance labels")
        one, one_axes = plt.subplots(1, 3, figsize=(12, 4))
        for ax, image, name in zip(one_axes, panels, names):
            ax.imshow(image); ax.set_title(name); ax.axis("off")
        one.suptitle(f"window {i:02d}: x={x0}:{x1}, y={y0}:{y1}; objects={nobj}, tissue={tissue_fraction:.2f}")
        one.tight_layout(); one.savefig(qcdir / f"qc_window_{i:02d}.jpg", dpi=180, pil_kwargs={"quality": 92}); plt.close(one)
        for ax, image, name in zip(axes[i - 1], panels, names):
            ax.imshow(image); ax.set_title(name); ax.axis("off")
        axes[i - 1, 0].set_ylabel(f"window {i:02d}\n{nobj} objects")
        manifest.append({"window": i, "x0": x0, "x1": x1, "y0": y0, "y1": y1, "objects": nobj,
                         "tissue_fraction": tissue_fraction, "mpp_um": mpp})
    fig.suptitle("Mouse brain full-slide segmentation QC", y=1.0); fig.tight_layout()
    fig.savefig(outdir / "qc_montage.jpg", dpi=160, pil_kwargs={"quality": 92}); plt.close(fig)
    json.dump(manifest, open(outdir / "qc_windows.json", "w"), indent=2)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--image", required=True, help="H&E image: .ims pyramid, or .jpg/.png/.tif")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--level", type=int, default=1, help=".ims only: pyramid level to segment (1 = half resolution)")
    ap.add_argument("--downsample", type=int, default=2, help="non-.ims only: integer box-downsampling factor")
    ap.add_argument("--mpp", type=float, default=None, help="non-.ims only: um/px of the INPUT image, recorded in the metadata")
    ap.add_argument("--batch-size", type=int, default=8)
    ap.add_argument("--allow-cpu", action="store_true")
    a = ap.parse_args()

    src = Path(a.image).resolve(); outdir = Path(a.outdir).resolve(); outdir.mkdir(parents=True, exist_ok=True)
    if not src.is_file():
        raise FileNotFoundError(src)
    t0 = time.time(); meta = {"source_image": str(src), "source_size_bytes": src.stat().st_size}
    if src.suffix.lower() == ".ims":
        levels = ims_levels(str(src)); mpp0 = ims_mpp(str(src))
        rgb = ims_read_level(str(src), a.level); mpp = float(np.mean(mpp0)) * (2 ** a.level)
        meta.update({"pyramid_levels": levels, "true_level0_shape_yx": ims_true_shape(str(src)), "mpp_um_level0_yx": mpp0,
                     "segmentation_level": a.level})
        print(f"[seg] IMS levels={levels}; mpp_level0={mpp0}; level={a.level}", flush=True)
    else:
        im = Image.open(src).convert("RGB"); W, H = im.size
        if a.downsample > 1:
            if W % a.downsample or H % a.downsample:
                print(f"[seg] WARNING: {W}x{H} is not divisible by {a.downsample}; the last partial row/column is dropped. "
                      "Use the spaceranger-ready.jpg written here as --image, not a separately resized file.", flush=True)
                im = im.crop((0, 0, W - W % a.downsample, H - H % a.downsample))
            im = im.reduce(a.downsample)
        rgb = np.asarray(im, dtype=np.uint8); mpp = a.mpp * a.downsample if a.mpp else None
        meta.update({"input_shape_yx": [H, W], "downsample": a.downsample, "mpp_um_input": a.mpp})
    print(f"[seg] array={rgb.shape}; mpp={mpp}", flush=True)
    if mpp is not None and not 0.25 <= mpp <= 0.45:
        print(f"[seg] WARNING: {mpp:.3f} um/px is outside the 0.25-0.45 um/px range this preset was chosen for "
              "(min_size and tile sizes are in pixels).", flush=True)

    jpeg = outdir / "spaceranger-ready.jpg"
    Image.fromarray(rgb, mode="RGB").save(jpeg, format="JPEG", quality=95, subsampling=0, optimize=False)
    print(f"[seg] wrote {jpeg}", flush=True)

    t_seg = time.time(); labels = segment_cpsam(rgb, a.batch_size, a.allow_cpu); seg_seconds = time.time() - t_seg
    np.save(outdir / "nuclei_mask.npy", labels, allow_pickle=False)
    n_objects = int(labels.max())      # Cellpose ids are contiguous; np.unique on a multi-GB mask is avoided
    print(f"[seg] wrote nuclei_mask.npy; objects={n_objects}; segmentation_seconds={seg_seconds:.1f}", flush=True)

    write_qc(rgb, labels, outdir, mpp)
    import cellpose
    params = {k: v for k, v in MOUSE_BRAIN_CPSAM.items() if k != "normalize"}
    params.update({"representation": "RGB", "tile_norm_blocksize": 256, "batch_size": a.batch_size, "diameter": None})
    meta.update({"preset": "mouse_brain", "model": "Cellpose-SAM (cpsam)", "cellpose_version": getattr(cellpose, "version", "unknown"),
                 "parameters": params, "segmentation_shape_yx": list(labels.shape), "spaceranger_jpeg_shape_yx": list(rgb.shape[:2]),
                 "mpp_um_segmentation": mpp, "n_objects": n_objects, "segmentation_seconds": seg_seconds, "total_seconds": time.time() - t0})
    json.dump(meta, open(outdir / "run_metadata.json", "w"), indent=2)
    print(f"[seg] complete in {meta['total_seconds']:.1f} s", flush=True)


if __name__ == "__main__":
    main()
