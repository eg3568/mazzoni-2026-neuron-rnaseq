#!/usr/bin/env python3
"""
STEP 2 of 3.  Reads samples.csv, segments every image, measures the marker
intensity of every neuronal soma, and writes results to RESULTS.xlsx + CSVs.

Percentile normalisation is used ONLY as input to Cellpose. All reported
intensities are RAW. 'snr' = soma mean / median background of the same field.
No positive/negative decision is made here - that is step 3.

Run:  python 2_analyze.py
Options: --soma_um 15  --nuc_um 8  --cellprob -1.0  --flow 0.4  --limit 10
"""
import argparse, json, warnings
from pathlib import Path
import numpy as np, pandas as pd, tifffile
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skimage.measure import regionprops
import torch
from cellpose import models, utils

warnings.filterwarnings("ignore")
IMG_DIR, OUT_DIR = Path("images"), Path("results")
KEEP = ["relpath", "filename", "subtype", "marker_name", "replicate",
        "is_negative_control", "pan_marker"]


def device():
    if torch.backends.mps.is_available(): return torch.device("mps"), True, "mps"
    if torch.cuda.is_available():         return torch.device("cuda"), True, "cuda"
    return torch.device("cpu"), False, "cpu"


def load_stack(p: Path):
    if p.suffix.lower() == ".nd2":
        import nd2
        with nd2.ND2File(str(p)) as im:
            names = [c.channel.name for c in im.metadata.channels]
            try: vx = float(im.voxel_size().x)
            except Exception: vx = np.nan
            a = im.asarray()
    else:
        a, names, vx = tifffile.imread(str(p)), [], np.nan
    a = np.squeeze(a)
    if a.ndim == 2:
        a = a[None, ...]
    elif a.ndim == 3 and int(np.argmin(a.shape)) != 0:
        a = np.moveaxis(a, int(np.argmin(a.shape)), 0)
    elif a.ndim > 3:
        raise ValueError(f"unexpected shape {a.shape}")
    return a, names, vx


def norm01(x):
    a = x.astype(np.float32)
    lo, hi = np.percentile(a, [1, 99])
    return np.clip((a - lo) / (hi - lo), 0, 1) if hi > lo else np.zeros_like(a)


def segment(model, img01, diam_px, cellprob, flow):
    return model.eval([img01], diameter=diam_px, channels=[0, 0],
                      cellprob_threshold=cellprob, flow_threshold=flow,
                      do_3D=False)[0][0]


def overlay(img01, mask, png, title):
    fig, ax = plt.subplots(figsize=(7, 7))
    ax.imshow(img01, cmap="gray", vmin=0, vmax=1)
    rgba = np.zeros((*img01.shape, 4), np.float32)
    rgba[utils.masks_to_outlines(mask)] = [0, 1, 1, .9]
    ax.imshow(rgba); ax.set_title(title, fontsize=8); ax.axis("off")
    plt.tight_layout(); plt.savefig(png, dpi=110, bbox_inches="tight"); plt.close(fig)


def main(a):
    for d in ("overlays_neuron", "overlays_marker", "masks"):
        (OUT_DIR / d).mkdir(parents=True, exist_ok=True)
    dev, gpu, dname = device()

    sheet = pd.read_csv("samples.csv").fillna("")
    sheet = sheet[sheet["use"].astype(str).str.lower().isin(["yes", "y", "1", "true"])]
    if a.limit: sheet = sheet.head(a.limit)
    if sheet.empty: raise SystemExit("No rows with use=yes in samples.csv")

    import cellpose
    (OUT_DIR / "run_parameters.json").write_text(json.dumps(dict(
        vars(a), cellpose_version=str(getattr(cellpose, "version", "?")),
        torch_version=torch.__version__, device=dname,
        note="raw 16-bit intensities; snr = soma mean / field background median;"
             " percentile normalisation used only as Cellpose input"), indent=2))

    print(f"\n{len(sheet)} image(s) | device {dname.upper()} | soma {a.soma_um} um"
          f" | nuc {a.nuc_um} um | cellprob {a.cellprob} | flow {a.flow}\n")
    m_cyto = models.Cellpose(model_type="cyto2",  gpu=gpu, device=dev)
    m_nuc  = models.Cellpose(model_type="nuclei", gpu=gpu, device=dev)
    soma_rows, field_rows, skipped = [], [], []

    for n, (_, r) in enumerate(sheet.iterrows(), 1):
        rel = str(r["relpath"]); f = IMG_DIR / rel
        md = {k: str(r.get(k, "")) for k in KEEP}
        try:
            if not f.exists(): raise FileNotFoundError("file not found")
            stack, names, vx = load_stack(f)
            nC = stack.shape[0]
            try:
                i_d, i_p, i_m = (int(r["dapi_channel"]), int(r["neuron_channel"]),
                                 int(r["marker_channel"]))
            except Exception:
                raise ValueError("dapi/neuron/marker_channel must be whole numbers")
            for lbl, i in (("dapi", i_d), ("neuron", i_p), ("marker", i_m)):
                if not 0 <= i < nC:
                    raise ValueError(f"{lbl}_channel={i} but file has {nC} channels")
            if len({i_d, i_p, i_m}) < 3:
                raise ValueError("two channel columns point at the same index")
            if str(r["um_per_px"]).strip():
                vx = float(r["um_per_px"])
            if not np.isfinite(vx) or vx <= 0:
                vx = a.um_per_px_fallback
        except Exception as e:
            skipped.append(dict(relpath=rel, reason=str(e)))
            print(f"[{n:03d}/{len(sheet)}] SKIP  {rel[-48:]}  :: {e}")
            continue

        nm = [names[i] if i < len(names) else f"ch{i}" for i in (i_d, i_p, i_m)]
        print(f"[{n:03d}/{len(sheet)}] {rel[-44:]:44s} "
              f"dapi={i_d}'{nm[0]}' neuron={i_p}'{nm[1]}' marker={i_m}'{nm[2]}'")

        dapi, pan, mk = stack[i_d], stack[i_p], stack[i_m]
        soma = segment(m_cyto, norm01(pan),  a.soma_um / vx, a.cellprob, a.flow)
        nuc  = segment(m_nuc,  norm01(dapi), a.nuc_um / vx,  a.nuc_cellprob, a.flow)
        n_pan, n_dapi = int(soma.max()), int(nuc.max())
        eff = n_pan / n_dapi if n_dapi else np.nan
        print(f"              {md['pan_marker'] or 'neuron'}+={n_pan:4d}  "
              f"DAPI+={n_dapi:4d}  efficiency="
              + (f"{eff:.1%}" if n_dapi else "n/a"))

        out = soma == 0
        bg = float(np.median(mk[out])) if out.any() else np.nan
        field_rows.append(dict(**md, um_per_px=round(vx, 5),
                               channels_used="|".join(nm),
                               n_dapi=n_dapi, n_neuron=n_pan,
                               pct_efficiency=round(100 * eff, 2) if n_dapi else np.nan,
                               bg_marker=bg))
        for p in regionprops(soma, intensity_image=mk):
            v = float(p.mean_intensity)
            soma_rows.append(dict(**md, soma_id=int(p.label),
                                  area_um2=round(p.area * vx * vx, 2),
                                  mean_raw=round(v, 1), bg_median=bg,
                                  snr=round(v / bg, 4) if bg else np.nan))

        stem = rel.replace("/", "__").rsplit(".", 1)[0]
        tifffile.imwrite(OUT_DIR / "masks" / f"{stem}_soma.tif", soma.astype(np.uint16))
        overlay(norm01(pan), soma, OUT_DIR / "overlays_neuron" / f"{stem}.png",
                f"{rel} | {md['pan_marker']} n={n_pan} DAPI={n_dapi}")
        overlay(norm01(mk), soma, OUT_DIR / "overlays_marker" / f"{stem}.png",
                f"{rel} | {md['marker_name']} bg={bg:.0f}")

    df_soma  = pd.DataFrame(soma_rows)
    df_field = pd.DataFrame(field_rows)
    df_soma.to_csv(OUT_DIR / "per_soma.csv", index=False)
    df_field.to_csv(OUT_DIR / "per_field.csv", index=False)
    if skipped:
        pd.DataFrame(skipped).to_csv(OUT_DIR / "skipped.csv", index=False)

    snr_tab = pd.DataFrame()
    if not df_soma.empty:
        snr_tab = (df_soma.groupby(["marker_name", "is_negative_control"])["snr"]
                   .describe(percentiles=[.5, .9, .95, .99]).round(2).reset_index())
    try:
        with pd.ExcelWriter(OUT_DIR / "RESULTS.xlsx", engine="openpyxl") as xl:
            df_field.to_excel(xl, "per_field", index=False)
            df_soma.to_excel(xl, "per_soma", index=False)
            if not snr_tab.empty:
                snr_tab.to_excel(xl, "snr_distribution", index=False)
            if skipped:
                pd.DataFrame(skipped).to_excel(xl, "skipped", index=False)
        print(f"\nwrote {OUT_DIR/'RESULTS.xlsx'}")
    except Exception as e:
        print(f"\n(Excel export failed: {e} - CSVs were still written)")

    print(f"wrote {OUT_DIR/'per_field.csv'}  ({len(df_field)} fields)")
    print(f"wrote {OUT_DIR/'per_soma.csv'}   ({len(df_soma)} somata)")
    if skipped: print(f"wrote {OUT_DIR/'skipped.csv'}  ({len(skipped)} skipped)")
    if not snr_tab.empty:
        print("\nBACKGROUND-RATIO (snr) PER SOMA  <-- choose thresholds from this")
        print(snr_tab.to_string(index=False))
    print("\nNEXT: look at results/overlays_neuron/ before trusting any number.")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--soma_um", type=float, default=15.0)
    p.add_argument("--nuc_um", type=float, default=8.0)
    p.add_argument("--cellprob", type=float, default=-1.0)
    p.add_argument("--nuc_cellprob", type=float, default=0.0)
    p.add_argument("--flow", type=float, default=0.4)
    p.add_argument("--um_per_px_fallback", type=float, default=0.36416)
    p.add_argument("--limit", type=int, default=0, help="only first N rows (testing)")
    main(p.parse_args())
