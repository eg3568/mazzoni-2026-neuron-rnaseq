#!/usr/bin/env python3
"""
STEP 1 of 3.  Scans ./images and writes samples.csv listing every image,
its channel names, and its pixel size. Pre-fills a best guess for the
channel assignment and sample identity, which YOU then check in Excel.

Run:  python 1_make_sheet.py
"""
import re, sys, csv
from pathlib import Path
import numpy as np

IMG_DIR = Path("images")
OUT = Path("samples.csv")
SKIP_NAMES = ("DIC", "TXRED", "TRITC", "BF")   # never used as pan/marker


def read_meta(p: Path):
    """Return dict with n_channels, channel_names, um_per_px, shape."""
    if p.suffix.lower() == ".nd2":
        import nd2
        with nd2.ND2File(str(p)) as im:
            names = [c.channel.name for c in im.metadata.channels]
            try:
                vx = round(float(im.voxel_size().x), 5)
            except Exception:
                vx = ""
            return dict(n_channels=im.sizes.get("C", 1), names=names,
                        um_per_px=vx, shape=str(im.sizes))
    else:
        import tifffile
        a = np.squeeze(tifffile.imread(str(p)))
        nC = 1 if a.ndim == 2 else int(min(a.shape))
        return dict(n_channels=nC, names=[], um_per_px="", shape=str(a.shape))


def idx_containing(names, want):
    w = want.upper().replace(" ", "")
    for i, n in enumerate(names):
        if w in n.upper().replace(" ", ""):
            return i
    return ""


def guess_subtype(text):
    t = text.upper()
    if re.search(r"NIL-?8", t):                 return "iBFCN"
    if "NIP" in t:                              return "iOMN"
    if re.search(r"(^|[^A-Z])AD([^A-Z]|$)|ASCL|DLX", t): return "iIN"
    if "NIL" in t:                              return "iSMN"
    if "NGN" in t:                              return "iN"
    return ""


def guess_marker(text):
    t = text.upper()
    if "VGLUT" in t:   return "vGLUT1"
    if "GAD"   in t:   return "GAD65_67"
    if "TRKA"  in t:   return "TrkA"
    if "PHOX2" in t:   return "PHOX2B"
    if "HB9"   in t:   return "HB9"
    if "MAP2"  in t or "TUBB3" in t: return "NONE"
    return ""


def main():
    if not IMG_DIR.exists():
        sys.exit("No ./images folder. Run:  mkdir -p images   then copy images in.")
    files = sorted([f for f in IMG_DIR.rglob("*")
                    if f.suffix.lower() in (".nd2", ".tif", ".tiff")
                    and "/Discard/" not in str(f)])
    if not files:
        sys.exit("No .nd2 or .tif files found anywhere under ./images")

    rows = []
    for f in files:
        rel = str(f.relative_to(IMG_DIR))
        try:
            m = read_meta(f)
        except Exception as e:
            rows.append(dict(relpath=rel, filename=f.name, use="no",
                             n_channels="ERROR", channel_names=str(e),
                             um_per_px="", dapi_channel="", neuron_channel="",
                             marker_channel="", subtype="", marker_name="",
                             replicate="", is_negative_control="no",
                             pan_marker="", CHECK="unreadable", notes=""))
            continue

        names = m["names"]
        i_dapi = idx_containing(names, "DAPI") if names else ""
        pan_is_tubb3 = bool(re.search(r"tubb3", rel, re.I))
        if names:
            if pan_is_tubb3:
                i_pan, i_mk = idx_containing(names, "GFP"), idx_containing(names, "CY5")
            else:
                i_pan, i_mk = idx_containing(names, "CY5"), idx_containing(names, "GFP")
        else:
            i_pan = i_mk = ""

        flags = []
        if m["n_channels"] == 1:
            flags.append("SINGLE-CHANNEL")
        if "" in (i_dapi, i_pan, i_mk):
            flags.append("CHANNELS-UNCLEAR")
        if m["n_channels"] not in (1, "ERROR") and int(m["n_channels"]) > 3:
            flags.append("EXTRA-CHANNELS")
        st = guess_subtype(rel)
        mk = guess_marker(rel)
        if not st: flags.append("SUBTYPE-UNCLEAR")
        if not mk: flags.append("MARKER-UNCLEAR")
        if not m["um_per_px"]: flags.append("NO-PIXEL-SIZE")

        rows.append(dict(
            relpath=rel, filename=f.name,
            use="no" if "SINGLE-CHANNEL" in flags else "yes",
            n_channels=m["n_channels"], channel_names=" | ".join(names),
            um_per_px=m["um_per_px"],
            dapi_channel=i_dapi, neuron_channel=i_pan, marker_channel=i_mk,
            subtype=st, marker_name=mk, replicate="",
            is_negative_control="yes" if re.search(r"\bNEG\b|NEGATIVE|NEGCTRL", rel, re.I) else "no",
            pan_marker="TUBB3" if pan_is_tubb3 else "MAP2",
            CHECK=";".join(flags), notes=""))

    cols = ["relpath", "filename", "use", "n_channels", "channel_names",
            "um_per_px", "dapi_channel", "neuron_channel", "marker_channel",
            "subtype", "marker_name", "replicate", "is_negative_control",
            "pan_marker", "CHECK", "notes"]
    with open(OUT, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader(); w.writerows(rows)

    from collections import Counter
    print(f"\nwrote {OUT}   ({len(rows)} images)\n")
    print("--- channel layouts found ---")
    for k, n in sorted(Counter(r["channel_names"] for r in rows).items()):
        print(f"  {n:4d}  {k or '(no channel names - TIFF)'}")
    print("\n--- rows needing your attention ---")
    for k, n in sorted(Counter(r["CHECK"] for r in rows).items()):
        if k: print(f"  {n:4d}  {k}")
    print(f"\nNow open samples.csv in Excel and fill in / check the columns.")
