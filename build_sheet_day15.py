#!/usr/bin/env python3
"""Build a PRE-FILLED sample sheet for the Day-15 Layout-A folders."""
import csv, re, sys
from pathlib import Path
import nd2

ROOT = Path("/Users/eg3568/Library/CloudStorage/Dropbox-NYULangoneHealth/"
            "Ernesto Gonzalez Stivala/Home/Microscope pictures/BFP-expression")

FOLDERS = ["Day15-VAChT-Jun25", "More Day 15 markers", "Day_15_NEG-group",
           "Day15-KOLF-Apr25", "Day15-KOLF-May25", "Day15-KOLF-NGN2-Apr25"]

def subtype(s):
    t = s.upper()
    if re.search(r'NIL-?8', t):            return "iBFCN"
    if "NIP" in t:                         return "iOMN"
    if re.search(r'\bAD\b|AD-|ASCL|DLX', t): return "iIN"
    if "NIL" in t:                         return "iSMN"
    if "NGN" in t:                         return "iN"
    return ""

def marker(s):
    t = s.upper()
    if "VGLUT" in t or "VGLUT1" in t or "VGLUT2" in t: return "vGLUT1"
    if "GAD" in t:                                     return "GAD65_67"
    if "TRKA" in t:                                    return "TrkA"
    if "PHOX2B" in t:                                  return "PHOX2B"
    if "HB9" in t:                                     return "HB9"
    if "MAP2" in t or "TUBB3" in t:                    return "MAP2_only"
    return ""

rows = []
for fol in FOLDERS:
    p = ROOT / fol
    if not p.exists():
        print("MISSING FOLDER:", fol); continue
    for f in sorted(p.rglob("*.nd2")):
        if "/Discard/" in str(f): continue
        rel = str(f.relative_to(ROOT))
        name = f.name
        try:
            with nd2.ND2File(str(f)) as im:
                chans = [c.channel.name for c in im.metadata.channels]
                vx = round(im.voxel_size().x, 5)
                nC = im.sizes.get("C", 1)
        except Exception as e:
            chans, vx, nC = [f"ERROR {e}"], "", ""

        tubb = "TUBB3" if re.search(r'tubb3', name, re.I) else "MAP2"
        if tubb == "TUBB3":                      # <marker>647-Tubb3488
            pan_ch, mk_ch = "GFP", "CY5"
        else:                                    # May25 convention
            pan_ch, mk_ch = "CY5", "GFP"

        neg = "yes" if re.search(r'\bNEG\b|NEG-|NegativeControl|NegCtrl', rel, re.I) else "no"
        mag = (re.search(r'(\d+)x', name, re.I).group(1) + "x"
               if re.search(r'(\d+)x', name, re.I) else "")

        flags = []
        if nC == 4: flags.append("4ch-check-which-is-which")
        if name.count("_") and re.search(r'[A-Z0-9]+-[A-Za-z0-9]+_[A-Z0-9]+-', name):
            flags.append("two-labels-in-filename")
        if not subtype(name) and not subtype(rel): flags.append("subtype-unclear")
        if not marker(name): flags.append("marker-unclear")

        rows.append(dict(
            relpath=rel, folder=fol, filename=name,
            n_channels=nC, channels="|".join(chans), um_per_px=vx, magnification=mag,
            background="KOLF2.1J" if "KOLF" in fol else "VAChT-Cre-tdTomato",
            subtype=subtype(name) or subtype(rel),
            marker=marker(name),
            panneuronal=tubb, panneuronal_channel=pan_ch, marker_channel=mk_ch,
            is_negative_control=neg, replicate="", field="",
            needs_check=";".join(flags), notes=""))

cols = list(rows[0].keys())
with open("sheet_day15.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader(); w.writerows(rows)

print(f"\nwrote sheet_day15.csv  ({len(rows)} files)\n")
from collections import Counter
print("--- per folder ---")
for k, n in sorted(Counter(r["folder"] for r in rows).items()): print(f"  {n:4d}  {k}")
print("--- channel layouts ---")
for k, n in sorted(Counter(r["channels"] for r in rows).items()): print(f"  {n:4d}  {k}")
print("--- subtype x marker ---")
for k, n in sorted(Counter((r["subtype"], r["marker"]) for r in rows).items()):
    print(f"  {n:4d}  {k[0] or '?':6s} {k[1] or '?'}")
print("--- needs_check ---")
for k, n in sorted(Counter(r["needs_check"] for r in rows).items()):
    if k: print(f"  {n:4d}  {k}")
