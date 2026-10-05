import nd2, sys
from pathlib import Path
ROOT = Path("/Users/eg3568/Library/CloudStorage/Dropbox-NYULangoneHealth/"
            "Ernesto Gonzalez Stivala/Home/Microscope pictures/BFP-expression")
FOLDERS = ["Day15-VAChT-Jun25/NIL8", "Day 15_markers", "More Day 15 markers",
           "Neuronal markers/Day 15/NIL", "Neuronal markers/Day 9/NIL",
           "Day15-KOLF-Apr25", "Day15-KOLF-May25", "Day15-KOLF-NGN2-Apr25",
           "Passaging-exp/Counts", "Before-After-Sorting"]
for f in FOLDERS:
    p = ROOT / f
    files = sorted(p.glob("*.nd2"))
    print("=" * 70); print(f"### {f}   ({len(files)} files)")
    for g in files[:2]:
        try:
            with nd2.ND2File(str(g)) as im:
                names = [c.channel.name for c in im.metadata.channels]
                print(f"  {g.name[:45]:45s} {im.sizes}  {im.dtype}  {names}")
        except Exception as e:
            print(f"  {g.name[:45]:45s} ERROR: {e}")
