import nd2, sys
from pathlib import Path
ROOT = Path()
FOLDERS = []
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
