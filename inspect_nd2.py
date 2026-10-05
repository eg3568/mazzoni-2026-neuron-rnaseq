import sys
from pathlib import Path
import numpy as np
import nd2

files = sorted(Path("images").glob("*.nd2"))
if not files:
    sys.exit("No .nd2 files found in ./images")

for f in files[:3]:
    print("=" * 72)
    print("file :", f.name)
    with nd2.ND2File(str(f)) as img:
        print("sizes      :", img.sizes)
        print("shape      :", img.shape)
        print("dtype      :", img.dtype)
        try:
            print("voxel size :", img.voxel_size())
        except Exception:
            pass
        try:
            print("n series/points:", img.sizes.get("P", 1))
        except Exception:
            pass
        print("CHANNEL NAMES:")
        try:
            for i, c in enumerate(img.metadata.channels):
                nm = c.channel.name
                em = getattr(c.channel, "emissionLambdaNm", "?")
                print(f"   ch{i}: name = {nm!r}   emission = {em} nm")
        except Exception as e:
            print("   (channel metadata unavailable:", e, ")")
        a = img.asarray()
    a = np.squeeze(a)
    print("array shape:", a.shape, " dtype:", a.dtype)
    if a.ndim == 3 and min(a.shape) <= 8:
        ax = int(np.argmin(a.shape))
        mx = np.iinfo(a.dtype).max
        for c in range(a.shape[ax]):
            ch = a[c] if ax == 0 else a[:, :, c]
            print(f"   ch{c}: mean={ch.mean():9.1f}  p50={np.percentile(ch,50):9.1f}  "
                  f"p99={np.percentile(ch,99):9.1f}  max={ch.max():6d}  "
                  f"saturated={100*(ch==mx).mean():.3f}%")
    else:
        print("   (multi-dimensional - send me the 'sizes' line above)")
