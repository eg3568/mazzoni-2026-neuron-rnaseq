import sys, numpy as np, tifffile
from pathlib import Path

files = sorted(list(Path("images").glob("*.tif")) + list(Path("images").glob("*.tiff")))
if not files:
    sys.exit("No TIFFs found in ./images - copy one representative image there first")

for f in files[:3]:
    a = tifffile.imread(str(f))
    print("=" * 60)
    print("file   :", f.name)
    print("dtype  :", a.dtype, "  (uint16 = 16-bit, uint8 = 8-bit)")
    print("shape  :", a.shape)
    print("min/max:", a.min(), "/", a.max())
    if a.ndim == 3:
        ax = int(np.argmin(a.shape))
        print("channel axis:", ax, " -> n_channels =", a.shape[ax])
        for c in range(a.shape[ax]):
            ch = a[c] if ax == 0 else a[:, :, c]
            print(f"   ch{c}: mean={ch.mean():8.1f}  p99={np.percentile(ch,99):8.1f}  max={ch.max()}")
