import sys, platform
print("python  :", sys.version.split()[0], "|", platform.machine())

import numpy, scipy, pandas, tifffile, skimage, matplotlib
print("numpy   :", numpy.__version__)
print("scipy   :", scipy.__version__)
print("pandas  :", pandas.__version__)
print("tifffile:", tifffile.__version__)
print("skimage :", skimage.__version__)

import torch
print("torch   :", torch.__version__)
print("MPS available (M2 GPU):", torch.backends.mps.is_available())

import cellpose
ver = getattr(cellpose, "version", "unknown")
print("cellpose:", ver)

major = str(ver).split(".")[0]
if major == "3":
    from cellpose import models
    assert hasattr(models, "Cellpose"), "legacy API missing"
    print("API check: OK  (models.Cellpose + model_type available)")
else:
    print("API check: WARNING - expected cellpose 3.x, got", ver)
