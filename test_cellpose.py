import numpy as np, torch
from cellpose import models
dev = torch.device("mps") if torch.backends.mps.is_available() else torch.device("cpu")
print("device:", dev)
m = models.Cellpose(model_type="cyto2", gpu=(dev.type!="cpu"), device=dev)
img = np.random.rand(256, 256).astype(np.float32)
masks, flows, styles, diams = m.eval([img], diameter=25, channels=[0,0],
                                     cellprob_threshold=-1.0, flow_threshold=0.4)
print("SUCCESS - returned", len(masks), "mask array, shape", masks[0].shape)
