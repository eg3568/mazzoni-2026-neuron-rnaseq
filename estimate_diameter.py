import numpy as np, nd2, torch, pandas as pd
from pathlib import Path
from cellpose import models

IMG = Path("images")
df = pd.read_csv("samples.csv").fillna("")
df = df[df.use.astype(str).str.lower()=="yes"]
sub = df.groupby(["folder","pan_marker"]).head(3)

dev = torch.device("mps") if torch.backends.mps.is_available() else torch.device("cpu")
print("device:", dev)
m = models.Cellpose(model_type="cyto2", gpu=(dev.type!="cpu"), device=dev)

rows=[]
for _, r in sub.iterrows():
    f = IMG / str(r["relpath"])
    if not f.exists():
        print("MISSING:", r["relpath"]); continue
    a = np.squeeze(nd2.imread(str(f)))
    if a.ndim==3 and int(np.argmin(a.shape))!=0:
        a = np.moveaxis(a, int(np.argmin(a.shape)), 0)
    ch = a[int(r["neuron_channel"])].astype(np.float32)
    lo,hi = np.percentile(ch,[1,99])
    img01 = np.clip((ch-lo)/(hi-lo),0,1)
    masks,_,_,diams = m.eval([img01], diameter=None, channels=[0,0],
                             cellprob_threshold=-1.0, flow_threshold=0.4)
    d = float(np.ravel(diams)[0]); um = d*float(r["um_per_px"])
    rows.append(um)
    print(f"{str(r['filename'])[:38]:38s} {r['pan_marker']:5s} "
          f"d={d:5.1f}px = {um:4.1f}um  n={int(masks[0].max())}")

if rows:
    print(f"\nMEDIAN = {np.median(rows):.1f} um   <-- use as --soma_um")
