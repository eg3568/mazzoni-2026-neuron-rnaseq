#!/usr/bin/env python3
"""
STEP 3 of 3.  Applies a marker threshold to results/per_soma.csv and writes
the final percentages.

  python 3_score.py --sweep     show % positive across a range of thresholds
  python 3_score.py             apply thresholds.csv and write final results
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd

OUT = Path("results")


def main(a):
    soma = pd.read_csv(OUT / "per_soma.csv").fillna({"marker_name": "",
                                                     "replicate": "", "subtype": ""})
    field = pd.read_csv(OUT / "per_field.csv")
    soma = soma[~soma.marker_name.isin(["", "NONE"])]

    if a.sweep:
        grid = np.round(np.arange(a.sweep_from, a.sweep_to + 1e-9, a.sweep_step), 3)
        rows = []
        for mk, g in soma.groupby("marker_name"):
            rows.append({"marker_name": mk, "n_soma": len(g),
                         **{f"{t:g}": round(100 * (g[a.metric] > t).mean(), 1)
                            for t in grid}})
        print(f"\n% of somata scored POSITIVE at each '{a.metric}' threshold\n")
        print(pd.DataFrame(rows).set_index("marker_name").to_string())
        print("\nAlso compare against your negative controls:")
        neg = soma[soma.is_negative_control.astype(str).str.lower() == "yes"]
        if neg.empty:
            print("  (no negative-control rows found)")
        else:
            print(neg.groupby("marker_name")[a.metric]
                  .describe(percentiles=[.5, .95, .99]).round(2).to_string())
        print("\nWrite your chosen values into thresholds.csv, then run without --sweep.")
        return

    tp = Path(a.thresholds)
    if not tp.exists():
        pd.DataFrame({"marker_name": sorted(soma.marker_name.unique()),
                      "threshold": 2.0}).to_csv(tp, index=False)
        print(f"created {tp} with a placeholder of 2.0 for every marker.\n"
              f"Edit it, then run this script again.")
        return
    thr = dict(pd.read_csv(tp).values)
    missing = [m for m in soma.marker_name.unique() if m not in thr]
    if missing: raise SystemExit(f"no threshold in {tp} for: {missing}")

    soma["positive"] = soma.apply(lambda r: r[a.metric] > thr[r.marker_name], axis=1)

    pf = (soma.groupby(["relpath", "subtype", "marker_name", "replicate",
                        "is_negative_control"], dropna=False)["positive"]
          .agg(n_positive="sum", n_soma="count").reset_index())
    pf["pct_positive"] = (100 * pf.n_positive / pf.n_soma).round(2)

    rep = (pf.groupby(["subtype", "marker_name", "replicate"], dropna=False)
           .agg(pct_positive=("pct_positive", "mean"),
                n_fields=("pct_positive", "size"),
                total_soma=("n_soma", "sum")).round(2).reset_index())

    summ = (rep.groupby(["subtype", "marker_name"], dropna=False)
            .agg(mean_pct=("pct_positive", "mean"), sd=("pct_positive", "std"),
                 n_replicates=("pct_positive", "size"),
                 total_soma=("total_soma", "sum")).round(1).reset_index())

    eff_rep = (field.groupby(["subtype", "replicate"], dropna=False)
               .agg(pct=("pct_efficiency", "mean")).reset_index())
    eff = (eff_rep.groupby("subtype", dropna=False)
           .agg(mean_pct=("pct", "mean"), sd=("pct", "std"),
                n_replicates=("pct", "size")).round(1).reset_index())

    for name, d in (("per_field_marker", pf), ("per_replicate_marker", rep),
                    ("SUMMARY_marker", summ), ("SUMMARY_efficiency", eff)):
        d.to_csv(OUT / f"{name}.csv", index=False)
    try:
        with pd.ExcelWriter(OUT / "FINAL_RESULTS.xlsx", engine="openpyxl") as xl:
            summ.to_excel(xl, "SUMMARY_marker", index=False)
            eff.to_excel(xl, "SUMMARY_efficiency", index=False)
            rep.to_excel(xl, "per_replicate", index=False)
            pf.to_excel(xl, "per_field", index=False)
            pd.read_csv(tp).to_excel(xl, "thresholds_used", index=False)
        print(f"wrote {OUT/'FINAL_RESULTS.xlsx'}")
    except Exception as e:
        print(f"(Excel export failed: {e} - CSVs still written)")

    print(f"\nmetric = {a.metric}   thresholds = {thr}")
    print("\n=== MARKER-POSITIVE % (mean of replicates) ===")
    print(summ.to_string(index=False))
    print("\n=== DIFFERENTIATION EFFICIENCY % (neuron+/DAPI+) ===")
    print(eff.to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--thresholds", default="thresholds.csv")
    p.add_argument("--metric", choices=["snr", "mean_raw"], default="snr")
    p.add_argument("--sweep", action="store_true")
    p.add_argument("--sweep_from", type=float, default=1.0)
    p.add_argument("--sweep_to", type=float, default=4.0)
    p.add_argument("--sweep_step", type=float, default=0.25)
    main(p.parse_args())
