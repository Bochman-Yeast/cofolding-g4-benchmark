#!/usr/bin/env python
"""compare_memorization.py -- compare regenerated memorization-control output with saved per-locus table and the draft/report values.
INPUTS: --regen_dir (output dir of memorization_control.py), --saved_per_locus (memorization_control_per_locus.csv)
OUTPUT: <regen_dir>/memorization_comparison.csv  (quantity, dataset, saved, regenerated, match)
Saved values are those stated in the draft / saved report (typed below, tolerance: counts exact, P/OR/rho +-0.0015 after rounding to the saved precision)."""
import argparse, os, numpy as np, pandas as pd, sys, scipy
ap = argparse.ArgumentParser(); ap.add_argument("--regen_dir", required=True); ap.add_argument("--saved_per_locus", required=True); A = ap.parse_args()
print("python", sys.version.split()[0], "pandas", pd.__version__, "numpy", np.__version__, "scipy", scipy.__version__)
S = pd.read_csv(os.path.join(A.regen_dir, "memorization_stats_regenerated.csv"), dtype=str)
L = pd.read_csv(os.path.join(A.regen_dir, "memorization_per_locus_regenerated.csv")); sv = pd.read_csv(A.saved_per_locus)
def g(ds, qn):
    r = S[(S.dataset == ds) & (S.quantity == qn)].value; return r.iloc[0] if len(r) else "NA"
rows = []
def cmpv(name, saved, ds, qn, tol=None, nd=3):
    v = g(ds, qn)
    try: ok = abs(float(v) - float(saved)) <= (tol if tol is not None else 0.5 * 10 ** -nd + 1e-9); vs = f"{float(v):.{nd}f}"
    except ValueError: ok = (str(v) == str(saved)); vs = v
    rows.append(dict(quantity=name, dataset=ds, saved=saved, regenerated=vs, match="yes" if ok else "no"))
D = "all70pre_49post"
for ds in [D, "excl_7MSV"]:
    pass
cmpv("accuracy pre", "51/70", D, "acc_pre"); cmpv("accuracy post", "26/49", D, "acc_post"); cmpv("Fisher P all", 0.033, D, "fisher_P_all")
cmpv("non-parallel pre", "11/30", D, "nonparallel_pre"); cmpv("non-parallel post", "2/25", D, "nonparallel_post"); cmpv("Fisher P non-parallel", 0.023, D, "fisher_P_nonparallel")
cmpv("logit non-parallel correct~post+id_query OR", 0.13, D, "nonparallel: correct~post+max_id_query | OR_post", nd=2)
cmpv("logit non-parallel correct~post+id_query P", 0.038, D, "nonparallel: correct~post+max_id_query | p")
cmpv("logit all correct~post+id_query OR", 0.447, D, "all: correct~post+max_id_query | OR_post")
cmpv("logit all correct~post+id_query P", 0.085, D, "all: correct~post+max_id_query | p")
cmpv("acc pre idq<0.90", "21/27", D, "acc_pre_idq<0.90"); cmpv("acc post idq<0.90", "24/46", D, "acc_post_idq<0.90"); cmpv("Fisher P idq<0.90", 0.045, D, "fisher_P_idq<0.90")
cmpv("Spearman id_query vs correct, pre non-parallel", -0.21, D, "spearman_max_id_query_vs_correct_pre_nonparallel", nd=2)
cmpv("median id_query pre", 0.950, D, "median_max_id_query_pre"); cmpv("median id_query post", 0.783, D, "median_max_id_query_post")
cmpv("median id_short pre", 1.000, D, "median_max_id_short_pre"); cmpv("median id_short post", 0.917, D, "median_max_id_short_post")
cmpv("n post id_query>=0.90", 3, D, "n_post_id_query>=0.90", nd=0)
saved_match = {("max_id_query",0.02):(20,.800,.650,4,1,.375),("max_id_query",0.05):(29,.793,.655,4,0,.125),("max_id_query",0.1):(37,.811,.649,7,1,.070),
               ("max_id_short",0.02):(29,.690,.586,4,1,.375),("max_id_short",0.05):(35,.686,.571,5,1,.219),("max_id_short",0.1):(48,.729,.521,10,0,.002)}
for rule, (c, cal), (n, ap_, apo, po, pst, p) in [(r_, kk, vv) for r_ in ("match", "matchOpt") for kk, vv in saved_match.items()]:
    k = f"{rule}[{c},cal={cal}]"
    cmpv(f"{k} n_pairs", n, D, k + " | n_pairs", nd=0); cmpv(f"{k} acc_pre", ap_, D, k + " | acc_pre"); cmpv(f"{k} acc_post", apo, D, k + " | acc_post")
    cmpv(f"{k} pre_only", po, D, k + " | pre_only_correct", nd=0); cmpv(f"{k} post_only", pst, D, k + " | post_only_correct", nd=0); cmpv(f"{k} McNemar P", p, D, k + " | mcnemar_exact_P")
out = pd.DataFrame(rows)
# per-locus
m = L.merge(sv, on="job", suffixes=("", "_sv"))
for c, cs in [("max_id_query", "max_id_query_sv"), ("max_id_short", "max_id_short_sv")]:
    d = (m[c] - m[cs]).abs(); exact = (d < 1e-6).sum()
    out.loc[len(out)] = dict(quantity=f"per-locus {c}: loci equal to saved (|d|<1e-6) of {len(m)}", dataset=D, saved=len(m), regenerated=int(exact), match="yes" if exact == len(m) else "no")
    out.loc[len(out)] = dict(quantity=f"per-locus {c}: max |difference|", dataset=D, saved="0", regenerated=f"{d.max():.4f}", match="yes" if d.max() < 1e-6 else "no")
m["dq"] = m.max_id_query - m.max_id_query_sv
m.loc[m.dq.abs() > 1e-6, ["job", "own", "post", "len", "max_id_query", "max_id_query_sv", "best_entry_query", "best_pdb_query", "max_id_short", "max_id_short_sv"]].to_csv(
    os.path.join(A.regen_dir, "memorization_per_locus_differences.csv"), index=False)
# 7MSV with/without
for ds in ["excl_7MSV"]:
    for qn in ["acc_pre", "acc_post", "fisher_P_all", "nonparallel_pre", "fisher_P_nonparallel", "median_max_id_query_pre", "acc_pre_idq<0.90", "fisher_P_idq<0.90",
               "nonparallel: correct~post+max_id_query | OR_post", "nonparallel: correct~post+max_id_query | p", "all: correct~post+max_id_query | OR_post", "all: correct~post+max_id_query | p",
               "spearman_max_id_query_vs_correct_pre_nonparallel"]:
        out.loc[len(out)] = dict(quantity="[no 7MSV] " + qn, dataset=ds, saved="(with 7MSV) " + g(D, qn)[:7], regenerated=g(ds, qn)[:7], match="n/a")
out.to_csv(os.path.join(A.regen_dir, "memorization_comparison.csv"), index=False)
pd.set_option("display.width", 250, "display.max_colwidth", 90, "display.max_rows", 200); print(out.to_string(index=False))
