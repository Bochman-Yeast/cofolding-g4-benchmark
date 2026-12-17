#!/usr/bin/env python
"""memorization_control.py -- AF3 pre- vs post-cutoff topology accuracy vs sequence similarity to pre-cutoff PDB DNA.

Method: Biopython PairwiseAligner, local mode, match +1, mismatch -1, gap open -2, gap extend -1.
  identity(query) = matches in best local alignment / query length   ("max_id_query", primary)
  identity(short) = matches / min(query length, reference length)     ("max_id_short", saturates)
Reference: all unique DNA sequences 12-80 nt from experimental PDB polymer entities of type DNA, initial release
  <= 2021-09-30 (downloaded from RCSB Search + GraphQL APIs, cached). For a query the entries of its own PDB entry are
  excluded (pre-cutoff queries; post-cutoff entries are not in the reference by construction).
Queries: 70 PDB-labelled benchmark loci (A_cd, pdb_present=True; sequence and PDB id from benchmark 'Comments') and the 49 A_postcutoff loci
  (sequence from post-cutoff set csv).  'correct' = AF3 seed-1 top topology call == label.

INPUTS  (command line): --af3 per-locus table, --bench g4bench_raw.csv, --post post_cutoff_g4_set.csv, --release pdb_present_release_dates.csv
OUTPUTS (in --outdir): memorization_per_locus_regenerated.csv, memorization_stats_regenerated.csv, memorization_matching_pairs.csv,
        pdb_dna_reference_cache.tsv (reference cache; reused if present, delete to re-download)
Seeds: numpy RandomState(--seed, default 20240601) for bootstrap; alignments are deterministic.
Usage: python memorization_control.py --af3 A.csv --bench B.csv --post P.csv --release R.csv --outdir out [--workers 8]
"""
import argparse, os, sys, json, time, platform
import numpy as np, pandas as pd, requests
from multiprocessing import Pool
from Bio import Align
import Bio, scipy, statsmodels.api as sm
from scipy import stats

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GQL = "https://data.rcsb.org/graphql"
CUTOFF = "2021-09-30T00:00:00Z"

def header():
    print("=== memorization_control.py ===")
    print("python", sys.version.split()[0], "| numpy", np.__version__, "| pandas", pd.__version__, "| scipy", scipy.__version__,
          "| statsmodels", sm.__version__, "| biopython", Bio.__version__, "| requests", requests.__version__, "|", platform.platform())

# ---------------------------------------------------------------- reference download
def download_reference(cache):
    if os.path.exists(cache):
        print("using cached reference", cache); return pd.read_csv(cache, sep="\t", keep_default_na=False)
    q = {"query": {"type": "group", "logical_operator": "and", "nodes": [
        {"type": "terminal", "service": "text", "parameters": {"attribute": "entity_poly.rcsb_entity_polymer_type", "operator": "exact_match", "value": "DNA"}},
        {"type": "terminal", "service": "text", "parameters": {"attribute": "entity_poly.rcsb_sample_sequence_length", "operator": "range", "value": {"from": 12, "to": 80, "include_lower": True, "include_upper": True}}},
        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.initial_release_date", "operator": "less_or_equal", "value": CUTOFF}},
        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.structure_determination_methodology", "operator": "exact_match", "value": "experimental"}}]},
        "return_type": "polymer_entity", "request_options": {"return_all_hits": True}}
    r = requests.post(SEARCH, json=q, timeout=180); r.raise_for_status()
    ids = [h["identifier"] for h in r.json()["result_set"]]
    print("search hits (polymer entities):", len(ids))
    rows = []
    gq = """query($ids:[String!]!){polymer_entities(entity_ids:$ids){rcsb_id
      rcsb_polymer_entity_container_identifiers{entry_id}
      entity_poly{pdbx_seq_one_letter_code_can rcsb_entity_polymer_type}}}"""
    for i in range(0, len(ids), 400):
        for attempt in range(4):
            rr = requests.post(GQL, json={"query": gq, "variables": {"ids": ids[i:i+400]}}, timeout=180)
            if rr.status_code == 200 and "errors" not in rr.json(): break
            time.sleep(3)
        rr.raise_for_status()
        for e in rr.json()["data"]["polymer_entities"]:
            rows.append((e["rcsb_id"], e["rcsb_polymer_entity_container_identifiers"]["entry_id"],
                         e["entity_poly"]["rcsb_entity_polymer_type"], e["entity_poly"]["pdbx_seq_one_letter_code_can"].replace("\n", "")))
    df = pd.DataFrame(rows, columns=["entity", "entry", "type", "seq"])
    df.to_csv(cache, sep="\t", index=False); return df

# ---------------------------------------------------------------- alignment
_REF = None
def _init(ref):
    global _REF, _AL
    _REF = ref
    _AL = Align.PairwiseAligner(); _AL.mode = "local"
    _AL.match_score = 1; _AL.mismatch_score = -1
    _AL.open_gap_score = -2; _AL.extend_gap_score = -1

def _one(args):
    """args=(query_seq, own_entry). ref = list of (seq, frozenset(entries)). returns best identity per normaliser."""
    q, own = args
    lq = len(q); best_q = (-1, None, 0); best_s = (-1, None, 0)
    for s, entries, in _REF:
        if entries <= {own}:           # sequence only occurs in the query's own entry -> excluded
            continue
        ls = len(s)
        try:
            m = _AL.align(q, s)[0].counts().identities
        except IndexError:        # no positive-scoring local alignment
            m = 0
        idq = m / lq; ids = m / min(lq, ls)
        if idq > best_q[0]: best_q = (idq, sorted(entries - {own})[0], ls)
        if ids > best_s[0]: best_s = (ids, sorted(entries - {own})[0], ls)
    return best_q, best_s

# ---------------------------------------------------------------- statistics
def fisher(a, n1, b, n2):
    return stats.fisher_exact([[a, n1 - a], [b, n2 - b]])[1]

def logit(df, cols, label):
    X = sm.add_constant(df[cols].astype(float)); 
    try:
        f = sm.Logit(df["correct"].astype(float), X).fit(disp=0, maxiter=200)
        ci = np.exp(f.conf_int().loc["post"]); return dict(model=label, OR_post=np.exp(f.params["post"]), lo95=ci[0], hi95=ci[1], p=f.pvalues["post"], n=len(df))
    except Exception as ex:
        return dict(model=label, OR_post=np.nan, lo95=np.nan, hi95=np.nan, p=np.nan, n=len(df), note=str(ex)[:60])

def match_pairs(df, col, cal):
    """1:1 matching without replacement within label class: greedily take the globally closest pre/post pair with |d|<=cal (ties: job order)."""
    out = []
    for lab, g in df.groupby("label"):
        pr = g[g.post == 0]; po = g[g.post == 1]
        cand = sorted(((abs(x[col] - y[col]), i, j) for i, x in pr.iterrows() for j, y in po.iterrows() if abs(x[col] - y[col]) <= cal + 1e-12))
        up, uo = set(), set()
        for d, i, j in cand:
            if i in up or j in uo: continue
            up.add(i); uo.add(j); out.append((lab, i, j, d))
    return out

def match_pairs_opt(df, col, cal):
    """Sensitivity rule: maximum-cardinality, minimum-total-|difference| 1:1 matching within label class (Hungarian algorithm)."""
    from scipy.optimize import linear_sum_assignment
    out = []
    for lab, g in df.groupby("label"):
        pr = g[g.post == 0]; po = g[g.post == 1]
        if not len(pr) or not len(po): continue
        C = np.abs(pr[col].values[:, None] - po[col].values[None, :]); big = 1e3
        Cc = np.where(C <= cal + 1e-12, C, big); r, c = linear_sum_assignment(Cc)
        out += [(lab, pr.index[i], po.index[j], C[i, j]) for i, j in zip(r, c) if Cc[i, j] < big]
    return out

def analyse(d, tag, rng):
    R = []
    def add(**k): k["dataset"] = tag; R.append(k)
    pre, post = d[d.post == 0], d[d.post == 1]
    a, n1, b, n2 = int(pre.correct.sum()), len(pre), int(post.correct.sum()), len(post)
    add(quantity="acc_pre", value=f"{a}/{n1}"); add(quantity="acc_post", value=f"{b}/{n2}")
    add(quantity="fisher_P_all", value=fisher(a, n1, b, n2))
    npd = d[d.label != "parallel"]; pn, qn = npd[npd.post == 0], npd[npd.post == 1]
    add(quantity="nonparallel_pre", value=f"{int(pn.correct.sum())}/{len(pn)}"); add(quantity="nonparallel_post", value=f"{int(qn.correct.sum())}/{len(qn)}")
    add(quantity="fisher_P_nonparallel", value=fisher(int(pn.correct.sum()), len(pn), int(qn.correct.sum()), len(qn)))
    for c in ["max_id_query", "max_id_short"]:
        add(quantity=f"median_{c}_pre", value=pre[c].median()); add(quantity=f"median_{c}_post", value=post[c].median())
    add(quantity="n_post_id_query>=0.90", value=int((post.max_id_query >= 0.9).sum()))
    add(quantity="n_pre_id_query>=0.90", value=int((pre.max_id_query >= 0.9).sum()))
    lo = d[d.max_id_query < 0.9]
    p_, q_ = lo[lo.post == 0], lo[lo.post == 1]
    add(quantity="acc_pre_idq<0.90", value=f"{int(p_.correct.sum())}/{len(p_)}"); add(quantity="acc_post_idq<0.90", value=f"{int(q_.correct.sum())}/{len(q_)}")
    add(quantity="fisher_P_idq<0.90", value=fisher(int(p_.correct.sum()), len(p_), int(q_.correct.sum()), len(q_)))
    # logistic
    d = d.copy(); d["hyb"] = (d.label == "hybrid").astype(float); d["anti"] = (d.label == "antiparallel").astype(float)
    npd = d[d.label != "parallel"]
    LR = [logit(d, ["post"], "all: correct~post"), logit(d, ["post", "max_id_query"], "all: correct~post+max_id_query"),
          logit(d, ["post", "max_id_short"], "all: correct~post+max_id_short"),
          logit(npd, ["post"], "nonparallel: correct~post"), logit(npd, ["post", "max_id_query"], "nonparallel: correct~post+max_id_query"),
          logit(npd, ["post", "max_id_short"], "nonparallel: correct~post+max_id_short")]
    for r in LR:
        for k in ["OR_post", "lo95", "hi95", "p", "n"]: add(quantity=f"{r['model']} | {k}", value=r[k])
    # spearman
    for c in ["max_id_query", "max_id_short"]:
        s = stats.spearmanr(pn[c], pn.correct); add(quantity=f"spearman_{c}_vs_correct_pre_nonparallel", value=s[0]); add(quantity=f"spearman_P_{c}_pre_nonparallel", value=s[1])
        s = stats.spearmanr(d[c], d.correct); add(quantity=f"spearman_{c}_vs_correct_all", value=s[0])
    # matching
    pairs_out = []
    for c in ["max_id_query", "max_id_short"]:
        for rule, cal in [(rl, cl) for rl in ("match", "matchOpt") for cl in (0.02, 0.05, 0.1)]:
            pr = (match_pairs if rule == "match" else match_pairs_opt)(d, c, cal); n = len(pr)
            xc = np.array([d.loc[i, "correct"] for _, i, j, _ in pr]); yc = np.array([d.loc[j, "correct"] for _, i, j, _ in pr])
            po_only, pst_only = int(((xc == 1) & (yc == 0)).sum()), int(((xc == 0) & (yc == 1)).sum())
            mp = stats.binomtest(po_only, po_only + pst_only, 0.5).pvalue if po_only + pst_only else 1.0
            diffs = xc - yc; bs = [diffs[rng.randint(0, n, n)].mean() for _ in range(5000)] if n else [np.nan]
            k = f"{rule}[{c},cal={cal}]"
            add(quantity=k + " | n_pairs", value=n); add(quantity=k + " | acc_pre", value=xc.mean() if n else np.nan); add(quantity=k + " | acc_post", value=yc.mean() if n else np.nan)
            add(quantity=k + " | acc_diff", value=diffs.mean() if n else np.nan)
            add(quantity=k + " | pre_only_correct", value=po_only); add(quantity=k + " | post_only_correct", value=pst_only); add(quantity=k + " | mcnemar_exact_P", value=mp)
            add(quantity=k + " | boot_lo", value=np.percentile(bs, 2.5)); add(quantity=k + " | boot_hi", value=np.percentile(bs, 97.5))
            for lab, i, j, dd in pr: pairs_out.append(dict(dataset=tag, rule=rule, metric=c, caliper=cal, label=lab, pre_job=d.loc[i, "job"], post_job=d.loc[j, "job"], abs_diff=dd))
    return R, pairs_out

def main():
    ap = argparse.ArgumentParser()
    for k in ["af3", "bench", "post", "release"]: ap.add_argument("--" + k, required=True)
    ap.add_argument("--outdir", default="out"); ap.add_argument("--workers", type=int, default=8); ap.add_argument("--seed", type=int, default=20240601)
    ap.add_argument("--cache", default=None)
    ap.add_argument("--own_override", nargs="*", default=[], help="diagnostic only: JOB=PDBID to override the own-entry exclusion, e.g. A_cd0068=6V0L")
    A = ap.parse_args(); os.makedirs(A.outdir, exist_ok=True); header()
    for k in ["af3", "bench", "post", "release"]: print("input", k, A.__dict__[k])
    cache = A.cache or os.path.join(A.outdir, "pdb_dna_reference_cache.tsv")
    ref = download_reference(cache)
    ref = ref[ref.type == "DNA"]
    uniq = ref.groupby("seq").entry.apply(lambda s: frozenset(s)).reset_index()
    print(f"REFERENCE: {len(ref)} DNA entities (saved report: 11188), {ref.seq.nunique()} unique sequences (saved report: 6944), {ref.entry.nunique()} entries")
    reflist = [(s, e) for s, e in zip(uniq.seq, uniq.entry)]
    # ---- queries
    af = pd.read_csv(A.af3); bn = pd.read_csv(A.bench); po = pd.read_csv(A.post); rl = pd.read_csv(A.release)
    pre = af[(af.set == "A_cd") & (af.pdb_present)].copy()
    idx = pre.job.str.extract(r"A_cd(\d+)")[0].astype(int)
    pre["seq"] = idx.map(lambda i: bn.Sequence[i]); pre["own"] = idx.map(lambda i: bn.Comments[i]); pre["post"] = 0
    assert pre.own.isin(rl.pdb).all() and len(pre) == 70
    for o in A.own_override:
        j, p_ = o.split("="); pre.loc[pre.job == j, "own"] = p_; print("DIAGNOSTIC own-entry override", j, "->", p_)
    ps = af[af.set == "A_postcutoff"].copy(); ps["own"] = ps.job.str.extract(r"A_pdb(\w{4})_")[0]
    ps["seq"] = ps.own.map(po.drop_duplicates("pdb_id").set_index("pdb_id").seq); ps["post"] = 1
    assert ps.seq.notna().all() and len(ps) == 49
    q = pd.concat([pre, ps], ignore_index=True)
    q["correct"] = (q.seed1_top == q.label).astype(int); q["len"] = q.seq.str.len()
    q["release"] = q.own.map(rl.set_index("pdb").release)
    print("queries:", len(q), "pre", (q.post == 0).sum(), "post", (q.post == 1).sum())
    t = time.time()
    jobs = list(zip(q.seq, q.own)); res = None
    if A.workers > 1:
        try:
            with Pool(A.workers, initializer=_init, initargs=(reflist,)) as p:
                res = p.map(_one, jobs, chunksize=2)
        except (PermissionError, OSError) as ex:
            print("multiprocessing unavailable (%s); running serially" % ex)
    if res is None:
        _init(reflist); res = [_one(j) for j in jobs]
    print("alignments done in %.0fs" % (time.time() - t))
    q["max_id_query"] = [r[0][0] for r in res]; q["best_entry_query"] = [r[0][1] for r in res]
    q["max_id_short"] = [r[1][0] for r in res]; q["best_entry_short"] = [r[1][1] for r in res]
    q.drop(columns=["majority25", "best_of_25", "n_seed_calls", "ptm_best", "frac_par", "frac_nog4", "pdb_present", "tetrads"]).to_csv(
        os.path.join(A.outdir, "memorization_per_locus_regenerated.csv"), index=False)
    rng = np.random.RandomState(A.seed); R = []; PO = []
    sets = {"all70pre_49post": q, "excl_7MSV": q[q.own != "7MSV"]}
    for tag, d in sets.items():
        r, p_ = analyse(d.reset_index(drop=True), tag, rng); R += r; PO += p_
    pd.DataFrame(R).to_csv(os.path.join(A.outdir, "memorization_stats_regenerated.csv"), index=False)
    pd.DataFrame(PO).to_csv(os.path.join(A.outdir, "memorization_matching_pairs.csv"), index=False)
    print("wrote outputs to", A.outdir)

if __name__ == "__main__":
    main()
