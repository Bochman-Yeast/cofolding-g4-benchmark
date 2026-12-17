#!/usr/bin/env python3
"""
build_post_cutoff_set.py -- rebuild the post-cutoff G-quadruplex (G4) structure set.

PURPOSE
  Regenerate, from public RCSB PDB data, the candidate table and final retained set used for
  the AlphaFold 3 post-cutoff memorization comparison, and (optionally) compare the result with a
  previously saved candidate table.  The saved table is only READ, never modified.

METHOD (mirrors the manuscript Methods; every assumption not stated there is marked ASSUMPTION)
  1. SEARCH (RCSB Search API v2 + Data API GraphQL).
     a. All experimental entries with a DNA polymer entity, initial release > --after (default
        2021-09-30) and < --before (default 2026-12-01).
     b. Sequence pre-filter (ASSUMPTION; designed for recall, not taken from the saved script):
        keep an entry if one DNA entity has 5-80 nt, >= 8 G in total (G count x copies in the
        entry), contains 'GG', and has G-fraction >= 0.25.  All kept entries are downloaded.
        Keyword hits (title/keywords/citation containing quadruplex/G4/tetrad) are recorded as a
        diagnostic column (keyword_hit) but do not add entries by themselves.
     LIMITS: G4s with < 8 G per entity or G-fraction < 0.25, DNA chains > 80 nt (e.g. G4 inside a
     long construct), entries where the G4 is formed only with crystallographic symmetry mates,
     and entries not typed 'DNA' (DNA/RNA hybrids) are not found.  RCSB content changes over time.
  2. G-TETRAD DETECTION on the first model of each mmCIF (gemmi).  Guanine-like residues = polymer
     residues other than RNA 'G' that carry N1, N2, N7, N9, O6, C4, C1', O4'.  Directed Hoogsteen
     edge i->j if d(N1_i,O6_j) < 3.3 A AND d(N2_i,N7_j) < 3.5 A (--hbond-mode or: either criterion;
     exploratory only).  A tetrad is a directed 4-cycle.  Crystal-symmetry mates are NOT generated.
     Stacks (ASSUMPTION, chosen so that the saved stack rows are reproduced as far as possible):
     tetrads are linked if they contain sequence-consecutive guanines (same chain, residue number
     differing by 1) AND their centroids are <= 5.0 A apart with normals <= 40 deg, or if they share a
     guanine; stacks with < 2 tetrads are discarded.  Tracts = maximal runs of consecutive residue
     numbers within a chain among a stack's tetrad guanines; tract direction = sign of the projection
     of C1'(last) - C1'(first) on the stack axis (0 for one-residue tracts).
     Glycosidic chi = O4'-C1'-N9-C4; syn if -90 < chi < +90 deg (draft Methods; --syn-lo/--syn-hi).
     TWO topology readouts are always written:
        topology_chi  : syn fraction over all tetrad guanines: < 0.12 parallel; 0.12-0.38 hybrid; > 0.38 antiparallel
                        (the rule stated in the draft Methods; default for topology_calc)
        topology_dirs : strand-direction readout: all non-zero tract directions equal -> parallel;
                        2:2 -> antiparallel; 3:1 -> hybrid  (the rule the SAVED table was found to follow)
     --label-source chi|dirs chooses which one feeds topology_calc / topology_final.
     mol = unimolecular / bimolecular / tetramolecular by the number of chains contributing tracts.
     complex_flag (ASSUMPTION, inferred from the saved table): >= 2 one-residue tracts in the stack;
     complex stacks get topology_calc empty and topology_final 'unresolved' (no manual review is done here).
  3. REDUNDANCY FILTER.  A stack is removed if its chain sequence has >= 90 % identity to any
     benchmark sequence (--bench) or to any pre-cutoff RCSB DNA entity (experimental, 12-80 nt,
     release <= --after).  Identity = identical positions in a global alignment (Biopython, match +1,
     mismatch 0, gap open -1, gap extend -0.5) divided by max(query length, target length); the best of the 10
     highest-scoring targets is used.  CALIBRATED ASSUMPTION: the original scoring scheme was not saved; these
     values were chosen on 50 randomly drawn saved sequences because they best reproduced the saved identity values.
  4. FINAL SET (ASSUMPTION inferred from the saved AF3 per-locus table): retained rows that are
     unimolecular and not complex, one entry per unique sequence (lowest PDB ID kept).
  5. Cross-check against the primary paper: keyword scan of the entry title, citation title and the
     PubMed abstract (NCBI E-utilities) for propeller/parallel, basket/chair/antiparallel,
     hybrid/(3+1).  Annotation only; it never changes topology_final.

INPUTS (command line)
  --bench CSV     benchmark table with a 'Sequence' column (g4bench_raw.csv)
  --saved CSV     (optional) saved candidate table, compared but never modified
  --saved-final CSV (optional) AF3 per-locus table with set == A_postcutoff (final 49 IDs)
  --after / --before   release window (exclusive)
  --label-source chi|dirs   readout used for topology_calc (default chi = draft Methods)
  --n1o6/--n2n7 (3.3/3.5 A), --hbond-mode and|or, --stack-mode adjacent|geometric|both, --min-tetrads (2)
  --syn-lo/--syn-hi    chi window counted as syn (default -90/+90 as in the draft Methods)
OUTPUTS (in --out)
  regenerated_candidates.csv   one row per (entry, stack)
  regenerated_final_set.csv    final retained set
  compare_entry_level.csv, compare_row_level.csv, compare_summary.txt   (if --saved given)
  run_log.txt                  header + summary printed at run time
RANDOMNESS: none in this pipeline; --seed is accepted and set for reproducibility of any future use.

Usage:
  python build_post_cutoff_set.py --bench g4bench_raw.csv --saved post_cutoff_g4_set.csv \
      --saved-final af3_bareG4_per_locus_chi.csv --out out --cache cif_cache
"""
import argparse, concurrent.futures as cf, gzip, io, itertools, math, os, random, re, sys, time, platform
import numpy as np, pandas as pd, requests

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPHQL = "https://data.rcsb.org/graphql"
FILES = "https://files.rcsb.org/download/{}.cif.gz"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
N1_O6, N2_N7 = 3.3, 3.5
SYN_LO, SYN_HI = 0.12, 0.38
HB_MODE = 'and'      # 'and': both N1-O6 and N2-N7 criteria; 'or': either
STACK_MODE = 'both'  # 'adjacent': tetrads linked by sequence-consecutive guanines; 'geometric': centroid/normal proximity; 'both': adjacent AND geometric
MIN_TET = 2
STACK_DIST = 5.0     # A, centroid distance for geometric stacking
SYN_WIN = (-90.0, 90.0)   # glycosidic chi window for 'syn' (draft Methods: -90..+90 deg)
ID_CUT = 0.90

def chunk(l, n): return [l[i:i + n] for i in range(0, len(l), n)]

def http(method, url, tries=4, **kw):
    for k in range(tries):
        try:
            r = requests.request(method, url, timeout=180, **kw)
            if r.status_code in (200, 204): return r
            if r.status_code in (429, 500, 502, 503, 504): time.sleep(2 * (k + 1)); continue
            r.raise_for_status()
        except requests.RequestException:
            if k == tries - 1: raise
            time.sleep(2 * (k + 1))
    raise RuntimeError("failed " + url)

# ------------------------------------------------------------------ 1. search
def term(attr, op, val, service="text"):
    return {"type": "terminal", "service": service, "parameters": {"attribute": attr, "operator": op, "value": val}}

def search(nodes, ret="entry"):
    out, start = [], 0
    while True:
        body = {"query": {"type": "group", "logical_operator": "and", "nodes": nodes}, "return_type": ret,
                "request_options": {"paginate": {"start": start, "rows": 1000}, "results_content_type": ["experimental"]}}
        r = http("POST", SEARCH, json=body)
        if r.status_code == 204: break
        j = r.json(); out += [h["identifier"] for h in j["result_set"]]; start += 1000
        if start >= j["total_count"]: break
    return out

QE = """query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id struct{title}
 rcsb_accession_info{initial_release_date} exptl{method}
 rcsb_entry_info{resolution_combined polymer_entity_count_protein deposited_model_count}
 rcsb_primary_citation{title pdbx_database_id_DOI pdbx_database_id_PubMed}
 polymer_entities{rcsb_id entity_poly{pdbx_seq_one_letter_code_can rcsb_entity_polymer_type rcsb_sample_sequence_length}
 rcsb_polymer_entity{pdbx_number_of_molecules} rcsb_polymer_entity_container_identifiers{auth_asym_ids}}}}"""
QP = """query($ids:[String!]!){polymer_entities(entity_ids:$ids){rcsb_id entity_poly{pdbx_seq_one_letter_code_can}}}"""

def gql(query, ids, key):
    r = http("POST", GRAPHQL, json={"query": query, "variables": {"ids": ids}})
    return r.json()["data"][key]

def fetch_entries(ids):
    with cf.ThreadPoolExecutor(6) as ex:
        return [e for part in ex.map(lambda c: gql(QE, c, "entries"), chunk(ids, 100)) for e in part if e]

def seq_prefilter(e):
    for pe in e["polymer_entities"]:
        ep = pe["entity_poly"]
        if ep["rcsb_entity_polymer_type"] != "DNA": continue
        s = ep["pdbx_seq_one_letter_code_can"]; n = pe["rcsb_polymer_entity"]["pdbx_number_of_molecules"] or 1
        if 5 <= len(s) <= 80 and s.count("G") * n >= 8 and "GG" in s and s.count("G") / len(s) >= 0.25: return True
    return False

def keyword_hits(after, before):
    dnode = [term("rcsb_accession_info.initial_release_date", "greater", after + "T23:59:59Z"),
             term("rcsb_accession_info.initial_release_date", "less", before + "T00:00:00Z")]
    hits = set()
    for attr in ["struct.title", "struct_keywords.text", "struct_keywords.pdbx_keywords", "citation.title"]:
        for w in ["quadruplex", "G4", "G-quadruplex", "tetrad", "G-tetrad"]:
            hits |= set(search(dnode + [term(attr, "contains_phrase", w)]))
    return hits

def precutoff_corpus(after):
    nodes = [term("rcsb_accession_info.initial_release_date", "less_or_equal", after + "T23:59:59Z"),
             term("entity_poly.rcsb_entity_polymer_type", "exact_match", "DNA"),
             term("entity_poly.rcsb_sample_sequence_length", "range", {"from": 12, "to": 80, "include_lower": True, "include_upper": True})]
    ents = search(nodes, "polymer_entity")
    with cf.ThreadPoolExecutor(6) as ex:
        res = [e for part in ex.map(lambda c: gql(QP, c, "polymer_entities"), chunk(ents, 150)) for e in part if e]
    seqs = sorted({e["entity_poly"]["pdbx_seq_one_letter_code_can"].replace("\n", "") for e in res})
    return len(ents), seqs

# ------------------------------------------------------------------ 2. geometry
def download(pid, cache):
    path = os.path.join(cache, pid + ".cif.gz")
    if not (os.path.exists(path) and os.path.getsize(path) > 100):
        r = http("GET", FILES.format(pid))
        with open(path, "wb") as f: f.write(r.content)
    return path

GUA_ATOMS = ["N1", "N2", "N7", "N9", "O6", "C4", "C1'", "O4'"]

def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n; w = b2 - np.dot(b2, b1n) * b1n
    return math.degrees(math.atan2(np.dot(np.cross(b1n, v), w), np.dot(v, w)))

def one_letter(gemmi, name):
    t = gemmi.find_tabulated_residue(name)
    if t is not None and t.one_letter_code != " ":
        return t.one_letter_code.upper()
    return "X"

def analyse_structure(path, mi=0):
    import gemmi
    st = gemmi.read_structure(path); st.setup_entities()
    model = st[mi]
    G = []  # guanine records
    chain_seq = {}
    for ch in model:
        s = []
        for res in ch:
            if res.entity_type != gemmi.EntityType.Polymer: continue
            t = gemmi.find_tabulated_residue(res.name)
            if t is not None and t.is_amino_acid(): continue
            s.append(one_letter(gemmi, res.name))
            if res.name == "G": continue  # RNA guanosine
            at = {a: res.find_atom(a, "*") for a in GUA_ATOMS}
            if any(v is None for v in at.values()): continue
            xyz = {a: np.array(v.pos.tolist()) for a, v in at.items()}
            G.append(dict(chain=ch.name, num=res.seqid.num, icode=res.seqid.icode.strip(), name=res.name, xyz=xyz,
                          chi=dihedral(xyz["O4'"], xyz["C1'"], xyz["N9"], xyz["C4"])))
        if s: chain_seq[ch.name] = "".join(s)
    n = len(G)
    if n < 4: return [], chain_seq, None
    N1 = np.array([g["xyz"]["N1"] for g in G]); O6 = np.array([g["xyz"]["O6"] for g in G])
    N2 = np.array([g["xyz"]["N2"] for g in G]); N7 = np.array([g["xyz"]["N7"] for g in G])
    d1 = np.linalg.norm(N1[:, None] - O6[None], axis=2); d2 = np.linalg.norm(N2[:, None] - N7[None], axis=2)
    A = ((d1 < N1_O6) & (d2 < N2_N7)) if HB_MODE == 'and' else ((d1 < N1_O6) | (d2 < N2_N7)); np.fill_diagonal(A, False)
    out = {i: list(np.where(A[i])[0]) for i in range(n)}
    tets = {}
    for i in range(n):
        for j in out[i]:
            for k in out[j]:
                if k == i: continue
                for l in out[k]:
                    if l in (i, j) or i not in out[l]: continue
                    fs = frozenset((i, j, k, l))
                    if fs not in tets:
                        # canonical rotation starting at lowest (chain,num) residue
                        cyc = [i, j, k, l]; key = lambda x: (G[x]["chain"], G[x]["num"], G[x]["icode"])
                        s0 = min(range(4), key=lambda x: key(cyc[x])); tets[fs] = cyc[s0:] + cyc[:s0]
    if not tets: return [], chain_seq, None
    T = []
    for fs, cyc in tets.items():
        pts = np.array([G[x]["xyz"]["N1"] for x in cyc]); c = pts.mean(0)
        nrm = np.linalg.svd(pts - c)[2][-1]
        T.append(dict(cyc=cyc, c=c, n=nrm, fs=fs))
    # stacks.  STACK_MODE 'adjacent' (default): two tetrads are in the same stack if they share a guanine or contain
    # sequence-consecutive guanines (same chain, residue numbers differing by 1), i.e. they are linked through a G-tract.
    # 'both': adjacent AND geometric.  'geometric': centroid distance <= 5.0 A and normal angle <= 40 deg, or shared guanine.
    parent = list(range(len(T)))
    def find(x):
        while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for a, b in itertools.combinations(range(len(T)), 2):
        ang = math.degrees(math.acos(min(1, abs(np.dot(T[a]["n"], T[b]["n"])))))
        geo = (np.linalg.norm(T[a]["c"] - T[b]["c"]) <= STACK_DIST and ang <= 40)
        if STACK_MODE == "geometric":
            link = geo
        else:
            ka = {(G[x]["chain"], G[x]["num"]) for x in T[a]["cyc"]}
            kb = {(G[x]["chain"], G[x]["num"]) for x in T[b]["cyc"]}
            link = any((c, k + 1) in ka for c, k in kb) or any((c, k + 1) in kb for c, k in ka)
            if STACK_MODE == "both": link = link and geo
        if link or (T[a]["fs"] & T[b]["fs"]): parent[find(a)] = find(b)
    groups = {}
    for i in range(len(T)): groups.setdefault(find(i), []).append(i)
    stacks = []
    for members in groups.values():
        tl = [T[m] for m in members]
        ref = tl[0]["n"]
        normals = np.array([t["n"] if np.dot(t["n"], ref) >= 0 else -t["n"] for t in tl])
        axis = normals.mean(0); axis /= np.linalg.norm(axis)
        order = sorted(range(len(tl)), key=lambda x: np.dot(tl[x]["c"], axis))
        tl = [tl[x] for x in order]
        gset = sorted({g for t in tl for g in t["cyc"]}, key=lambda x: (G[x]["chain"], G[x]["num"], G[x]["icode"]))
        chi_str = " | ".join("".join("s" if SYN_WIN[0] < G[g]["chi"] < SYN_WIN[1] else "a" for g in t["cyc"]) for t in tl)
        chis = [[G[g]["chi"] for g in t["cyc"]] for t in tl]
        nsyn = chi_str.count("s"); ng = chi_str.count("s") + chi_str.count("a")
        # tracts
        tracts, dirs = [], []
        bychain = {}
        for g in gset: bychain.setdefault(G[g]["chain"], []).append(g)
        for chn, gl in bychain.items():
            gl = sorted(gl, key=lambda x: (G[x]["num"], G[x]["icode"])); run = [gl[0]]
            for g in gl[1:]:
                if G[g]["num"] - G[run[-1]]["num"] == 1: run.append(g)
                else: tracts.append((chn, run)); run = [g]
            tracts.append((chn, run))
        for chn, run in tracts:
            if len(run) == 1: dirs.append(0)
            else:
                dv = np.dot(axis, G[run[-1]]["xyz"]["C1'"] - G[run[0]]["xyz"]["C1'"]); dirs.append(int(np.sign(dv)))
        stacks.append(dict(chis=chis, ntet=len(tl), chains=sorted({G[g]["chain"] for g in gset}), chi=chi_str, syn_frac=nsyn / ng,
                           tracts=";".join(f"{c}:{G[r[0]]['num']}-{G[r[-1]]['num']}" for c, r in tracts), dirs=dirs,
                           ntracts=len(tracts), n_zero_tracts=sum(1 for x in dirs if x == 0),
                           first_chain=sorted({G[g]['chain'] for g in gset})[0], first_num=G[gset[0]]["num"]))
    stacks = [x for x in stacks if x["ntet"] >= MIN_TET]
    stacks.sort(key=lambda s: (-s["ntet"], s["first_chain"], s["first_num"]))
    return stacks, chain_seq, None

def topo_from_dirs(dirs):
    """Strand-direction readout: all non-zero tract directions equal -> parallel; 2:2 -> antiparallel; 3:1 -> hybrid."""
    v = [x for x in dirs if x != 0]
    if len(v) < 2: return None
    up = sum(1 for x in v if x > 0); dn = len(v) - up
    if up == 0 or dn == 0: return "parallel"
    return "antiparallel" if up == dn else "hybrid"

def topo_from_syn(f):
    return "parallel" if f < SYN_LO else ("hybrid" if f <= SYN_HI else "antiparallel")

# ------------------------------------------------------------------ 3. identity
def make_aligner():
    """Global alignment, match +1, mismatch 0, gap open -1, gap extend -0.5.  CALIBRATED: the original scoring scheme was not
    saved; these values were chosen on a random sample of 50 saved sequences because they reproduced the saved identity
    values best (see verification report).  Identity = identical positions / max(len(query), len(target))."""
    from Bio import Align
    al = Align.PairwiseAligner(); al.mode = "global"
    al.match_score, al.mismatch_score, al.open_gap_score, al.extend_gap_score = 1, 0, -1, -0.5
    return al

def best_identity(al, q, targets, top=10):
    """Rank all targets by alignment score, then compute identity for the `top` best (approximation to the max)."""
    sc = np.array([al.score(q, t) for t in targets]); best = (0.0, "")
    for i in np.argsort(-sc, kind="stable")[:top]:
        try: a = al.align(q, targets[i])[0]
        except Exception: continue
        mt = 0
        for (s1, e1), (s2, e2) in zip(*a.aligned):
            mt += sum(q[s1 + k] == targets[i][s2 + k] for k in range(e1 - s1))
        ident = mt / max(len(q), len(targets[i]))
        if ident > best[0]: best = (ident, targets[i])
    return best

# ------------------------------------------------------------------ paper cross-check
TOPO_TERMS = [("parallel", r"(?<!anti)(?<!anti-)\bparallel|propeller"), ("antiparallel", r"anti-?parallel|basket|chair"),
              ("hybrid", r"hybrid|\(3\s?\+\s?1\)|3\+1|mixed")]
def text_claims(txt):
    t = (txt or "").lower(); found = []
    for lab, pat in TOPO_TERMS:
        if re.search(pat, t): found.append(lab)
    return found

def fetch_abstracts(pmids):
    out = {}
    for c in chunk(sorted(p for p in pmids if p), 100):
        try:
            r = http("GET", EUTILS, params={"db": "pubmed", "id": ",".join(map(str, c)), "retmode": "xml", "rettype": "abstract"})
            import xml.etree.ElementTree as ET
            for art in ET.fromstring(r.content).iter("PubmedArticle"):
                pm = art.findtext(".//PMID"); out[pm] = " ".join("".join(x.itertext()) for x in art.iter("AbstractText"))
        except Exception as e:
            print("abstract fetch failed:", e, file=sys.stderr)
        time.sleep(0.4)
    return out

# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bench", required=True); ap.add_argument("--saved"); ap.add_argument("--saved-final")
    ap.add_argument("--after", default="2021-09-30"); ap.add_argument("--before", default="2026-12-01")
    ap.add_argument("--out", default="out"); ap.add_argument("--cache", default="cif_cache")
    ap.add_argument("--syn-lo", type=float, default=-90.0); ap.add_argument("--syn-hi", type=float, default=90.0)
    ap.add_argument("--label-source", choices=["chi", "dirs"], default="chi",
                    help="which readout defines topology_calc/topology_final: glycosidic-chi syn fraction (draft Methods, default) "
                         "or strand-direction readout (what the saved table was found to use)")
    ap.add_argument("--n1o6", type=float, default=3.3); ap.add_argument("--n2n7", type=float, default=3.5)
    ap.add_argument("--hbond-mode", choices=["and", "or"], default="and"); ap.add_argument("--stack-mode", choices=["adjacent", "geometric", "both"], default="both")
    ap.add_argument("--min-tetrads", type=int, default=2)
    ap.add_argument("--threads", type=int, default=8); ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--max-entries", type=int, default=0, help="debug only: cap number of downloaded entries")
    a = ap.parse_args()
    random.seed(a.seed); np.random.seed(a.seed)
    global SYN_WIN, N1_O6, N2_N7, HB_MODE, STACK_MODE, MIN_TET
    SYN_WIN = (a.syn_lo, a.syn_hi); N1_O6, N2_N7, HB_MODE, STACK_MODE, MIN_TET = a.n1o6, a.n2n7, a.hbond_mode, a.stack_mode, a.min_tetrads
    os.makedirs(a.out, exist_ok=True); os.makedirs(a.cache, exist_ok=True)
    import gemmi, Bio
    log = io.StringIO()
    def P(*x):
        s = " ".join(str(i) for i in x); print(s); log.write(s + "\n")
    P("# build_post_cutoff_set.py run", time.strftime("%Y-%m-%d %H:%M:%S"))
    P("python", platform.python_version(), "| numpy", np.__version__, "| pandas", pd.__version__, "| gemmi", gemmi.__version__,
      "| biopython", Bio.__version__, "| requests", requests.__version__)
    P("inputs: bench =", os.path.basename(a.bench), "| saved =", a.saved and os.path.basename(a.saved),
      "| saved-final =", a.saved_final and os.path.basename(a.saved_final), "| window: >", a.after, "and <", a.before)
    P("outputs in:", a.out, "| syn window (deg): (%g, %g)" % SYN_WIN, "| tetrad N1-O6 <", N1_O6, "N2-N7 <", N2_N7, "| syn-fraction cut-offs", SYN_LO, SYN_HI)

    # 1. search
    dn = [term("rcsb_accession_info.initial_release_date", "greater", a.after + "T23:59:59Z"),
          term("rcsb_accession_info.initial_release_date", "less", a.before + "T00:00:00Z"),
          term("entity_poly.rcsb_entity_polymer_type", "exact_match", "DNA")]
    ids = search(dn); P("DNA-containing experimental entries in window:", len(ids))
    E = fetch_entries(ids)
    cand = [e for e in E if seq_prefilter(e)]; P("entries passing sequence pre-filter:", len(cand))
    kw = keyword_hits(a.after, a.before); P("keyword-hit entries (diagnostic):", len(kw),
        "| of which not passing pre-filter:", len(kw - {e['rcsb_id'] for e in cand}))
    meta = {e["rcsb_id"]: e for e in cand}
    # chain -> entity canonical one-letter sequence (modified residues mapped to parent, as in pdbx_seq_one_letter_code_can)
    canon = {e["rcsb_id"]: {c: pe["entity_poly"]["pdbx_seq_one_letter_code_can"].replace("\n", "")
                            for pe in e["polymer_entities"] if pe["entity_poly"]["rcsb_entity_polymer_type"] == "DNA"
                            for c in (pe["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"] or [])} for e in cand}
    pids = sorted(meta)
    if a.max_entries: pids = pids[:a.max_entries]
    # 2. download + geometry
    def work(pid):
        try:
            return pid, analyse_structure(download(pid, a.cache)), None
        except Exception as ex:
            return pid, None, repr(ex)
    rows, failed = [], []
    with cf.ThreadPoolExecutor(a.threads) as ex:
        for pid, res, err in ex.map(work, pids):
            if err: failed.append((pid, err)); continue
            stacks, cseq, _ = res; e = meta[pid]
            for si, s in enumerate(stacks):
                nch = len(s["chains"]); mol = {1: "unimolecular", 2: "bimolecular", 4: "tetramolecular"}.get(nch, f"{nch}-chain")
                comp = s["n_zero_tracts"] >= 2
                seq = canon.get(pid, {}).get(s["chains"][0]) or cseq.get(s["chains"][0], "")
                ri = (e["rcsb_entry_info"] or {})
                rows.append(dict(pdb_id=pid, stack=si, mol=mol, ntet=s["ntet"], chains=",".join(s["chains"]), ntracts=s["ntracts"],
                                 n_zero_tracts=s["n_zero_tracts"], complex_flag=comp, dirs=str(s["dirs"]), chi=s["chi"],
                                 syn_frac=round(s["syn_frac"], 4), chi_deg=";".join(",".join(f"{c:.0f}" for c in t) for t in s["chis"]), tracts=s["tracts"], seq=seq, seq_len=len(seq),
                                 topology_chi=None if comp else topo_from_syn(s["syn_frac"]),
                                 topology_dirs=None if comp else topo_from_dirs(s["dirs"]),
                                 release_date=e["rcsb_accession_info"]["initial_release_date"][:10],
                                 method=(e["exptl"] or [{}])[0].get("method"),
                                 resolution=(ri.get("resolution_combined") or [None])[0], nmodels=ri.get("deposited_model_count"),
                                 has_protein=(ri.get("polymer_entity_count_protein") or 0) > 0,
                                 doi=(e["rcsb_primary_citation"] or {}).get("pdbx_database_id_DOI"),
                                 pmid=(e["rcsb_primary_citation"] or {}).get("pdbx_database_id_PubMed"),
                                 pub_title=(e["rcsb_primary_citation"] or {}).get("title"), entry_title=e["struct"]["title"],
                                 keyword_hit=pid in kw))
    P("entries analysed:", len(pids) - len(failed), "| failed:", len(failed), failed[:5])
    df = pd.DataFrame(rows)
    # keep stacks (>=1 tetrad by definition) ; topology_final
    df["topology_calc"] = df["topology_chi"] if a.label_source == "chi" else df["topology_dirs"]
    df["topology_final"] = df.topology_calc.fillna("unresolved")
    P("entries with >=1 tetrad:", df.pdb_id.nunique(), "| stack rows:", len(df))

    # 3. redundancy
    bench = pd.read_csv(a.bench); bseq = sorted(set(bench.Sequence.astype(str).str.upper().str.replace("U", "T")))
    n_ent, pre = precutoff_corpus(a.after); P(f"pre-cutoff corpus: {n_ent} DNA entities, {len(pre)} unique sequences; benchmark: {len(bseq)} sequences")
    al = make_aligner(); cache = {}
    for s in df.seq.unique():
        cache[s] = (best_identity(al, s, bseq)[0], best_identity(al, s, pre)[0]) if s else (0.0, 0.0)
    df["id_bench"] = df.seq.map(lambda s: cache[s][0]); df["id_pre"] = df.seq.map(lambda s: cache[s][1])
    def reason(r):
        out = []
        if r.id_bench >= ID_CUT: out.append(">=90% id to g4bench")
        if r.id_pre >= ID_CUT: out.append(">=90% id to pre-cutoff PDB seq")
        return "; ".join(out) or None
    df["exclusion_reason"] = df.apply(reason, axis=1); df["retained"] = df.exclusion_reason.isna()

    # cross-check with paper text (annotation only; retained rows)
    ab = fetch_abstracts(set(df[df.retained].pmid.dropna().astype(int).astype(str)))
    def paper(r):
        if not r.retained: return pd.Series([None, None])
        txt = " ".join([str(r.pub_title or ""), str(r.entry_title or ""), ab.get(str(int(r.pmid)) if pd.notna(r.pmid) else "", "")])
        c = text_claims(txt)
        claim = "/".join(c) if c else None
        if not c: cc = "no_topology_text"
        elif r.topology_final in c: cc = "agree" if len(c) == 1 else "consistent_multiple_terms"
        else: cc = "DISAGREE"
        return pd.Series([claim, cc])
    df[["paper_claim", "crosscheck"]] = df.apply(paper, axis=1)

    # 4. final set
    fin = df[df.retained & (df["mol"] == "unimolecular") & (~df.complex_flag)].sort_values(["pdb_id", "stack"])
    fin = fin.drop_duplicates("seq", keep="first")
    df["final_set"] = df.set_index(["pdb_id", "stack"]).index.isin(fin.set_index(["pdb_id", "stack"]).index)
    df.to_csv(os.path.join(a.out, "regenerated_candidates.csv"), index=False)
    fin = df[df.final_set]; fin.to_csv(os.path.join(a.out, "regenerated_final_set.csv"), index=False)
    P(f"\nREGENERATED: candidate stack rows {len(df)} ({df.pdb_id.nunique()} entries); retained rows {int(df.retained.sum())};"
      f" final set n = {len(fin)}")
    P("final topology (label source=%s):" % a.label_source, fin.topology_final.value_counts().to_dict(),
      "| chi readout:", fin.topology_chi.value_counts().to_dict(), "| strand-direction readout:", fin.topology_dirs.value_counts().to_dict(), "| method:", fin.method.value_counts().to_dict())

    # 5. comparison with saved table (read only)
    if a.saved:
        sv = pd.read_csv(a.saved)
        sfin = None
        if a.saved_final:
            apl = pd.read_csv(a.saved_final); apl = apl[apl["set"] == "A_postcutoff"]
            sfin = set(apl.job.str.extract(r"A_pdb(\w{4})_")[0])
        se, re_ = set(sv.pdb_id), set(df.pdb_id)
        L = []
        L.append(f"saved candidate rows {len(sv)} / entries {len(se)}; regenerated rows {len(df)} / entries {len(re_)}")
        L.append(f"entries recovered {len(se & re_)}; missed {len(se - re_)}; extra {len(re_ - se)}")
        L.append("missed: " + ",".join(sorted(se - re_)))
        L.append("extra: " + ",".join(sorted(re_ - se)))
        ent = pd.DataFrame({"pdb_id": sorted(se | re_)})
        ent["in_saved"] = ent.pdb_id.isin(se); ent["in_regenerated"] = ent.pdb_id.isin(re_)
        ent["status"] = np.where(ent.in_saved & ent.in_regenerated, "recovered", np.where(ent.in_saved, "missed", "extra"))
        sret = set(sv[sv.retained].pdb_id); rret = set(df[df.retained].pdb_id)
        ent["saved_retained"] = ent.pdb_id.isin(sret); ent["regen_retained"] = ent.pdb_id.isin(rret)
        ent["saved_final"] = ent.pdb_id.isin(sfin) if sfin is not None else np.nan
        ent["regen_final"] = ent.pdb_id.isin(set(fin.pdb_id))
        ent.to_csv(os.path.join(a.out, "compare_entry_level.csv"), index=False)
        # row level: match on (pdb_id, tracts)
        m = sv.merge(df, on=["pdb_id", "tracts"], how="outer", suffixes=("_saved", "_regen"), indicator=True)
        m.to_csv(os.path.join(a.out, "compare_row_level.csv"), index=False)
        canon = lambda c: " | ".join(sorted("".join(sorted(t)) for t in str(c).split(" | ")))
        m["chi_canon_saved"] = m.chi_saved.map(canon); m["chi_canon_regen"] = m.chi_regen.map(canon)
        m.to_csv(os.path.join(a.out, "compare_row_level.csv"), index=False)
        both = m[m._merge == "both"]
        L.append(f"stack rows matched on (pdb_id, tracts): {len(both)} of saved {len(sv)}; saved-only {int((m._merge=='left_only').sum())}; regenerated-only {int((m._merge=='right_only').sum())}")
        for c in ["mol", "ntet", "chi", "chi_canon", "ntracts", "complex_flag", "topology_calc", "retained", "seq"]:
            x, y = both[c + "_saved"], both[c + "_regen"]
            L.append(f"  matched rows: {c} identical {int(((x == y) | (x.isna() & y.isna())).sum())}/{len(both)}")
        L.append(f"  retained: saved {int(sv.retained.sum())} rows / {len(sret)} entries; regenerated {int(df.retained.sum())} rows / {len(rret)} entries")
        for rd in ["topology_chi", "topology_dirs"]:
            x, y = both["topology_calc_saved"], both[rd]
            L.append(f"  matched rows: saved topology_calc == regenerated {rd}: {int(((x == y) | (x.isna() & y.isna())).sum())}/{len(both)}")
        for k, (sa, sb) in {"id_bench": ("id_bench_saved", "id_bench_regen"), "id_pre": ("id_pre_saved", "id_pre_regen")}.items():
            r = np.corrcoef(both[sa], both[sb])[0, 1]
            agree = ((both[sa] >= ID_CUT) == (both[sb] >= ID_CUT)).sum()
            L.append(f"  {k}: Pearson r {r:.3f}; mean abs diff {np.abs(both[sa]-both[sb]).mean():.3f}; >=0.90 decision agrees {int(agree)}/{len(both)}; exact equal {int((np.isclose(both[sa],both[sb],atol=0.002)).sum())}")
        if sfin is not None:
            rf = set(fin.pdb_id)
            L.append(f"FINAL SET: saved {len(sfin)}; regenerated {len(rf)}; shared {len(sfin & rf)}; saved-only {sorted(sfin - rf)}; regenerated-only {sorted(rf - sfin)}")
            sf = sv[sv.pdb_id.isin(sfin) & sv.retained & (sv["mol"] == "unimolecular") & (~sv.complex_flag)].drop_duplicates("seq")
            L.append(f"  saved-final composition from saved table (one row per sequence, lowest ID): {sf.topology_final.value_counts().to_dict()} {sf.method.value_counts().to_dict()}")
            # compare on shared representative sequences rather than IDs: sequence-level
            sseq = set(sv[sv.pdb_id.isin(sfin)].seq); rseq = set(fin.seq)
            L.append(f"  unique sequences: saved {len(sseq)}, regenerated {len(rseq)}, shared {len(sseq & rseq)}")
        txt = "\n".join(L); P("\nCOMPARISON WITH SAVED TABLE\n" + txt)
        open(os.path.join(a.out, "compare_summary.txt"), "w").write(txt + "\n")
    open(os.path.join(a.out, "run_log.txt"), "w").write(log.getvalue())

if __name__ == "__main__":
    main()
