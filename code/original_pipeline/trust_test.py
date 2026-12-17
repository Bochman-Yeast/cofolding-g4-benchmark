#!/usr/bin/env python3
"""trust_test.py - protein-G4 mutant-vs-wild-type "trust test" for AF3 (and any model with the same score schema).

Question the code answers (it draws NO conclusion by itself): does a model's GLOBAL chain-pair ipTM change, or its LOCAL
interface-PAE change at the mutated residues, separate panel mutants labelled disruptive from neutral/control mutants, and does either
beat a trivial contact-count / proximity baseline?

INPUT  --scores   per-sample interface scores (run_scoring.py output, interface_scores.csv). One row per (slurm_id, construct, seed, sample,
                  matched_construct). Rows with matched_construct == '' are a construct scored on its OWN mutated residues; rows of a
                  reference (WT) with matched_construct == <mutant> are the WT scored on THAT mutant's residue set (required: the WT local PAE must be
                  computed on the same residues as the mutant, not on the union set stored in the manifest).
       --manifest construct_manifest.csv (construct, entry_id, base_wt_name, mutation, mutation_class)
       --panel    panel.csv (label cross-check only; labels used for the test come from manifest mutation_class, which is panel-derived)
OUTPUT --out-dir  complexes_eligible.csv, per_mutant_stats.csv, auc_summary.csv, label_check.csv, duplicates_check.csv, trust_test_log.txt
USAGE  python trust_test.py --scores interface_scores.csv --manifest construct_manifest.csv --panel panel.csv --out-dir results/
       python trust_test.py --selftest                       (synthetic data with a known injected effect; checks the statistics code)
       python trust_test.py ... --surrogate-ref Q81D,...    DRY-RUN ONLY: use named non-WT constructs as stand-in references. Output goes to
                                                            <out-dir>/SURROGATE_* and carries no biological meaning.
Design (all choices are arguments or constants below):
 * unit of replication: seed. Samples within one AF3 seed share MSA/trunk and are not independent, so the PRIMARY test uses per-seed means
   (Mann-Whitney U, mutant vs reference). A sample-level test is reported as sensitivity (anti-conservative).
 * duplicated runs: the same (construct, seed, sample) can exist under several slurm ids; they are collapsed (mean) before any test, and
   duplicates_check.csv reports whether they were identical. They are NOT counted as independent replicates.
 * predictors (higher = more disruptive): d_iptm = ref - mut chain-pair ipTM; d_localpae = mut - ref mean PAE(mutated-residue tokens <-> NA tokens);
   d_contacts = ref - mut protein-NA atom-pair contacts (<cutoff A); d_rescontacts likewise for residues; prox = -(ref sidechain min distance
   of mutated residues to NA) i.e. closer in the reference = more likely disruptive (a structure-only baseline).
 * effect sizes: Cliff's delta and Hedges g (seed level and sample level), per-metric BH-FDR over all tested mutants.
 * ROC/AUC: mutant level. Score per mutant = standardised effect (Hedges g, sample level, sign so that + = disruptive-like). Also raw mean deltas.
   AUC CI = stratified bootstrap over mutants; AUC difference (metric - baseline) bootstrap CI; permutation p for AUC vs 0.5.
 * labels: DISRUPTIVE / NEUTRAL sets below; every other class is excluded from AUC (still gets per-mutant stats).
"""
import argparse, os, sys, json, itertools
import numpy as np, pandas as pd
from scipy import stats

DISRUPTIVE = {'interface_binding_deficient'}
NEUTRAL = {'crystal_contact_control_retains_binding','distal_control_retains_binding','distal_control_increased_binding',
           'distal_or_contact_control_retains_binding','matched_control_retains_binding','interface_retains_binding',
           'interface_retains_binding_redundant_site','control'}
# excluded on purpose (panel_notes caveats 3,4): modest-loss, partial, retains_function, function/catalytic controls (binding not assayed), disease variants
SENS_DISRUPTIVE = DISRUPTIVE | {'interface_modest_loss'}   # sensitivity analysis
METRICS = {  # name: (column, sign so that + = disruptive-like when delta = mut - ref)
    'iptm': ('chain_pair_iptm_mean', -1), 'localpae': ('local_pae_mean', +1),
    'contacts': ('n_contacts_atom_pairs', -1), 'rescontacts': ('n_prot_residues_in_contact', -1)}
KEYCOLS = ['construct','matched_construct','seed','sample']

def log(msg, fh=None):
    print(msg); 
    if fh: fh.write(msg+'\n')

def label_of(cls, sens=False):
    d = SENS_DISRUPTIVE if sens else DISRUPTIVE
    return 'disruptive' if cls in d else ('neutral' if cls in NEUTRAL else 'excluded')

def hedges_g(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float); a, b = a[~np.isnan(a)], b[~np.isnan(b)]
    na, nb = len(a), len(b)
    if na < 2 or nb < 2: return np.nan
    sp = np.sqrt(((na-1)*a.var(ddof=1)+(nb-1)*b.var(ddof=1))/(na+nb-2))
    if sp == 0: return 0.0 if a.mean() == b.mean() else np.sign(a.mean()-b.mean())*np.inf
    return (a.mean()-b.mean())/sp*(1-3/(4*(na+nb)-9))

def cliffs_delta(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float); a, b = a[~np.isnan(a)], b[~np.isnan(b)]
    if len(a) == 0 or len(b) == 0: return np.nan
    return float((np.sign(a[:,None]-b[None,:])).mean())

def mwu(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float); a, b = a[~np.isnan(a)], b[~np.isnan(b)]
    if len(a) < 2 or len(b) < 2: return np.nan
    if np.ptp(np.concatenate([a, b])) == 0: return 1.0
    return float(stats.mannwhitneyu(a, b, alternative='two-sided', method='auto').pvalue)

def bh(p):
    p = np.asarray(p, float); out = np.full_like(p, np.nan); ok = ~np.isnan(p); n = ok.sum()
    if n == 0: return out
    pv = p[ok]; o = np.argsort(pv); r = pv[o]*n/(np.arange(1, n+1)); r = np.minimum.accumulate(r[::-1])[::-1]
    q = np.empty(n); q[o] = np.minimum(r, 1); out[ok] = q; return out

def auc(score, y):
    """AUC of score for y==1 (ties 0.5). NaN if a class is empty."""
    score, y = np.asarray(score, float), np.asarray(y, int); ok = ~np.isnan(score); score, y = score[ok], y[ok]
    p, n = score[y == 1], score[y == 0]
    if len(p) == 0 or len(n) == 0: return np.nan
    return float(((p[:,None] > n[None,:]).sum()+0.5*(p[:,None] == n[None,:]).sum())/(len(p)*len(n)))

def boot_auc(score, y, nb=2000, seed=0):
    rng = np.random.default_rng(seed); score, y = np.asarray(score, float), np.asarray(y, int)
    ok = ~np.isnan(score); score, y = score[ok], y[ok]; pi, ni = np.where(y == 1)[0], np.where(y == 0)[0]
    if len(pi) < 2 or len(ni) < 2: return (np.nan, np.nan)
    v = []
    for _ in range(nb):
        i = np.concatenate([rng.choice(pi, len(pi)), rng.choice(ni, len(ni))]); v.append(auc(score[i], y[i]))
    return tuple(np.nanpercentile(v, [2.5, 97.5]))

def boot_auc_diff(s1, s2, y, nb=2000, seed=1):
    rng = np.random.default_rng(seed); s1, s2, y = (np.asarray(x, float) for x in (s1, s2, y)); y = y.astype(int)
    ok = ~(np.isnan(s1) | np.isnan(s2)); s1, s2, y = s1[ok], s2[ok], y[ok]; pi, ni = np.where(y == 1)[0], np.where(y == 0)[0]
    if len(pi) < 2 or len(ni) < 2: return np.nan, (np.nan, np.nan)
    d0 = auc(s1, y)-auc(s2, y); v = []
    for _ in range(nb):
        i = np.concatenate([rng.choice(pi, len(pi)), rng.choice(ni, len(ni))]); v.append(auc(s1[i], y[i])-auc(s2[i], y[i]))
    return d0, tuple(np.nanpercentile(v, [2.5, 97.5]))

def perm_p_auc(score, y, nperm=5000, seed=2):
    rng = np.random.default_rng(seed); score, y = np.asarray(score, float), np.asarray(y, int); ok = ~np.isnan(score); score, y = score[ok], y[ok]
    a0 = auc(score, y)
    if np.isnan(a0): return np.nan
    v = np.array([abs(auc(score, rng.permutation(y))-0.5) for _ in range(nperm)])
    return float((1+(v >= abs(a0-0.5)).sum())/(1+nperm))

def collapse(scores, fh=None):
    """Collapse duplicate slurm-id runs of identical (construct, matched_construct, seed, sample); return (collapsed df, duplicates report)."""
    s = scores[scores.status == 'ok'].copy() if 'status' in scores else scores.copy()
    s['matched_construct'] = s.get('matched_construct', pd.Series('', index=s.index)).fillna('')
    num = [c for _, (c, _) in METRICS.items()]+['mut_sidechain_min_dist_to_na','mut_min_dist_to_na','iptm','ptm','ranking_score','local_pae_prot_to_na','local_pae_na_to_prot']
    num = [c for c in num if c in s.columns]
    g = s.groupby(KEYCOLS)
    rep = g.agg(n_runs=('slurm_id', 'nunique') if 'slurm_id' in s else ('seed', 'size'),
                max_abs_diff_iptm=('chain_pair_iptm_mean', lambda x: float(np.ptp(x))),
                max_abs_diff_contacts=('n_contacts_atom_pairs', lambda x: float(np.ptp(x)))).reset_index()
    dup = rep[rep.n_runs > 1]
    dsum = dup.groupby('construct').agg(n_seed_samples_duplicated=('seed', 'size'), mean_n_runs=('n_runs', 'mean'),
                                        max_iptm_diff=('max_abs_diff_iptm', 'max'), max_contact_diff=('max_abs_diff_contacts', 'max')).reset_index()
    meta = [c for c in ('entry_id', 'mutation', 'mutation_class', 'has_clash') if c in s.columns]
    out = g[num].mean().join(g[meta].first()).reset_index()
    out['n_runs'] = rep.n_runs.values
    return out, dsum

def seed_means(df, col):
    return df.groupby('seed')[col].mean().values

def per_mutant_stats(S, man, ref_of, fh=None):
    rows = []
    for mut, ref in ref_of.items():
        m_own = S[(S.construct == mut) & (S.matched_construct == '')]
        r_all = S[S.construct == ref]
        r_match = r_all[r_all.matched_construct == mut]      # reference scored on the mutant's residue set
        r_own = r_all[r_all.matched_construct == '']
        info = man.loc[mut]; row = dict(entry_id=info.entry_id, mutant=mut, reference=ref, mutation=info.mutation, mutation_class=info.mutation_class,
                                        label=label_of(info.mutation_class), label_sens=label_of(info.mutation_class, True),
                                        n_samples_mut=len(m_own), n_seeds_mut=m_own.seed.nunique(), n_samples_ref=len(r_own), n_seeds_ref=r_own.seed.nunique(),
                                        local_residue_set='mutated indices' if m_own.get('local_pae_mean', pd.Series(dtype=float)).notna().any() else 'none (deletion/unmapped): local metrics NaN')
        for name, (col, sign) in METRICS.items():
            local = name == 'localpae'
            R = r_match if local else r_own          # global/contact metrics: reference own rows (independent of residue set)
            a, b = m_own[col].values, R[col].values
            if len(R) == 0 and local: row[f'{name}_note'] = 'no matched reference rows'
            row[f'{name}_mut_mean'], row[f'{name}_ref_mean'] = np.nanmean(a) if len(a) else np.nan, np.nanmean(b) if len(b) else np.nan
            row[f'{name}_delta'] = sign*(row[f'{name}_mut_mean']-row[f'{name}_ref_mean'])   # + = disruptive-like
            ma, mb = (seed_means(m_own, col) if len(a) else np.array([])), (seed_means(R, col) if len(b) else np.array([]))
            row[f'{name}_p_seed'] = mwu(ma, mb); row[f'{name}_p_sample'] = mwu(a, b)
            row[f'{name}_cliff_seed'] = sign*cliffs_delta(ma, mb); row[f'{name}_cliff_sample'] = sign*cliffs_delta(a, b)
            row[f'{name}_g_sample'] = sign*hedges_g(a, b); row[f'{name}_g_seed'] = sign*hedges_g(ma, mb)
        # structure-only proximity baseline from the reference model (own-residue rows of the reference scored on the mutant's residues)
        pd_ = r_match['mut_sidechain_min_dist_to_na'].mean() if len(r_match) else np.nan
        row['prox_ref_sidechain_min_dist'] = pd_; row['prox_score'] = -pd_ if not np.isnan(pd_) else np.nan
        rows.append(row)
    R = pd.DataFrame(rows)
    for name in METRICS:
        R[f'{name}_q_seed'] = bh(R[f'{name}_p_seed'].values); R[f'{name}_q_sample'] = bh(R[f'{name}_p_sample'].values)
    return R

def auc_tables(R, fh=None, nboot=2000, nperm=5000):
    out = []
    preds = {'iptm': 'iptm_g_sample', 'localpae': 'localpae_g_sample', 'contacts': 'contacts_g_sample', 'rescontacts': 'rescontacts_g_sample',
             'proximity_baseline': 'prox_score'}
    rawp = {'iptm': 'iptm_delta', 'localpae': 'localpae_delta', 'contacts': 'contacts_delta', 'rescontacts': 'rescontacts_delta'}
    for lab_col, lab in (('label', 'primary'), ('label_sens', 'sens_modest_as_disruptive')):
        sub = R[R[lab_col] != 'excluded']; y = (sub[lab_col] == 'disruptive').astype(int).values
        scopes = [('ALL_COMPLEXES_pooled', sub, y)]+[(f'complex_{e}', sub[sub.entry_id == e], (sub[sub.entry_id == e][lab_col] == 'disruptive').astype(int).values) for e in sorted(sub.entry_id.unique())]
        for scope, d, yy in scopes:
            npos, nneg = int(yy.sum()), int((1-yy).sum())
            for pname, pc in list(preds.items())+[(k+'_rawdelta', v) for k, v in rawp.items()]:
                if pc not in d: continue
                sc = d[pc].values.astype(float); sc = np.where(np.isinf(sc), np.nan, sc)
                a = auc(sc, yy) if (npos and nneg) else np.nan
                ci = boot_auc(sc, yy, nboot) if scope.startswith('ALL') else (np.nan, np.nan)
                pp = perm_p_auc(sc, yy, nperm) if (scope.startswith('ALL') and npos >= 2 and nneg >= 2) else np.nan
                out.append(dict(labels=lab, scope=scope, predictor=pname, n_disruptive=npos, n_neutral=nneg, n_scored=int((~np.isnan(sc)).sum()), AUC=a,
                                AUC_ci_lo=ci[0], AUC_ci_hi=ci[1], perm_p=pp,
                                note='' if (npos >= 2 and nneg >= 2) else 'fewer than 2 mutants in a class: AUC unstable/undefined'))
            if scope.startswith('ALL'):
                for a_, b_ in (('iptm', 'localpae'), ('localpae', 'proximity_baseline'), ('iptm', 'proximity_baseline'), ('localpae', 'contacts'), ('iptm', 'contacts')):
                    d0, ci = boot_auc_diff(d[preds[a_]].values, d[preds[b_]].values, yy, nboot)
                    out.append(dict(labels=lab, scope=scope, predictor=f'AUC_diff {a_} - {b_}', n_disruptive=npos, n_neutral=nneg, AUC=d0, AUC_ci_lo=ci[0], AUC_ci_hi=ci[1]))
    return pd.DataFrame(out)

def concordance(R):
    rows = []
    for scope, d in [('ALL', R)]+[(e, R[R.entry_id == e]) for e in sorted(R.entry_id.unique())]:
        d = d[['iptm_g_sample', 'localpae_g_sample', 'contacts_g_sample']].replace([np.inf, -np.inf], np.nan).dropna()
        if len(d) >= 4:
            r1, p1 = stats.spearmanr(d.iptm_g_sample, d.localpae_g_sample); r2, p2 = stats.spearmanr(d.iptm_g_sample, d.contacts_g_sample)
            rows.append(dict(scope=scope, n=len(d), spearman_iptm_vs_localpae=r1, p1=p1, spearman_iptm_vs_contacts=r2, p2=p2))
        else: rows.append(dict(scope=scope, n=len(d), note='n<4'))
    return pd.DataFrame(rows)

def run(scores, man, panel, out, surrogate=None, nboot=2000, nperm=5000):
    os.makedirs(out, exist_ok=True); fh = open(os.path.join(out, 'trust_test_log.txt'), 'w')
    S, dsum = collapse(scores, fh); dsum.to_csv(os.path.join(out, 'duplicates_check.csv'), index=False)
    log(f'rows after collapse: {len(S)}; constructs with duplicated slurm runs: {len(dsum)}', fh)
    man = man.set_index('construct') if 'construct' in man.columns else man
    finished = set(S.construct)
    # label cross-check against the panel (entry_id + mutation string)
    pk = panel.assign(k=panel.entry_id+'|'+panel.mutation.astype(str)).set_index('k').mutation_class
    mk = man[man.mutation != 'WT'].assign(k=lambda d: d.entry_id+'|'+d.mutation.astype(str))
    lc = mk.reset_index()[['construct', 'entry_id', 'mutation', 'mutation_class', 'k']]; lc['panel_class'] = lc.k.map(pk)
    lc['status'] = np.where(lc.panel_class.isna(), 'not_in_panel_by_string', np.where(lc.panel_class == lc.mutation_class, 'match', 'MISMATCH'))
    lc.drop(columns='k').to_csv(os.path.join(out, 'label_check.csv'), index=False)
    log('label check: '+json.dumps(lc.status.value_counts().to_dict()), fh)
    # eligibility
    rows, ref_of = [], {}
    for base, grp in man.groupby('base_wt_name'):
        muts = [c for c in grp.index if grp.loc[c, 'mutation'] != 'WT']
        wt = base
        if surrogate: refs = [c for c in muts if c in finished and c.split('_', 2)[-1] in surrogate or c in surrogate]
        else: refs = [wt] if wt in finished else []
        fm = [c for c in muts if c in finished and c not in refs]
        ok = bool(refs) and len(fm) > 0
        rows.append(dict(base_wt=base, entry_id=grp.entry_id.iloc[0], reference=','.join(refs), reference_finished=bool(refs), n_mutants_total=len(muts), n_mutants_finished=len(fm), eligible=ok))
        if ok:
            for c in fm: ref_of[c] = refs[0]
    El = pd.DataFrame(rows); El.to_csv(os.path.join(out, 'complexes_eligible.csv'), index=False)
    log(El.to_string(), fh)
    if not ref_of:
        log('NO eligible complex (need a finished reference AND >=1 finished mutant): stopping after writing eligibility + checks.', fh); fh.close(); return None
    R = per_mutant_stats(S, man, ref_of, fh); R.to_csv(os.path.join(out, 'per_mutant_stats.csv'), index=False)
    A = auc_tables(R, fh, nboot, nperm); A.to_csv(os.path.join(out, 'auc_summary.csv'), index=False)
    concordance(R).to_csv(os.path.join(out, 'concordance_iptm_vs_localpae.csv'), index=False)
    log(f'per-mutant rows: {len(R)}; label counts: '+json.dumps(R.label.value_counts().to_dict()), fh); fh.close(); return R, A

def selftest(out):
    """Synthetic scores with injected effects; checks collapse/BH/AUC/pairing code. Pure code validation, no AF3 data."""
    rng = np.random.default_rng(7); recs = []; man = []; panel = []
    for e in range(3):
        wt = f'T_S{e}_WT'; man.append(dict(construct=wt, entry_id=f'S{e}', base_wt_name=wt, mutation='WT', mutation_class='WT'))
        muts = [(f'D{i}', 'interface_binding_deficient') for i in range(4)]+[(f'N{i}', 'distal_control_retains_binding') for i in range(4)]
        for m, cls in muts:
            c = f'T_S{e}_{m}'; man.append(dict(construct=c, entry_id=f'S{e}', base_wt_name=wt, mutation=m, mutation_class=cls)); panel.append(dict(entry_id=f'S{e}', mutation=m, mutation_class=cls))
        for c in [wt]+[f'T_S{e}_{m}' for m, _ in muts]:
            disr = '_D' in c; mut = c != wt
            for slurm in (1, 2):
                for seed in range(1, 6):
                    sh = rng.normal(0, .03)
                    for smp in range(1, 6):
                        base = dict(construct=c, slurm_id=slurm, seed=seed, sample=smp, status='ok', entry_id=f'S{e}')
                        def mk(own, tgt, loc_pae):
                            r = dict(base, matched_construct=tgt, chain_pair_iptm_mean=.8-(.15 if disr else 0)*(mut)+sh+rng.normal(0, .02),
                                     local_pae_mean=loc_pae+(4 if (disr and mut) else 0)+rng.normal(0, 1),
                                     n_contacts_atom_pairs=300-(40 if disr and mut else 0)+rng.normal(0, 25), n_prot_residues_in_contact=60+rng.normal(0, 3),
                                     mut_sidechain_min_dist_to_na=3+rng.normal(0, .5)); return r
                        recs.append(mk(True, '', 6))
                        if not mut:
                            for m, _ in muts: recs.append(mk(True, f'T_S{e}_{m}', 6))
    sc = pd.DataFrame(recs); mdf = pd.DataFrame(man); pdf = pd.DataFrame(panel)
    res = run(sc, mdf, pdf, out, nboot=300, nperm=500); R, A = res
    pool = A[(A.labels == 'primary') & (A.scope == 'ALL_COMPLEXES_pooled')].set_index('predictor').AUC
    chk = dict(iptm_AUC=pool['iptm'], localpae_AUC=pool['localpae'], contacts_AUC=pool['contacts'], proximity_AUC=pool['proximity_baseline'])
    # injected truth: iptm/localpae/contacts separate classes; proximity has no signal
    assert chk['iptm_AUC'] > .95 and chk['localpae_AUC'] > .95 and chk['contacts_AUC'] > .9, chk
    assert chk['proximity_AUC'] < .9, chk
    d = pd.read_csv(os.path.join(out, 'duplicates_check.csv')); assert (d.mean_n_runs == 2).all()
    assert np.allclose(bh([.01, .04, .03, .005]), [.02, .04, .04, .02]), bh([.01, .04, .03, .005])
    assert abs(auc([3, 2, 1, 0], [1, 1, 0, 0])-1) < 1e-12 and abs(auc([1, 1, 1, 1], [1, 1, 0, 0])-.5) < 1e-12
    print('SELFTEST PASSED', chk)

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--scores'); ap.add_argument('--manifest'); ap.add_argument('--panel'); ap.add_argument('--out-dir', default='trust_results')
    ap.add_argument('--surrogate-ref', default='', help='DRY-RUN ONLY: comma list of mutant names (construct suffix or full) used as stand-in references')
    ap.add_argument('--selftest', action='store_true'); ap.add_argument('--nboot', type=int, default=2000); ap.add_argument('--nperm', type=int, default=5000)
    a = ap.parse_args()
    if a.selftest: return selftest(a.out_dir)
    sur = set(x for x in a.surrogate_ref.split(',') if x) or None
    out = os.path.join(a.out_dir, 'SURROGATE_NOT_FOR_INTERPRETATION') if sur else a.out_dir
    run(pd.read_csv(a.scores, keep_default_na=False, na_values=['']).assign(), pd.read_csv(a.manifest), pd.read_csv(a.panel), out, sur, a.nboot, a.nperm)

if __name__ == '__main__': main()
