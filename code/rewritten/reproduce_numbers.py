#!/usr/bin/env python
"""reproduce_numbers.py - regenerate the headline numbers of the AF3 G-quadruplex manuscript from saved result tables.

Usage:  python reproduce_numbers.py --data <folder with the CSV files listed below> --out reproduced_numbers.csv
Inputs (names as in the project archive):
  af3_per_locus_chi_current.csv, af3_bareG4_per_locus_strand.csv, pdb70_classifier_check.csv, boltz2_per_locus.csv,
  chai1_935_per_locus.csv, chai1_935_all_samples.csv, chai1_desktop_invalid_results.csv, boltz_h100_vs_desktop_40loci.csv,
  boltz_h100_check.csv, boltz2_all_samples_results.csv, all_results3.csv, HANDOFF_04c_yeast_cation_job_manifest.csv,
  lesion_C2_results.csv, trust_per_mutant_stats.csv, trust_auc_summary.csv
Memorization-control numbers are produced by memorization_control.py (separate script).
Bootstrap seed is fixed (SEED) so intervals are repeatable; the manuscript's intervals came from earlier unseeded runs and
agree to about 0.003.
"""
import argparse, itertools, os, platform
import numpy as np, pandas as pd, scipy, sklearn
from scipy.stats import binomtest, spearmanr
from sklearn.metrics import cohen_kappa_score, balanced_accuracy_score, roc_auc_score

SEED = 20261208
CLASSES = ['parallel', 'antiparallel', 'hybrid']
SHANNON_VIII = {'K': 1.51, 'Rb': 1.61, 'Na': 1.18, 'Cs': 1.74, 'Sr': 1.26, 'NH4': 1.60, 'Ca': 1.12, 'Li': 0.92, 'Mg': 0.89}  # NH4 assumed
SOURCED_PAIRS = [('K','Rb'),('K','Na'),('K','Li'),('K','Cs'),('Rb','Cs'),('Na','Li'),('Sr','Ca'),('Sr','Mg'),('Ca','Mg')]  # Hardin 1992; Venczel & Sen 1993
HARDIN_CHAIN = [['K'],['Ca'],['Na'],['Mg'],['Li']]
LARGY_TIERS = [['Sr'],['K'],['Ca'],['NH4','Na','Rb'],['Mg'],['Li','Cs']]  # Largy et al. 2016 compiled trend

rows = []
def put(name, value, note=''):
    rows.append(dict(quantity=name, value=value, note=note))
    print(f'{name}: {value}  {note}')

def boot_acc(y, p, rng, n=4000):
    a = (np.asarray(y) == np.asarray(p)).astype(float)
    bs = [a[rng.integers(0, len(a), len(a))].mean() for _ in range(n)]
    return a.mean(), np.percentile(bs, [2.5, 97.5])

def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--data', required=True); ap.add_argument('--out', default='reproduced_numbers.csv')
    a = ap.parse_args(); D = lambda f: os.path.join(a.data, f)
    print('python', platform.python_version(), 'numpy', np.__version__, 'pandas', pd.__version__, 'scipy', scipy.__version__, 'sklearn', sklearn.__version__)
    rng = np.random.default_rng(SEED)
    # ---- AF3 topology (CD-labelled loci)
    A = pd.read_csv(D('af3_per_locus_chi_current.csv'))
    cd = A[(A.set == 'A_cd') & (~A.pdb_present.astype(bool))].copy(); put('n CD loci', len(cd))
    acc, ci = boot_acc(cd.label, cd.seed1_top, rng); put('AF3 seed-1 top accuracy', round(acc, 4), f'CI {np.round(ci,3)}')
    base = (cd.label == 'parallel').mean(); put('always-parallel baseline', round(base, 4))
    put('AF3 kappa', round(cohen_kappa_score(cd.label, cd.seed1_top), 3)); put('AF3 balanced accuracy', round(balanced_accuracy_score(cd.label, cd.seed1_top), 3))
    acc25, ci25 = boot_acc(cd.label, cd.majority25, rng); put('AF3 25-sample plurality accuracy', round(acc25, 4), f'CI {np.round(ci25,3)}')
    ind = (cd.label.values == cd.seed1_top.values).astype(float); pj = (cd.label.values == 'parallel').astype(float)
    d = [(lambda i: (ind[i] - pj[i]).mean())(rng.integers(0, len(ind), len(ind))) for _ in range(4000)]
    put('AF3 minus baseline, pp (95% CI)', np.round(np.percentile(d, [2.5, 97.5]) * 100, 2))
    for k in CLASSES: put(f'AF3 recall {k}', round((cd[cd.label == k].seed1_top == k).mean(), 3))
    put('AF3 hybrid called parallel', round((cd[cd.label == 'hybrid'].seed1_top == 'parallel').mean(), 3))
    put('AF3 antiparallel called parallel', round((cd[cd.label == 'antiparallel'].seed1_top == 'parallel').mean(), 3))
    put('AF3 non-parallel called parallel', round((cd[cd.label != 'parallel'].seed1_top == 'parallel').mean(), 4))
    put('AF3 fraction called parallel', round((cd.seed1_top == 'parallel').mean(), 4))
    put('AF3 pTM AUROC (correct vs incorrect)', round(roc_auc_score(cd.seed1_top == cd.label, cd.ptm_best), 3))
    for k in CLASSES: put(f'AF3 precision of {k} calls', round((cd[cd.seed1_top == k].label == k).mean(), 3))
    # per-seed accuracy (top = max ranking_score within seed; ties broken by first row -> differs slightly from per-locus table)
    R = pd.read_csv(D('all_results3.csv')); aa = R[R.job.str.startswith('A_cd') & R.job.isin(cd.job)]
    top = aa.loc[aa.groupby(['job', 'seed']).ranking_score.idxmax()][['job', 'seed', 'chi_call']].merge(cd[['job', 'label']], on='job')
    put('per-seed accuracy (first-max tie-break)', top.assign(ok=top.chi_call == top.label).groupby('seed').ok.mean().round(3).to_dict())
    put('loci with identical top call in 5 seeds', round(top.groupby('job').chi_call.nunique().eq(1).mean(), 3))
    # ---- readout ceiling
    pc = pd.read_csv(D('pdb70_classifier_check.csv'))
    put('chi readout vs label (of 70)', int((pc.chi_call == pc.label).sum())); put('strand readout vs label (of 70)', int((pc.strand_call == pc.label).sum()))
    put('hybrid called antiparallel by chi', f"{int(((pc.label=='hybrid')&(pc.chi_call=='antiparallel')).sum())}/{int((pc.label=='hybrid').sum())}")
    S = pd.read_csv(D('af3_bareG4_per_locus_strand.csv')); sc = S[(S.set == 'A_cd') & (~S.pdb_present.astype(bool))]
    put('strand readout: plurality no tetrad core (of 935)', int((sc.majority25 == 'no_G4').sum()))
    # ---- Boltz-2 and Chai-1
    B = pd.read_csv(D('boltz2_per_locus.csv')); C = pd.read_csv(D('chai1_935_per_locus.csv'))
    for nm, T, col, cf in [('Boltz-2', B, 'top_conf', 'conf'), ('Chai-1', C, 'top', 'conf')]:
        m = cd[['job', 'label', 'seed1_top']].merge(T[['job', col, cf]], on='job')
        ac, c2 = boot_acc(m.label, m[col], rng); put(f'{nm} accuracy', round(ac, 4), f'CI {np.round(c2,3)}')
        put(f'{nm} kappa', round(cohen_kappa_score(m.label, m[col]), 3))
        for k in CLASSES: put(f'{nm} recall {k}', round((m[m.label == k][col] == k).mean(), 3))
        put(f'{nm} non-parallel called parallel', round((m[m.label != 'parallel'][col] == 'parallel').mean(), 4))
        put(f'{nm} confidence AUROC', round(roc_auc_score(m[col] == m.label, m[cf]), 3))
        put(f'{nm} fraction called parallel', round((m[col] == 'parallel').mean(), 4))
        n1 = int(((m.seed1_top == m.label) & (m[col] != m.label)).sum()); n2 = int(((m.seed1_top != m.label) & (m[col] == m.label)).sum())
        put(f'AF3-only-correct vs {nm}-only-correct', (n1, n2), f'exact binomial P = {binomtest(n1, n1 + n2).pvalue:.3g}')
        put(f'AF3 and {nm} same call', round((m.seed1_top == m[col]).mean(), 4))
        if nm == 'Boltz-2':
            for k in CLASSES: put(f'Boltz-2 precision {k}', round((m[m[col] == k].label == k).mean(), 3))
        else:
            put('Chai-1 top sample with no tetrad core', int((m[col] == 'no_tetrad').sum()))
            cored = m[m[col] != 'no_tetrad']; put('Chai-1 cored top samples called parallel', round((cored[col] == 'parallel').mean(), 3)); put('Chai-1 cored top samples correct', round((cored[col] == cored.label).mean(), 3))
            ma, cma = boot_acc(m.label, C.set_index('job').loc[m.job, 'maj'].values, rng); put('Chai-1 plurality accuracy', round(ma, 4))
    ch = pd.read_csv(D('chai1_935_all_samples.csv')); put('Chai-1 models', len(ch)); put('Chai-1 samples without tetrad core', round((ch.chi_call == 'no_tetrad').mean(), 3))
    # ---- post-cutoff set accuracy (AF3 and Boltz-2)
    pre = A[(A.set == 'A_cd') & (A.pdb_present.astype(bool))]; post = A[A.set == 'A_postcutoff']
    put('AF3 pre-cutoff correct', f"{int((pre.seed1_top==pre.label).sum())}/{len(pre)}"); put('AF3 post-cutoff correct', f"{int((post.seed1_top==post.label).sum())}/{len(post)}")
    bp = B[B.set == 'A_postcutoff']; put('Boltz-2 post-cutoff accuracy', round((bp.top_conf == bp.label).mean(), 3))
    # ---- desktop vs H100 checks
    bh = pd.read_csv(D('boltz_h100_vs_desktop_40loci.csv')); put('Boltz-2 H100 vs desktop same top call', f"{int((bh.h100==bh.desk).sum())}/{len(bh)}"); put('Boltz-2 confidence rho', round(spearmanr(bh.conf_h, bh.conf_d)[0], 3))
    hb = pd.read_csv(D('boltz_h100_check.csv')); ba = pd.read_csv(D('boltz2_all_samples_results.csv')); ba = ba[ba.job.isin(set(hb.job))]
    put('mean sample confidence H100 / desktop', (round(hb.confidence.mean(), 3), round(ba.confidence.mean(), 3))); put('no-core fraction H100 / desktop', (round((hb.chi_call == 'no_tetrad').mean(), 3), round((ba.chi_call == 'no_tetrad').mean(), 3)))
    loc = pd.read_csv(D('chai1_desktop_invalid_results.csv')); h = ch[ch.job.isin(loc.job.unique())]
    put('Chai-1 desktop: samples with a core / total', f"{int((loc.chi_call!='no_tetrad').sum())}/{len(loc)}"); put('Chai-1 mean sample pTM desktop vs H100', (round(loc.ptm.mean(), 3), round(h.ptm.mean(), 3)))
    # ---- cation seating
    M = pd.read_csv(D('HANDOFF_04c_yeast_cation_job_manifest.csv')); near = R.groupby('job').near4.mean().rename('near4').reset_index(); M = M.merge(near, on='job')
    bc = M[M.set == 'B_cation']; mean_fixed = bc.groupby('cation').near4.mean(); put('cation mean near4 (795 loci)', mean_fixed.round(3).to_dict()); put('cation median near4', bc.groupby('cation').near4.median().round(2).to_dict())
    W = bc.pivot(index='locus', columns='cation', values='near4'); put('K tighter than Sr (fraction of loci)', round((W.K < W.Sr).mean(), 3))
    rf = {k: abs(v - 1.51) for k, v in SHANNON_VIII.items()}
    put('Spearman seating vs radius fit', round(spearmanr([-mean_fixed[k] for k in SHANNON_VIII], [-rf[k] for k in SHANNON_VIII])[0], 3))
    put('sourced pairs agreeing (seating)', sum(mean_fixed[x] < mean_fixed[y] for x, y in SOURCED_PAIRS)); put('sourced pairs agreeing (radius fit)', sum(rf[x] < rf[y] for x, y in SOURCED_PAIRS))
    def agree(tiers):
        n = s = r = 0
        for i, j in itertools.combinations(range(len(tiers)), 2):
            for x in tiers[i]:
                for y in tiers[j]: n += 1; s += mean_fixed[x] < mean_fixed[y]; r += rf[x] < rf[y]
        return int(s), int(r), n
    put('Hardin chain K>Ca>Na>Mg>Li: seating, radius, pairs', agree(HARDIN_CHAIN)); put('Largy tiers: seating, radius, strict pairs', agree(LARGY_TIERS))
    hbc = M[M.set == 'B_chargebal']; l685 = set(hbc.locus)
    put('fixed count on 685 loci', {c: round(bc[(bc.cation == c) & bc.locus.isin(l685)].near4.mean(), 2) for c in ['Sr', 'Ca', 'Mg']}); put('half count on 685 loci', {c: round(hbc[hbc.cation == c + '_half'].near4.mean(), 2) for c in ['Sr', 'Ca', 'Mg']})
    # ---- lesions
    L = pd.read_csv(D('lesion_C2_results.csv')); L[['x', 'g4', 'lesion']] = L.job.str.split('_', expand=True); lt = L.groupby(['g4', 'lesion']).hoog_pairs.agg(['mean', 'std', 'count']).round(2)
    wt = lt.xs('WT', level='lesion')['mean']; lt['pct_change'] = [round((lt.loc[(g, l), 'mean'] / wt[g] - 1) * 100, 1) for g, l in lt.index]; put('lesion Hoogsteen pairs', lt.to_dict('index'))
    # ---- perturbation test
    T = pd.read_csv(D('trust_auc_summary.csv')); P = T[(T.scope == 'ALL_COMPLEXES_pooled')]
    for _, r in P[P.predictor.isin(['iptm', 'localpae', 'contacts', 'rescontacts', 'proximity_baseline'])].iterrows(): put(f'AUC {r.labels} {r.predictor}', f'{r.AUC:.3f} ({r.AUC_ci_lo:.3f}-{r.AUC_ci_hi:.3f}) P={r.perm_p:.4f}', f'n={int(r.n_disruptive)}+{int(r.n_neutral)}')
    pm = pd.read_csv(D('trust_per_mutant_stats.csv')); l42 = pm[pm.label.isin(['disruptive', 'neutral'])]
    put('classified mutants (disruptive/neutral)', l42.label.value_counts().to_dict()); put('|d ipTM| <= 0.05 among classified', f"{int((l42.iptm_delta.abs()<=.05).sum())}/{len(l42)}"); put('median d ipTM by class', l42.groupby('label').iptm_delta.median().round(3).to_dict())
    put('variants with ipTM q<0.05', int((pm.iptm_q_seed < .05).sum())); put('variants with local PAE q<0.05 (by class)', pm[pm.localpae_q_seed < .05].label.value_counts().to_dict())
    pd.DataFrame(rows).to_csv(a.out, index=False); print('wrote', a.out)

if __name__ == '__main__':
    main()
