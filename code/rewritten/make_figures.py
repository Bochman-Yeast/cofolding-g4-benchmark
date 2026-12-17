#!/usr/bin/env python
"""
make_figures.py - regenerate manuscript Figures 1-5 (AF3 G-quadruplex study) from saved tables only.

Usage
-----
    python make_figures.py --data-dir DATA --out-dir OUT [--figs 1 2 3 4 5] [--seed 20240601]

Inputs (all in --data-dir; plain file names, i.e. artifact names without the version prefix)
    af3_bareG4_per_locus_chi.csv   Fig 1a, 1d, 2   (AF3 per-locus calls; sets A_cd / A_postcutoff, pdb_present)
    boltz2_per_locus.csv           Fig 1b, 1d      (Boltz-2, top_conf = top-confidence sample)
    chai1_935_per_locus.csv        Fig 1c, 1d      (Chai-1, column `top` = top-ranked sample; see NOTE)
    all_results3.csv               Fig 3           (per-sample results; B_atl_<locus>_<ion>[half] jobs, column near4)
    lesion_C2_results.csv          Fig 4           (hoog_pairs per sample; C2_<system>_<lesion> jobs)
    trust_per_mutant_stats.csv     Fig 5           (per-mutant stats; *_g_sample columns, prox_score)
    trust_auc_summary.csv          Fig 5a          (saved AUC and 95 % bootstrap CI, primary labels, pooled)
Outputs (in --out-dir)
    fig{1..5}_<name>_v2.png (300 dpi, RGB) and .pdf (editable text, TrueType 42)
    numbers_comparison.csv   one row per compared quantity: shown-in-existing-figure/caption vs regenerated
    Values marked source='image' were read by eye from the existing PNG (tolerance column gives the
    reading precision); source='printed' values are labels printed on the figure or in the caption.

Journal constraints (NAR Genomics & Bioinformatics): widths 178 mm (double) or 84 mm (single), height <= 230 mm,
sans-serif lettering >= 5 pt at final size (figures are drawn at final physical size), 300 dpi, RGB, <= 2 MB.

NOTE (Chai-1 column): in chai1_935_per_locus.csv the column `top_conf` is identical, locus by locus, to
Boltz-2's `top_conf` (checked at run time) and so cannot be Chai-1 output. The existing Fig 1c / 1d values are
reproduced by column `top`, which is what is plotted here.
Random seed is used only for horizontal jitter of strip plots and for the bootstrap check in Fig 5.
"""
import argparse, io, os, sys, platform
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from scipy import stats
from PIL import Image

MM = 1 / 25.4
BLUE, ORANGE, GREEN, GREY, PURPLE, DARK = "#2B6CB0", "#D9822B", "#2E8F5B", "#8A8F98", "#7B5EA7", "#454545"
LIGHTBLUE, LIGHTGREY = "#9DB4D6", "#D5D8DC"
CMP = []   # comparison records


def cmp(fig, quantity, shown, regen, tol, source):
    ok = (shown is not None) and abs(float(shown) - float(regen)) <= tol
    CMP.append(dict(figure=fig, quantity=quantity, shown=shown, regenerated=round(float(regen), 4),
                    tolerance=tol, source=source, match="yes" if ok else "NO"))


def setup():
    fams = {f.name for f in matplotlib.font_manager.fontManager.ttflist}
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": [f for f in ["Arial", "Helvetica", "DejaVu Sans"] if f in fams] or ["DejaVu Sans"],
        "mathtext.default": "regular", "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.size": 6, "axes.labelsize": 7, "axes.titlesize": 7, "xtick.labelsize": 6, "ytick.labelsize": 6,
        "legend.fontsize": 6, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False,
        "figure.dpi": 100, "savefig.facecolor": "white", "figure.facecolor": "white"})


def letter(ax, s, dx=-22, dy=3):
    ax.annotate(s, xy=(0, 1), xycoords="axes fraction", xytext=(dx, dy), textcoords="offset points",
                fontsize=9, fontweight="bold", ha="left", va="bottom")


def title(ax, s):
    ax.set_title(s, loc="left", fontsize=7, fontweight="normal", pad=4)


def check_text(fig, name):
    """Geometric check (bbox overlap between visible texts; texts inside canvas)."""
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    T = [(t, t.get_window_extent(r)) for t in fig.findobj(matplotlib.text.Text) if t.get_text().strip() and t.get_visible()]
    W, H = fig.bbox.width, fig.bbox.height
    bad = [(a.get_text()[:20], b.get_text()[:20]) for i, (a, ba) in enumerate(T) for b, bb in T[i + 1:] if ba.overlaps(bb)]
    out = [t.get_text()[:20] for t, bb in T if bb.x0 < -1 or bb.y0 < -1 or bb.x1 > W + 1 or bb.y1 > H + 1]
    small = sorted({round(t.get_fontsize(), 2) for t, _ in T})
    print(f"  [{name}] text overlaps: {bad or 'none'}; outside canvas: {out or 'none'}; font sizes used (pt): {small}")


def save(fig, out_dir, stem, wmm, hmm):
    assert wmm <= 178 and hmm <= 230
    check_text(fig, stem)
    pdf = os.path.join(out_dir, stem + ".pdf"); fig.savefig(pdf)
    buf = io.BytesIO(); fig.savefig(buf, format="png", dpi=300); buf.seek(0)
    png = os.path.join(out_dir, stem + ".png")
    Image.open(buf).convert("RGB").save(png, dpi=(300, 300), optimize=True)
    im = Image.open(png)
    print(f"  saved {stem}.png/.pdf  {wmm}x{hmm} mm, {im.size} px, mode {im.mode}, {os.path.getsize(png)/1e6:.2f} MB")
    plt.close(fig)


def wilson(k, n, z=1.959964):
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def auroc(pos, neg):
    """P(score_pos > score_neg) + 0.5 P(tie) (Mann-Whitney U / (n1 n2))."""
    r = stats.rankdata(np.concatenate([pos, neg])); n1, n2 = len(pos), len(neg)
    return (r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n2)


def load(d, name):
    p = os.path.join(d, name)
    if not os.path.exists(p):
        sys.exit(f"missing input: {p}")
    return pd.read_csv(p)


ROWS = ["parallel", "antiparallel", "hybrid"]
COLS = ["parallel", "antiparallel", "hybrid", "no_tetrad"]


def confusion(df, call):
    m = pd.crosstab(df["label"], df[call]).reindex(index=ROWS, columns=COLS, fill_value=0)
    return m.div(m.sum(1), axis=0)


# ------------------------------------------------------------------ Figure 1
def fig1(a):
    print("Figure 1")
    af = load(a.data_dir, "af3_bareG4_per_locus_chi.csv"); bz = load(a.data_dir, "boltz2_per_locus.csv")
    ch = load(a.data_dir, "chai1_935_per_locus.csv")
    cd = af[(af.set == "A_cd") & (~af.pdb_present)]
    bz = bz[~bz.pdb_present]
    assert len(cd) == len(bz) == len(ch) == 935 and set(cd.job) == set(ch.job) == set(bz.job)
    lab = cd.set_index("job").label
    assert (ch.set_index("job").label.reindex(lab.index) == lab).all() and (bz.set_index("job").label.reindex(lab.index) == lab).all()
    dup = (ch.set_index("job").top_conf == bz.set_index("job").top_conf.reindex(ch.job)).mean()
    print(f"  Chai-1 top_conf identical to Boltz-2 top_conf in {dup:.3f} of loci (so Chai-1 column `top` is used)")
    mats = {"AlphaFold 3": confusion(cd, "seed1_top"), "Boltz-2": confusion(bz, "top_conf"), "Chai-1": confusion(ch, "top")}
    shown = {"AlphaFold 3": [[.68, .08, .12, .13], [.29, .49, .18, .04], [.52, .22, .21, .04]],
             "Boltz-2": [[.75, .02, .10, .13], [.73, .08, .13, .06], [.68, .04, .22, .05]],
             "Chai-1": [[.61, .01, .11, .27], [.68, .01, .11, .19], [.62, .02, .17, .19]]}
    for nm, m in mats.items():
        for i, r in enumerate(ROWS):
            for j, c in enumerate(COLS):
                cmp("1" + "abc"[list(mats).index(nm)], f"{nm} row-normalised [{r} -> {c}]", shown[nm][i][j], m.iloc[i, j], 0.0051, "printed")
    fpar = {"CD labels": (cd.label == "parallel").mean(), "AF3": (cd.seed1_top == "parallel").mean(),
            "Boltz-2": (bz.top_conf == "parallel").mean(), "Chai-1": (ch.top == "parallel").mean()}
    nocore = (ch.top == "no_tetrad").mean()
    for k, v in zip(fpar, [.48, .55, .73, .63]):
        cmp("1d", f"fraction called parallel, {k}", v, fpar[k], 0.0051, "printed")
    cmp("1d", "Chai-1 fraction with no tetrad core", .23, nocore, 0.0051, "printed")
    for k, v in fpar.items():
        print(f"  parallel fraction {k}: {v:.4f}")

    fig = plt.figure(figsize=(178 * MM, 100 * MM))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.05, 0.85], left=0.115, right=0.985, top=0.93, bottom=0.10, hspace=0.62, wspace=0.12)
    cl = ["par.", "anti-\npar.", "hyb.", "no\ncore"]
    for k, (nm, m) in enumerate(mats.items()):
        ax = fig.add_subplot(gs[0, k]); v = m.values
        ax.imshow(v, cmap="Blues", vmin=0, vmax=1.0, aspect="auto")
        for i in range(3):
            for j in range(4):
                ax.text(j, i, f"{v[i,j]:.2f}", ha="center", va="center", fontsize=6, color="white" if v[i, j] > 0.55 else "black")
        ax.set_xticks(range(4)); ax.set_xticklabels(cl); ax.set_yticks(range(3))
        ax.set_yticklabels(ROWS if k == 0 else [""] * 3)
        ax.set_xlabel("Predicted topology"); title(ax, nm)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
        letter(ax, "abc"[k], dx=-34 if k == 0 else -15, dy=4)
        if k == 0: ax.set_ylabel("CD-labelled topology")
    ax = fig.add_subplot(gs[1, :]); xs = np.arange(4); cols = [GREY, BLUE, ORANGE, GREEN]
    vals = list(fpar.values())
    ax.bar(xs, vals, 0.55, color=cols)
    ax.bar(3, nocore, 0.55, bottom=vals[3], facecolor="white", edgecolor=GREEN, hatch="////", linewidth=0.6)
    for x_, v_ in zip(xs, vals):
        ax.text(x_, v_ + 0.02 if x_ < 3 else v_ - 0.03, f"{v_:.2f}", ha="center", va="bottom" if x_ < 3 else "top", fontsize=6,
                color="black" if x_ < 3 else "white")
    ax.text(3.35, vals[3] + nocore / 2, f"no tetrad\ncore {nocore:.2f}", va="center", fontsize=6)
    ax.set_xticks(xs); ax.set_xticklabels(list(fpar)); ax.set_xlim(-0.6, 4.1); ax.set_ylim(0, 1.0)
    ax.set_ylabel("Fraction called parallel"); title(ax, "Parallel over-calling on 935 CD-labelled loci")
    letter(ax, "d", dx=-34, dy=4)
    save(fig, a.out_dir, "fig1_parallel_bias_v2", 178, 100)


# ------------------------------------------------------------------ Figure 2
def fig2(a):
    print("Figure 2")
    af = load(a.data_dir, "af3_bareG4_per_locus_chi.csv"); af["ok"] = af.seed1_top == af.label
    pre = af[(af.set == "A_cd") & af.pdb_present]; post = af[af.set == "A_postcutoff"]; cdl = af[(af.set == "A_cd") & ~af.pdb_present]
    groups = [("Structures\nbefore cutoff\n(NMR, n=%d)" % len(pre), pre), ("Structures\nafter cutoff\n(n=%d)" % len(post), post),
              ("CD-labelled\n(n=%d)" % len(cdl), cdl)]
    acc, lo, hi, base = [], [], [], []
    for _, d in groups:
        k, n = int(d.ok.sum()), len(d); l, h = wilson(k, n)
        acc.append(k / n); lo.append(l); hi.append(h); base.append((d.label == "parallel").mean())
        print(f"  n={n} correct={k} acc={k/n:.4f} Wilson=({l:.4f},{h:.4f}) always-parallel={base[-1]:.4f}")
    kpre, kpost = int(pre.ok.sum()), int(post.ok.sum())
    P = stats.fisher_exact([[kpre, len(pre) - kpre], [kpost, len(post) - kpost]])[1]
    wrong, right = cdl[~cdl.ok].ptm_best.values, cdl[cdl.ok].ptm_best.values
    au = auroc(right, wrong); print(f"  Fisher P={P:.4f}; AUROC(correct>wrong)={au:.4f}; medians wrong/correct={np.median(wrong)}/{np.median(right)}; n={len(wrong)}/{len(right)}")
    for nm, v, s, t in [("n before", 70, len(pre), 0), ("n after", 49, len(post), 0), ("n CD", 935, len(cdl), 0)]:
        cmp("2a", nm, v, s, t, "printed")
    for nm, v, r_ in zip(["before", "after", "CD"], [.73, .53, .50], acc): cmp("2a", f"accuracy {nm}", v, r_, 0.0051, "printed")
    for nm, v, r_ in zip(["before", "after", "CD"], [(.615, .82), (.395, .662), (.465, .53)], zip(lo, hi)):
        cmp("2a", f"Wilson lower {nm}", v[0], r_[0], 0.01, "image"); cmp("2a", f"Wilson upper {nm}", v[1], r_[1], 0.01, "image")
    for nm, v, r_ in zip(["before", "after", "CD"], [.571, .49, .479], base): cmp("2a", f"always-parallel accuracy {nm}", v, r_, 0.01, "image")
    cmp("2a", "Fisher exact P (before vs after)", 0.03, P, 0.0051, "printed")
    cmp("2b", "AUROC correct vs incorrect", 0.49, au, 0.0051, "printed")
    cmp("2b", "median pTM, wrong calls", 0.19, np.median(wrong), 0.005, "image"); cmp("2b", "median pTM, correct calls", 0.18, np.median(right), 0.005, "image")

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(178 * MM, 80 * MM), gridspec_kw=dict(left=0.075, right=0.985, bottom=0.2, top=0.88, wspace=0.28))
    x = np.arange(3); col = [BLUE, BLUE, GREY]
    ax.bar(x, acc, 0.6, color=col)
    ax.errorbar(x, acc, yerr=[np.array(acc) - lo, np.array(hi) - acc], fmt="none", ecolor="black", capsize=2, lw=0.7)
    for i in x:
        ax.hlines(base[i], i - 0.4, i + 0.4, color="black", linestyle=(0, (4, 2)), lw=0.9)
        ax.text(i + 0.12, hi[i] + 0.02, f"{acc[i]:.2f}", fontsize=6, ha="left", va="bottom")
    ax.plot([0, 1], [0.935, 0.935], color="black", lw=0.7); ax.text(0.5, 0.945, f"Fisher P = {P:.2f}", ha="center", va="bottom", fontsize=6)
    ax.legend(handles=[Line2D([], [], color="black", ls=(0, (4, 2)), lw=0.9, label="always-parallel accuracy")], frameon=False, loc="upper right", bbox_to_anchor=(1.02, 1.04))
    ax.set_xticks(x); ax.set_xticklabels([g[0] for g in groups]); ax.set_ylim(0, 1.08); ax.set_xlim(-0.55, 2.55)
    ax.set_ylabel("AF3 topology accuracy"); title(ax, "Accuracy drops on structures AF3 has not seen"); letter(ax, "a", dx=-30)
    rng = np.random.default_rng(a.seed)
    for i, v in enumerate([wrong, right]):
        bx.scatter(i + rng.uniform(-0.28, 0.28, len(v)), v, s=3, color=BLUE, alpha=0.35, lw=0)
        bx.hlines(np.median(v), i - 0.33, i + 0.33, color="black", lw=1.6)
    bx.set_xticks([0, 1]); bx.set_xticklabels([f"wrong call\n(n={len(wrong)})", f"correct call\n(n={len(right)})"]); bx.set_xlim(-0.6, 1.6)
    bx.set_ylabel("AF3 pTM (top-ranked sample)"); title(bx, f"pTM does not flag errors (AUROC {au:.2f})"); letter(bx, "b", dx=-30)
    save(fig, a.out_dir, "fig2_memorization_confidence_v2", 178, 80)


# ------------------------------------------------------------------ Figure 3
SHANNON = dict(K=1.51, Rb=1.61, Na=1.18, Cs=1.74, Sr=1.26, NH4=1.60, Ca=1.12, Li=0.92, Mg=0.89)  # NH4 assumed
CHARGE = dict(K=1, Rb=1, Na=1, Cs=1, NH4=1, Li=1, Sr=2, Ca=2, Mg=2)
PAIRS = [("K", "Rb"), ("K", "Na"), ("K", "Li"), ("K", "Cs"), ("Rb", "Cs"), ("Na", "Li"), ("Sr", "Ca"), ("Sr", "Mg"), ("Ca", "Mg")]
# Hardin et al. 1992: K>Rb>Cs, K>Na>Li ; Venczel & Sen 1993: Sr>Ca>Mg
IONLAB = {"K": "K$^{+}$", "Rb": "Rb$^{+}$", "Na": "Na$^{+}$", "Cs": "Cs$^{+}$", "NH4": "NH$_4^{+}$", "Li": "Li$^{+}$",
          "Sr": "Sr$^{2{+}}$", "Ca": "Ca$^{2{+}}$", "Mg": "Mg$^{2{+}}$"}
# values read by eye from the existing PNG (bar ends in panel c; half-count bar tops in panel a)
SHOWN3_C = {("K", "Rb"): (.156, .899), ("K", "Na"): (.269, .802), ("K", "Li"): (.733, .890), ("K", "Cs"): (.464, .918),
            ("Rb", "Cs"): (.428, .911), ("Na", "Li"): (.731, .889), ("Sr", "Ca"): (.379, .758), ("Sr", "Mg"): (.975, .981), ("Ca", "Mg"): (.950, .962)}
SHOWN3_A = dict(K=2.7, Rb=2.7, Na=3.0, Cs=3.1, Sr=3.4, NH4=3.7, Ca=3.7, Li=4.2, Mg=7.2)
SHOWN3_HALF = dict(Sr=3.1, Ca=3.3, Mg=6.8)


def fig3(a):
    print("Figure 3")
    ar = load(a.data_dir, "all_results3.csv"); b = ar[ar.job.str.startswith("B_atl_")].copy()
    x = b.job.str.extract(r"^B_atl_(\d+)_([A-Za-z0-9]+)$"); b["locus"], b["ion"] = x[0], x[1]
    assert b.near4.notna().all()
    pl = b.groupby(["ion", "locus"]).near4.mean().reset_index()   # mean over samples within locus
    mean = pl.groupby("ion").near4.mean(); cnt = pl.groupby("ion").near4.size()
    full = {i: mean[i] for i in SHANNON}; half = {i: mean[i + "half"] for i in ("Sr", "Ca", "Mg")}
    print("  loci per ion (full):", sorted(set(cnt[list(SHANNON)])), " (half):", sorted(set(cnt[[i + 'half' for i in half]])))
    cmp("3a", "n loci, full ion count", 795, cnt["K"], 0, "printed"); cmp("3a", "n loci, half count", 685, cnt["Mghalf"], 0, "printed")
    for i in SHANNON: cmp("3a", f"mean seating {i}", SHOWN3_A[i], full[i], 0.0501, "printed")
    for i in half: cmp("3a", f"mean seating {i} half count", SHOWN3_HALF[i], half[i], 0.1, "image")
    ions = list(SHANNON); fit = np.array([-abs(SHANNON[i] - 1.51) for i in ions]); se = np.array([full[i] for i in ions])
    rho, pv = stats.spearmanr(fit, se); print(f"  Spearman rho(fit, seating distance) = {rho:.4f} (p={pv:.4f}), n={len(ions)}")
    cmp("3b", "|Spearman rho| (caption: 0.78)", 0.78, abs(rho), 0.0051, "printed")
    cmp("3b", "sign of rho (caption/figure show +0.78)", 0.78, rho, 0.0051, "printed")
    rho_s = f"{rho:.2f}".replace("-", "\u2212")
    W = pl.pivot(index="locus", columns="ion", values="near4")
    fr = {}
    for p, q in PAIRS:
        d = W[q] - W[p]; ok = d.notna()
        fr[(p, q)] = ((d[ok] > 0.1).mean(), (d[ok].abs() <= 0.1).mean(), (d[ok] < -0.1).mean())
        s = SHOWN3_C[(p, q)]
        cmp("3c", f"{p}>{q}: tighter fraction", s[0], fr[(p, q)][0], 0.01, "image")
        cmp("3c", f"{p}>{q}: tighter+tie cumulative", s[1], fr[(p, q)][0] + fr[(p, q)][1], 0.01, "image")
        print(f"  {p}>{q}: tighter {fr[(p,q)][0]:.3f} tie {fr[(p,q)][1]:.3f} looser {fr[(p,q)][2]:.3f} (n={ok.sum()})")

    fig = plt.figure(figsize=(178 * MM, 120 * MM))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 0.95], width_ratios=[1.05, 1], left=0.085, right=0.985, top=0.93, bottom=0.17, hspace=0.5, wspace=0.22)
    ax = fig.add_subplot(gs[0, 0]); order = sorted(ions, key=lambda i: full[i])
    for k, i in enumerate(order):
        ax.bar(k, full[i], 0.7, color=BLUE if CHARGE[i] == 1 else ORANGE)
        if i in half: ax.bar(k, half[i], 0.7, facecolor="none", edgecolor="black", hatch="///", lw=0.6)
        ax.text(k, full[i] + 0.1, f"{full[i]:.1f}", ha="center", va="bottom", fontsize=6)
    ax.set_xticks(range(9)); ax.set_xticklabels([IONLAB[i] for i in order]); ax.set_ylim(0, 8.3); ax.set_xlim(-0.6, 8.6)
    ax.set_ylabel("Mean distance to four\nnearest O6 (Å)"); title(ax, f"Seating by cation ({cnt['K']} loci)"); letter(ax, "a", dx=-32)
    ax.legend(handles=[Patch(color=BLUE, label="monovalent"), Patch(color=ORANGE, label="divalent"),
                       Patch(facecolor="white", edgecolor="black", hatch="///", label=f"divalent, half count ({cnt['Mghalf']} loci)")],
              frameon=False, loc="upper left", handlelength=1.4, borderaxespad=0.2)
    bx = fig.add_subplot(gs[0, 1])
    off = dict(K=(2, 7), Rb=(-3, 7), Na=(-3, -10), Cs=(2, -10), NH4=(-4, 7), Li=(4, 5), Sr=(3, 5), Ca=(3, 5), Mg=(5, -1))
    for i in ions:
        bx.scatter(-abs(SHANNON[i] - 1.51), full[i], s=18, color=BLUE if CHARGE[i] == 1 else ORANGE, zorder=3, lw=0)
        bx.annotate(IONLAB[i], (-abs(SHANNON[i] - 1.51), full[i]), xytext=off[i], textcoords="offset points", fontsize=6, ha="left")
    bx.set_xlim(-0.72, 0.12); bx.set_ylim(2.2, 7.7)
    bx.set_xlabel("Ionic-radius fit to K$^{+}$ cavity (−|r − 1.51 Å|)"); bx.set_ylabel("Mean seating distance (Å)")
    title(bx, f"Seating tracks radius fit (ρ = {rho_s}, {len(ions)} ions)"); letter(bx, "b", dx=-32)
    cx = fig.add_subplot(gs[1, :]); cx.set_position([0.13, 0.17, 0.855, 0.33]); y = np.arange(len(PAIRS))[::-1]
    for yi, pr in zip(y, PAIRS):
        t, e, l = fr[pr]
        cx.barh(yi, t, 0.7, color=GREEN); cx.barh(yi, e, 0.7, left=t, color=LIGHTGREY); cx.barh(yi, l, 0.7, left=t + e, color=PURPLE)
    cx.set_yticks(y); cx.set_yticklabels([f"{IONLAB[p]} > {IONLAB[q]}" for p, q in PAIRS]); cx.set_xlim(0, 1); cx.set_ylim(-0.6, 8.6)
    cx.set_xlabel(f"Fraction of {cnt['K']} loci"); title(cx, "Per locus, most sourced pairs are tied; only Li$^{+}$ and Mg$^{2{+}}$ pairs separate in most loci")
    letter(cx, "c", dx=-60)
    cx.legend(handles=[Patch(color=GREEN, label="better-stabilizing ion seated tighter (>0.1 Å)"), Patch(color=LIGHTGREY, label="within 0.1 Å"),
                       Patch(color=PURPLE, label="better-stabilizing ion seated looser (>0.1 Å)")], frameon=False, ncol=3,
              loc="upper center", bbox_to_anchor=(0.45, -0.3), handlelength=1.2, columnspacing=1.2)
    save(fig, a.out_dir, "fig3_cation_seating_v2", 178, 120)


# ------------------------------------------------------------------ Figure 4
SYS = [("cMYC", "c-MYC\n(3 tetrads)"), ("hTel", "human telomeric\n(3 tetrads)"), ("TBA", "TBA\n(2 tetrads)")]
LES = [("WT", "Unmodified", GREY), ("8oxoG", "8-oxo-dG", BLUE), ("O6meG", "O$^{6}$-methyl-dG", ORANGE), ("abasic", "Abasic site", DARK)]
SHOWN4 = {("cMYC", "WT"): 11.9, ("cMYC", "8oxoG"): 10.7, ("cMYC", "O6meG"): 10.4, ("cMYC", "abasic"): 9.9,
          ("hTel", "WT"): 12.0, ("hTel", "8oxoG"): 11.1, ("hTel", "O6meG"): 11.3, ("hTel", "abasic"): 10.25,
          ("TBA", "WT"): 6.5, ("TBA", "8oxoG"): 5.2, ("TBA", "O6meG"): 4.7, ("TBA", "abasic"): 3.15}


def fig4(a):
    print("Figure 4")
    ls = load(a.data_dir, "lesion_C2_results.csv")
    x = ls.job.str.extract(r"^C2_(\w+?)_(WT|8oxoG|O6meG|abasic)$"); ls["sys"], ls["les"] = x[0], x[1]
    g = ls.groupby(["sys", "les"]).hoog_pairs.agg(n="size", mean="mean", sd=lambda s: s.std(ddof=1))
    assert (g.n == 25).all(), g.n   # 5 seeds x 5 samples
    print(g.round(2).to_string())
    for k, v in SHOWN4.items(): cmp("4", f"mean Hoogsteen pairs {k[0]} {k[1]}", v, g.loc[k, "mean"], 0.1, "image")
    cmp("4", "n samples per bar (caption: 25)", 25, g.n.min(), 0, "printed")
    drops = {s: [g.loc[(s, "WT"), "mean"] - g.loc[(s, l), "mean"] for l in ("8oxoG", "O6meG", "abasic")] for s, _ in SYS}
    for s in ("cMYC", "hTel"): print(f"  {s}: pair loss {np.round(drops[s],2)}; title '1-2 pairs' holds: {max(drops[s]) <= 2.0 + 1e-9}")
    print(f"  TBA (2 tetrads): pair loss {np.round(drops['TBA'],2)}")
    fig, ax = plt.subplots(figsize=(84 * MM, 68 * MM), gridspec_kw=dict(left=0.14, right=0.985, bottom=0.17, top=0.86))
    w = 0.2
    for j, (l, nm, c) in enumerate(LES):
        xs = np.arange(3) + (j - 1.5) * w
        ax.bar(xs, [g.loc[(s, l), "mean"] for s, _ in SYS], w, color=c, label=nm)
        ax.errorbar(xs, [g.loc[(s, l), "mean"] for s, _ in SYS], yerr=[g.loc[(s, l), "sd"] for s, _ in SYS], fmt="none", ecolor="black", capsize=1.2, lw=0.6)
    ax.set_xticks(range(3)); ax.set_xticklabels([n for _, n in SYS]); ax.set_ylim(0, 17.5); ax.set_xlim(-0.55, 2.55)
    ax.set_ylabel("Hoogsteen pairs per model"); title(ax, "Three-tetrad G4s lose only 1–2 pairs per lesion")
    ax.legend(frameon=False, ncol=2, loc="upper right", handlelength=1.2, columnspacing=0.8, labelspacing=0.25, borderaxespad=0.1)
    save(fig, a.out_dir, "fig4_lesions_v2", 84, 68)


# ------------------------------------------------------------------ Figure 5
PRED = [("iptm", "iptm_g_sample", "Chain-pair ipTM drop", BLUE, .59, (.415, .757)),
        ("localpae", "localpae_g_sample", "Local interface PAE rise", BLUE, .62, (.425, .795)),
        ("contacts", "contacts_g_sample", "Atom contacts lost", LIGHTBLUE, .68, (.50, .847)),
        ("rescontacts", "rescontacts_g_sample", "Contacted residues lost", LIGHTBLUE, .77, (.61, .90)),
        ("proximity_baseline", "prox_score", "Wild-type side-chain distance\nto DNA (no AF3 mutant run)", GREY, .85, (.715, .963))]


def fig5(a):
    print("Figure 5")
    t = load(a.data_dir, "trust_per_mutant_stats.csv"); sm = load(a.data_dir, "trust_auc_summary.csv")
    s = t[t.label.isin(["disruptive", "neutral"])].copy(); y = (s.label == "disruptive").values
    print(f"  mutants: {y.sum()} disruptive, {(~y).sum()} neutral, {s.entry_id.nunique()} complexes")
    cmp("5a", "n binding-deficient", 25, y.sum(), 0, "printed"); cmp("5a", "n control", 17, (~y).sum(), 0, "printed"); cmp("5a", "n complexes", 11, s.entry_id.nunique(), 0, "printed")
    sm = sm[(sm.labels == "primary") & (sm.scope == "ALL_COMPLEXES_pooled")].set_index("predictor")
    rng = np.random.default_rng(a.seed); res = {}
    for p, col, nm, c, shown, ci in PRED:
        v = s[col].values; m = ~np.isnan(v); auc = auroc(v[m & y], v[m & ~y])
        idx = np.where(m)[0]; bs = []
        for _ in range(2000):
            r = rng.choice(idx, len(idx)); yy = y[r]
            if yy.all() or (~yy).all(): continue
            bs.append(auroc(v[r][yy], v[r][~yy]))
        bl = tuple(np.percentile(bs, [2.5, 97.5]))
        res[p] = (auc, sm.loc[p, "AUC_ci_lo"], sm.loc[p, "AUC_ci_hi"])
        print(f"  {p}: AUC regenerated {auc:.4f} | saved summary {sm.loc[p,'AUC']:.4f} CI ({sm.loc[p,'AUC_ci_lo']:.3f},{sm.loc[p,'AUC_ci_hi']:.3f}) | "
              f"percentile-bootstrap check CI ({bl[0]:.3f},{bl[1]:.3f}) [not the saved procedure]")
        cmp("5a", f"AUC {p} (printed label)", shown, auc, 0.0051, "printed")
        cmp("5a", f"AUC {p} vs saved trust_auc_summary", round(sm.loc[p, "AUC"], 4), auc, 0.0006, "saved table")
        cmp("5a", f"CI lower {p} (saved table vs figure)", ci[0], sm.loc[p, "AUC_ci_lo"], 0.01, "image")
        cmp("5a", f"CI upper {p} (saved table vs figure)", ci[1], sm.loc[p, "AUC_ci_hi"], 0.01, "image")
    dis = s[y].iptm_delta.values; ctl = s[~y].iptm_delta.values
    print(f"  ipTM delta medians: binding-deficient {np.median(dis):.4f}, control {np.median(ctl):.4f}")
    cmp("5b", "median ipTM change, binding-deficient", .006, np.median(dis), 0.003, "image"); cmp("5b", "median ipTM change, control", -.007, np.median(ctl), 0.003, "image")

    fig = plt.figure(figsize=(178 * MM, 68 * MM))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1], left=0.19, right=0.985, bottom=0.2, top=0.87, wspace=0.55)
    ax = fig.add_subplot(gs[0]); yp = np.arange(5)[::-1]
    for yi, (p, col, nm, c, shown, ci) in zip(yp, PRED):
        auc, lo, hi = res[p]
        ax.errorbar(auc, yi, xerr=[[auc - lo], [hi - auc]], fmt="o", color=c, ms=4, capsize=2, lw=1.0)
        ax.text(auc, yi + 0.28, f"{auc:.2f}", ha="center", va="bottom", fontsize=6)
    ax.axvline(0.5, color="black", ls=":", lw=0.8)
    ax.set_yticks(yp); ax.set_yticklabels([r[2] for r in PRED]); ax.set_xlim(0.3, 1.0); ax.set_ylim(-0.6, 4.7)
    ax.set_xlabel("AUC, binding-deficient vs control mutants (95% CI)"); title(ax, "ipTM and local PAE do not separate the classes")
    letter(ax, "a", dx=-90)
    bx = fig.add_subplot(gs[1]); rng = np.random.default_rng(a.seed)
    for i, (v, c) in enumerate([(dis, ORANGE), (ctl, BLUE)]):
        bx.scatter(i + rng.uniform(-0.15, 0.15, len(v)), v, s=7, color=c, alpha=0.85, lw=0)
        bx.hlines(np.median(v), i - 0.25, i + 0.25, color="black", lw=1.4)
    bx.axhline(0, color=GREY, lw=0.6, zorder=0)
    bx.set_xticks([0, 1]); bx.set_xticklabels([f"binding-deficient\n(n = {len(dis)})", f"control\n(n = {len(ctl)})"]); bx.set_xlim(-0.55, 1.55)
    bx.set_ylabel("Change in chain-pair ipTM\n(mutant − wild type)"); title(bx, "ipTM changes are small in both classes"); letter(bx, "b", dx=-34)
    save(fig, a.out_dir, "fig5_trust_test_v2", 178, 68)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", required=True); ap.add_argument("--out-dir", required=True)
    ap.add_argument("--figs", type=int, nargs="*", default=[1, 2, 3, 4, 5]); ap.add_argument("--seed", type=int, default=20240601)
    a = ap.parse_args(); os.makedirs(a.out_dir, exist_ok=True); setup()
    import matplotlib, scipy, PIL
    print("python", platform.python_version(), "| numpy", np.__version__, "| pandas", pd.__version__, "| matplotlib", matplotlib.__version__,
          "| scipy", scipy.__version__, "| pillow", PIL.__version__, "| seed", a.seed)
    print("inputs from", a.data_dir, "->", a.out_dir)
    for f in a.figs: {1: fig1, 2: fig2, 3: fig3, 4: fig4, 5: fig5}[f](a)
    df = pd.DataFrame(CMP); df.to_csv(os.path.join(a.out_dir, "numbers_comparison.csv"), index=False)
    print(f"\ncompared {len(df)} quantities; match yes: {(df.match=='yes').sum()}, NO: {(df.match=='NO').sum()}")
    if (df.match == "NO").any(): print(df[df.match == "NO"].to_string())


if __name__ == "__main__":
    main()
