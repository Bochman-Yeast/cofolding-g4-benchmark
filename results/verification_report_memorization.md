# Verification report: memorization / similarity control (regenerated)

Scripts: `memorization_control.py` (downloads the PDB DNA reference from RCSB Search + GraphQL, aligns, computes all statistics) and `compare_memorization.py` (comparison with saved values). Run log header lists package versions (python 3.11.16, biopython 1.88, numpy 2.4.6, pandas 2.3.3, scipy 1.17.1, statsmodels 0.15.0). Fixed bootstrap seed 20240601; alignments are deterministic. Run end-to-end from an empty cache; wall time about 35 s serial.

## Declared deviations / differences from the task
1. **Reference size not identical.** Regenerated today: 11,177 DNA entities, **6,936** unique sequences, 5,787 entries (saved: 11,188 / 6,944). The RCSB search was re-run live (DNA polymer entities, 12-80 nt, released <= 2021-09-30, experimental); the current PDB differs slightly from the earlier snapshot (re-annotation/obsoletion), and I cannot recover the exact earlier query. This did not change any query's maximum identity (see per-locus below).
2. **PDB IDs of pre-cutoff loci taken from the benchmark file** (`g4bench_raw.csv`, column Comments, row index = A_cd number; all 70 IDs are in the release-date file). The saved analysis instead mapped 66/70 by sequence and 4 by manual inspection. **The saved manual mapping disagrees with the benchmark for two loci:** saved A_cd0010 -> 7MSV, benchmark says A_cd0010 = 2KF7; saved A_cd0068 -> 6V0L, benchmark says A_cd0068 = **7MSV** (released 2021-10-20). (A_cd0055 -> 6V0L and A_cd0069 -> 7O1H agree.) So the post-cutoff entry in the "pre" set is A_cd0068 (AF3 correct, parallel), not A_cd0010 as stated in the saved report. In the saved analysis A_cd0068's own-entry exclusion removed 6V0L (the true near-identical neighbour, 18/19 matching), giving identity 0.789 instead of 0.947. The benchmark-based mapping is the better-supported one; the saved value for this locus looks like a mapping error. I did not alter the script to force agreement; a diagnostic flag `--own_override A_cd0068=6V0L` exists solely to show that this single locus explains the discrepancies (below).
3. Matching rule: the saved report does not state the algorithm. Primary rule (a priori): greedy globally-closest 1:1 pairs within label class without replacement (`match[...]`). Sensitivity: minimum-cost maximum-cardinality matching (`matchOpt[...]`). Bootstrap CIs use 5,000 resamples of pairs (seed fixed), so they are not expected to equal the saved ones exactly.
4. 'Correct' recomputed as seed1_top == label from the AF3 per-locus table (identical to saved `correct` for all 119 loci). Ties among equally scoring local alignments: first alignment returned by Biopython is used.
5. Multiprocessing is blocked in this sandbox; the script falls back to serial execution (no effect on results).

## A. Core statistics, benchmark-based mapping (script default)
| quantity | saved | regenerated | match |
|---|---|---|---|
| accuracy pre | 51/70 | 51/70 | yes |
| accuracy post | 26/49 | 26/49 | yes |
| Fisher P all | 0.033 | 0.033 | yes |
| non-parallel pre | 11/30 | 11/30 | yes |
| non-parallel post | 2/25 | 2/25 | yes |
| Fisher P non-parallel | 0.023 | 0.023 | yes |
| logit non-parallel correct~post+id_query OR | 0.13 | 0.13 | yes |
| logit non-parallel correct~post+id_query P | 0.038 | 0.038 | yes |
| logit all correct~post+id_query OR | 0.447 | 0.456 | no |
| logit all correct~post+id_query P | 0.085 | 0.095 | no |
| acc pre idq<0.90 | 21/27 | 20/26 | no |
| acc post idq<0.90 | 24/46 | 24/46 | yes |
| Fisher P idq<0.90 | 0.045 | 0.047 | no |
| Spearman id_query vs correct, pre non-parallel | -0.21 | -0.21 | yes |
| median id_query pre | 0.95 | 0.950 | yes |
| median id_query post | 0.783 | 0.783 | yes |
| median id_short pre | 1.0 | 1.000 | yes |
| median id_short post | 0.917 | 0.917 | yes |
| n post id_query>=0.90 | 3 | 3 | yes |
| per-locus max_id_query: loci equal to saved (|d|<1e-6) of 119 | 119 | 118 | no |
| per-locus max_id_query: max |difference| | 0 | 0.1579 | no |
| per-locus max_id_short: loci equal to saved (|d|<1e-6) of 119 | 119 | 118 | no |
| per-locus max_id_short: max |difference| | 0 | 0.1012 | no |

All core quantities reproduce except those that depend on the A_cd0068 identity: with 0.947 instead of 0.789, one pre-cutoff locus moves from the <0.90 bin to >=0.90 (accuracy pre <0.90: 20/26 vs 21/27, Fisher P 0.047 vs 0.045) and the all-loci adjusted OR shifts 0.447 -> 0.456 (P 0.085 -> 0.095). Conclusions are unchanged (non-parallel OR 0.13, P 0.038 identical). 118/119 per-locus identities are identical to the saved table; the one exception is A_cd0068 (max_id_query 0.947 vs 0.789; max_id_short 0.947 vs 0.846).

## B. Diagnostic: same run with the saved A_cd0068 own-entry assignment (6V0L)
All 23 core quantities and all 119 x 2 per-locus identities **match exactly** (`final_diag_savedmap/memorization_comparison.csv`, section below). This shows the reference-size difference (6,936 vs 6,944) and the alignment implementation reproduce the saved numbers; the only discrepancy is the A_cd0068 assignment.

| quantity | saved | regenerated | match |
|---|---|---|---|
| accuracy pre | 51/70 | 51/70 | yes |
| accuracy post | 26/49 | 26/49 | yes |
| Fisher P all | 0.033 | 0.033 | yes |
| non-parallel pre | 11/30 | 11/30 | yes |
| non-parallel post | 2/25 | 2/25 | yes |
| Fisher P non-parallel | 0.023 | 0.023 | yes |
| logit non-parallel correct~post+id_query OR | 0.13 | 0.13 | yes |
| logit non-parallel correct~post+id_query P | 0.038 | 0.038 | yes |
| logit all correct~post+id_query OR | 0.447 | 0.447 | yes |
| logit all correct~post+id_query P | 0.085 | 0.085 | yes |
| acc pre idq<0.90 | 21/27 | 21/27 | yes |
| acc post idq<0.90 | 24/46 | 24/46 | yes |
| Fisher P idq<0.90 | 0.045 | 0.045 | yes |
| Spearman id_query vs correct, pre non-parallel | -0.21 | -0.21 | yes |
| median id_query pre | 0.95 | 0.950 | yes |
| median id_query post | 0.783 | 0.783 | yes |
| median id_short pre | 1.0 | 1.000 | yes |
| median id_short post | 0.917 | 0.917 | yes |
| n post id_query>=0.90 | 3 | 3 | yes |
| per-locus max_id_query: loci equal to saved (|d|<1e-6) of 119 | 119 | 119 | yes |
| per-locus max_id_query: max |difference| | 0 | 0.0000 | yes |
| per-locus max_id_short: loci equal to saved (|d|<1e-6) of 119 | 119 | 119 | yes |
| per-locus max_id_short: max |difference| | 0 | 0.0000 | yes |

## C. Similarity-matched comparisons
The saved report's matched tables (1:1, within label class, caliper on identity, McNemar exact) were reproduced only partly. Under both the primary greedy rule and the optimal-matching sensitivity rule, some counts reproduce (caliper 0.02 query-normalised: 20 pairs, 0.800 vs 0.650, McNemar P 0.375 -- exact match with greedy rule), but most rows do not: e.g. saved short-normalised caliper 0.1 reported 48 pairs, 10 vs 0, P = 0.002; regenerated greedy (benchmark mapping) gives 42 pairs, 8 vs 1, P = 0.039; optimal matching gives 48 pairs but 9 vs 1, P = 0.021. **The P = 0.002 end of the draft's "P from 0.002 to 0.375" range is therefore not reproduced by any rule I tried; the regenerated range is about 0.021-0.375 (optimal) or 0.039-0.375 (greedy).** The accuracy differences (pre minus post) are about 0.09-0.17 in the regenerated variants (draft: 0.10-0.21). The original matching code was not saved; I did not search further matching rules to hit the saved values. Treat the matched-analysis P values as rule-dependent.

Greedy rule (primary), benchmark mapping:
| quantity | saved | regenerated | match |
|---|---|---|---|
| match[max_id_query,cal=0.02] n_pairs | 20 | 20 | yes |
| match[max_id_query,cal=0.02] acc_pre | 0.8 | 0.800 | yes |
| match[max_id_query,cal=0.02] acc_post | 0.65 | 0.650 | yes |
| match[max_id_query,cal=0.02] pre_only | 4 | 4 | yes |
| match[max_id_query,cal=0.02] post_only | 1 | 1 | yes |
| match[max_id_query,cal=0.02] McNemar P | 0.375 | 0.375 | yes |
| match[max_id_query,cal=0.05] n_pairs | 29 | 27 | no |
| match[max_id_query,cal=0.05] acc_pre | 0.793 | 0.815 | no |
| match[max_id_query,cal=0.05] acc_post | 0.655 | 0.667 | no |
| match[max_id_query,cal=0.05] pre_only | 4 | 5 | no |
| match[max_id_query,cal=0.05] post_only | 0 | 1 | no |
| match[max_id_query,cal=0.05] McNemar P | 0.125 | 0.219 | no |
| match[max_id_query,cal=0.1] n_pairs | 37 | 31 | no |
| match[max_id_query,cal=0.1] acc_pre | 0.811 | 0.742 | no |
| match[max_id_query,cal=0.1] acc_post | 0.649 | 0.613 | no |
| match[max_id_query,cal=0.1] pre_only | 7 | 6 | no |
| match[max_id_query,cal=0.1] post_only | 1 | 2 | no |
| match[max_id_query,cal=0.1] McNemar P | 0.07 | 0.289 | no |
| match[max_id_short,cal=0.02] n_pairs | 29 | 28 | no |
| match[max_id_short,cal=0.02] acc_pre | 0.69 | 0.679 | no |
| match[max_id_short,cal=0.02] acc_post | 0.586 | 0.571 | no |
| match[max_id_short,cal=0.02] pre_only | 4 | 4 | yes |
| match[max_id_short,cal=0.02] post_only | 1 | 1 | yes |
| match[max_id_short,cal=0.02] McNemar P | 0.375 | 0.375 | yes |
| match[max_id_short,cal=0.05] n_pairs | 35 | 33 | no |
| match[max_id_short,cal=0.05] acc_pre | 0.686 | 0.667 | no |
| match[max_id_short,cal=0.05] acc_post | 0.571 | 0.576 | no |
| match[max_id_short,cal=0.05] pre_only | 5 | 4 | no |
| match[max_id_short,cal=0.05] post_only | 1 | 1 | yes |
| match[max_id_short,cal=0.05] McNemar P | 0.219 | 0.375 | no |
| match[max_id_short,cal=0.1] n_pairs | 48 | 42 | no |
| match[max_id_short,cal=0.1] acc_pre | 0.729 | 0.690 | no |
| match[max_id_short,cal=0.1] acc_post | 0.521 | 0.524 | no |
| match[max_id_short,cal=0.1] pre_only | 10 | 8 | no |
| match[max_id_short,cal=0.1] post_only | 0 | 1 | no |
| match[max_id_short,cal=0.1] McNemar P | 0.002 | 0.039 | no |

Greedy rule, diagnostic run (saved A_cd0068 assignment):
| quantity | saved | regenerated | match |
|---|---|---|---|
| match[max_id_query,cal=0.02] n_pairs | 20 | 20 | yes |
| match[max_id_query,cal=0.02] acc_pre | 0.8 | 0.800 | yes |
| match[max_id_query,cal=0.02] acc_post | 0.65 | 0.650 | yes |
| match[max_id_query,cal=0.02] pre_only | 4 | 4 | yes |
| match[max_id_query,cal=0.02] post_only | 1 | 1 | yes |
| match[max_id_query,cal=0.02] McNemar P | 0.375 | 0.375 | yes |
| match[max_id_query,cal=0.05] n_pairs | 29 | 27 | no |
| match[max_id_query,cal=0.05] acc_pre | 0.793 | 0.815 | no |
| match[max_id_query,cal=0.05] acc_post | 0.655 | 0.667 | no |
| match[max_id_query,cal=0.05] pre_only | 4 | 5 | no |
| match[max_id_query,cal=0.05] post_only | 0 | 1 | no |
| match[max_id_query,cal=0.05] McNemar P | 0.125 | 0.219 | no |
| match[max_id_query,cal=0.1] n_pairs | 37 | 32 | no |
| match[max_id_query,cal=0.1] acc_pre | 0.811 | 0.750 | no |
| match[max_id_query,cal=0.1] acc_post | 0.649 | 0.625 | no |
| match[max_id_query,cal=0.1] pre_only | 7 | 6 | no |
| match[max_id_query,cal=0.1] post_only | 1 | 2 | no |
| match[max_id_query,cal=0.1] McNemar P | 0.07 | 0.289 | no |
| match[max_id_short,cal=0.02] n_pairs | 29 | 29 | yes |
| match[max_id_short,cal=0.02] acc_pre | 0.69 | 0.690 | yes |
| match[max_id_short,cal=0.02] acc_post | 0.586 | 0.586 | yes |
| match[max_id_short,cal=0.02] pre_only | 4 | 4 | yes |
| match[max_id_short,cal=0.02] post_only | 1 | 1 | yes |
| match[max_id_short,cal=0.02] McNemar P | 0.375 | 0.375 | yes |
| match[max_id_short,cal=0.05] n_pairs | 35 | 34 | no |
| match[max_id_short,cal=0.05] acc_pre | 0.686 | 0.676 | no |
| match[max_id_short,cal=0.05] acc_post | 0.571 | 0.588 | no |
| match[max_id_short,cal=0.05] pre_only | 5 | 4 | no |
| match[max_id_short,cal=0.05] post_only | 1 | 1 | yes |
| match[max_id_short,cal=0.05] McNemar P | 0.219 | 0.375 | no |
| match[max_id_short,cal=0.1] n_pairs | 48 | 43 | no |
| match[max_id_short,cal=0.1] acc_pre | 0.729 | 0.698 | no |
| match[max_id_short,cal=0.1] acc_post | 0.521 | 0.535 | no |
| match[max_id_short,cal=0.1] pre_only | 10 | 8 | no |
| match[max_id_short,cal=0.1] post_only | 0 | 1 | no |
| match[max_id_short,cal=0.1] McNemar P | 0.002 | 0.039 | no |

Optimal-matching rule (sensitivity), benchmark mapping:
| quantity | saved | regenerated | match |
|---|---|---|---|
| matchOpt[max_id_query,cal=0.02] n_pairs | 20 | 21 | no |
| matchOpt[max_id_query,cal=0.02] acc_pre | 0.8 | 0.810 | no |
| matchOpt[max_id_query,cal=0.02] acc_post | 0.65 | 0.667 | no |
| matchOpt[max_id_query,cal=0.02] pre_only | 4 | 4 | yes |
| matchOpt[max_id_query,cal=0.02] post_only | 1 | 1 | yes |
| matchOpt[max_id_query,cal=0.02] McNemar P | 0.375 | 0.375 | yes |
| matchOpt[max_id_query,cal=0.05] n_pairs | 29 | 29 | yes |
| matchOpt[max_id_query,cal=0.05] acc_pre | 0.793 | 0.759 | no |
| matchOpt[max_id_query,cal=0.05] acc_post | 0.655 | 0.655 | yes |
| matchOpt[max_id_query,cal=0.05] pre_only | 4 | 4 | yes |
| matchOpt[max_id_query,cal=0.05] post_only | 0 | 1 | no |
| matchOpt[max_id_query,cal=0.05] McNemar P | 0.125 | 0.375 | no |
| matchOpt[max_id_query,cal=0.1] n_pairs | 37 | 38 | no |
| matchOpt[max_id_query,cal=0.1] acc_pre | 0.811 | 0.763 | no |
| matchOpt[max_id_query,cal=0.1] acc_post | 0.649 | 0.605 | no |
| matchOpt[max_id_query,cal=0.1] pre_only | 7 | 7 | yes |
| matchOpt[max_id_query,cal=0.1] post_only | 1 | 1 | yes |
| matchOpt[max_id_query,cal=0.1] McNemar P | 0.07 | 0.070 | yes |
| matchOpt[max_id_short,cal=0.02] n_pairs | 29 | 28 | no |
| matchOpt[max_id_short,cal=0.02] acc_pre | 0.69 | 0.679 | no |
| matchOpt[max_id_short,cal=0.02] acc_post | 0.586 | 0.571 | no |
| matchOpt[max_id_short,cal=0.02] pre_only | 4 | 4 | yes |
| matchOpt[max_id_short,cal=0.02] post_only | 1 | 1 | yes |
| matchOpt[max_id_short,cal=0.02] McNemar P | 0.375 | 0.375 | yes |
| matchOpt[max_id_short,cal=0.05] n_pairs | 35 | 34 | no |
| matchOpt[max_id_short,cal=0.05] acc_pre | 0.686 | 0.676 | no |
| matchOpt[max_id_short,cal=0.05] acc_post | 0.571 | 0.559 | no |
| matchOpt[max_id_short,cal=0.05] pre_only | 5 | 5 | yes |
| matchOpt[max_id_short,cal=0.05] post_only | 1 | 1 | yes |
| matchOpt[max_id_short,cal=0.05] McNemar P | 0.219 | 0.219 | yes |
| matchOpt[max_id_short,cal=0.1] n_pairs | 48 | 48 | yes |
| matchOpt[max_id_short,cal=0.1] acc_pre | 0.729 | 0.708 | no |
| matchOpt[max_id_short,cal=0.1] acc_post | 0.521 | 0.542 | no |
| matchOpt[max_id_short,cal=0.1] pre_only | 10 | 9 | no |
| matchOpt[max_id_short,cal=0.1] post_only | 0 | 1 | no |
| matchOpt[max_id_short,cal=0.1] McNemar P | 0.002 | 0.021 | no |

## D. With and without the post-cutoff entry in the 'pre' set (7MSV = A_cd0068 in the benchmark mapping)
Columns: with 7MSV (70 pre loci) vs without (69 pre loci), regenerated values.

| quantity | saved | regenerated | match |
|---|---|---|---|
| [no 7MSV] acc_pre | (with 7MSV) 51/70 | 50/69 | n/a |
| [no 7MSV] acc_post | (with 7MSV) 26/49 | 26/49 | n/a |
| [no 7MSV] fisher_P_all | (with 7MSV) 0.03264 | 0.03392 | n/a |
| [no 7MSV] nonparallel_pre | (with 7MSV) 11/30 | 11/30 | n/a |
| [no 7MSV] fisher_P_nonparallel | (with 7MSV) 0.02345 | 0.02345 | n/a |
| [no 7MSV] median_max_id_query_pre | (with 7MSV) 0.94987 | 0.95238 | n/a |
| [no 7MSV] acc_pre_idq<0.90 | (with 7MSV) 20/26 | 20/26 | n/a |
| [no 7MSV] fisher_P_idq<0.90 | (with 7MSV) 0.04682 | 0.04682 | n/a |
| [no 7MSV] nonparallel: correct~post+max_id_query | OR_post | (with 7MSV) 0.13045 | 0.13045 | n/a |
| [no 7MSV] nonparallel: correct~post+max_id_query | p | (with 7MSV) 0.03769 | 0.03769 | n/a |
| [no 7MSV] all: correct~post+max_id_query | OR_post | (with 7MSV) 0.45628 | 0.46285 | n/a |
| [no 7MSV] all: correct~post+max_id_query | p | (with 7MSV) 0.09474 | 0.10080 | n/a |
| [no 7MSV] spearman_max_id_query_vs_correct_pre_nonparallel | (with 7MSV) -0.2084 | -0.2084 | n/a |

Excluding 7MSV leaves post-cutoff results essentially unchanged: pre accuracy 50/69, Fisher P 0.034 (vs 0.033), non-parallel results unchanged (11/30 vs 2/25, P 0.023, OR 0.13, P 0.038), all-loci adjusted OR 0.463, P 0.10. Note that the saved report's implied 7MSV locus (A_cd0010, incorrect) differs from the benchmark's (A_cd0068, correct); dropping the true 7MSV locus removes a correct parallel locus.

## Summary
- Reproduced exactly (benchmark mapping): 51/70 vs 26/49 with Fisher P 0.033; non-parallel 11/30 vs 2/25, P 0.023; non-parallel logistic OR 0.13, P 0.038; accuracy below 0.90 identity for post (24/46); Spearman -0.21; medians 0.95 / 0.783 (0.917 for short); 3 post loci >= 0.90.
- Not reproduced because of one locus mapping (A_cd0068): all-loci adjusted OR 0.456 (saved 0.447), P 0.095 (saved 0.085), pre <0.90 accuracy 20/26 (saved 21/27), P 0.047 (saved 0.045). With the saved mapping they reproduce exactly.
- Matched-pair results: partially reproduced; the P = 0.002 value is not reproduced.
- Reference size: 11,177 / 6,936 vs 11,188 / 6,944 (live API drift).
