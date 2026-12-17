# Verification report: rebuilding the post-cutoff G4 structure set

Run date 2026-12-08. Script: [build_post_cutoff_set.py]({{artifact:528c54fd-2965-4e6a-9ef3-26ba8ec6ac93}}). Package versions printed at run time: Python 3.11.16, numpy 2.4.6, pandas 2.3.3, gemmi 0.7.5, Biopython 1.88, requests 2.34.2. The saved table (`post_cutoff_g4_set.csv`, 200 rows) was only read, never altered. The script uses no random numbers (a `--seed` option is accepted but unused). All numbers below are copied from the run logs ([run_logs.txt]({{artifact:7dfc5566-68eb-4753-ae93-d4d1b27eb0d6}})).

## Headline

1. **The search recovers 141 of the 148 saved entries** under the exact thresholds in the draft (N1-O6 < 3.3 Å, N2-N7 < 3.5 Å). It finds 2 entries the saved table lacks. A relaxed H-bond variant (exploratory, run C) recovers 148/148.
2. **The final set is not reproduced exactly: 46 regenerated vs 49 saved** (45 shared, 4 saved-only, 1 regenerated-only).
3. **The saved topology labels do not follow the rule written in the Methods.** The saved `topology_calc` is a function of the saved strand-direction column (`dirs`) in all 176 non-complex rows (parallel = all tracts the same direction, 2:2 = antiparallel, 3:1 = hybrid). It is not a function of the saved `chi` column. Applying the draft's χ rule (syn fraction 0.12/0.38) to the saved χ strings of the 49 final loci changes 8 labels (hybrid to antiparallel), giving 24 parallel / 6 hybrid / 19 antiparallel instead of 24/14/11. The saved χ strings themselves were also built with a syn window of 0° to about 120° (on an earlier revision of the stack rule, a grid search over windows gave lower bound 0° and upper bound 102° to 124° for exact agreement of syn counts on all matched stacks), not the −90° to +90° stated in the draft. **The Methods text and the label provenance need to be reconciled before submission.** I did not recompute any AF3 accuracy on the alternative labels.

## Comparison tables (saved value vs regenerated value)

Runs: **A** = draft χ rule for labels; **B** = same geometry, strand-direction readout for labels (reproduces the saved labels); **C** = exploratory, relaxed H-bond rule (either distance criterion), strand-direction labels. A and B differ only in the label columns; candidate lists and retained sets are identical.

### Candidate list (run A/B)

| Quantity | Saved | Regenerated | Match |
|---|---|---|---|
| Candidate entries | 148 | 143 | no |
| Candidate stack rows | 200 | 194 | no |
| Saved entries recovered | 148 | 141 | no (7 missed) |
| Entries found that the saved table lacks | 0 | 2 (8QKX, 9PLC) | no |
| Stack rows matched on (entry, tract set) | 200 | 146 | no |
| Retained after redundancy filter (rows / entries) | 87 / 81 | 86 / 80 | no |

Missed entries (A/B): 7ALU, 7OAR, 7ZKO, 8P6B, 9E2W, 9FTA, 9IMY. Cause: tetrad detection under the strict 3.3/3.5 Å AND rule (for example in 7OAR a true tetrad edge 7→11 has N1-O6 = 3.39 Å). The relaxed rule (run C) recovers all seven. Extra entries: 8QKX is a bimolecular quadruplex-duplex NMR entry (retained; saved table has no row for it); 9PLC is a 2-tetrad X-ray stack with 4 one-residue tracts, removed by the filter as ≥90 % identical to a pre-cutoff sequence. I do not know why the saved search did not list them.

### Matched stack rows (146 rows matched on entry + tract set)

| Quantity | Saved | Regenerated | Match |
|---|---|---|---|
| mol (uni/bi/tetra) | – | – | 146/146 yes |
| Number of tetrads | – | – | 146/146 yes |
| Number of tracts | – | – | 146/146 yes |
| complex_flag (rule inferred from the saved table) | – | – | 146/146 yes |
| Chain sequence (entity canonical sequence) | – | – | 146/146 yes |
| χ string, literal | – | – | 77/146 no (guanine/tetrad order differs) |
| χ string, order-insensitive, draft window (−90°, 90°) | – | – | 110/146 no |
| χ string, order-insensitive, window (0°, 120°) (diagnostic run with the same geometry code, output not saved) | – | – | 146/146 yes |
| Topology, draft χ rule (A) | – | – | 115/146 no |
| Topology, strand-direction readout (B) | – | – | 142/146 no (4 differ) |
| Retained flag | – | – | 146/146 yes |
| Identity to benchmark, ≥0.90 decision | – | – | 146/146 yes |
| Identity to pre-cutoff PDB, ≥0.90 decision | – | – | 146/146 yes |
| Identity values equal within 0.003 (bench / pre-cutoff) | – | – | 133 / 129 of 146 |

The identity values are not an independent test: the alignment scoring (global; match 1, mismatch 0, gap open −1, extend −0.5; identity = matches/longer sequence) was calibrated on 50 randomly drawn saved sequences because the original scheme was not saved. On the other 35 unique sequences (held out): bench equal within 0.003 in 30/35, pre-cutoff in 31/35, ≥0.90 decision 35/35 for both, largest absolute difference 0.043 (bench) and 0.25 (pre-cutoff). The first local-alignment definition I tried (matches/query length) gave identity 1.0 for gapped alignments and removed or kept the wrong entries, so it was abandoned.

### Final retained set (unimolecular, non-complex, one entry per unique sequence, lowest PDB ID)

| Quantity | Saved | Regenerated (strand readout, B) | Regenerated (draft χ rule, A) | Match |
|---|---|---|---|---|
| Final n | 49 | 46 | 46 | no |
| Parallel / hybrid / antiparallel | 24 / 14 / 11 | 22 / 12 / 12 | 21 / 3 / 22 | no |
| NMR / X-ray / cryo-EM | 31 / 12 / 6 | 30 / 11 / 5 | 30 / 11 / 5 | no |
| Unique sequences shared with saved | 49 | 45 | 45 | no |
| Labels agreeing on the 45 shared entries | – | 44/45 (8KF9: saved hybrid, regenerated antiparallel) | 33/45 (11 hybrid→antiparallel, 8DUT parallel→hybrid) | B nearly; A no |

Saved-only: 7OAR, 9E2W, 9IMY (no stack detected), 7XH9 (see below). Regenerated-only: 8TAA. Under the relaxed H-bond variant (C) the final set has 48 entries, 48 shared, only 7XH9 missing, labels 23/13/12 (parallel/hybrid/antiparallel), methods 31/11/6.

Why 7XH9 and 8TAA differ: the saved table splits stacked dimeric G4s (7X7G, 7XDH, 7XH9, 7XHD, 7XIE) into separate 2-tetrad "unimolecular" stacks plus one flagged interface stack, and keeps 8TAA/9C46 as one 4-tetrad "complex" stack. My stack rule (sequence-consecutive guanines AND centroid ≤5 Å) merges the dimer into one 6-tetrad bimolecular stack and splits 8TAA into a complex 2-tetrad stack and a clean 2-tetrad stack. The saved segmentation rule could not be recovered, so these 54 saved-only and 48 regenerated-only stack rows (by tract set) remain unexplained.

### Cross-check against papers (annotation only)

Of 75 retained matched rows, the regenerated keyword cross-check class equals the saved class in 66. All 9 disagreements involve rows the saved table marked non-unimolecular (6) or `no_topology_text` vs `DISAGREE` (3). The paper text scanned is entry title, citation title and PubMed abstract; full texts were not read.

## What is documented in the script as an assumption (not recoverable from the draft)

- Search design: all experimental entries with a DNA polymer entity released 2021-10-01 to 2026-11-30 (5,226), prefiltered by sequence (entity 5-80 nt, ≥8 G in total, contains GG, G fraction ≥0.25) to 1,604 entries that are downloaded. The prefilter recovers all 148 saved entries. Limits: G4s in DNA chains >80 nt, G-poor sequences, symmetry-generated tetrads (no symmetry mates are built), DNA/RNA hybrids (excluded by the API DNA type). RCSB content changes, so a later run can differ.
- Only model 1 of NMR ensembles is analysed (saved nmodels up to 20; whether the original used a representative model is unknown).
- Stack rule, minimum 2 tetrads, complex_flag (≥2 one-residue tracts), and the final-set rule (one lowest-ID entry per unique sequence among non-complex unimolecular retained rows) were inferred from the saved table and the AF3 per-locus table (the 49 saved final IDs were taken from `set == A_postcutoff`).
- The keyword search (218 hits, 70 outside the prefilter) is recorded in a diagnostic column only.

## Deviations from the task

1. The script's default thresholds are the draft's, but it additionally emits the strand-direction readout and offers `--label-source dirs`, because the saved labels follow that readout; the χ-rule run is A.
2. The stack rule, complex rule, final-set rule and identity scoring are inferred or calibrated; I tuned the identity scoring and the stack rule (adjacency, geometry, both; several distance cut-offs tried) and tested a relaxed H-bond rule against the saved table, so run B/C agreement with the saved table is partly by design. Run A with draft thresholds is the unbiased reading of the Methods.
3. Exact reproduction was not achieved; no script setting was changed to force the 49.
4. Full-text papers were not read; cross-check uses abstracts only.

## Files

- [build_post_cutoff_set.py]({{artifact:528c54fd-2965-4e6a-9ef3-26ba8ec6ac93}}): script
- [regenerated_candidates_A_chi_draftrule.csv]({{artifact:20ba37ff-4c83-48d5-bb4e-603a641bf385}}): regenerated candidate table (carries both topology readouts)
- [regenerated_final_set_A_chi_draftrule.csv]({{artifact:3c6946ef-3036-4521-b95d-a626b54cc4ff}}), [regenerated_final_set_B_strand_readout.csv]({{artifact:7dd98c92-0e46-442d-9f52-73d2063e56a1}}): final sets under each label rule
- [compare_entry_level_A.csv]({{artifact:b43a6f52-92f3-45f1-b2f3-642e0984da4b}}), [compare_row_level_A.csv]({{artifact:80ea331b-dd19-4825-a0a6-773afc3d0434}}): entry-level and row-level comparison with the saved table
- [regenerated_candidates_C_exploratory_relaxed_hbond.csv]({{artifact:31ef7d89-364d-4066-a91e-9dc0c9b487ec}}), [compare_entry_level_C.csv]({{artifact:d94db663-1f16-4396-ad4b-feeb6bd063c6}}): exploratory relaxed-H-bond run
- [run_logs.txt]({{artifact:7dfc5566-68eb-4753-ae93-d4d1b27eb0d6}}): run headers and comparison summaries for A, B, C
