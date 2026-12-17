# Code bundle for "Co-folding models default to parallel G-quadruplexes and respond little to lesions or point mutations"

Everything here was either saved from the production run (original_pipeline/) or rewritten on 8 Dec 2026 to replace code that was never saved (rewritten/). Each rewritten script was run end to end and compared with the saved result; the comparison reports are in verification/. Nothing was adjusted to force agreement. Cluster account names appear in the sbatch files; no credentials are included.

## Run order (what regenerates what)
1. Inputs: `rewritten/build_af3_inputs.py` writes the AlphaFold 3 JSON inputs from the job manifests (verified byte-for-byte against three input files kept on Quartz: a topology job and two lesion jobs; cation-screen inputs were not checked because those files were no longer on disk). Protein-G4 constructs: `original_pipeline/derive_mutant_data.py` and `construct_manifest_aug.csv`.
2. AlphaFold 3 on Quartz: `original_pipeline/worker.sh` (bare DNA, work queue), `worker_protein.sh` (protein-G4), the sbatch files. Boltz-2: `run_boltz.py` (desktop) and the H100 check via `score_boltz_check.py`. Chai-1: `run_chai_quartz.py`, `run_chai_shard.py`, `score_chai2.py` (H100). `run_chai.py` and `chai_shim.py` are the invalid desktop runs.
3. Scoring: `g4score.py` / `g4score_v2.py` (topology readouts, Hoogsteen tetrad detection, cation seating `near4`), `score_chunk.py`, `run_chunk.sh`; protein-G4 interface scores: `score_interface.py`, `run_scoring.py`; statistics of the perturbation test: `trust_test.py`.
4. Numbers: `rewritten/reproduce_numbers.py --data <folder of CSVs>` regenerates the topology, Boltz-2, Chai-1, readout-ceiling, cation, lesion and perturbation-test numbers (output in verification/reproduced_numbers.csv). Fixed bootstrap seed 20261208.
5. Memorization control: `rewritten/memorization_control.py` (downloads the PDB DNA reference itself) and `compare_memorization.py`.
6. Post-cutoff structure set: `rewritten/build_post_cutoff_set.py` (see limits below).
7. Figures 1-5: `rewritten/make_figures.py`; regime map (Table 2, Figure 6) and graphical abstract: `rewritten/make_regime_map_and_graphical_abstract.py`; supplement: `rewritten/build_supplement_tables.py`.

## Status of each rewritten script
| Script | Reproduces the saved result? |
|---|---|
| reproduce_numbers.py | Yes for every quantity it covers (values match HANDOFF_02_quantitative_claims.csv); bootstrap intervals agree to about 0.003 because the original runs were unseeded; per-seed accuracy range 0.480-0.510 versus 0.481-0.507 in the draft (tie-breaking of equal ranking scores) |
| build_af3_inputs.py | Yes for the three input files compared |
| build_supplement_tables.py | Yes (all eight tables identical to the saved workbook apart from rounding) |
| make_figures.py | 131 of 132 compared numbers match; the Spearman rho in Figure 3b is -0.78 (distance versus radius fit), the original caption had +0.78 |
| memorization_control.py | Core statistics reproduce; one locus (A_cd0068) had a wrong PDB assignment in the original analysis, which changes four numbers slightly (corrected in the manuscript); similarity-matched P values only partly reproduce because the matching code was lost (greedy and optimal matching rules now stated) |
| build_post_cutoff_set.py | Partly: rebuilds 46 of the 49 structures (45 shared); several rules (stack definition, complex flag, final selection, identity-filter scoring) had to be inferred. Not a substitute for the saved candidate table |
| make_regime_map_and_graphical_abstract.py | New items; numbers are copied from the results |

## Known problems found while rewriting
- The saved post-cutoff labels follow the strand-direction readout (all strands one direction = parallel, 2:2 = antiparallel, 3:1 = hybrid), not the glycosidic-chi rule written in the earlier Methods. The saved chi strings count a guanine as syn over roughly 0 to 120 degrees, not -90 to +90. Applying the chi rule would relabel 8 of 49 structures (24/6/19 instead of 24/14/11).
- chai1_935_per_locus.csv contained a stray `top_conf` column copied from Boltz-2; use chai1_935_per_locus_clean.csv.
- No analysis-kernel package versions were recorded for the original runs; the rewritten scripts print versions at run time.
