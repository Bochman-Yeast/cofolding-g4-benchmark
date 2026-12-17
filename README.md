# Co-folding models default to parallel G-quadruplexes and respond little to lesions or point mutations

**Spencer J. Gray and Matthew L. Bochman**  
Molecular & Cellular Biochemistry, Indiana University Bloomington

> Paper submitted to *NAR Genomics and Bioinformatics* (December 2026).

---

## Overview

This repository contains the analysis code and all primary result tables for the manuscript.  We benchmark three structure co-folding predictors — AlphaFold 3 (AF3), Boltz-2, and Chai-1 — against G-quadruplex (G4) DNA topology, cation seating, chemical lesions, and protein-interface perturbations.

**Main findings**

| Question | Verdict |
|---|---|
| Do co-folding models predict G4 topology reliably? | No — all three default to parallel regardless of sequence |
| Does confidence separate correct from incorrect calls? | No |
| Does accuracy depend on training-set exposure? | Lower post-cutoff, but similarity and class mix do not explain it |
| Does AF3 seat cations chemically? | Consistent with stability orders, but ionic radius explains it equally well |
| Does AF3 confidence report mutation effects on binding? | No — ipTM and local PAE do not separate binding-deficient from control mutants |

---

## Repository layout

```
code/
  rewritten/          # Verified analysis scripts (run-order in 00_README_code.md)
  original_pipeline/  # Original Quartz pipeline scripts (sbatch/shell wrappers in archive)
  00_README_code.md   # Run order, inputs, and expected outputs for each script
data/
  g4bench_loci.csv           # 1,005 G4 sequences from G4ShapePredictor (Liew et al. 2024)
  post_cutoff_g4_set.csv     # 49 post-cutoff PDB G4 entries
  pdb_present_release_dates.csv  # PDB release dates for the 70 NMR benchmark structures
  panel.csv                  # 54-entry protein–G4 perturbation panel (Table S1)
  construct_manifest_aug.csv # All 82 AF3 construct definitions
  yeast_loci_final.csv       # 1,044 S. cerevisiae G4 loci
  recql4_pathogenic_missense.csv  # ClinVar RECQL4 alleles used in the panel
results/
  af3_bareG4_per_locus_chi.csv    # AF3 per-locus topology calls (χ readout)
  boltz2_per_locus.csv            # Boltz-2 per-locus calls
  chai1_935_per_locus_clean.csv   # Chai-1 per-locus calls (all 935 CD-labelled loci)
  lesion_C2_results.csv           # AF3 lesion-screen Hoogsteen pair counts
  trust_per_mutant_stats.csv      # Per-variant ipTM and PAE statistics
  trust_auc_summary.csv           # AUROC summary for the perturbation test (Table S8)
  memorization_per_locus_regenerated.csv  # Memorization control per-locus data
  Table2_regime_map.csv           # Regime map (Table 2 in main text)
  [+ additional verification and intermediate tables]
supplement/
  Supplementary_Information.docx  # Supplementary Figure S1 and Tables S2–S5
  Supplementary_Tables_S1-S8_v2.xlsx  # All supplementary tables
```

---

## Reproducing the analysis

### Requirements

```bash
pip install pandas numpy scipy matplotlib seaborn biopython openpyxl
```

AF3 3.0.3, Boltz-2 2.2.1, and Chai-1 0.6.1 must be installed separately; see [structure prediction prerequisites](code/00_README_code.md). All structure prediction jobs were run on IU Quartz (H100 GPUs); the per-locus result tables in `results/` are the primary deposited outputs and can be used without re-running the predictors.

### Run order

See [`code/00_README_code.md`](code/00_README_code.md) for the full run order. In brief:

```bash
# 1. Reproduce all numbers quoted in the paper
python code/rewritten/reproduce_numbers.py

# 2. Re-generate figures
python code/rewritten/make_figures.py

# 3. Rebuild supplementary tables
python code/rewritten/build_supplement_tables.py

# 4. Memorization control
python code/rewritten/memorization_control.py
```

---

## Data sources

- **G4 topology benchmark (G4Bench):** G4ShapePredictor dataset (Liew *et al.*, *Sci. Rep.*, 2024; doi:[10.1038/s41598-024-74826-2](https://doi.org/10.1038/s41598-024-74826-2))
- **Post-cutoff PDB G4 structures:** downloaded from RCSB PDB (accessed December 2026)
- **Yeast G4 loci:** Gray & Bochman (2026), bioRxiv doi:[10.64898/2026.07.07.737069](https://doi.org/10.64898/2026.07.07.737069)
- **Protein panel:** published structures from RCSB PDB (accessions in `data/panel.csv`)
- **ClinVar RECQL4 variants:** NCBI ClinVar (accessed December 2026)

---

## Citation

If you use this code or data, please cite:

> Gray SJ, Bochman ML. Co-folding models default to parallel G-quadruplexes and respond little to lesions or point mutations. *NAR Genomics and Bioinformatics* (2026). doi: [TO BE ADDED AFTER PUBLICATION] | Zenodo archive: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25341625.svg)](https://doi.org/10.5281/zenodo.25341625)

---

## License

Code is released under the **MIT License**. Data files derived from public databases retain their original licenses (see individual source citations above).
