[![DOI](https://img.shields.io/badge/DOI-10.26434/chemrxiv.15015265/v1-green)](https://doi.org/10.26434/chemrxiv.15015265/v1
) [![License: CC BY-NC-ND 4.0](https://img.shields.io/badge/License-CC%20BY--NC--ND%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by-nc-nd/4.0/)

[![DOI](https://img.shields.io/badge/DOI-10.5281/zenodo.25716504-blue)](https://doi.org/10.5281/zenodo.25716504) [![License: CC BY-NC-ND 4.0](https://img.shields.io/badge/License-CC%20BY--NC--ND%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by-nc-nd/4.0/)

[![DOI](https://img.shields.io/badge/DOI-10.26434/chemrxiv.15013509/v1-green)](https://doi.org/10.26434/chemrxiv.15013509/v1) [![License: CC BY-NC-ND 4.0](https://img.shields.io/badge/License-CC%20BY--NC--ND%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by-nc-nd/4.0/)

[![DOI](https://img.shields.io/badge/DOI-10.5281/zenodo.24857915-blue)](https://doi.org/10.5281/zenodo.24857915) [![License: CC BY-NC-ND 4.0](https://img.shields.io/badge/License-CC%20BY--NC--ND%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by-nc-nd/4.0/)

[![DOI](https://img.shields.io/badge/DOI-10.5281/zenodo.24855804-blue)](https://doi.org/10.5281/zenodo.24855804) [![License: CC BY-NC-ND 4.0](https://img.shields.io/badge/License-CC%20BY--NC--ND%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by-nc-nd/4.0/)

# UPDSF v6.3.0 — UNIFIED PREBIOTIC DNA SELECTION FRAMEWORK

**Chemical Filtering and Thymine-over-Uracil Enrichment Model**
Mass-Consistent | Kinetically-Consistent | Provenance-Tracked



Environment: 🐍 Python 3.8+

## Author: Seyed Mohammad Reza Hashemi (Reza Hashemi)

## ORCID: 0009-0002-0645-5180

---

## Overview

UPDSF is a stochastic, mass-consistent simulator of prebiotic nucleotide chemistry that asks a
classical question with modern tools: **could environmental chemical filtering alone — without
enzymes, templates, or encoding — have enriched thymine (deoxyribose-based) nucleotides over
uracil (ribose-based) nucleotides in the first nucleic-acid-like polymers?**

The U/T comparison is *paired*: U is modeled as a **ribonucleotide** and T as a
**deoxyribonucleotide**, so the Chemical Selection Index (CSI) isolates the chemical
consequences of the sugar scaffold rather than the base alone.

The framework demonstrates a **chemical filter, not Darwinian evolution**: a non-Darwinian,
purely dissipative selection driven by differential hydrolytic destruction.

<br>
<br>

📂 **Complete Analysis: Matter World Hypothesis**

The detailed reports and raw data for Complete Analysis:  Matter World Hypothesis can be found in the 📄 [Matter World Hypothesis](Matter_World_Hypothesis.md)

<br>
<br>

## Key features

- **Mass-consistent engine** — bookkeeping conserved to ~10⁻¹⁵ relative error; consumed-identity
  residuals exactly zero.
- **Provenance tracking** — every parameter tagged as `literature` / `assumed` / `imposed` /
  `derived`; no hidden knobs.
- **Decomposable Chemical Selection Index (CSI)** — multiplicative split into a direct
  DNA-vs-free-pool discrimination term (D) and a free-pool drift term (F), with controls
  (zero-UV, equal-pools, matched-influx) that make the decomposition auditable.
- **Six-species nucleotide registry** — U, T, A, G, C, X with explicit sugar, free-pool form,
  polymer form, and role; C→U and G→X deamination; lipid compartments; clay adsorption; UV
  photochemistry at 260 nm.
- **Reproducible** — deterministic seed policy
  (`grid: 42 + i*100 + j + rep*10007; confirmatory: 900000 + rep*7919`), dt = 60 s.

## Headline results (90 °C, pH 11, dark hydrothermal-vent scenario, 240 h)

| Quantity | Value |
|---|---|
| CSI (T-over-U enrichment in DNA) | **2.08 ± 0.02** (200 replicates, CV 0.95%) |
| Direct discrimination term (D) | 1.79 |
| Free-pool drift term (F) | 1.17 |
| Extrapolated U/T hydrolytic stability ratio | ~357 (robust: CSI 2.07–2.10 across Ea_T 28–36 kcal/mol) |
| UV contribution | ΔCSI < 2% (selection survives the full flux × quantum-yield grid) |
| Long-horizon filter strength | CSI 64 at 10,000 h (rising regime) |
| Time to CSI peak | ~232 h (still rising at horizon end) |

**Negative results are reported in full:** UV, lipid T-entry, and T-hydrolysis multipliers are
inert; high CSI values obtained by destroying the population (extreme UV corner,
no-compartments) are flagged as enrichment-by-elimination artifacts.

## Outputs

Each experiment exports machine-readable JSON + CSV: per-replicate raw series, summary
statistics (mean/SD/quantiles), paired deltas, regime and shape classifications, and full
mass-balance audit fields.

## Repository contents

- `UPDSF_v6.3.0.py` — the simulator (single-file, standard library only)
- `results/` — analysis JSON and summary CSVs from the simulation campaign


## Citation

Reza Hashemi. (2026). mrhashemi2000/UPDSF_v6.3.0: Initial release [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.24855804

Chemical Filtering and Thymine (deoxyribose based) nucleotides-over-Uracil (ribose-based) nucleotides Enrichment in Dark Hydrothermal-Vent Conditions: A Mass-Consistent Stochastic Model with Explicit Decomposition of Selection. https://doi.org/10.26434/chemrxiv.15013509/v1

## License

Copyright ©️ 2026 Seyed Mohammad Reza Hashemi

This work is licensed under a Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International License (CC BY-NC-ND 4.0).
