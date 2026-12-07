# results/

Outputs of the MATLAB scripts in `sims/` and `build/`, one folder per Sim. The files here are the
ones used for the paper; rerunning a Sim overwrites them.

**File names:** `<kcats>[_<version>]_simNN[a-d]_<name>.csv` (Sim 8: `sim08_<name>.csv`, all
variants in one file)
- `<kcats>` is the kcat variant of the models (`relaxed` throughout the paper).
- `<version>` is the ecaYeast-GEM version (`uncalibrated` = no pool bounds, `calibrated` = pool
  bounds B_p). It is present only when a Sim runs on one model version.
- The letter after the number marks a part of the Sim (e.g. `sim03a` = Sim 3, Part A).

**Model names in the `model` columns:** `ecYeastGEMrelaxed` = ecYeast-GEM, the GECKO baseline.
`uncalibratedRelaxed` / `calibratedRelaxed` = ecaYeast-GEM, the POLECAT model. In Sim 1,
`relaxed_<version>` = ecaYeast-GEM.

**Units:**

| Quantity | Unit |
|---|---|
| Fluxes (exchange fluxes, q-values) | mmol gDW⁻¹ h⁻¹ |
| Growth rate μ, dilution rate D | h⁻¹ |
| Enzyme / protein masses (E_p, B_p, M_p, P_tot) | mg gDW⁻¹ |
| `*Fraction`, `*Share`, `*PerPtot` | dimensionless |

Each PNG next to a CSV is that Sim's own diagnostic plot. The paper figures are drawn by the R
scripts in `figures/`.

**Proteomics:** files from Sims 5–7 contain values derived from the Lu et al. 2026
proteomics, as per-gene measured masses (`measured`) and per-pool measured masses and ratios
(`measMass_*`, `measRatio_*`, `M_p`, `R_p`). The raw tables are not included; see
`data/README.md`.

## sim01: chemostat on 12 carbon sources (Figure 2)

`<kcats>_<version>_sim01_chemostat_all_carbon_sources.csv`: one row per model, carbon source and
growth rate. The file of each version also holds the ecYeast-GEM rows. One run of Sim 1 writes the
files of both versions (`uncalibrated`, `calibrated`).

| Column | Meaning |
|---|---|
| model, condition | model name; carbon source |
| growthRate, muMax | imposed growth rate D; maximal growth rate on that carbon source (h⁻¹) |
| carbonFlux, oxygenFlux, co2Flux, ethanolFlux | absolute exchange fluxes |
| totalProteinUsageFraction | protein budget used, E_tot / P_tot |
| enzymeMassFraction | total enzyme mass / P_tot (ecYeast-GEM: equals the budget) |
| mitoProtein, mitoProteinShare | enzyme mass in m + mm (mg gDW⁻¹), and its share of the enzyme mass (NaN for ecYeast-GEM) |
| cytoProtein, cytoProteinShare | the same for the cytosol |

## sim02: flux variability analysis (Figure 2)

| File | Content |
|---|---|
| `relaxed_sim02_fva_ranges.csv` | per reaction, model and condition: `minFlux`, `maxFlux`, `range` = max − min of the net flux; reaction `compartment` and `subsystem` |
| `relaxed_sim02_fva_summary.csv` | per model and condition: `mu`, `glucose`, `ethanol`, `oxygen` at the optimum; `massPerPtot`; numbers of reactions that are zero, fixed or variable; `medianRange`; `fracComplete` (share of variable reactions with range ≥ 1000); `pRankSumVsRef` (Wilcoxon rank-sum p against ecYeast-GEM) |
| `relaxed_sim02_fva_change_bins.csv` | change of each reaction's range relative to ecYeast-GEM, binned as in Sánchez et al. 2017 (counts `n_*` and percentages `pct_*`) |
| `relaxed_sim02_fva_by_compartment.csv`, `..._by_subsystem.csv` | the same changes grouped by compartment or subsystem: `pctReduced`, `pctIncreased`, `medianRelChange` |

Model names: `GEM` = yeast-GEM, `ecYeastGEM`, `uncalibrated`, `calibrated`. Conditions: `D0.10`
(chemostat, D = 0.10 h⁻¹) and `batch`.

## sim03: mitochondrial enzyme allocation (Figure 3)

| File | Content |
|---|---|
| `relaxed_calibrated_sim03a_compartment_burden.csv` | per carbon source and compartment: `growth` (h⁻¹), enzyme mass `protein` (mg gDW⁻¹), `fractionOfTotal` of the enzyme mass |
| `relaxed_calibrated_sim03a_enzyme_burden.csv` | the same per enzyme; `localConc` = enzyme mass / φ_p |
| `relaxed_calibrated_sim03a_top_enzymes.csv` | the largest enzymes per compartment and carbon source |
| `relaxed_calibrated_sim03b_growth_sensitivity.csv` | growth when the mitochondrial φ is scaled by `phi_m_scale` (geometry `test`; `both` = m + mm together): φ per pool (`phi_*`), `growth` and `growth_norm` (relative to scale 1), exchange fluxes `v_*`, `Etot` and `enzymeMass` (mg gDW⁻¹), `protein_m/mm/c`, mass shares `mito_fraction`, `memb_fraction`, `cyto_fraction`, `localConc_pool_*`, `mitoAtBound` |

## sim04: inner mitochondrial membrane (IMM, `mm`) vs matrix (`m`) (Figure 3, section 2.3)

`f` = φ_mm / (φ_m + φ_mm), run for f = 0.25, 0.5 and 0.75. The results do not depend on f.

| File | Content |
|---|---|
| `relaxed_calibrated_sim04_reference.csv` | per f and carbon source: `mu` (μ*); `B_mm_ref`, `B_m_ref` = the smallest pool φ_p E_p that still supports μ*; `E_mm_min`, `E_m_min` = the corresponding enzyme masses; `B_mm_model`, `B_m_model` = the bounds of the model (mg gDW⁻¹) |
| `relaxed_calibrated_sim04_sensitivity.csv` | slopes near the reference when B_mm or B_m is compressed: O₂ uptake `dO2_dmm`, `dO2_dm`; growth `dmu_dmm`, `dmu_dm`; `dAmm_dm`; `mm_share`; `fermentative` (true/false) |
| `relaxed_calibrated_sim04b_validation.csv` | per carbon source: `mu`, `m_share`, `mm_share`, `qO2`, `fermentative`. `m_share` and `mm_share` are LP-degenerate, so alternative optima exist |
| `relaxed_calibrated_sim04c_glucose_trace.csv` | along the B_mm compression on glucose: `frac` of B_mm,ref, `mu`, `vO2`, `mmProtein`, `O2_per_protein` |
| `relaxed_calibrated_sim04d_oxygen_trace.csv` | O₂-consuming reactions, reference vs compressed B_mm: `O2_reference`, `O2_compressed`, `change` |

## sim05: predictions vs compartment-resolved proteomics (Figures 4, S4)

| File | Content |
|---|---|
| `relaxed_sim05_gene_correlations_all.csv` | per model and proteomics condition: `growthMode`, `D`, `glucoseUsed`, `simulation`, `mu`; `nMeasured`, `nInUse` enzymes; `pearsonLog10` (Pearson r of log10 masses), `spearman` (both > 0), `spearmanWithUnused` (unused enzymes as 0); `predictedMass` |
| `relaxed_sim05_gene_correlations.csv` | the same for the two reference conditions only |
| `relaxed_sim05_genes_batch.csv`, `..._chemostat.csv` | per gene: `measured` mass and predicted mass `pred_<model>` (mg gDW⁻¹) |
| `relaxed_sim05_pools.csv` | per pool (`members` = compartments): measured `measRatio_*` (ProMassRatio) and `measMass_*` (mg gDW⁻¹), `phi`, `B_calibrated`, `massAllowed_calibrated` = B_p / φ_p (mass limit), and simulated E_p per model and condition |
| `relaxed_sim05_pool_correlations.csv` | Pearson / Spearman over the pools, per model, condition and measured quantity |
| `relaxed_sim05_compartment_map.csv` | data compartment → model compartment → pool; `ratioBatchRef` |
| `relaxed_sim05_conditions.csv` | every proteomics condition, `kept` or skipped (`reason`) |
| `relaxed_sim05_enzymes_across_conditions.csv` | per model and enzyme: Spearman / Pearson (log10) of predicted vs measured mass across conditions |

## sim06: pool shares and totals vs proteomics (Figure 4)

| File | Content |
|---|---|
| `relaxed_sim06_shares.csv` | per condition, model and pool: measured `R_p` (ProMassRatio) and `ratioShare`, `M_p` (mg gDW⁻¹) and `massShare`, model `E_p` (mg gDW⁻¹) and `modelShare` |
| `relaxed_sim06_share_correlations.csv` | per model, condition and measured quantity: `pearson`, `spearman`, `shareMismatch` = ½ Σ_p \|difference\| |
| `relaxed_sim06_totals.csv` | reference conditions: total enzyme mass `sumE` (with and without prot_standard), measured masses, `Ptot`, budget `Etot`, `measBudget`, ratios to P_tot |
| `relaxed_sim06_conditions.csv`, `relaxed_sim06_compartment_map.csv` | as in Sim 5 |

## sim07: measured masses as bounds (Figure 4)

| File | Content |
|---|---|
| `relaxed_sim07_part3_growth.csv` | per condition, model and bound type (`bounds`: none / pools / enzymes): `glucoseBound`, `mu`, `feasibleAtD`, predicted and measured `glucose`, `O2`, `ethanol`; `nBounded`, `nAtBound`; `maxCouplingViolation` |
| `relaxed_sim07_part3_at_bound.csv`, `relaxed_sim07_part3_conditions.csv` | pools / enzymes at their measured bound; conditions kept or skipped |
| `relaxed_sim07_pool_bounds.csv` | Part 1: per pool, φ, measured mass `M_*` and bound `B_*` = φ_p M_p for the batch and chemostat references; `E_none_*` = unbounded model |
| `relaxed_sim07_enzyme_bounds_batch.csv`, `..._chemostat.csv` | Part 2: bounded enzymes, measured mass, number of compartment copies, how the bound was applied |
| `relaxed_sim07_growth.csv`, `relaxed_sim07_at_bound.csv`, `relaxed_sim07_curves.csv`, `relaxed_sim07_measured.csv`, `relaxed_sim07_compartment_map.csv` | Parts 1–2: growth tests, Crabtree classification (`onset`, `muMax`, `ethanolTop`, `class`), chemostat curves, measured physiology of the references |

## sim08: kcat tuning (Figure S1)

`sim08_kcat_tuning_all_variants.csv`: one row per kcat changed by GECKO's `sensitivityTuning`, with
columns `variant`, `rxn`, `rxnName`, `enzymes`, `oldKcat` and `newKcat` (s⁻¹). A variant that
needed no tuning has one row with an empty `rxn`.

## sim09: van Hoek et al. 1998 chemostat (Figures S2, S3)

`relaxed_calibrated_sim09_vanHoek1998.csv` has one row per variant and measured dilution rate
`mu_exp`.

| Column | Meaning |
|---|---|
| variant | `<objective>-<model>`: objective `minProt` (no prefix) or `minDist`; model `GECKO`, `poolBounds` or `noPoolBounds` |
| prot_usage, prot_fraction | budget E_tot (mg gDW⁻¹) and E_tot / P_tot |
| mito_share | share of the enzyme mass in m + mm |
| L1_deviation | weighted L1 distance to the measured fluxes |
| `<flux>_pred`, `<flux>_exp`, `<flux>_dev` | predicted, measured and deviation for qO2, qCO2, qGlucose, qEtOH, qAcetate, qPyruvate, qGlycerol |
| share_`<comp>` | share of the enzyme mass per compartment |

## calibration: Step 3, pool-bound calibration

`<kcats>_step3_sampling.mat` holds the Latin hypercube calibration record: 10,000 samples, seed 1,
the settings, every sample's distance to ecYeast-GEM, and the best samples. It was written by
`build/step3_calibrate_pool_bounds.m`. Do not rerun it to reproduce the paper; the calibrated
models in `models/` come from this record. The script also writes `<kcats>_step3_reference.csv`,
`<kcats>_step3_samples.csv` and `<kcats>_step3_top.csv`; they are not shipped, because the `.mat`
record holds the same data.
