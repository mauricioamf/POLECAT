# data/

Inputs of the MATLAB scripts. GECKO reads its input files from `data/<file>` (the adapter sets
`params.path` to the repository root), so they stay directly in this folder.

| File | Used by | Source |
|---|---|---|
| `uniprot.tsv`, `kegg.tsv` | Step 1 (GECKO: `makeEcModel`, `getECfromDatabase`) | UniProt and KEGG, as downloaded by GECKO 3 |
| `DLKcat.tsv` | Step 1 (`readDLKcatOutput`) | DLKcat kcat predictions for yeast-GEM |
| `smilesDB.tsv` | Step 1 (`findMetSmiles`) | metabolite SMILES, GECKO 3 |
| `ComplexPortal.json` | Step 1 (`getComplexData`, `applyComplexData`) | Complex Portal |
| `customKcats.tsv` | Step 1 (`applyCustomKcats`) | manually curated kcats |
| `pseudoRxns.tsv` | Step 1 (`makeEcModel`, `getStandardKcat`) | GECKO 3 yeast example |
| `vanHoek1998.tsv` | Sim 9 | van Hoek et al. 1998, glucose-limited chemostat; growth and exchange fluxes (mmol gDW⁻¹ h⁻¹), semicolon-separated, two header rows (reaction IDs, names) |
| `protein_database/` | Sims 5, 6, 7 | Lu et al. 2026, compartment-resolved absolute proteomics. **Not redistributed**, see below |

## Proteomics (Lu et al. 2026)

Obtain them from the original publication and place them in `data/protein_database/` under these names:

| File | Content |
|---|---|
| `compartment_annotation_refine.csv` | compartment, gene (one row per pair) |
| `physiology_collection_v2.csv` | one row per sample (DBID P1, P2, …): growth mode, condition, dilution rate, qGlucose, qO2, qEtOH, … |
| `mass_fraction_combine_v2.csv` | gene × sample: protein mass (g gDW⁻¹) |
| `ProMassRatio_across_compartment_combine.csv` | compartment × sample: protein mass ratio |

Source: [data/proteomics_for_database_2024_09_16](https://github.com/hongzhonglu/large_scale_yeast_proteomics_analysis/tree/35c6f2370f33a866963c02a54fa8a523b91ae3c4/data/proteomics_for_database_2024_09_16)

Please cite the original publication if you use this data:

> H. Lu, Z. Zhang, S. He, Y. Zhang, Y. Wang, F. Tao, & J. Nielsen, Protein resource allocation across subcellular compartments revealed by large-scale absolute quantitative proteomics in yeast, Proc. Natl. Acad. Sci. U.S.A. 123 (44) e2621208123, https://doi.org/10.1073/pnas.2621208123 (2026).