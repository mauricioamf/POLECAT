# models/

Model files. GECKO's `saveEcModel` writes to this folder (`<repository root>/models/`).

**Naming:**
- `ecYeastGEM_<kcats>` is ecYeast-GEM, the GECKO baseline. It is a MATLAB struct `ecModel`.
- `ecYeastGEMComp_<kcats>_<version>` is ecaYeast-GEM, the POLECAT model. It is a MATLAB struct
  `ecModelComp`, loaded with `loadCompModel(version, [], kcats)`.

The kcat variants are:
- `unrelaxed`: GECKO kcats before `sensitivityTuning`.
- `relaxed`: after `sensitivityTuning` of ecYeast-GEM. This is the variant used throughout the paper.
- `relaxedAfter`: `sensitivityTuning` run on the compartment model after Step 2.

The versions are `uncalibrated` (no pool bounds) and `calibrated` (pool bounds B_p).

| File | Written by | Read by |
|---|---|---|
| `ecYeastGEM_relaxed.mat` | `build/step1_build_ecyeastgem.m` | Step 2 (`relaxed`), all Sims |
| `ecYeastGEM_unrelaxed.mat` | shipped as is (ecYeast-GEM before `sensitivityTuning`; no script in this repository writes it) | Step 2 (`unrelaxed`), Sim 8 |
| `ecYeastGEMComp_{relaxed,unrelaxed}_uncalibrated.mat` | `build/step2_build_ecayeastgem.m` | Step 3, Sims |
| `ecYeastGEMComp_{relaxed,unrelaxed}_calibrated.mat` | `build/step3_calibrate_pool_bounds.m` (do not rerun) | Sims |
| `ecYeastGEMComp_relaxedAfter_uncalibrated.mat` | `build/step2b_tune_after_restructuring.m` | no figure |
| `yeast-GEM.mat` | shipped as is (conventional yeast-GEM 9.0.2) | Step 1, Sim 2 (`GEM` model) |
| `ecYeastGEM.yml` | the original GECKO 3 ecYeast-GEM, built from yeast-GEM 9.0.2 | `RunPOLECAT.m` (default input) |

Not shipped, written when the build scripts are rerun: Step 1 also writes
`ecYeastGEM_relaxed.yml` and `ecYeastGEM_relaxed_stage3.yml` (before the final save), and Step 2
writes YAML and Excel exports of each model, `ecYeastGEMComp_<kcats>_uncalibrated.{yml,xlsx}`.