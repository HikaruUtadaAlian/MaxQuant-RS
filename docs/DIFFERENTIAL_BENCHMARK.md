# Real-Dataset Differential Benchmarks & Multi-Round Calibration vs. Official Stock MaxQuant v2.7.5.0 (`v50` Locked Full-LTO)

## 1. Benchmark Environment, Protocol & Strict Blind-Holdout Discipline

To verify that `MaxQuant-RS` (`maxquant-rs`) achieves `>= 95%` scientific identification and PTM site parity with Official Stock MaxQuant **without overfitting to calibration datasets**, we evaluated **one single locked production binary (`v50`)** across **9 real Orbitrap `.raw` datasets** spanning **8 distinct PTMs** (`Succinyl (K)`, `Crotonyl (K)`, `Lactyl (K)`, `GlyGly (K)`, `Acetyl (K)`, `Phospho (STY)`, `Methyl/Dimethyl (KR)`, `Oxidation (M)`), **Label-Free DDA & TMT6plex MS2**, and **HCD-FTMS & LTQ-Orbitrap CID-ITMS**:

- **Reference Oracle:** 100% unmodified Official Stock MaxQuant **v2.7.5.0** (`.NET 8`, `MaxQuantCmd.dll`).
- **Locked Rust Binary (`v50`):** Built once from the frozen commit with `CARGO_PROFILE_RELEASE_LTO=fat CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1`, `#![forbid(unsafe_code)]` across all 8 workspace crates, **`278 / 278` unit & integration tests passing**, `0` clippy warnings, and `0` library `.unwrap()` calls.
- **Strict Split Honesty:**
  1. **Strictly Untouched Blind Holdout (1 dataset — `PXD045413`, Human `Succinyl (K)`):** Downloaded fresh *after* source code freeze and run **exactly once** with the locked `v50` binary, with zero pre-inspection and zero post-tuning.
  2. **Core Calibration Suite (7 datasets — `PXD032154`, `PXD088495`, `PXD040466`, `PXD036307`, `PXD029508`, `PXD051809`, `PXD008320`):** Used during iterative algorithmic parity refinement, then re-executed end-to-end with the identical locked `v50` binary.
  3. **Post-Mortem Calibration (1 dataset — `PXD053886`, Human `Lactyl (K)`):** Initially probed as a holdout, investigated post-mortem (revealing Stock's own run-to-run bootstrap non-determinism and a `modifications.xml` `notCterm` vs. `anywhere` mismatch), and therefore honestly reclassified as **post-mortem calibration** against a live Stock v2.7.5.0 reference using identical `modifications.xml`.
- **Database & Configuration:** Identical UniProt Human `9606.fasta` (`20,414` target + `246` `CON__` contaminants + `REV__` `DecoyStrategyRevert("KR")` decoys) and identical `mqpar.xml` + `modifications.xml` per dataset.
- **Metrics Reported:**
  - **Primary-Scan Exact-Sequence & Exact-Modification Recall / Precision:** Top-scoring non-reverse target PSM per `(Raw file, Scan number)` in `msms.txt`.
  - **Unique Target Peptide & Lead ProteinGroup Recall / Precision:** Non-reverse target entries in `peptides.txt` and `proteinGroups.txt`.
  - **PTM Site Table Parity (`maxquant-rs compare-sites <OUR_RS> <REF_STOCK>`):** Non-reverse, non-contaminant target sites comparing 15-mer (`±7 AA`) Recall (`|RS ∩ Stock| / |Stock|`), Precision (`|RS ∩ Stock| / |RS|`), F1, Jaccard (`|RS ∩ Stock| / |RS ∪ Stock|`), Class I (`Localization prob >= 0.75`) Recall, and Pearson `r` of `Score` and `Localization prob`.

---

## 2. Locked `v50` Full-LTO Summary Table Across All 9 Datasets

### 2.1 Aggregate Pooled Parity

| Evaluation Split | Datasets | Primary-Scan Exact-Seq Recall (Prec) | Primary-Scan Exact-Mod Recall | Unique Target Peptide Recall (Prec) | Lead ProteinGroup Recall |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **Strictly Untouched Blind Holdout (`PXD045413`)** | **1** | **`97.21%`** (`2,228 / 2,292`; P `96.37%`) | **`97.21%`** (`2,228 / 2,292`) | **`97.92%`** (`1,504 / 1,536`; P `96.23%`) | **`94.93%`** (`412 / 434`) |
| **Core Calibration Suite** | **7** | **`98.35%`** (`26,934 / 27,385`; P `96.24%`) | **`98.24%`** (`26,902 / 27,385`) | **`98.76%`** (`19,161 / 19,402`; P `96.35%`) | **`97.22%`** (`5,949 / 6,119`) |
| **Calibration + Post-Mortem (`PXD053886`)** | **8** | **`98.29%`** (`27,998 / 28,484`; P `96.07%`) | **`98.18%`** (`27,966 / 28,484`) | **`98.72%`** (`19,695 / 19,951`; P `96.20%`) | **`97.14%`** (`6,207 / 6,390`) |
| **ALL 9 Datasets Pooled** | **9** | **`98.21%`** (`30,226 / 30,776`; P `96.09%`) | **`98.11%`** (`30,194 / 30,776`) | **`98.66%`** (`21,199 / 21,487`; P `96.21%`) | **`97.00%`** (`6,619 / 6,824`) |

### 2.2 Per-Dataset Wall-Clock Speedup, Identification Parity & Site Parity

| Dataset & Split | Raw File(s), Mode & Primary PTM | Stock v2.7.5.0 Wall | RS `v50` Wall\* (Pure Search/FDR) | Speedup | Scan ExSeq Recall | Peptide Recall | Primary PTM Site Parity (`compare-sites` RS vs. Stock) | `Oxidation (M)` Site Recall |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- | ---: |
| **`PXD045413`** *(Untouched Blind Holdout)* | `N4-Succinylation.raw` (`349.4 MiB`, LFQ, 16T), **`Succinyl (K)`** | `1,885.00 s` (`31.42 m`) | **`253.09 s`** (`36.89 s`) | **`7.45×`** | **`97.21%`** (`2,228/2,292`) | **`97.92%`** (`1,504/1,536`) | RS `644` (CI `635`) vs. Stock `662` (CI `653`): **`96.53%` R / `99.22%` P / `97.86%` F1 / `95.80%` Jac** (`CI R 96.48%`, **`r = 0.9960`**, `loc_r = 0.9386`) | **`100.00%`** (`92/92`, `F1 99.46%`) |
| **`PXD032154`** *(Calibration)* | `F9278TPCrR1.raw` (`338.0 MiB`, **TMT6plex MS2**, 12T), **`Crotonyl (K)`** | `5,436.63 s` (`90.61 m`) | **`204.93 s`** (`39.13 s`) | **`26.53×`** | **`99.57%`** (`6,471/6,499`) | **`99.71%`** (`4,077/4,089`) | RS `3,419` (CI `3,389`) vs. Stock `3,345` (CI `3,318`): **`99.67%` R / `97.54%` P / `98.60%` F1 / `97.20%` Jac** (`CI R 99.67%`, **`r = 0.9938`**, `loc_r = 0.9937`) | **`98.98%`** (`195/197`, `F1 98.24%`) |
| **`PXD088495`** *(Calibration)* | `QE1_MS_463_Aaron_PP_Sample3.raw` (`666.6 MiB`, LFQ, 12T), **`Phospho (STY)`** | `6,887.33 s` (`114.79 m`) | **`573.41 s`** (`251.79 s`) | **`12.01×`** | **`99.12%`** (`5,282/5,329`) | **`99.18%`** (`3,375/3,403`) | RS `3,747` (CI `2,542`) vs. Stock `3,753` (CI `2,530`): **`98.37%` R / `98.53%` P / `98.45%` F1 / `96.95%` Jac** (`CI R 99.41%`, **`r = 0.9956`**, `loc_r = 0.9970`) | **`100.00%`** (`166/166`, `F1 99.40%`) |
| **`PXD040466`** *(Calibration)* | `200403_30820_KA_x.raw` (`168.1 MiB`, LFQ, 12T), **`GlyGly (K)`** | `2,960.83 s` (`49.35 m`) | **`128.77 s`** (`49.71 s`) | **`22.99×`** | **`98.54%`** (`9,657/9,800`) | **`99.01%`** (`7,931/8,010`) | RS `1,133` (CI `965`) vs. Stock `1,126` (CI `959`): **`99.64%` R / `99.03%` P / `99.34%` F1 / `98.68%` Jac** (`CI R 99.58%`, **`r = 0.9942`**, `loc_r = 0.9944`) | **`99.61%`** (`1,272/1,277`, `F1 99.38%`) |
| **`PXD036307`** *(Calibration)* | `HD145LPLa_PTB372_FS_55.raw` (`122.5 MiB`, LFQ, 12T), **`Lactyl (K)`** | `1,485.30 s` (`24.76 m`) | **`94.72 s`** (`45.26 s`) | **`15.68×`** | **`97.88%`** (`1,663/1,699`) | **`98.31%`** (`1,517/1,543`) | RS `183` (CI `171`) vs. Stock `174` (CI `164`): **`99.43%` R / `94.54%` P / `96.92%` F1 / `94.02%` Jac** (`CI R 99.39%`, `r = 0.9174`, `loc_r = 0.9457`) | **`100.00%`** (`63/63`, `F1 99.21%`) |
| **`PXD029508`** *(Calibration)* | `Kbhb_Site-Map-2nd_time-Trypsin-gel-3.raw` (`571.2 MiB`, LFQ, 12T), **`Acetyl (K)`** | `1,321.77 s` (`22.03 m`) | **`345.41 s`** (`57.05 s`) | **`3.83×`**\* | **`95.92%`** (`1,858/1,937`) | **`96.81%`** (`788/814`) | RS `53` (CI `43`) vs. Stock `52` (CI `44`): **`94.23%` R / `92.45%` P / `93.33%` F1 / `87.50%` Jac** (`CI R 93.18%`, **`r = 0.9992`**, `loc_r = 1.0000`) | **`94.83%`** (`55/58`, `F1 94.83%`) |
| **`PXD051809`** *(Calibration)* | `F9065TPCrR1.raw` (`290.6 MiB`, **TMT6plex MS2**, 12T), **`Acetyl (K)`** | `2,419.84 s` (`40.33 m`) | **`171.69 s`** (`32.12 s`) | **`14.09×`** | **`94.48%`** (`821/869`) | **`94.45%`** (`681/721`) | RS `82` (CI `81`) vs. Stock `77` (CI `76`): **`93.51%` R / `87.80%` P / `90.57%` F1 / `82.76%` Jac** (`CI R 93.42%`, **`r = 0.9996`**, `loc_r = 1.0000`) | **`94.74%`** (`36/38`, `F1 87.80%`) |
| **`PXD008320`** *(Calibration)* | `010304.raw` + `02.raw` (`136.2 MiB`, **CID-ITMS**, 12T), **`Methyl/Dimethyl (KR)`** | `3,212.81 s` (`53.55 m`) | **`127.97 s`** (`38.31 s`) | **`25.11×`** | **`94.41%`** (`1,182/1,252`) | **`96.35%`** (`792/822`) | **`Dimethyl (K)`**: RS `60` vs. Stock `39`, **`92.31%` R** (`r = 1.0000`); **`Methyl (KR)`**: RS `91` vs. Stock `44`, `84.09%` R (`r = 0.9997`) *(see §3.1)* | **`98.21%`** (`110/112`, `F1 95.65%`) |
| **`PXD053886`** *(Post-Mortem Calib)* | `HFX_20240605-1_F1_R1.raw` (`938.5 MiB`, LFQ, 16T), **`Lactyl (K)`** | `2,521.00 s` (`42.02 m`) | **`556.25 s`** (`60.74 s`) | **`4.53×`**\* | **`96.82%`** (`1,064/1,099`) | **`97.27%`** (`534/549`) | RS `15` (CI `15`) vs. Stock `17` (CI `15`): `76.47%` R / `86.67%` P / `86.67%` CI R (`13/15`, **`r = 1.0000`**, `loc_r = 1.0000`) *(see §3.2)* | **`96.55%`** (`28/29`, `F1 83.58%`) |

> \*Timing note: All 9 locked `v50` runs executed sequentially under `nice -n 10` on a live multi-user workstation running 7 concurrent Sage proteomics workers (shared HDD I/O contention). The parenthesized column ("Pure Search/FDR") equals `Total Wall − (Feature detection + ThermoRawFileParser streaming)` and demonstrates that the Rust search, 2D recalibration, PTM localization, FDR, protein assembly, and TSV export stages run in **`32–61 s`** on single-file Orbitrap datasets (even on the `938.5 MiB` file!). On an unloaded disk (`v0.1.0` baseline), `PXD029508` completed end-to-end in `101–115 s` (`11.44×–13.08×`).

---

## 3. Forensic Root-Cause Analyses of Residual Divergence

### 3.1 `PXD008320` (`LTQ-Orbitrap CID-ITMS`, `94.41%` Exact-Seq Recall)
Decomposing per-scan calibrated precursor mass errors (`dm_rs - dm_stock`) on `010304.raw` showed nearly identical uncalibrated MS1 centroids (`median = -0.0027 ppm`) alongside a localized `+1.85 ppm` shift near `m/z = 530..532`. Inspection revealed that both engines agreed on `~99.5%` of First Search calibration points (`864 / 882` plus 18 rounding ties), but Stock MaxQuant v2.7.5.0 contains a known CID mass-list key bug (`charge = 0`) that drops ~15 `z >= 3` peptides from Stock's First Search. That drop phase-shifts Stock's 25-point knot grid enough for a single `+8.272 ppm` outlier (`m/z = 531.8084`) to survive Pass 1 and skew Stock's recalibration by `+1.8 ppm` (`RS` stays accurate at `-0.005 ppm` vs. Stock `-1.63 ppm` on affected peptides) while also recovering genuine `z >= 3` methylated/dimethylated peptides (`60 vs. 39` `Dimethyl (K)`, `91 vs. 44` `Methyl (KR)`). We deliberately did **not** replicate Stock's bug.

### 3.2 `PXD053886` (`Post-Mortem Calibration`, `96.82%` Exact-Seq Recall vs. Live Stock `01/01/2027`)
When an archived Stock MaxQuant run (`12/26/2026`) disagreed with both `MaxQuant-RS` and a fresh live Stock MaxQuant v2.7.5.0 re-run (`01/01/2027`, `2,521.00 s` wall clock) on `~15%` of scans (`1,051 / 1,231 = 85.38%`), root-cause forensics proved two Stock-side causes:
1. **Configuration position mismatch:** Official `stock_mq/bin/conf/modifications.xml` defines `Lactyl (K)` with `<position>notCterm</position>`, whereas an older custom `modifications.xml` used `<position>anywhere</position>` (15 C-terminal `Lactyl (K)` scans).
2. **Unsynchronized `static System.Random` race in Stock's MS1 bootstrap (`ndp >= 99`):** The archived Stock run retained 54 high-`ndp` (`404–748`) out-of-tolerance features (`EDQTEYLEER`, `VATVSLPR`, `FSGVPDR`, `FSGSGSGTDFTLK`, `IITHPNFNGNTLDNDIMLIKLSSPATLNSR`) that **both** live Stock v2.7.5.0 (`01/01/2027`) and `MaxQuant-RS` rejected.

Against live Stock v2.7.5.0 using identical `stock_mq/bin/conf/modifications.xml`, locked `MaxQuant-RS v50` achieved **`96.82%`** primary-scan exact-sequence & exact-modification recall (`1,064 / 1,099`), **`97.27%`** unique peptide recall (`534 / 549`), and **`95.20%`** lead protein-group recall (`258 / 271`). Because we inspected `PXD053886` during this post-mortem, we explicitly classify it as **post-mortem calibration** and validated generalization on the strictly untouched **`PXD045413`** blind holdout (`97.21%` scan recall, `97.92%` peptide recall, `96.53%` `Succinyl (K)` site recall, `99.22%` precision).

---

## 4. Major Algorithmic Upgrades From `v0.1.0` (`90` Tests) to `v50` (`278` Tests)

Between `v0.1.0` (`90/90` tests, `57.7%–77.6%` recall) and `v50` (`278/278` tests, `97.21%` untouched blind-holdout recall / `98.21%` pooled recall), every discrepancy between `MaxQuant-RS` and Stock MaxQuant v2.7.5.0 was isolated to exact mathematical kernels under strict Red->Green TDD:

1. **Hill-First 3D MS1 Feature Detection & Isotope Pattern Deconvolution (`mq-ms1/src/{hill_first.rs, features3d.rs}`):** Replaced heuristic scan-window clustering with full 3D elution hill construction, valley splitting, intensity-weighted centroiding, deterministic bootstrap mass-precision estimation, and C13 monoisotopic/charge assignment.
2. **Exact Levenberg-Marquardt Nonlinear Autocorrelation Scale Calibration (`mq-ms1/src/features3d.rs`, `AutocorrFitfuncPpm`):** Replaced heuristic two-phase coordinate search with an exact Levenberg-Marquardt nonlinear least-squares solver (`a_init = [0.1; m]`, `y[k] = 1 + sum_{j>=k} a_j^2`, centered finite-difference Jacobian `eps = 5e-5`, full-pivoting Gauss-Jordan solver, `round_ties_even` evaluation, plus active boundary-zero polish).
3. **2D `(m/z, RT)` Piecewise-Linear Recalibration & Individualized Mass Filtering (`mq-ms1/src/recal.rs`):** Matched multi-pass MAD outlier rejection, knot-grid interpolation, and per-feature individualized `ppm` search windows (`doMassFiltering`).
4. **Full HCD/FTMS + CID/ITMS + TMT6plex Scoring & Deisotoping Parity (`mq-ms1/src/deisotope.rs`, `mq-andromeda/src/{binomial.rs, fragments.rs, index_search.rs, localize.rs}`):** Aligned instrument-specific fragment tolerances, neutral-loss rules, charge-state fragment scoring (`max(Score_1+, Score_1+/2+)`), exact `4,096`-state PTM localization, and lossless CSR inverted-index search (`0 ULP` vs. brute force).
5. **Conservative Target-Decoy PAVA PEP, Separate Modified-Peptide FDR & Site Clustering (`mq-fdr/src/{pep.rs, fdr.rs, protein_groups.rs, sites.rs}`):** Enforced decoy-first tie-block accounting, strict `D / T` 1% FDR across PSM, modified-peptide, protein-group, and site tables, and full cross-table foreign-key referential integrity.
