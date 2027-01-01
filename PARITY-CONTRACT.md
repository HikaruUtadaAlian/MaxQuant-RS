# MaxQuant-RS Parity Contract (`port-to-rust` & `rir-characterize`)

## 1. End State & Seam
- **End State:** **A — Standalone Pure-Rust CLI Replacement (`maxquant-rs`)**.
- **External Seam:** Command-line invocation consuming official `mqpar.xml` + `modifications.xml` + FASTA + raw mass-spectrometry files (`.mzML`, `.mzML.gz`, Bruker `.d`, `.apl`, or Thermo `.raw` via streaming `ThermoRawFileParser` bridge) and writing `combined/txt/*.txt` (`<Modification>Sites.txt`, `msms.txt`, `peptides.txt`, `modificationSpecificPeptides.txt`, `proteinGroups.txt`, `evidence.txt`, `summary.txt`, `parameters.txt`) plus `combined/proc/#runningTimes.txt`.
- **Reference Oracle:** Unmodified official **Stock MaxQuant v2.7.5.0** running on Linux `x86_64`.

## 2. Exact Mathematical & Chemical Invariants

### 2.1 IEEE-754 64-Bit Physical & Atomic Constants (`0 ULP` Exact)
- `MASS_PROTON` = `f64::from_bits(0x3FF0_1DCD_EDA1_3D2E)` (`1.0072764666`)
- `MASS_ELECTRON` = `f64::from_bits(0x3F41_F9D2_6297_5F1C)` (`0.00054857990943`)
- `MASS_WATER` = `f64::from_bits(0x4032_02B4_5E06_26A8)` (`18.0105646863`)
- `MASS_AMMONIA` = `f64::from_bits(0x4031_06CB_EC02_AE41)` (`17.0265491015`)
- `MASS_H` = `f64::from_bits(0x3FF0_200D_240F_5ABA)` (`1.0078250321`)
- `MASS_D` (`Hx`) = `f64::from_bits(0x4000_1CE1_649A_9A87)` (`2.014101778`)
- `MASS_C` = `f64::from_bits(0x4028_0000_0000_0000)` (`12.0`)
- `C13_C12_DIFF` = `f64::from_bits(0x3FF0_0DBD_CD6A_2670)` (`1.0033548378`, so `Cx` = `13.0033548378`)
- `MASS_N` = `f64::from_bits(0x402C_0192_EA7F_9A7D)` (`14.0030740052`)
- `MASS_O` = `f64::from_bits(0x402F_FD65_7308_76A1)` (`15.9949146221`)
- `MASS_P` = `f64::from_bits(0x403E_F948_6F2F_8DB7)` (`30.97376151`)
- `MASS_S` = `f64::from_bits(0x403F_F8D9_9FEE_F33D)` (`31.97207069`)
- `SULPHUR_SHIFT` = `f64::from_bits(0x3F86_59D5_F3E2_C800)` (`0.010913535600000301`)
- `ISOTOPE_DIFF` = `f64::from_bits(0x3FF0_0BD6_4545_F000)` (`1.002889891241466`)
- `A_ION_OFFSET` = `f64::from_bits(0xC03D_00B3_8BC5_30FC)` (`-29.0027396542`)
- `B_ION_OFFSET` = `f64::from_bits(0xBFF0_200D_240F_5ABA)` (`-1.0078250321`)
- `C_ION_OFFSET` = `f64::from_bits(0x4030_04CB_19C1_B896)` (`16.0187240694`)
- `X_ION_OFFSET` = `f64::from_bits(0x403A_FCB1_E743_45A4)` (`26.987089589999997`)
- `Y_ION_OFFSET` = `f64::from_bits(0x3FF0_200D_240F_5ABA)` (`1.0078250321`)
- `Z_ION_OFFSET` = `f64::from_bits(0xC030_04CB_19C1_B896)` (`-16.0187240694`)
- `Z_DOT_ION_OFFSET` = `f64::from_bits(0xC02E_0594_8F01_85D4)` (`-15.0108990373`)
- All 22 amino-acid residue monoisotopic masses (`A..O`) use exact 64-bit IEEE-754 bit patterns matching Cox & Mann 2008.

### 2.2 Target-Decoy `DecoyStrategyRevert("KR")` Rule
1. Reverse the full protein sequence `seq` into byte buffer `rev`.
2. Iterate `i` from `1` to `rev.len() - 1` (left-to-right): if `rev[i]` is in `special_aas` (default `{'K', 'R'}`), swap `rev[i]` with `rev[i - 1]` (and advance so a swapped residue is not cascaded backward). Verified: `"MABCDKPEFGHRXYZ" -> "ZYRXHGFEKPDCBAM"`.
3. Decoy protein accession carries prefix `"REV__"`.

### 2.3 Hill-First 3D MS1 Feature Detection, Bootstrap Precision & Nonlinear Autocorrelation Scale (`mq-ms1`)
- **3D Chromatographic Elution Hills (`hill_first.rs`, `features3d.rs`):** Constructs centroided MS1 hills across adjacent scans within instrument ppm tolerance, splits valleys cleanly, computes intensity-weighted centroid `m/z` and retention-time envelopes, and performs `M+0..M+3` C13 isotope pattern grouping and charge assignment.
- **Bootstrap Mass-Precision Calibration & Levenberg-Marquardt Autocorrelation Spline (`AutocorrFitfuncPpm`):** Estimates per-hill centroid mass uncertainty via deterministic reproducible bootstrap resampling and calibrates the non-increasing piecewise-linear autocorrelation scale $y(x) \ge 1$ (`y[k] = 1 + sum_{j>=k} a_j^2`) via exact Levenberg-Marquardt nonlinear least squares (`a_init = [0.1; m]`, centered finite-difference Jacobian `eps = 5e-5`, full-pivoting Gauss-Jordan linear solver, `round_ties_even` grid evaluation, plus boundary-zero polish for active $a_j = 0$ constraints).
- **2D `(m/z, RT)` Piecewise-Linear Recalibration (`recal.rs`):** Fits sequential `m/z` and retention-time knot splines with MAD outlier rejection from high-confidence First Search identifications and applies individualized `4.2 * σ_MAD` post-calibration mass filtering (`doMassFiltering`).

### 2.4 Isobaric Label (`TMT` / `iTRAQ`) + Variable PTM Interaction Rule
- When `lcmsRunType` is `Reporter MS2` / `Reporter ion MS2` or `Reporter MS3` / `Reporter ion MS3` with `IsobaricLabelInfo` (`TMT6plex`, `TMT10plex`, `TMT11plex`, `TMTpro` 16/18plex, `iTRAQ4plex`, `iTRAQ8plex`):
  - Monoisotopic label delta mass on Lysine (`internalLabel`, e.g. `TMT6plex-Lys126` = `+229.162932 Da`) applies to **every unmodified `K`** in the peptide, and is **replaced (not stacked)** when a variable Lysine PTM (`Acetyl (K)`, `2-OHib (K)`, `Lactyl (K)`, `Crotonyl (K)`, `Succinyl (K)`, etc.) occupies that `K`.
  - Terminal label delta mass (`terminalLabel`, e.g. `TMT6plex-Nter126` = `+229.162932 Da`) applies to the peptide N-terminus **unless** occupied by an N-terminal modification (e.g. `Acetyl (Protein N-term)`).

### 2.5 Andromeda Scoring, Lossless Fragment Index & PTM Site Localization
- **Andromeda Binomial Score:** Exact Lanczos `Gammln`, `-10 * log10(sum_{j=k}^n C(n,j) p^j (1-p)^(n-j))`, midpoint banker's rounding (`f64::round_ties_even()` at `1200.0 Da`), and optimal intensity threshold `q in 1..=TopX` per `100 Da` interval (`0 ULP` parity).
- **Lossless Fragment Inverted Index Invariant:** For every spectrum and precursor mass window, `LosslessFragmentIndex` MUST return the **exact same top-1 score, top-2 delta score, and winning modified peptide** as `BruteForce` scan over all candidate modified peptides (`k >= 1` peak match guarantee; `k = 0` peptides have score `0.0`).
- **PTM Site Localization:** Evaluates positional permutations of variable modifications across candidate residues in the winning peptide sequence (exact enumeration up to `4,096` states, exact combinatorial complement weighting `C(m - 1, k - 1) - visited_with` above `4,096`, and joint multi-PTM swapping when distinct variable PTMs co-target the same residue class); localization weight `w_i = 10^(Score_i / 10.0)` normalized over all states yields unbiased `Localization prob` in `[0.0, 1.0]` and `31-mer Sequence window` (`±15` residues around modified site, `_`-padded at protein termini).

### 2.6 Target-Decoy Statistical, Quantification & Table Referential Invariants
- **Strict Target-Decoy FDR & Decoy-First Tie Accounting:** Zero small-sample single-decoy exemptions and zero `min(PEP_FDR, TD_FDR)` cherry-picking; equal-score / equal-PEP candidates sort decoys ahead of targets and accumulate full tie-block `(D, T)` counts before computing `q = D / max(T, 1)` across PAVA `PEP`, PSM/modified-peptide FDR, `ProteinGroups` FDR, and `<Modification>Sites.txt` FDR.
- **Explicit Pipeline Mode Enforcement:** `mq-cli` explicitly rejects multi-`parameterGroup` (`>1`) and SILAC `multiplicity > 1` `mqpar.xml` configurations with actionable diagnostics rather than silently falling back, and links `MsLevel::Ms3` reporter scans to parent `MsLevel::Ms2` precursor scans in `Reporter ion MS3` runs.
- **Complete Cox et al. 2014 `MaxLFQ` & 3D MS1 Feature Deduplication:** Multi-run Label-Free quantification applies global pairwise-median least-squares delayed normalization across runs, enforces `min_ratio_count` (zeroing isolated single-run features when `n_runs > 1`), and deduplicates 3D MS1 feature intensities by `(raw_file_idx, feature_id)` when multiple MS2 scans trigger on the same chromatographic elution peak.
- **Cross-Table Referential Integrity:** `Peptide IDs` and `Mod. peptide IDs` in `<Modification>Sites.txt` map 1-to-1 onto the dense exported `id` column (`0..N`) of `peptides.txt` and `modificationSpecificPeptides.txt`, and `summary.txt` reports true `MS/MS Submitted` vs. `MS/MS Identified` scan counts.

## 3. Empirical Parity Verification & Non-Replicated Stock Bugs
- **Verified Target Achieved (`v50`, Locked Full-LTO Binary, `278/278` Tests):**
  - **Strictly Untouched Blind Holdout (`PXD045413`, `Succinyl (K)`):** **`97.21%`** primary-scan exact-sequence & exact-modification recall (`2,228 / 2,292`), **`97.92%`** unique peptide recall (`1,504 / 1,536`), **`96.53%`** `Succinyl (K)` 15-mer site recall (**`99.22%`** precision, **`97.86%`** F1, **`r = 0.9960`**).
  - **All 9 Datasets Pooled (`30,776` Stock scans across 8 PTMs, HCD-FTMS + TMT6plex + CID-ITMS):** **`98.21%`** primary-scan exact-sequence recall (`30,226 / 30,776`), **`98.11%`** exact-modification recall, **`98.66%`** unique peptide recall (`21,199 / 21,487`), **`97.00%`** lead protein-group recall (`6,619 / 6,824`).
- **Known Stock MaxQuant v2.7.5.0 Defects Deliberately NOT Replicated:**
  1. **CID-ITMS `charge=0` mass-key defect (`PXD008320`):** Stock MaxQuant drops a subset of `z >= 3` peptides in CID-ITMS First Search, phase-shifting its knot grid so an `+8.27 ppm` outlier corrupts calibration on `010304.raw` by `~1.8 ppm`. `MaxQuant-RS` preserves correct charge keying and stays deterministic and unbiased (`-0.005 ppm` vs. Stock `-1.63 ppm` on affected peptides).
  2. **Unsynchronized `static System.Random` bootstrap race (`PXD053886`):** Stock MaxQuant exhibits run-to-run non-determinism on high-`ndp` (`>= 99`) MS1 bootstrap features (two runs of identical Stock v2.7.5.0 on `PXD053886` disagreed on `15%` of scans due to bootstrap race + `modifications.xml` `Lactyl (K)` `notCterm` vs. `anywhere` config). `MaxQuant-RS` is 100% deterministic across threads and runs.
- **Unacceptable Regressions:**
  - Crash/panic on valid `mqpar.xml`, FASTA, `.mzML`, `.d`, or `.raw` input.
  - Missing or malformed official columns in `<Modification>Sites.txt` or `msms.txt`.
  - Divergence `> 0 ULP` in unit-level `AndromedaScore` / `Deisotoping` kernels, or divergence between `LosslessFragmentIndex` and `BruteForce` search modes.
