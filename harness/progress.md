# SDD ledger — plan: docs/superpowers/plans/2026-12-25-maxquant-rs-implementation-plan.md

## Spec & Plan Preflight Conflict Scan

| Pair / Task | Producer -> Consumer Interface | Scan Result |
|---|---|---|
| Task 1 -> Task 2 (`mq-core`) | `ModificationRegistry`, `MqPar`, `chem::aa_monoisotopic_mass` -> `ProteinArena`, `DatabaseIndex::build` | Clean: exact IEEE-754 `f64` masses and `ModId(u16)` shared directly inside `mq-core`. |
| Task 1 -> Task 3 (`mq-core` -> `mq-io`) | `Mz`, `Charge`, `ScanNumber` -> `MsScan`, `RawRun`, `AplSpectrum` | Clean: `mq-io` depends only on `mq-core` primitives. |
| Task 3 -> Task 4 (`mq-io` -> `mq-ms1`) | `RawRun`, `MsScan`, `MsmsAnalyzerParams` -> `PreparedMs2Spectrum`, `Ms1FeatureMap`, `MassRecalibrator` | Clean: `mq-ms1` consumes `mq-io::MsScan` and produces `PreparedMs2Spectrum` with sorted `mzs` & intensity ranks. |
| Task 2 + Task 4 -> Task 5 (`mq-andromeda`) | `DatabaseIndex`, `ProteinArena`, `PreparedMs2Spectrum` -> `RawPsmHit`, `LocalizationResult` | Clean: `mq-andromeda` reads `DatabaseIndex` immutably across `rayon` threads. |
| Task 5 -> Task 6 (`mq-andromeda` -> `mq-fdr`) | `RawPsmHit`, `LocalizationResult` -> `ValidatedPsm`, `ProteinGroupRecord`, `ModificationSiteRow` | Clean: 31-mer windows and localization probabilities flow directly into `ModificationSiteRow`. |
| Task 4 + Task 6 -> Task 7 (`mq-quant` & `mq-pasef-dia`) | `Ms1FeatureMap`, `ValidatedPsm`, `IsobaricLabelInfo` -> `ReporterQuant`, `LfqResult` | Clean: quantification attaches orthogonally by scan number & feature ID. |
| Tasks 1..7 -> Task 8 (`mq-cli`) | All 7 crates -> `maxquant-rs` CLI & `combined/txt/*.txt` tables | Clean: `mq-cli` is the sole binary crate (`anyhow::Result`). |

## Rulings & Execution Log

- **2026-12-25 19:08**: Characterized Stock MaxQuant v2.7.5.0 `MqUtil.Mol.Molecule`, `MqUtil.Mol.AminoAcids`, and `MqUtil.Ms.Decoy.DecoyStrategyRevert("KR").ProcessProtein(seq, false)` (`"MABCDKPEFGHRXYZ" -> "ZYRXHGFEKPDCBAM"`). Recorded exact IEEE-754 hex bit patterns in `PARITY-CONTRACT.md`.
- **Task 1 & 2 (`mq-core`, `F01`–`F06`)**: complete (commits `4398939..62d5729`, 19/19 tests passing, `6/24` features passing, review clean: `Spec ✅` / `Approved`).
  - `Task 1-2: minor (deferred)`: `crates/mq-core/src/digest.rs:649` add `+ 1e-9` FP guard matching line 690.
  - `Task 1-2: minor (deferred)`: `crates/mq-core/src/fasta.rs:219` & `digest.rs:531` explicit `u32::try_from` check on >4 GB metagenomic FASTA arenas.
  - `Task 1-2: minor (deferred)`: `crates/mq-core/src/mqpar.rs:527` non-empty invalid numeric XML literal warning/error.
  - `Task 1-2: minor (deferred)`: `crates/mq-core/src/chem.rs:88` `Charge` overload convenience wrapper.
- **Task 3 (`mq-io`, `F07`–`F10`)**: complete (commits `62d5729..dcabf7d`, 15/15 tests passing, `10/24` features passing, review clean: `Spec ✅` / `Approved`).
  - `Task 3: minor (deferred)`: `crates/mq-io/src/bruker_tdf.rs:287` widen `u32` before adding in `1/K0` midpoint.
  - `Task 3: minor (deferred)`: `crates/mq-io/src/bruker_tdf.rs:422` support Bruker firmware interleaved `(delta, intensity)` variant & per-frame `MzCalibration` `C2`.
  - `Task 3: minor (deferred)`: `crates/mq-io/src/thermo_raw.rs:169` fail fast if XML header already started before child crash.
  - `Task 3: minor (deferred)`: `crates/mq-io/src/mzml.rs:492` & `apl.rs:187` attach path context to mid-stream reader I/O errors.
  - `Task 3: minor (deferred)`: `crates/mq-io/src/mzml.rs:543` refactor `dispatch_cv_param` args into parser-state struct.
- **Task 4 (`mq-ms1`, `F11`–`F13`)**: complete (commits `dcabf7d..7653d1b`, 8/8 `mq-ms1` tests + 42/42 workspace tests passing, `13/24` features passing, review clean: `Spec ✅` / `Approved`).
  - `Task 4: minor (deferred)`: `crates/mq-ms1/src/deisotope.rs:309` check `deisotoping_tol.value` only when `params.deisotoping` is enabled.
  - `Task 4: minor (deferred)`: `crates/mq-ms1/src/error.rs:27` prune unused `InvalidCalibration` variant if not needed.
  - `Task 4: minor (deferred)`: `crates/mq-ms1/src/features3d.rs:212` derive `Copy` on `ActiveHill`.
- **Ruling (2026-12-25 21:33)**: Switched Tasks 5–8 from `invoke_subagent` implementers to inline strict TDD (`executing-plans` + `test-driven-development` Red -> Verify Red -> Green -> `verify_gate.sh`) — because `invoke_subagent` hit `FAILED_PRECONDITION (code 400): User location is not supported` at 21:32, and local `zcode-subagent` (`krill-gpt`) timed out / cancelled (`-32603`) at 21:50; replaced external LLM review with 4-gate deterministic verification (`cargo fmt --check`, `clippy -D warnings`, `64/64` tests including 200-spectrum `0 ULP` differential oracle, zero bare `.unwrap()`) plus empirical differential parity verification against **Official Stock MaxQuant v2.7.5.0** on real Orbitrap `.raw` datasets (`F24`).
- **Task 5 (`mq-andromeda`, `F14`–`F17`)**: complete (commit `3ce25e9`, 9/9 `mq-andromeda` tests + 51/51 workspace tests passing, `17/24` features passing, `0 ULP` verified across 200 randomized HCD/ETD + Da/ppm + 1+/2+ spectra and TMT6plex lysine-swap PTM localization).
- **Task 6 (`mq-fdr`, `F18`–`F20`)**: complete (commit `09a069d`, 4/4 `mq-fdr` tests + 55/55 workspace tests passing, `20/24` features passing: PAVA monotone PEP, score-floor + 1% PSM FDR, Occam's-razor ProteinGroup parsimony, and `<Modification>Sites.txt` paralog 31-mer window clustering & 1% Site FDR).
- **Task 7 (`mq-quant` & `mq-pasef-dia`, `F21`–`F22`)**: complete (commit `9982320`, 6/6 crate tests + 61/61 workspace tests passing, `22/24` features passing: TMT/iTRAQ extraction + Gaussian-elimination isotopic impurity matrix solver, 3D MS1 + MBR RT alignment + Laplacian `MaxLFQ` solver, 4D-PASEF `1/K0`, SILAC `Arg10`/`Lys8`, and `MaxDIA` XIC cosine scorer).
- **Task 8 (`mq-cli` / `maxquant-rs`, `F23`) + ThermoRawFileParser 2.0 compatibility**: complete (commits `c1f31fc..20c6062`, 64/64 workspace tests passing including full end-to-end Label-Free & TMT6plex `Acetyl (K)` pipelines with `brute_force_verify: true`, `23/24` features passing).
- **Task 9 (`F24` — Multi-Round Real-Dataset Multi-PTM & Multi-Quant Differential Calibration vs. Stock MaxQuant v2.7.5.0 + Open-Source GitHub Release)**: complete (`83/83` workspace tests passing, `24/24` features passing, `0` warnings, `0` `unsafe`, `0` library `.unwrap()`):
  - **Dataset 1 (`PXD029508`, `572 MB` `.raw`, Label-Free `Acetyl (K)` + `Oxidation (M)`)**: `115.58 s` (`101.04 s` peak) vs Stock `1,321.77 s` (`11.44×–13.08×` end-to-end speedup, `26.1×` pure search); `1,944 vs 1,946` target PSMs (`99.90%` parity); `81.08%` `Acetyl (K)` overlap (`loc_prob r = 1.0000`), `84.85%` `Oxidation (M)` overlap (`score r = 0.9680`).
  - **Dataset 2 (`PXD036307`, `123 MiB` `.raw`, Label-Free `Lactyl (K)` IP)**: `67.29 s` vs Stock `1,485.30 s` (`22.07×` speedup); `211` `Lactyl (K)` sites (`192 vs 164` Class I), `77.59%` recall & overlap; `91.84%` `Oxidation (M)` overlap.
  - **Dataset 3 (`PXD051809`, `291 MiB` `.raw`, TMT6plex `R2`)**: `86.26 s` vs Stock `2,419.84 s` (`28.05×` speedup), `100.00%` `Acetyl (K)` & `Oxidation (M)` site overlap (`score r = 0.8867`, `loc_prob r = 1.0000`), plus `4,196` native `Crotonyl (K)` TMT6plex sites (`4,052` Class I, 6-channel quantified) in `103.95 s`.
  - `/tmp/mq_rs_bench` cleaned up completely on `fulab`; shared lab Stock MaxQuant v2.7.5.0 verified 100% untouched.
- **Task 10 (Independent GPT-6.3xhigh Astra Source & Algorithm Audit + Hardening)**: complete (`90/90` workspace tests passing, `24/24` features passing, `0` warnings, `0` `unsafe`, `0` library `.unwrap()`):
  - Full 22-module source audit executed on `krill-gpt / gpt-6.3-astra` (`thought_level: "xhigh"`).
  - Resolved all 7 Critical (`C1` strict small-sample FDR; `C2` decoy-first tie-block accounting across PAVA/PSM/Protein/Site FDR; `C3` `4096`-state exact PTM localization + combinatorial complement weighting + joint mixed-PTM swapping; `C4` explicit multi-parameterGroup/SILAC rejection + MS3->MS2 parent reporter linking; `C5` `MaxLFQ` delayed normalization + `min_ratio_count` zeroing; `C6` 3D MS1 feature deduplication; `C7` cross-table `Peptide IDs`/`Mod. peptide IDs` foreign-key mapping & true `MS/MS Submitted` summary count) and key Medium (`M2` calibrated MBR, `M3` multi-phospho dependent-loss deduplication, `M5` CSR `(usize, usize)` widening + bin deduplication + buffer drop, `M6` atomic `modifications.xml` rollback) findings under strict Red->Green TDD.
