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
