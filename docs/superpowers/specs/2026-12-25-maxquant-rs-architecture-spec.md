# MaxQuant-RS Pure-Rust Architecture & Full-Pipeline Specification

**Date:** 2026-12-25  
**Repository:** `/Users/utadahikaru/ZCodeProject/MaxQuant-RS`  
**License:** MIT (100% clean-room open-source Rust; zero proprietary binaries)  
**Parity Authority:** [`PARITY-CONTRACT.md`](../../../PARITY-CONTRACT.md) & Official Stock MaxQuant v2.7.5.0

---

## 1. System Overview & Workspace Crate Topology

`MaxQuant-RS` (`maxquant-rs`) is a 100% pure-Rust, single-binary, shared-memory multi-core (`rayon`) re-implementation of the MaxQuant quantitative proteomics and PTM site-discovery engine. It accepts standard MaxQuant `mqpar.xml` + `modifications.xml` + FASTA + raw mass-spectrometry files (`.mzML`, Bruker `timsTOF .d`, and Thermo `.raw` via streaming zero-disk `ThermoRawFileParser` pipe) and emits official MaxQuant-format `combined/txt/*.txt` tables (`<Modification>Sites.txt`, `msms.txt`, `peptides.txt`, `modificationSpecificPeptides.txt`, `proteinGroups.txt`, `evidence.txt`, `summary.txt`, `parameters.txt`) and `combined/proc/#runningTimes.txt`.

The Cargo workspace is decomposed into **8 strictly layered crates** with acyclic dependencies:

1. **`crates/mq-core`**: Physical/atomic IEEE-754 constants, domain newtypes (`NeutralMassDa`, `Mz`, `Ppm`, `Charge`, `ScanNumber`, `ProteinId`, `PeptideId`, `ModId`), chemical composition parser (`modifications.xml`), full `mqpar.xml` parser, `ProteinArena` (FASTA + built-in contaminants + `DecoyStrategyRevert("KR")`), multi-enzyme cleavage (`Trypsin/P`, `Trypsin`, `Lys-C`, `Lys-C/P`, `Glu-C`, `Asp-N`, `Arg-C`, `Chymotrypsin+`, unspecific), and combinatorial PTM + Isobaric (`TMT`/`iTRAQ`) + `SILAC` mass expansion.
2. **`crates/mq-io`**: Unified `RawReader` trait, `MsScan` / `RawRun` SoA containers, native streaming `MzMlReader` (`quick-xml` + `flate2` + `base64` 32/64-bit IEEE-754 + profile parabolic centroiding), native `AplReader` / `AplWriter` (for isolate-stage `.apl` parity tests against Stock MaxQuant), native `BrukerTdfReader` (`.d/analysis.tdf` SQLite + `zstd` frame decompression + TOF-to-`m/z` + `1/K0` mobility calibration), and zero-disk streaming `ThermoRawStreamReader`.
3. **`crates/mq-ms1`**: Intra-file multi-core (`rayon`) 3D MS1 feature detection (consecutive-scan `m/z` hill linking, isotope envelope grouping, monoisotopic precursor apex determination, co-isolated `Second Peptide` precursor detection), MS2 `SpectrumDeIsotoping` (exact `float32` sulfur-shift C13 collapsing + higher-charge fragment single-charging + `TopX` per `100 Da` window preparation), and 2D nonlinear `(m/z, RT)` spline/piecewise mass recalibration between `First Search` and `Main Search`.
4. **`crates/mq-andromeda`**: Theoretical fragment generator (`b`, `y`, `a`, `c`, `z`, `H2O`/`NH3` neutral losses, modification-dependent neutral losses, TMT-shifted fragment masses, `1+`/`2+` fragment charges), exact Lanczos `Gammln` binomial scorer (`ScoreQSearchEngineM` + thread-local lazy score memoization), precursor-slabbed `LosslessFragmentIndex` + `BruteForce` parity verifier (`First Search`, `Main Search`, `Second Peptide Search`), and `ScoreQSafeFast` PTM positional permutation site-localization engine (`Localization prob`, `Score diff`, `Probabilities` string, `31-mer Sequence window`).
5. **`crates/mq-fdr`**: Multi-feature target-decoy Posterior Error Probability (`PEP`) estimator (monotonic isotonic empirical Bayes over Andromeda `Score`, `Delta score`, peptide length, charge, missed cleavages, and calibrated ppm mass error), `1%` PSM FDR (`minScoreModifiedPeptides` + `minDeltaScoreModifiedPeptides`), Peptide & ModificationSpecificPeptide assembly, greedy Occam's-razor `ProteinGroup` assembly (`proteinFdr`), and canonical `<Modification>Sites.txt` site clustering + `1%` Site FDR (`siteFdr`).
6. **`crates/mq-quant`**: TMT/iTRAQ MS2/MS3 reporter-ion integrator + isotopic-impurity linear matrix correction (`correctionFactorM2..P2`), Label-Free 3D MS1 precursor intensity mapper, nonlinear cross-run RT alignment (`Match-Between-Runs`), and pairwise median log-ratio `MaxLFQ` solver.
7. **`crates/mq-pasef-dia`**: Extended acquisition support — 4D `DDA-PASEF` precursor `1/K0` ion-mobility matching, `SILAC` heavy/medium/light pair quantification, and library/in-silico `MaxDIA` chromatogram extraction & scoring.
8. **`crates/mq-cli` (`maxquant-rs`)**: Production CLI binary (`run`, `dryrun`, `inspect-db`, `compare-sites`), stage timer (`#runningTimes.txt`), and high-throughput buffered TSV writers (`combined/txt/*.txt`).

---

## 2. Global Engineering & Safety Constraints

- **Edition & Toolchain:** Rust 2021/2024 compatible (`rustc >= 1.80`, verified locally on `rustc 1.97.1`).
- **Safety Policy:** Workspace `[workspace.lints.rust]` sets `unsafe_code = "deny"`. All 8 crates compile with **zero `unsafe` blocks** (using safe slice iterators, `bytemuck`/byte-array conversions `f64::from_le_bytes`, `rusqlite` bundled, and `zstd` safe bindings).
- **Error Policy (`rust-errors`):** Library crates (`mq-core` .. `mq-pasef-dia`) define typed `thiserror::Error` enums and return `Result<T, E>`; `.unwrap()` / `.expect()` on input-derived data in `src/` outside `#[cfg(test)]` is forbidden. Binary crate `mq-cli` uses `anyhow::Result`.
- **Ownership Policy (`ownership-not-clone`):** Zero `String` allocation per peptide or per candidate PTM state; zero `Arc<Mutex<_>>` in scoring hot loops (`rayon` immutable shared slices + thread-local reusable scratch buffers).
- **Compact Build Profile:** `[profile.dev]` and `[profile.test]` set `debug = 0` to keep local SSD footprint `< 500 MB`; `[profile.release]` sets `lto = "thin"`, `codegen-units = 1`, `opt-level = 3`.

---

## 3. Data Flow Pipeline (End-to-End `maxquant-rs run <mqpar.xml>`)

```text
mqpar.xml + modifications.xml + FASTA
   │
   ▼  [Stage 1: mq-core]
ProteinArena (Target + Contaminants + REV__ Revert("KR") Decoys)
   + Digested PeptideSpans (Trypsin/P, maxMissedCleavages)
   │
   ▼  [Stage 2: mq-io + mq-ms1 (rayon parallel across & within runs)]
RawRuns (.raw stream / .mzML / Bruker .d)
   ──► 3D MS1 Feature Detection & Isotope Envelopes + Second-Peptide Co-Precursors
   ──► MS2 SpectrumDeIsotoping (float32 sulfur-shift + TopX/100Da peaklists)
   │
   ▼  [Stage 3: mq-andromeda First Search (20 ppm, base mods)]
High-confidence First-Search PSMs (FDR <= 1%, Score >= 60)
   │
   ▼  [Stage 4: mq-ms1 Nonlinear Mass Recalibration]
Per-run 2D (m/z, RT) systematic ppm error curve subtracted -> recalibrated MS2 precursors (4.5 ppm)
   │
   ▼  [Stage 5: mq-andromeda Main Search + Second Peptide Search]
Slabbed LosslessFragmentIndex (exact ScoreQSearchEngineM binomial score, 0-ULP verified vs BruteForce)
   + PTM Site Localization (ScoreQSafeFast over all residue permutations -> Localization prob & 31-mer window)
   │
   ▼  [Stage 6: mq-fdr + mq-quant + mq-cli]
Isotonic Multi-Feature PEP ──► 1% PSM FDR ──► Razor ProteinGroups (1% Protein FDR)
   ──► TMT Impurity-Corrected Reporter Intensities / LFQ + MBR Intensities
   ──► 1% Site-FDR <Modification>Sites.txt + msms.txt + peptides.txt + proteinGroups.txt + evidence.txt + summary.txt
```

---

## 4. Verification & Differential Acceptance Criteria

1. **Workspace Gate (`harness/verify_gate.sh`):**
   - `cargo fmt --all -- --check` exits `0`
   - `cargo clippy --workspace --all-targets -- -D warnings` exits `0`
   - `cargo test --workspace --release` exits `0`
2. **Unit & Property Differential Gates (`0 ULP` / Exact):**
   - Chemical formulas (`TMT6plex`, `Lactyl (K)`, `2-OHib (K)`, `Crotonyl (K)`, `Succinyl (K)`, `Acetyl (K)`), 22 amino-acid masses, and `DecoyStrategyRevert("KR")` match Stock `MqUtil.dll` at **`0 ULP` / 100% string equality**.
   - `LosslessFragmentIndex` matches `BruteForce` Andromeda search on **100.0% of spectra (`0 ULP` score & delta-score difference)**.
3. **End-to-End Multi-PTM Differential Gate Against Stock MaxQuant v2.7.5.0 (`fulab`):**
   - Run `maxquant-rs run` vs Stock MaxQuant v2.7.5.0 on real Orbitrap `.raw` datasets across **Label-Free PTM** and **TMT6plex PTM (`PXD060797` `Kac`, etc.)** using `maxquant-rs compare-sites`:
     - Verify **`10×+` end-to-end wall-clock speedup** over Stock MaxQuant v2.7.5.0;
     - Verify high-fidelity site count & site overlap (`15-mer` / `31-mer` sequence-window overlap, `(Protein, Position)` overlap, Class I localization agreement, and Andromeda Score Pearson `r`) against Stock MaxQuant v2.7.5.0!
