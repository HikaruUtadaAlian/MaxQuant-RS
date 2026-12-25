# MaxQuant-RS Pure-Rust Proteomics Engine Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use `superpowers:subagent-driven-development` and `superpowers:test-driven-development` to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking, synchronized with `harness/feature_list.json` and `harness/progress.md`.

**Goal:** Build `MaxQuant-RS` (`maxquant-rs`), a 100% pure-Rust multi-core replacement for the MaxQuant quantitative proteomics and PTM site-discovery pipeline that reads `mqpar.xml`, `modifications.xml`, FASTA, and `.mzML` / Bruker `.d` / Thermo `.raw` runs and outputs official MaxQuant-format `*Sites.txt`, `msms.txt`, `peptides.txt`, `modificationSpecificPeptides.txt`, `proteinGroups.txt`, `evidence.txt`, and `summary.txt` tables matching Stock MaxQuant v2.7.5.0 sites at `10×–50×` higher speed.

**Architecture:** 8-crate Cargo workspace (`mq-core`, `mq-io`, `mq-ms1`, `mq-andromeda`, `mq-fdr`, `mq-quant`, `mq-pasef-dia`, `mq-cli`) built around a flat contiguous `ProteinArena`, zero-clone `PeptideSpan` descriptors, intra-file `rayon` 3D MS1 feature detection & 2D nonlinear mass recalibration, a precursor-slabbed `LosslessFragmentIndex` backed by `0-ULP` exact Andromeda binomial scoring & `ScoreQSafeFast` PTM site localization, isotonic multi-feature PEP + 1% target-decoy PSM/Peptide/Site/Razor-ProteinGroup FDR, and TMT/LFQ/MBR/PASEF/SILAC/DIA quantification.

**Tech Stack:** Rust (`rustc 1.97+`, `unsafe_code = "deny"`), `rayon`, `quick-xml`, `flate2`, `base64`, `rusqlite` (`bundled`), `zstd`, `regex`, `thiserror`, `anyhow`, `clap`, `serde`, `serde_json`, `ryu`, `itoa`, `rustc-hash`.

**Spec:** `docs/superpowers/specs/2026-12-25-maxquant-rs-architecture-spec.md` & `PARITY-CONTRACT.md`

## Global Constraints

- `unsafe_code = "deny"` across every workspace crate (`[workspace.lints.rust]`).
- `cargo clippy --workspace --all-targets -- -D warnings` and `cargo fmt --all -- --check` must exit `0` after every task.
- Library crates (`mq-core` .. `mq-pasef-dia`) return `Result<T, CrateError>` via `thiserror` and contain zero `.unwrap()` / `.expect()` on input-derived values in `src/`.
- All IEEE-754 physical constants, 22 amino-acid residue masses, ion mass offsets, and `DecoyStrategyRevert("KR")` protein reversal follow `PARITY-CONTRACT.md` verbatim (`0 ULP` / exact bit patterns).
- `LosslessFragmentIndex` must return `0 ULP` identical top-1 Andromeda score, top-2 delta score, and winning modified peptide as `BruteForce` precursor-window search on every test spectrum.

---

### Task 1: `mq-core` — IEEE-754 Chemistry, Domain Newtypes, `modifications.xml` & `mqpar.xml` Parsers

**Files:**
- Create: `crates/mq-core/src/types.rs`
- Create: `crates/mq-core/src/chem.rs`
- Create: `crates/mq-core/src/modifications.rs`
- Create: `crates/mq-core/src/mqpar.rs`
- Modify: `crates/mq-core/src/lib.rs`

**Interfaces:**
- Produces:
  - `NeutralMassDa(f64)`, `Mz(f64)`, `Ppm(f64)`, `Charge(NonZeroU8)`, `ScanNumber(u32)`, `ProteinId(u32)`, `PeptideId(u32)`, `ModId(u16)`, `Tolerance { value: f64, in_ppm: bool }`
  - `chem::{MASS_PROTON, MASS_WATER, MASS_AMMONIA, SULPHUR_SHIFT, ISOTOPE_DIFF, C13_C12_DIFF, B_ION_OFFSET, Y_ION_OFFSET, aa_monoisotopic_mass(u8) -> Option<f64>, parse_mq_composition(&str) -> Result<f64, CoreError>}`
  - `modifications::{ModificationDef, ModPosition, ModificationRegistry::from_xml_str(&str) -> Result<Self, CoreError>, ModificationRegistry::builtin_with_custom_kptms() -> Self}`
  - `mqpar::{MqPar, ParameterGroup, LcmsRunType, IsobaricLabelInfo, MsmsAnalyzerParams, MqPar::from_xml_path(&Path) -> Result<Self, CoreError>}`

- [ ] **Step 1: Write failing tests** in `crates/mq-core/src/{chem,modifications,mqpar}.rs` asserting `0 ULP` hex equality for all 22 amino acids, `parse_mq_composition("H(20) C(8) Cx(4) N O(2) Nx")` (`229.162932 Da` TMT6plex), `H(4) C(3) O(2)` (`72.021129 Da` `Lactyl (K)`), `H(6) C(4) O(2)` (`86.036779 Da` `2-OHib (K)`), and full `mqpar.xml` parsing (Label-Free `ST`, TMT6plex `Reporter ion MS2`, SILAC multiplicity, FTMS/ITMS tolerances).
- [ ] **Step 2: Verify RED** via `cargo test -p mq-core`.
- [ ] **Step 3: Implement `types.rs`, `chem.rs`, `modifications.rs`, `mqpar.rs`**.
- [ ] **Step 4: Verify GREEN & Gate** via `./harness/verify_gate.sh`, update `harness/feature_list.json` (`F01`–`F03`), and commit.

---

### Task 2: `mq-core` — Flat `ProteinArena`, `DecoyStrategyRevert("KR")`, Multi-Enzyme Cleavage & Combinatorial PTM/TMT Generator

**Files:**
- Create: `crates/mq-core/src/fasta.rs`
- Create: `crates/mq-core/src/digest.rs`
- Modify: `crates/mq-core/src/lib.rs`

**Interfaces:**
- Consumes: `ModificationRegistry`, `MqPar`, `chem::aa_monoisotopic_mass`
- Produces:
  - `revert_protein_kr(seq: &[u8], special_aas: &[u8]) -> Vec<u8>` (exact `"MABCDKPEFGHRXYZ" -> "ZYRXHGFEKPDCBAM"` parity)
  - `ProteinArena { entries: Vec<ProteinMeta>, seq_bytes: Vec<u8> }` with `from_fasta_files(paths, parse_rule, include_contaminants, decoy_special_aas) -> Result<Self, CoreError>`
  - `PeptideSpan { protein_id: ProteinId, start: u32, len: u16, missed_cleavages: u8, flags: u8 }`
  - `ModPeptideEntry { peptide_id: PeptideId, neutral_mass: f64, mod_Layout: SmallModVec }`
  - `DatabaseIndex::build(arena: &ProteinArena, params: &DigestAndModParams) -> Self` (`rayon` parallel digestion, unique peptide deduplication with protein-link posting list, combinatorial variable PTM + TMT base-label displacement expansion sorted ascending by `neutral_mass`)

- [ ] **Step 1: Write failing tests** asserting `revert_protein_kr(b"MABCDKPEFGHRXYZ", b"KR") == b"ZYRXHGFEKPDCBAM"`, `Trypsin/P` vs `Trypsin` proline rule, N-terminal Met clipping, and TMT6plex + `Acetyl (K)` displacement mass (`K(ac)` gets `+42.010565`, unmodified `K` gets `+229.162932`, free N-term gets `+229.162932`, `Ac-Nterm` displaces `TMT-Nter`).
- [ ] **Step 2: Verify RED** via `cargo test -p mq-core`.
- [ ] **Step 3: Implement `fasta.rs` and `digest.rs`**.
- [ ] **Step 4: Verify GREEN & Gate** via `./harness/verify_gate.sh`, update `harness/feature_list.json` (`F04`–`F06`), and commit.

---

### Task 3: `mq-io` — Unified `RawReader`, Pure-Rust `MzMlReader`, `AplReader`/`AplWriter`, `BrukerTdfReader` & `ThermoRawStreamReader`

**Files:**
- Create: `crates/mq-io/src/spectrum.rs`
- Create: `crates/mq-io/src/mzml.rs`
- Create: `crates/mq-io/src/apl.rs`
- Create: `crates/mq-io/src/bruker_tdf.rs`
- Create: `crates/mq-io/src/thermo_raw.rs`
- Modify: `crates/mq-io/src/lib.rs`

**Interfaces:**
- Consumes: `mq_core::types::{Mz, Charge, ScanNumber}`
- Produces:
  - `MsLevel::{Ms1, Ms2, Ms3}`, `MassAnalyzer::{Ftms, Itms, Tof, Unknown}`, `FragMethod::{Hcd, Cid, Etd, Unknown}`
  - `MsScan { scan_number: ScanNumber, ms_level: MsLevel, rt_min: f64, analyzer: MassAnalyzer, frag: FragMethod, is_centroided: bool, precursor_mz: Option<f64>, precursor_charge: Option<u8>, precursor_intensity: f64, isolation_window: Option<(f64, f64)>, inv_k0: Option<f64>, mzs: Vec<f64>, intensities: Vec<f32> }`
  - `RawRun { name: String, scans: Vec<MsScan> }`
  - `read_run_auto(path: &Path, thermo_parser_hint: Option<&Path>) -> Result<RawRun, IoError>`
  - `apl::{parse_apl_file(&Path) -> Result<Vec<AplSpectrum>, IoError>, write_apl_file(&Path, &[AplSpectrum]) -> Result<(), IoError>}`

- [ ] **Step 1: Write failing tests** for 32-bit/64-bit zlib+base64 `mzML` decoding, profile-to-centroid 3-point parabolic peak picking, `.apl` round-trip (`charge=2+`, UTF-8 BOM), and synthetic Bruker `.d/analysis.tdf` SQLite + `zstd` frame decoding.
- [ ] **Step 2: Verify RED** via `cargo test -p mq-io`.
- [ ] **Step 3: Implement `spectrum.rs`, `mzml.rs`, `apl.rs`, `bruker_tdf.rs`, `thermo_raw.rs`**.
- [ ] **Step 4: Verify GREEN & Gate** via `./harness/verify_gate.sh`, update `harness/feature_list.json` (`F07`–`F10`), and commit.

---

### Task 4: `mq-ms1` — Intra-File Parallel 3D Feature Detection, `SpectrumDeIsotoping` & 2D Nonlinear Mass Recalibration

**Files:**
- Create: `crates/mq-ms1/src/deisotope.rs`
- Create: `crates/mq-ms1/src/features3d.rs`
- Create: `crates/mq-ms1/src/recal.rs`
- Modify: `crates/mq-ms1/src/lib.rs`

**Interfaces:**
- Consumes: `mq_core::chem::{MASS_PROTON, SULPHUR_SHIFT, ISOTOPE_DIFF}`, `mq_io::spectrum::{RawRun, MsScan}`
- Produces:
  - `deisotope_ms2_to_peaklist(scan: &MsScan, params: &MsmsAnalyzerParams) -> PreparedMs2Spectrum` (exact `float32` `sulphur_shift / charge` C13 envelope collapse, multiply-charged fragment shifting to `MH+`, and `TopX` per `100 Da` intensity ranking)
  - `detect_ms1_features_3d(run: &RawRun, ppm_tol: f64) -> Ms1FeatureMap` (`rayon` intra-file hill tracing, monoisotopic precursor mass & charge refinement, MS1 precursor apex intensity lookup, and co-isolated `Second Peptide` candidate extraction within MS2 isolation windows)
  - `MassRecalibrator::fit(cal_points: &[CalPoint]) -> Self` & `recalibrate_precursor_mass(&self, mz: f64, rt_min: f64, charge: u8) -> f64` (2D piecewise-linear / LOESS spline over `m/z` + `RT` removing systematic Orbitrap/TOF drift)

- [ ] **Step 1: Write failing tests** proving: (a) `float32` sulfur-shift boundary parity with Stock `SpectrumDeIsotoping`, (b) `z=2` fragment envelope shifted cleanly to `1+ MH+`, (c) synthetic 3D LC-MS Gaussian elution hill monoisotopic mass & co-isolated second-peptide extraction, and (d) synthetic `+6.5 ppm` nonlinear RT drift reduced to `< 0.3 ppm` residual after `MassRecalibrator::fit`.
- [ ] **Step 2: Verify RED** via `cargo test -p mq-ms1`.
- [ ] **Step 3: Implement `deisotope.rs`, `features3d.rs`, `recal.rs`**.
- [ ] **Step 4: Verify GREEN & Gate** via `./harness/verify_gate.sh`, update `harness/feature_list.json` (`F11`–`F13`), and commit.

---

### Task 5: `mq-andromeda` — Exact Binomial Scorer, Theoretical Ion Generator, `LosslessFragmentIndex` & `ScoreQSafeFast` PTM Site Localization

**Files:**
- Create: `crates/mq-andromeda/src/binomial.rs`
- Create: `crates/mq-andromeda/src/fragments.rs`
- Create: `crates/mq-andromeda/src/index_search.rs`
- Create: `crates/mq-andromeda/src/localize.rs`
- Modify: `crates/mq-andromeda/src/lib.rs`

**Interfaces:**
- Consumes: `mq_core::{DatabaseIndex, ProteinArena}`, `mq_ms1::PreparedMs2Spectrum`
- Produces:
  - `binomial::{gammln(f64) -> f64, andromeda_score_func(n: usize, k: usize, topx: usize) -> f64, score_q_search_engine_m(...) -> (f64, usize)}`
  - `fragments::generate_theoretical_ions(seq: &[u8], mod_deltas: &[f64], nterm_delta: f64, precursor_charge: u8, neutral_losses: bool) -> TheoreticalIons`
  - `search_spectra_bruteforce(...) -> Vec<RawPsmHit>` & `search_spectra_indexed(...) -> Vec<RawPsmHit>` (`rayon` parallel over precursor-mass slabs; guaranteed `0 ULP` identical top-1 score & delta score to `search_spectra_bruteforce`)
  - `localize_ptm_sites(seq: &[u8], target_mod: ModId, n_mods: usize, other_mods: &[(usize, f64)], nterm_delta: f64, charge: u8, spec: &PreparedMs2Spectrum, tol: Tolerance) -> LocalizationResult` (`ScoreQSafeFast` over all `C(M, k)` site permutations -> per-residue `Localization prob`, `Score diff`, formatted `Probabilities` string, and `31-mer Sequence window`)

- [ ] **Step 1: Write failing tests** asserting: (a) `0 ULP` Lanczos `gammln` and banker's rounding at `1200.0 Da`, (b) `search_spectra_indexed == search_spectra_bruteforce` across 200 randomized modified spectra (`0 ULP` score & delta-score difference!), and (c) multi-lysine peptide `AKBKCKR` PTM localization probabilities sum appropriately and distinguish fragment-supported positions (`Prob > 0.95` vs ambiguous `0.50 / 0.50`).
- [ ] **Step 2: Verify RED** via `cargo test -p mq-andromeda`.
- [ ] **Step 3: Implement `binomial.rs`, `fragments.rs`, `index_search.rs`, `localize.rs`**.
- [ ] **Step 4: Verify GREEN & Gate** via `./harness/verify_gate.sh`, update `harness/feature_list.json` (`F14`–`F17`), and commit.

---

### Task 6: `mq-fdr` — Isotonic Multi-Feature PEP, 1% PSM / Peptide / Razor ProteinGroup / Modification-Site FDR Engine

**Files:**
- Create: `crates/mq-fdr/src/pep.rs`
- Create: `crates/mq-fdr/src/fdr.rs`
- Create: `crates/mq-fdr/src/protein_groups.rs`
- Create: `crates/mq-fdr/src/sites.rs`
- Modify: `crates/mq-fdr/src/lib.rs`

**Interfaces:**
- Consumes: `mq_core::{ProteinArena, DatabaseIndex, MqPar}`, `mq_andromeda::{RawPsmHit, LocalizationResult}`
- Produces:
  - `estimate_posterior_error_probabilities(psms: &mut [PsmRecord])` (PAVA isotonic target-decoy local FDR conditioned on Andromeda score, delta score, peptide length, charge, and ppm error)
  - `filter_psms_fdr(psms: &[PsmRecord], fdr: f64, min_score_mod: f64, min_delta_mod: f64) -> Vec<ValidatedPsm>`
  - `assemble_razor_protein_groups(psms: &[ValidatedPsm], arena: &ProteinArena, protein_fdr: f64) -> Vec<ProteinGroupRecord>`
  - `build_modification_site_table(mod_id: ModId, mod_name: &str, psms: &[ValidatedPsm], groups: &[ProteinGroupRecord], arena: &ProteinArena, site_fdr: f64) -> Vec<ModificationSiteRow>` (includes `31-mer Sequence window` for all mapped isoforms, `Proteins`, `Positions within proteins`, `Leading proteins`, `Localization prob`, `Score diff`, `PEP`, `Score`, `Delta score`, `Reverse`, `Potential contaminant`)

- [ ] **Step 1: Write failing tests** verifying PAVA monotonicity of PEP (`score_a > score_b => pep_a <= pep_b`), exact `1%` target-decoy step-up q-value cutoff, Occam's-razor parsimony on shared-peptide paralogs, and `31-mer` `_`-padded terminal sequence windows (`len == 31`, center index `15 == 'K'`).
- [ ] **Step 2: Verify RED** via `cargo test -p mq-fdr`.
- [ ] **Step 3: Implement `pep.rs`, `fdr.rs`, `protein_groups.rs`, `sites.rs`**.
- [ ] **Step 4: Verify GREEN & Gate** via `./harness/verify_gate.sh`, update `harness/feature_list.json` (`F18`–`F20`), and commit.

---

### Task 7: `mq-quant` & `mq-pasef-dia` — TMT Reporter Impurity Solver, Label-Free + MBR + MaxLFQ, 4D-PASEF, SILAC & MaxDIA

**Files:**
- Create: `crates/mq-quant/src/reporter.rs`
- Create: `crates/mq-quant/src/lfq_mbr.rs`
- Modify: `crates/mq-quant/src/lib.rs`
- Create: `crates/mq-pasef-dia/src/pasef.rs`
- Create: `crates/mq-pasef-dia/src/silac.rs`
- Create: `crates/mq-pasef-dia/src/dia.rs`
- Modify: `crates/mq-pasef-dia/src/lib.rs`

**Interfaces:**
- Produces:
  - `extract_and_correct_reporters(scan: &MsScan, labels: &[IsobaricLabelInfo], tol_ppm: f64) -> ReporterQuant` (Gaussian elimination over tridiagonal/pentadiagonal `-2,-1,+1,+2` isotopic impurity matrix, clamped `>= 0.0`)
  - `quantify_lfq_and_mbr(runs: &[Ms1FeatureMap], psms: &[ValidatedPsm], enable_mbr: bool) -> LfqResult` (nonlinear cross-run RT alignment + pairwise median log-ratio Gauss-Seidel/CG `MaxLFQ` solver)
  - `pasef::match_4d_ion_mobility(...)`, `silac::quantify_silac_pairs(...)`, `dia::score_dia_library_features(...)`

- [ ] **Step 1: Write failing tests** for TMT6plex 6×6 isotopic-impurity matrix inversion recovering exact true channel abundances, `MaxLFQ` recovering exact `1 : 2 : 4` protein ratios from noisy peptide intensities, SILAC `Arg10/Lys8` heavy/light pair extraction, and 4D `1/K0` mobility matching + DIA fragment co-elution cosine/hyper-scoring.
- [ ] **Step 2: Verify RED** via `cargo test -p mq-quant -p mq-pasef-dia`.
- [ ] **Step 3: Implement `mq-quant` and `mq-pasef-dia`**.
- [ ] **Step 4: Verify GREEN & Gate** via `./harness/verify_gate.sh`, update `harness/feature_list.json` (`F21`–`F22`), and commit.

---

### Task 8: `mq-cli` (`maxquant-rs`) — End-to-End Pipeline Orchestrator, Official `combined/txt/*.txt` Writers & Built-In `compare-sites` Differential Evaluator

**Files:**
- Create: `crates/mq-cli/src/tables.rs`
- Create: `crates/mq-cli/src/pipeline.rs`
- Create: `crates/mq-cli/src/compare.rs`
- Modify: `crates/mq-cli/src/main.rs`

**Interfaces:**
- Consumes: All 7 workspace library crates
- Produces:
  - CLI subcommands:
    - `maxquant-rs run <mqpar.xml> [--threads N] [--modifications-xml <path>] [--thermo-parser <path>]` (also accepts positional `maxquant-rs <mqpar.xml>` like official `MaxQuantCmd.dll`!)
    - `maxquant-rs dryrun <mqpar.xml>`
    - `maxquant-rs inspect-db <mqpar.xml>`
    - `maxquant-rs compare-sites <our_sites.txt> <ref_sites.txt> [--json <out.json>]`
  - Official `combined/txt/` outputs: `<ModName>Sites.txt`, `msms.txt`, `peptides.txt`, `modificationSpecificPeptides.txt`, `proteinGroups.txt`, `evidence.txt`, `summary.txt`, `parameters.txt`, and `combined/proc/#runningTimes.txt`.

- [ ] **Step 1: Write failing end-to-end integration test** constructing a synthetic multi-protein FASTA + `Acetyl (K)` modified MS1/MS2 `mzML` + `mqpar.xml`, running the full pipeline (`First Search` -> `Mass Recalibration` -> `Main Search` -> `Second Peptide Search` -> `PTM Localization` -> `1% FDR` -> `Writing tables`), and asserting `Acetyl (K)Sites.txt` & `msms.txt` identify the ground-truth modified lysine sites with `Localization prob > 0.95` and exact `31-mer` sequence windows.
- [ ] **Step 2: Verify RED** via `cargo test -p mq-cli`.
- [ ] **Step 3: Implement `tables.rs`, `pipeline.rs`, `compare.rs`, `main.rs`**.
- [ ] **Step 4: Verify GREEN & Gate** via `./harness/verify_gate.sh`, update `harness/feature_list.json` (`F23`), and commit.

---

### Task 9: Real-Dataset Differential Calibration Against Official Stock MaxQuant v2.7.5.0 on `fulab` & Iterative Parity Refinement

**Files:**
- Create: `harness/run_fulab_differential.sh`
- Create: `docs/DIFFERENTIAL_BENCHMARK.md`

- [ ] **Step 1:** Cross-compile static Linux `x86_64` release binary (`maxquant-rs`) or compile natively on `fulab`, keeping `fulab`'s original MaxQuant installation 100% untouched.
- [ ] **Step 2:** Run `maxquant-rs` side-by-side against **Official Stock MaxQuant v2.7.5.0** across real Orbitrap `.raw` datasets covering **different modifications & chemistries** (including Label-Free Orbitrap `.raw` and TMT6plex `PXD060797` `Kac`, plus Mammalian `Khib`/`Kcr` validation).
- [ ] **Step 3:** Inspect `maxquant-rs compare-sites` differential metrics (`Site Count Ratio`, `15-mer` / `31-mer` Overlap %, `(Protein, Position)` Overlap %, Class I `Prob >= 0.75` Agreement %, Score Pearson `r`, and Wall-Clock Speedup `×`). Iteratively calibrate any MS2 peak-filtering, neutral-loss, recalibration, or PEP/Site-FDR threshold mismatch until site parity meets `PARITY-CONTRACT.md`!
- [ ] **Step 4:** Flip `F24` in `harness/feature_list.json` to `"passes": true`, run `./harness/verify_gate.sh`, write `docs/DIFFERENTIAL_BENCHMARK.md` + `README.md`, audit zero proprietary files, and publish `MaxQuant-RS` to GitHub!
