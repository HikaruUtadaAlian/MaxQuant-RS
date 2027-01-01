# MaxQuant-RS (`maxquant-rs`)

**Pure-Rust, Multi-Core Quantitative Shotgun Proteomics & PTM Site Discovery Engine**  
**纯安全 Rust 编写的高并发定量蛋白质组学与翻译后修饰（PTM）位点检索引擎（兼容单参数组 DDA `mqpar.xml` 与 `*Sites.txt`）**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Rust: Safe Only](https://img.shields.io/badge/unsafe__code-deny-brightgreen.svg)](Cargo.toml)
[![Tests: 278 Passing](https://img.shields.io/badge/tests-278%20passing-brightgreen.svg)](harness/verify_gate.sh)

---

## Important Attribution & Non-Affiliation Notice / 重要声明与学术引用说明

> **English:**  
> **MaxQuant-RS (`maxquant-rs`)** is an **independent, clean-room, 100% pure-Rust open-source implementation** of the quantitative shotgun proteomics, Andromeda binomial peptide-spectrum scoring, PTM site localization, target-decoy FDR, and MaxLFQ / isobaric reporter-ion quantification algorithms described in the published MaxQuant scientific literature.  
> - **Non-Affiliation:** This project is **not** affiliated with, endorsed by, or an official product of the Max Planck Institute of Biochemistry or Prof. Jürgen Cox's laboratory. The name "MaxQuant" is referenced strictly to indicate drop-in configuration/output format compatibility (`mqpar.xml`, `modifications.xml`, `combined/txt/<Modification>Sites.txt`) and differential algorithmic calibration against Official Stock MaxQuant v2.7.5.0.  
> - **100% Safe Rust Workspace & Zero Proprietary Files:** Every crate in this repository (`mq-*`) enforces `#![forbid(unsafe_code)]` (`[workspace.lints.rust] unsafe_code = "deny"`). `.mzML`, `.mzML.gz`, Bruker `.d`, and `.apl` files are parsed natively in Rust; proprietary Thermo `.raw` files are ingested via an external open-source `ThermoRawFileParser` subprocess bridge. Zero proprietary binaries, `.dll` assemblies, or vendor SDKs are included in this repository.
>
> **中文说明：**  
> **MaxQuant-RS (`maxquant-rs`)** 是基于已发表的 MaxQuant / Andromeda / MaxLFQ 科学文献算法原理、工作区全部 8 个 crate 采用 **纯安全 Rust（全局 `#![forbid(unsafe_code)]`）从零独立重写的开源高并发蛋白质组学与修饰位点搜索引擎**。  
> - **非官方附属声明：** 本项目为独立开源软件工程实现，与德国马普生物化学研究所（MPIB）及 Jürgen Cox 教授团队无官方隶属或背书关系。项目名称及文档中提及 MaxQuant 仅用于说明参数文件（`mqpar.xml`、`modifications.xml`）与结果表（`combined/txt/<Modification>Sites.txt`、`msms.txt`、`proteinGroups.txt` 等）的格式兼容性，以及与原版 MaxQuant v2.7.5.0 的实测位点交叉标定。  
> - **零闭源依赖与边界透明：** 本仓库仅包含 MIT 许可的纯 Rust 源码，原生解析 `.mzML`/`.mzML.gz`/Bruker `.d`/`.apl`（读取闭源 Thermo `.raw` 时通过外部开源 `ThermoRawFileParser` 管道桥接），不包含任何闭源二进制文件、反编译代码或厂商私有动态库。

### Mandatory Academic Citations / 学术引用

If you use `MaxQuant-RS` in academic research, please cite the foundational MaxQuant, Andromeda, and MaxLFQ papers:

1. **MaxQuant:** Cox, J. & Mann, M. MaxQuant enables high peptide identification rates, individualized p.p.b.-range mass accuracies and proteome-wide protein quantification. *Nature Biotechnology* **26**, 1367–1372 (2008). https://doi.org/10.1038/nbt.1511
2. **Andromeda & PTM Localization:** Cox, J. *et al.* Andromeda: A peptide search engine integrated into the MaxQuant environment. *Journal of Proteome Research* **10**(4), 1794–1805 (2011). https://doi.org/10.1021/pr101065j
3. **MaxLFQ:** Cox, J. *et al.* Accurate proteome-wide label-free quantification by delayed normalization and maximal peptide ratio extraction, termed MaxLFQ. *Molecular & Cellular Proteomics* **13**(9), 2513–2526 (2014). https://doi.org/10.1074/mcp.M113.031591

---

## Why MaxQuant-RS? / 核心特性与提速原理

Official `.NET` MaxQuant serializes several stages on single-RAW-file runs, materializes large intermediate peaklist/index structures on disk across many process barriers, and scans candidate peptides sequentially within narrow precursor windows. `MaxQuant-RS` preserves the full chemistry, 3D MS1 feature extraction, 2D nonlinear recalibration, Andromeda binomial scoring, PTM localization, and target-decoy FDR mathematics while redesigning the execution engine in idiomatic Rust:

- **`7.45×–26.53×` End-to-End Speedup Across Real Orbitrap `.raw` Datasets (Locked Full-LTO Binary `v50`):** Full intra-file `rayon` work-stealing parallelism across MS1 3D hill-first feature detection, nonlinear Levenberg-Marquardt autocorrelation mass-precision calibration, MS2 deisotoping, First Search, 2D `(m/z, RT)` mass recalibration, Main + Second-Peptide search, and combinatorial PTM site localization—with **zero intermediate `.apl` disk landing**.
- **98.21% Pooled Scan-Level Parity & 97.21% Strictly Untouched Blind-Holdout Parity (`v50`):**
  - **Strictly Untouched Blind Holdout (`PXD045413`, Human `Succinyl (K)`):** Single-shot run with the locked `v50` binary and zero pre-inspection or post-tuning achieved **`97.21%`** primary-scan exact-sequence & exact-modification recall (`2,228 / 2,292`), **`97.92%`** unique target peptide recall (`1,504 / 1,536`), and **`96.53%`** `Succinyl (K)` 15-mer site recall (**`99.22%`** precision, **`97.86%`** F1, **`95.80%`** Jaccard, Andromeda score **`r = 0.9960`**) in **`4.22 min`** vs. Stock **`31.42 min`** (**`7.45×` faster**).
  - **All 9 Datasets Pooled (`30,776` Stock scans, `21,487` unique peptides, 8 distinct PTMs across HCD-FTMS Label-Free, TMT6plex MS2, and LTQ-Orbitrap CID-ITMS):** **`98.21%`** primary-scan exact-sequence recall (`30,226 / 30,776`), **`98.11%`** exact-modification recall (`30,194 / 30,776`), **`98.66%`** unique target peptide recall (`21,199 / 21,487`), and **`97.00%`** lead protein-group recall (`6,619 / 6,824`).
- **Mathematically Lossless Precursor-Slabbed CSR Fragment Index (`0 ULP` Exact):** Groups MS2 spectra into `250 Da` precursor slabs and builds tight L2-cache-resident Compressed Sparse Row (CSR) fragment posting lists (`0.02 Da` bins), verified bit-for-bit (`0 ULP` in IEEE-754 `f64`) identical to brute-force candidate scoring across 200 randomized HCD/ETD, Da/ppm, and multi-charge spectra.
- **Exact Chemical, MS1 3D, Recalibration & Statistical Parity (`PARITY-CONTRACT.md`):**
  - Exact IEEE-754 64-bit atomic, ion-offset, and 22 amino-acid monoisotopic masses (`0 ULP`), `DecoyStrategyRevert("KR")` reversal, and `CON__` contaminant propagation.
  - Hill-first 3D MS1 chromatographic elution detection, bootstrap mass-precision error estimation, exact Levenberg-Marquardt nonlinear autocorrelation scale calibration (`Gauss-Jordan` full-pivoting solver + boundary-zero polish), C13 isotope-cluster deconvolution, and 2D `(m/z, RT)` piecewise-linear recalibration.
  - Exact Lanczos `gammln`, banker's rounding (`f64::round_ties_even()` at `1200.0 Da`), `a_2 + b_2..b_{L-1} + y_1..y_{L-1}` backbone series, deduplicated dependent neutral losses, protonated PTM diagnostic ions (`acK*`, `acK`), `max(Score_1+, Score_1+/2+)` higher-charge fragment scoring, and `10^(Score / 10)` positional isomer PTM localization probabilities (exact combinatorial enumeration up to `4,096` states + unbiased complement accounting + joint multi-PTM positional swapping).
  - Conservative decoy-first tie-block accounting across joint `(is_modified × peptide_length)` stratified PAVA isotonic Posterior Error Probability (`PEP`), strict `D / T` 1% target-decoy FDR (separate modified-peptide 1% FDR, zero small-sample decoy exemptions), Razor `ProteinGroup` parsimony, 3D MS1 chromatographic feature deduplication, and `<Modification>Sites.txt` Class I (`Localization prob >= 0.75`) site clustering with verified foreign-key referential integrity across `peptides.txt` and `modificationSpecificPeptides.txt`.
- **Comprehensive PTM & Quantification Support:**
  - **Built-in K-PTM & PTM Repertoire:** `Acetyl (K)`, `Lactyl (K)`, `2-OHib (K)`, `Kbhb (K)`, `Crotonyl (K)`, `Succinyl (K)`, `Malonyl (K)`, `Glutaryl (K)`, `Propionyl (K)`, `Butyryl (K)`, `Formyl (K)`, `Benzoyl (K)`, `GlyGly (K)`, `Methyl/Dimethyl/Trimethyl (KR)`, `Phospho (STY)`, `Oxidation (M)`, `Deamidation (NQ)`, `Carbamidomethyl (C)`, plus atomic official `modifications.xml` override/merge support.
  - **CLI Pipeline & Library Quantification Modes:** End-to-end `maxquant-rs run` supports single-parameter-group DDA Label-Free 3D MS1 + calibrated Match-Between-Runs (MBR) + delayed-normalized Laplacian `MaxLFQ` (`min_ratio_count` enforced), and Isobaric Reporter-Ion MS2 & MS3->MS2 parent-linked (`TMT6plex`, `TMT10plex`, `TMT11plex`, `TMTpro` 16/18plex, `iTRAQ4plex`, `iTRAQ8plex`) workflows with Gaussian-elimination isotopic impurity correction and lysine tag-vs-PTM displacement localization. Multi-`parameterGroup` and SILAC `multiplicity > 1` `mqpar.xml` configs fail fast with explicit diagnostics rather than silently downgrading; `mq-pasef-dia` additionally provides library crates for `SILAC` (`Arg6/10`, `Lys4/6/8`), `4D-PASEF` (`1/K0`), and library-based `MaxDIA` XIC scoring.

---

## Real-Dataset Differential Benchmarks vs. Official Stock MaxQuant v2.7.5.0 / 实测数据集对标结果

All 9 datasets below were evaluated with **one single locked full-LTO `v50` binary** (`CARGO_PROFILE_RELEASE_LTO=fat CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1`) against **100% unmodified Official Stock MaxQuant v2.7.5.0** using identical `mqpar.xml`, `modifications.xml`, and UniProt Human `9606.fasta` (`+ 246 CON__` contaminants + `REV__` decoys). See [`docs/DIFFERENTIAL_BENCHMARK.md`](docs/DIFFERENTIAL_BENCHMARK.md) for full stage-by-stage timings, post-mortem forensics, and calibration history.

### 1. Strictly Untouched Blind Holdout (Zero Pre-Inspection, Zero Post-Tuning)

| Dataset | Raw File & Mode | Target PTM | Stock v2.7.5.0 Wall | MaxQuant-RS `v50` Wall | Speedup | Primary Scan ExSeq / ExMod Recall | Unique Peptide Recall | Primary PTM Site Parity (`compare-sites` RS vs. Stock) |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **`PXD045413`** | `N4-Succinylation.raw` (`349.4 MiB`, HCD-FTMS, Label-Free, 16T) | **`Succinyl (K)`** | `1,885.00 s` (`31.42 min`) | **`253.09 s`** (`4.22 min`) | **`7.45×`** | **`97.21%`** (`2,228 / 2,292`) | **`97.92%`** (`1,504 / 1,536`) | **`96.53%` R / `99.22%` P / `97.86%` F1** (`639/662`, Jaccard `95.80%`, Class I R `96.48%`, Score **`r = 0.9960`**); `Ox(M)` **`100.00%` R** (`92/92`) |

### 2. Core Calibration Suite (7 Datasets) + Post-Mortem Calibration (1 Dataset)

| Dataset & Split | Instrument, Quant & Target PTM | Stock v2.7.5.0 Wall | MaxQuant-RS `v50` Wall\* | Speedup | Primary Scan ExSeq Recall | Unique Peptide Recall | Primary PTM Site Parity (`compare-sites` RS vs. Stock) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **`PXD032154`** *(Calib)* | HCD-FTMS, **TMT6plex MS2**, **`Crotonyl (K)`** (`338.0 MiB`) | `5,436.63 s` | **`204.93 s`** | **`26.53×`** | **`99.57%`** (`6,471 / 6,499`) | **`99.71%`** (`4,077 / 4,089`) | **`99.67%` R / `97.54%` P / `98.60%` F1** (`3,334/3,345`, Class I R `99.67%`, **`r = 0.9938`**) |
| **`PXD088495`** *(Calib)* | HCD-FTMS, Label-Free, **`Phospho (STY)`** (`666.6 MiB`) | `6,887.33 s` | **`573.41 s`** | **`12.01×`** | **`99.12%`** (`5,282 / 5,329`) | **`99.18%`** (`3,375 / 3,403`) | **`98.37%` R / `98.53%` P / `98.45%` F1** (`3,692/3,753`, Class I R **`99.41%`**, **`r = 0.9956`**) |
| **`PXD040466`** *(Calib)* | HCD-FTMS, Label-Free, **`GlyGly (K)`** (`168.1 MiB`) | `2,960.83 s` | **`128.77 s`** | **`22.99×`** | **`98.54%`** (`9,657 / 9,800`) | **`99.01%`** (`7,931 / 8,010`) | **`99.64%` R / `99.03%` P / `99.34%` F1** (`1,122/1,126`, Jaccard `98.68%`, **`r = 0.9942`**) |
| **`PXD036307`** *(Calib)* | HCD-FTMS, Label-Free, **`Lactyl (K)`** (`122.5 MiB`) | `1,485.30 s` | **`94.72 s`** | **`15.68×`** | **`97.88%`** (`1,663 / 1,699`) | **`98.31%`** (`1,517 / 1,543`) | **`99.43%` R / `94.54%` P / `96.92%` F1** (`173/174`, Class I R `99.39%`, `r = 0.9174`) |
| **`PXD029508`** *(Calib)* | HCD-FTMS, Label-Free, **`Acetyl (K)`** (`571.2 MiB`) | `1,321.77 s` | **`345.41 s`** | **`3.83×`**\* | **`95.92%`** (`1,858 / 1,937`) | **`96.81%`** (`788 / 814`) | **`94.23%` R / `92.45%` P / `93.33%` F1** (`49/52`, **`r = 0.9992`**, `loc_r = 1.0000`) |
| **`PXD051809`** *(Calib)* | HCD-FTMS, **TMT6plex MS2**, **`Acetyl (K)`** (`290.6 MiB`) | `2,419.84 s` | **`171.69 s`** | **`14.09×`** | **`94.48%`** (`821 / 869`) | **`94.45%`** (`681 / 721`) | **`93.51%` R / `87.80%` P / `90.57%` F1** (`72/77`, **`r = 0.9996`**, `loc_r = 1.0000`) |
| **`PXD008320`** *(Calib)* | **LTQ-Orbitrap CID-ITMS** (2 files), **`Methyl/Dimethyl (KR)`** | `3,212.81 s` | **`127.97 s`** | **`25.11×`** | **`94.41%`** (`1,182 / 1,252`) | **`96.35%`** (`792 / 822`) | **`Dimethyl (K)`: `92.31%` R (`r = 1.0000`)**; `Methyl (KR)`: `84.09%` R (`r = 0.9997`); `Ox(M)`: **`98.21%` R** *(RS recovers `z >= 3` peptides dropped by Stock's CID `charge=0` bug)* |
| **`PXD053886`** *(Post-mortem vs. live Stock)* | HCD-FTMS, Label-Free, **`Lactyl (K)`** (`938.5 MiB`, 16T) | `2,521.00 s` | **`556.25 s`** | **`4.53×`**\* | **`96.82%`** (`1,064 / 1,099`) | **`97.27%`** (`534 / 549`) | `Ox(M)`: **`96.55%` R** (`28/29`, `r = 0.9890`); `Lactyl (K)`: `76.47%` R / `86.67%` Class I R (`13/15`, **`r = 1.0000`**) |
| **All 9 Pooled** | **8 PTMs, HCD-FTMS + TMT6plex + CID-ITMS** | — | — | **`7.45×–26.53×`** | **`98.21%`** (`30,226 / 30,776`) | **`98.66%`** (`21,199 / 21,487`) | Lead ProteinGroups pooled recall: **`97.00%`** (`6,619 / 6,824`); Exact-Mod scan recall: **`98.11%`** (`30,194 / 30,776`) |

> \*Note: The locked `v50` full-LTO suite ran sequentially on a busy shared server alongside 7 concurrent proteomics search workers (`nice -n 10`), so large-file `ThermoRawFileParser` I/O (`PXD029508`, `PXD053886`) reflects shared-disk contention; pure Rust search/recalibration/FDR stages took **`36.89 s`** on `PXD045413`, **`52.04 s`** on `PXD029508`, and **`55.33 s`** on `PXD053886`.

---

## Workspace Architecture / 8-Crate 模块架构

```text
MaxQuant-RS/
├── crates/
│   ├── mq-core/       # 0-ULP constants, modifications.xml & mqpar.xml parsers, ProteinArena, multi-enzyme digest, DatabaseIndex
│   ├── mq-io/         # Streaming mzML/mzML.gz, MaxQuant .apl, Bruker timsTOF .d (SQLite+zstd), ThermoRawFileParser bridge
│   ├── mq-ms1/        # Hill-first 3D MS1 feature detection, LM nonlinear autocorrelation calibration, C13 refinement, Second-Peptide, 2D recal, MS2 deisotoping
│   ├── mq-andromeda/  # Lanczos binomial scorer, a2/b/y/c/z* + diagnostic ions, 0-ULP CSR fragment index, PTM site localization
│   ├── mq-fdr/        # Joint (mod × length) PAVA isotonic PEP, 1% target-decoy FDR, Razor ProteinGroups, <Mod>Sites.txt builder
│   ├── mq-quant/      # TMT/iTRAQ reporter extraction & isotopic impurity matrix solver, 3D MS1 + MBR + MaxLFQ solver
│   ├── mq-pasef-dia/  # 4D-PASEF 1/K0 ion-mobility matching, SILAC heavy/light pair ratios, library-based MaxDIA XIC scorer
│   └── mq-cli/        # `maxquant-rs` CLI binary (`run`, `dryrun`, `inspect-db`, `compare-sites`) & buffered TSV table writers
├── docs/
│   └── DIFFERENTIAL_BENCHMARK.md
├── harness/           # 24-feature quality gate (`verify_gate.sh`: fmt, clippy -D warnings, 278 tests, 0 unsafe, 0 library unwrap)
├── PARITY-CONTRACT.md
├── NOTICE.md
└── LICENSE            # MIT License
```

---

## Installation & Quick Start / 编译与使用指南

### Build from Source / 源码编译

Requires Rust `1.80+` (`cargo`):

```bash
git clone https://github.com/HikaruUtadaAlian/MaxQuant-RS.git
cd MaxQuant-RS
# Standard release build
cargo build --release
# Recommended production full-LTO build (used in v50 benchmarks)
CARGO_PROFILE_RELEASE_LTO=fat CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1 cargo build --release
# Binary is produced at ./target/release/maxquant-rs
```

### Command-Line Usage / 命令行用法

1. **Drop-in `mqpar.xml` Execution (兼容原版 `mqpar.xml` 一键运行):**

```bash
# Direct shorthand (compatible with `MaxQuantCmd.exe mqpar.xml`)
maxquant-rs path/to/mqpar.xml

# Full options with thread override, official modifications.xml, and Thermo .raw parser
maxquant-rs run path/to/mqpar.xml \
  --threads 16 \
  --modifications-xml /path/to/conf/modifications.xml \
  --thermo-parser /path/to/ThermoRawFileParser \
  --output-dir /path/to/output
```

> **Note on Thermo `.raw` files:** `MaxQuant-RS` natively reads `.mzML`, `.mzML.gz`, Bruker `.d`, and `.apl` with zero external tools. To read proprietary Thermo `.raw` files directly without manual conversion, install open-source [ThermoRawFileParser](https://github.com/compomics/ThermoRawFileParser) on `PATH` or pass `--thermo-parser`.

2. **Inspect Theoretical Digest & PTM Search Space (`inspect-db`):**

```bash
maxquant-rs inspect-db path/to/mqpar.xml --modifications-xml /path/to/modifications.xml
```

3. **Dry-Run Configuration Validation (`dryrun`):**

```bash
maxquant-rs dryrun path/to/mqpar.xml
```

4. **Differential PTM Site Table Verification (`compare-sites`):**

```bash
# Positional order: compare-sites <OUR_SITES> <REF_SITES>
maxquant-rs compare-sites \
  /path/to/maxquant_rs/combined/txt/"Succinyl (K)Sites.txt" \
  /path/to/stock_maxquant/combined/txt/"Succinyl (K)Sites.txt"
```

### Output Directory Layout / 输出表结构

`maxquant-rs` writes official MaxQuant-compatible tab-separated tables under `combined/`:

- `combined/txt/<Modification>Sites.txt` (e.g., `Succinyl (K)Sites.txt`, `Crotonyl (K)Sites.txt`, `Lactyl (K)Sites.txt`, `GlyGly (K)Sites.txt`, `Phospho (STY)Sites.txt`, `Acetyl (K)Sites.txt`, `Oxidation (M)Sites.txt`) — including `Proteins`, `Positions within proteins`, `Leading proteins`, `Protein`, `Position`, `Amino acid`, `Sequence window` (31-mer), `Localization prob`, `Score diff`, `PEP`, `Score`, `Delta score`, `<Mod> Probabilities`, `Intensity` / `Reporter intensity corrected 1..N`, `Reverse`, `Potential contaminant`, `id`, `MS/MS IDs`.
- `combined/txt/msms.txt`
- `combined/txt/peptides.txt`
- `combined/txt/modificationSpecificPeptides.txt`
- `combined/txt/proteinGroups.txt`
- `combined/txt/evidence.txt`
- `combined/txt/summary.txt` & `parameters.txt`
- `combined/proc/#runningTimes.txt`

---

## Quality & Verification Gate / 软件工程质量门禁

Run the full 4-stage verification harness locally:

```bash
./harness/verify_gate.sh
```

Enforces:
1. `cargo fmt --all -- --check`
2. `cargo clippy --workspace --all-targets -- -D warnings` (`0` warnings)
3. `cargo test --workspace` (`278` unit & end-to-end integration tests, including 200-spectrum `0 ULP` CSR-vs-brute-force differential verification, Levenberg-Marquardt `AutocorrFitfuncPpm` analytical optimality tests, hill-first 3D MS1 & 2D recalibration suites, and full statistical/combinatorial regression tests)
4. Zero `unsafe` blocks (`#![forbid(unsafe_code)]`) and zero bare `.unwrap()` calls in library crates.

---

## License / 开源协议

Released under the [MIT License](LICENSE). See [NOTICE.md](NOTICE.md) for non-affiliation details and academic citation requirements.
