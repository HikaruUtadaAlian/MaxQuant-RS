# MaxQuant-RS (`maxquant-rs`)

**Pure-Rust, Multi-Core Quantitative Shotgun Proteomics & PTM Site Discovery Engine**  
**纯安全 Rust 编写的高并发定量蛋白质组学与翻译后修饰（PTM）位点检索引擎（兼容单参数组 DDA `mqpar.xml` 与 `*Sites.txt`）**

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Rust: Safe Only](https://img.shields.io/badge/unsafe__code-deny-brightgreen.svg)](Cargo.toml)

---

## Important Attribution & Non-Affiliation Notice / 重要声明与学术引用说明

> **English:**  
> **MaxQuant-RS (`maxquant-rs`)** is an **independent, clean-room, 100% pure-Rust open-source implementation** of the quantitative shotgun proteomics, Andromeda binomial peptide-spectrum scoring, PTM site localization, target-decoy FDR, and MaxLFQ / isobaric reporter-ion quantification algorithms described in the published MaxQuant scientific literature.  
> - **Non-Affiliation:** This project is **not** affiliated with, endorsed by, or an official product of the Max Planck Institute of Biochemistry or Prof. Jürgen Cox's laboratory. The name "MaxQuant" is referenced strictly to indicate drop-in configuration/output format compatibility (`mqpar.xml`, `modifications.xml`, `combined/txt/<Modification>Sites.txt`) and differential algorithmic calibration against Stock MaxQuant v2.7.5.0.  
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

Official `.NET` MaxQuant serializes several stages on single-RAW-file runs, materializes large intermediate peaklist/index structures on disk across puluhan process barriers, and scans candidate peptides sequentially within narrow precursor windows. `MaxQuant-RS` preserves the core chemistry, binomial scoring, PTM localization, and target-decoy FDR mathematics while redesigning the execution engine in idiomatic Rust:

- **`11.4×–28.1×` End-to-End Speedup on Real Orbitrap `.raw` Datasets:** Full intra-file `rayon` work-stealing parallelism across MS1 3D feature detection, MS2 deisotoping, First Search, 2D `(m/z, RT)` mass recalibration, Main + Second-Peptide search, and combinatorial PTM site localization—with **zero intermediate `.apl` disk landing**.
- **Mathematically Lossless Precursor-Slabbed CSR Fragment Index (`0 ULP` Exact):** Groups MS2 spectra into `250 Da` precursor slabs and builds tight L2-cache-resident Compressed Sparse Row (CSR) fragment posting lists (`0.02 Da` bins), verified bit-for-bit (`0 ULP` in IEEE-754 `f64`) identical to brute-force candidate scoring across 200 randomized HCD/ETD, Da/ppm, and multi-charge spectra.
- **Exact Chemical & Numerical Parity (`PARITY-CONTRACT.md`):**
  - Exact IEEE-754 64-bit atomic, ion-offset, and 22 amino-acid monoisotopic masses (`0 ULP`).
  - Exact `DecoyStrategyRevert("KR")` target-decoy reversal and `CON__` contaminant propagation.
  - Exact `float32`-truncated sulfur-shift MS2 isotope clustering (`(double)(float)(SULPHUR_SHIFT / charge)`), C13 `M+0..M+3` precursor back-stepping, and `TopX / 100 Da` local intensity ranking.
  - Exact Lanczos `gammln`, banker's rounding (`f64::round_ties_even()` at `1200.0 Da`), `a_2 + b_2..b_{L-1} + y_1..y_{L-1}` backbone series, deduplicated dependent neutral losses, protonated PTM diagnostic ions (`acK*`, `acK`), and `10^(Score / 10)` positional isomer PTM localization probabilities (exact combinatorial enumeration up to `4,096` states + unbiased complement accounting + joint multi-PTM positional swapping).
  - Conservative decoy-first tie-block accounting across joint `(is_modified × peptide_length)` stratified PAVA isotonic Posterior Error Probability (`PEP`), strict `D / T` 1% target-decoy FDR (with separate modified-peptide 1% FDR and zero small-sample decoy exemptions), Razor `ProteinGroup` parsimony, 3D MS1 chromatographic feature deduplication, and `<Modification>Sites.txt` Class I (`Localization prob >= 0.75`) site clustering with verified foreign-key referential integrity across `peptides.txt` and `modificationSpecificPeptides.txt`.
- **Comprehensive PTM & Quantification Support:**
  - **Built-in K-PTM & PTM Repertoire:** `Acetyl (K)`, `Lactyl (K)`, `2-OHib (K)`, `Kbhb (K)`, `Crotonyl (K)`, `Succinyl (K)`, `Malonyl (K)`, `Glutaryl (K)`, `Propionyl (K)`, `Butyryl (K)`, `Formyl (K)`, `Benzoyl (K)`, `GlyGly (K)`, `Methyl/Dimethyl/Trimethyl (KR)`, `Phospho (STY)`, `Oxidation (M)`, `Deamidation (NQ)`, `Carbamidomethyl (C)`, plus atomic official `modifications.xml` override/merge support.
  - **CLI Pipeline & Library Quantification Modes:** End-to-end `maxquant-rs run` supports single-parameter-group DDA Label-Free 3D MS1 + calibrated Match-Between-Runs (MBR) + delayed-normalized Laplacian `MaxLFQ` (`min_ratio_count` enforced), and Isobaric Reporter-Ion MS2 & MS3->MS2 parent-linked (`TMT6plex`, `TMT10plex`, `TMT11plex`, `TMTpro` 16/18plex, `iTRAQ4plex`, `iTRAQ8plex`) workflows with Gaussian-elimination isotopic impurity correction and lysine tag-vs-PTM displacement localization. Multi-`parameterGroup` and SILAC `multiplicity > 1` `mqpar.xml` configs fail fast with explicit diagnostics rather than silently downgrading; `mq-pasef-dia` additionally provides library crates for `SILAC` (`Arg6/10`, `Lys4/6/8`), `4D-PASEF` (`1/K0`), and library-based `MaxDIA` XIC scoring.

---

## Real-Dataset Differential Benchmarks vs. Official Stock MaxQuant v2.7.5.0 / 实测数据集对标结果

All benchmarks were executed side-by-side on the same Linux `x86_64` server using identical `12`-thread budgets, identical `mqpar.xml` & `modifications.xml` configurations, identical UniProt human `9606.fasta` (`20,414` target + `246` `CON__` contaminant proteins + `REV__` decoys), and **100% unmodified Official Stock MaxQuant v2.7.5.0** as reference oracle. See [`docs/DIFFERENTIAL_BENCHMARK.md`](docs/DIFFERENTIAL_BENCHMARK.md) for full stage-by-stage timings and methodology.

| Dataset | Instrument & Mode | Target PTMs | Stock MaxQuant v2.7.5.0 (12T) | MaxQuant-RS (12T) | End-to-End Speedup | Site Overlap, Recall vs. Stock, Jaccard & Correlation (`compare-sites`) |
| :--- | :--- | :--- | ---: | ---: | ---: | :--- |
| **PXD029508** (`572 MB` `.raw`, `33,669` MS2) | Q Exactive Plus, Label-Free | `Acetyl (K)`, `Oxidation (M)` | `1,321.77 s` (`22.03 min`) | **`115.58 s`** (`1.93 min`; `101.04 s` peak) | **`11.44×–13.08×`** (`26.0×` pure search) | Target PSM volume `1,944 vs 1,946`; `Acetyl (K)` (`37 vs 52`, `30` shared): **81.1%** overlap/precision, **57.7%** recall vs. Stock, **50.8%** Jaccard (`score r = 0.809`, `loc_prob r = 1.000`); `Oxidation (M)`: **84.8%** overlap, **48.3%** recall (`score r = 0.968`) |
| **PXD036307** (`123 MiB` `.raw`, `14,224` MS2) | Orbitrap Exploris, Label-Free IP | `Lactyl (K)`, `Oxidation (M)` | `1,485.30 s` (`24.76 min`) | **`67.29 s`** (`1.12 min`) | **`22.07×`** | `Lactyl (K)` (`211 vs 174`, `135` shared): **77.6%** recall vs. Stock & **77.6%** overlap, **54.0%** Jaccard (`192 vs 164` Class I, `76.8%` Class I recall/overlap); `Oxidation (M)`: **91.8%** overlap, **71.4%** recall (`loc_prob r = 1.000`) |
| **PXD051809** (`291 MiB` `.raw`, `20,381` MS2) | Orbitrap, **TMT6plex MS2 (`R2`)** | `Acetyl (K)`, `Oxidation (M)` (+ native `Crotonyl (K)`) | `2,419.84 s` (`40.33 min`) | **`86.26 s`** (`1.44 min`) | **`28.05×`** (`77.8×` DB/TMT index) | `Acetyl (K)` (`25 vs 77` background without `Crotonyl (K)`, `25` shared): **100.0%** precision/overlap, **32.5%** recall vs. Stock (`score r = 0.887`, `loc_prob r = 1.000`); built-in `Crotonyl (K)` + TMT6plex finds **4,196** sites (**4,052** Class I, 100% 6-ch quantified) in **`103.95 s`** |

---

## Workspace Architecture / 8-Crate 模块架构

```text
MaxQuant-RS/
├── crates/
│   ├── mq-core/       # 0-ULP constants, modifications.xml & mqpar.xml parsers, ProteinArena, multi-enzyme digest, DatabaseIndex
│   ├── mq-io/         # Streaming mzML/mzML.gz, MaxQuant .apl, Bruker timsTOF .d (SQLite+zstd), ThermoRawFileParser bridge
│   ├── mq-ms1/        # 3D MS1 feature detection, C13 precursor refinement, Second-Peptide discovery, 2D recalibration, MS2 deisotoping
│   ├── mq-andromeda/  # Lanczos binomial scorer, a2/b/y/c/z* + diagnostic ions, 0-ULP CSR fragment index, PTM site localization
│   ├── mq-fdr/        # Joint (mod × length) PAVA isotonic PEP, 1% target-decoy FDR, Razor ProteinGroups, <Mod>Sites.txt builder
│   ├── mq-quant/      # TMT/iTRAQ reporter extraction & isotopic impurity matrix solver, 3D MS1 + MBR + MaxLFQ solver
│   ├── mq-pasef-dia/  # 4D-PASEF 1/K0 ion-mobility matching, SILAC heavy/light pair ratios, library-based MaxDIA XIC scorer
│   └── mq-cli/        # `maxquant-rs` CLI binary (`run`, `dryrun`, `inspect-db`, `compare-sites`) & buffered TSV table writers
├── docs/
│   └── DIFFERENTIAL_BENCHMARK.md
├── harness/           # 24-feature quality gate (`verify_gate.sh`: fmt, clippy -D warnings, tests, 0 unsafe, 0 library unwrap)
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
cargo build --release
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
maxquant-rs compare-sites \
  /path/to/maxquant_rs/combined/txt/"Lactyl (K)Sites.txt" \
  /path/to/stock_maxquant/combined/txt/"Lactyl (K)Sites.txt"
```

### Output Directory Layout / 输出表结构

`maxquant-rs` writes official MaxQuant-compatible tab-separated tables under `combined/`:

- `combined/txt/<Modification>Sites.txt` (e.g., `Acetyl (K)Sites.txt`, `Lactyl (K)Sites.txt`, `Oxidation (M)Sites.txt`) — including `Proteins`, `Positions within proteins`, `Leading proteins`, `Protein`, `Position`, `Amino acid`, `Sequence window` (31-mer), `Localization prob`, `Score diff`, `PEP`, `Score`, `Delta score`, `<Mod> Probabilities`, `Intensity` / `Reporter intensity corrected 1..N`, `Reverse`, `Potential contaminant`, `id`, `MS/MS IDs`.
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
3. `cargo test --workspace` (`90` unit & end-to-end integration tests, including 200-spectrum `0 ULP` CSR-vs-brute-force differential verification and full post-audit statistical/combinatorial regression tests)
4. Zero `unsafe` blocks (`#![forbid(unsafe_code)]`) and zero bare `.unwrap()` calls in library crates.

---

## License / 开源协议

Released under the [MIT License](LICENSE). See [NOTICE.md](NOTICE.md) for non-affiliation details and academic citation requirements.
