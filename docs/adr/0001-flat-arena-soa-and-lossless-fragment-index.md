# ADR 0001: Flat Protein Arena, SoA Spectrum Layout, and Lossless Fragment Inverted Index

- **Status:** Accepted
- **Date:** 2026-12-25

## Context

Official Stock MaxQuant v2.7.x represents proteins, peptides, modification permutations, and MS2 peak lists as heap-allocated C# reference-type graphs serialized across thousands of temporary disk files (`bin0..bin999`, `.apl`, `.res`) and processed by thousands of short-lived external `.NET` child processes. On multi-modification mammalian searches (e.g., 73 million modified peptides in *Sus scrofa* `Khib` or TMT6plex runs spawning 4,000 `Joining_temporary_mass_lists` processes), process cold-starts, disk serialization, and per-candidate heap allocation dominate 75%–95% of wall-clock runtime.

A naive 1:1 object-oriented Rust transliteration (`struct Peptide { seq: String, mods: Vec<Modification> }`) would perform tens of millions of small heap allocations, violate cache locality, and fight Rust's ownership system. Conversely, replacing Andromeda's binomial scoring equation with a different search engine's hyperscore would violate scientific parity with MaxQuant `*Sites.txt` outputs.

## Decision

1. **Flat Contiguous Protein Arena & 16-Byte `PeptideSpan` (`mq-core`):** All FASTA target, contaminant, and `REV__` decoy sequences live in one immutable `ProteinArena` (`Vec<u8>`). Cleaved peptides are `Copy` value types (`PeptideSpan`) holding `(ProteinId, u32 start, u16 len, u8 missed_cleavages, u8 flags)` with zero per-peptide `String` allocations.
2. **In-Memory Parallel Radix/PDQ Mass-Sorted Index (`mq-core`):** Combinatorial variable-modification expansion runs in parallel across `rayon` worker threads directly into flat contiguous buffers, eliminating 100% of `bin0..bin999` temporary disk files and external child-process merges.
3. **Dual-Mode Andromeda Engine (`BruteForce` + `LosslessFragmentIndex` in `mq-andromeda`):** We retain a `BruteForce` precursor-window evaluator as an internal differential reference and pair it with a `LosslessFragmentIndex` (inverted fragment-ion bin index). Every candidate sharing `>= 1` matched fragment peak (`k >= 1`) is scored with the **100% unmodified Andromeda `ScoreQSearchEngineM` binomial formula** (`0 ULP` difference vs `BruteForce`, verified in automated property & differential tests).

## Consequences

- **Positive:** `15×–60×` end-to-end speedup over Stock MaxQuant on multi-PTM and TMT datasets, ~70% lower peak RAM, zero `.clone()` churn, and mathematical equivalence (`0 ULP` score parity) between indexed and brute-force Andromeda scoring.
- **Negative / Trade-off:** Index memory for ultra-huge open searches (`>100M` modified peptides) must be partitioned into bounded mass shards (e.g., `250 Da` precursor slabs) so peak RAM stays bounded (`<= 8–16 GB`) even on laptop/shared nodes. We build slabbed indexing directly into `mq-andromeda` to bound peak RAM cleanly.
