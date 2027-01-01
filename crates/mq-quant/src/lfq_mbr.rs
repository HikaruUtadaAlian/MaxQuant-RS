use mq_core::chem::neutral_mass_to_mz;
use mq_fdr::ValidatedPsm;
use mq_ms1::Ms1FeatureMap;
use rustc_hash::FxHashMap;

/// Maps each validated PSM to its matching 3D `Ms1Feature`, returning `(intensity, Option<(raw_file_idx, feature_id)>)`
/// so downstream peptide/site/protein aggregators deduplicate chromatographic features instead of
/// multiplying feature intensity across repeated MS2 triggers (C6).
pub fn assign_psm_ms1_features(
    psms: &[ValidatedPsm],
    feature_maps: &[Ms1FeatureMap],
    ppm_tol: f64,
    rt_pad_min: f64,
) -> Vec<(f64, Option<(usize, u32)>)> {
    psms.iter()
        .map(|v| {
            let c = &v.candidate;
            if let Some(fmap) = feature_maps.get(c.raw_file_idx) {
                if let Some(feat) = fmap.find_best_feature(
                    c.hit.obs_mz,
                    Some(c.hit.charge),
                    c.rt_min,
                    ppm_tol,
                    rt_pad_min,
                ) {
                    if feat.intensity_sum > 0.0 {
                        return (feat.intensity_sum, Some((c.raw_file_idx, feat.id)));
                    }
                }
            }
            (c.precursor_intensity.max(0.0), None)
        })
        .collect()
}

pub fn assign_psm_ms1_intensities(
    psms: &[ValidatedPsm],
    feature_maps: &[Ms1FeatureMap],
    ppm_tol: f64,
    rt_pad_min: f64,
) -> Vec<f64> {
    assign_psm_ms1_features(psms, feature_maps, ppm_tol, rt_pad_min)
        .into_iter()
        .map(|(v, _)| v)
        .collect()
}

fn median_f64(vals: &mut [f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    vals.sort_by(|a, b| a.total_cmp(b));
    let mid = vals.len() / 2;
    if vals.len() % 2 == 1 {
        vals[mid]
    } else {
        0.5 * (vals[mid - 1] + vals[mid])
    }
}

#[derive(Copy, Clone)]
struct RunLandmark {
    rt_min: f64,
    theo_mz: f64,
    score: f64,
}

pub fn match_between_runs_matrix(
    psms: &[ValidatedPsm],
    psm_intensities: &[f64],
    feature_maps: &[Ms1FeatureMap],
    n_runs: usize,
    enable_mbr: bool,
    match_ppm: f64,
    aligned_rt_tol_min: f64,
) -> FxHashMap<(u32, u8), Vec<f64>> {
    let mut matrix: FxHashMap<(u32, u8), Vec<f64>> = FxHashMap::default();
    if n_runs == 0 || psms.is_empty() {
        return matrix;
    }

    let mut rts_by_key_run: FxHashMap<(u32, u8), Vec<Option<RunLandmark>>> = FxHashMap::default();

    for (idx, v) in psms.iter().enumerate() {
        let c = &v.candidate;
        if c.raw_file_idx >= n_runs {
            continue;
        }
        let key = (c.hit.mod_peptide_idx, c.hit.charge);
        let intensity = psm_intensities
            .get(idx)
            .copied()
            .unwrap_or(c.precursor_intensity)
            .max(0.0);

        let row = matrix.entry(key).or_insert_with(|| vec![0.0; n_runs]);
        if intensity > row[c.raw_file_idx] {
            row[c.raw_file_idx] = intensity;
        }

        let theo_mz = neutral_mass_to_mz(c.hit.theo_neutral_mass, c.hit.charge.max(1));
        let rt_slots = rts_by_key_run
            .entry(key)
            .or_insert_with(|| vec![None; n_runs]);
        match rt_slots[c.raw_file_idx] {
            Some(lm) if lm.score >= c.hit.score => {}
            _ => {
                rt_slots[c.raw_file_idx] = Some(RunLandmark {
                    rt_min: c.rt_min,
                    theo_mz,
                    score: c.hit.score,
                });
            }
        }
    }

    if !enable_mbr || n_runs < 2 {
        return matrix;
    }

    // Fit pairwise RT shift `delta_rt[src][dst] = median(rt_dst - rt_src)` from shared precursors,
    // requiring at least 2 shared RT landmarks before permitting MBR transfer between `(src, dst)` (M2).
    let mut rt_shifts = vec![vec![0.0_f64; n_runs]; n_runs];
    let mut has_rt_alignment = vec![vec![false; n_runs]; n_runs];
    for src in 0..n_runs {
        for dst in 0..n_runs {
            if src == dst {
                continue;
            }
            let mut diffs = Vec::new();
            for slots in rts_by_key_run.values() {
                if let (Some(lm_s), Some(lm_d)) = (slots[src], slots[dst]) {
                    diffs.push(lm_d.rt_min - lm_s.rt_min);
                }
            }
            if diffs.len() >= 2 {
                rt_shifts[src][dst] = median_f64(&mut diffs);
                has_rt_alignment[src][dst] = true;
            }
        }
    }

    // Transfer unsequenced 3D MS1 features into missing cells
    for (key, row) in &mut matrix {
        let Some(slots) = rts_by_key_run.get(key) else {
            continue;
        };
        let charge = key.1;
        for dst in 0..n_runs {
            if row[dst] > 0.0 {
                continue;
            }
            let Some(fmap) = feature_maps.get(dst) else {
                continue;
            };
            if fmap.features.is_empty() {
                continue;
            }
            let mut projected_rts = Vec::new();
            let mut ref_mz = 0.0_f64;
            for (src, slot) in slots.iter().enumerate() {
                if !has_rt_alignment[src][dst] {
                    continue;
                }
                if let Some(lm_s) = *slot {
                    projected_rts.push(lm_s.rt_min + rt_shifts[src][dst]);
                    ref_mz = lm_s.theo_mz;
                }
            }
            if projected_rts.is_empty() || ref_mz <= 0.0 {
                continue;
            }
            let expected_rt = median_f64(&mut projected_rts);
            if let Some(feat) = fmap.find_best_feature(
                ref_mz,
                Some(charge),
                expected_rt,
                match_ppm,
                aligned_rt_tol_min,
            ) {
                if feat.intensity_sum > 0.0 {
                    row[dst] = feat.intensity_sum;
                }
            }
        }
    }

    matrix
}

fn solve_dense_symmetric(a: &mut [Vec<f64>], b: &mut [f64]) -> Option<Vec<f64>> {
    let n = b.len();
    if n == 0 {
        return Some(Vec::new());
    }
    for col in 0..n {
        let mut pivot = col;
        let mut max_v = a[col][col].abs();
        for (r, row) in a.iter().enumerate().skip(col + 1) {
            if row[col].abs() > max_v {
                max_v = row[col].abs();
                pivot = r;
            }
        }
        if max_v < 1e-12 {
            return None;
        }
        if pivot != col {
            a.swap(col, pivot);
            b.swap(col, pivot);
        }
        let diag = a[col][col];
        let (top_rows, bottom_rows) = a.split_at_mut(col + 1);
        let pivot_slice = &top_rows[col][(col + 1)..n];
        for (offset, row) in bottom_rows.iter_mut().enumerate() {
            let r = col + 1 + offset;
            let f = row[col] / diag;
            row[col] = 0.0;
            for (dst, &piv) in row[(col + 1)..n].iter_mut().zip(pivot_slice.iter()) {
                *dst -= f * piv;
            }
            b[r] -= f * b[col];
        }
    }
    let mut x = vec![0.0_f64; n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for j in (i + 1)..n {
            s -= a[i][j] * x[j];
        }
        x[i] = s / a[i][i];
    }
    Some(x)
}

/// Applies Cox et al. 2014 delayed cross-run normalization to `matrix` so systematic
/// sample-loading offsets across runs are removed prior to per-protein `MaxLFQ` solving (C5).
/// Returns the multiplicative run scale factors `N_0 .. N_{n_runs - 1}` applied (`I_norm = I_raw / N_r`).
pub fn delayed_normalize_mbr_matrix(
    matrix: &mut FxHashMap<(u32, u8), Vec<f64>>,
    n_runs: usize,
) -> Vec<f64> {
    if n_runs <= 1 || matrix.is_empty() {
        return vec![1.0; n_runs];
    }

    // Build global pairwise median log-ratios `r_{i,j} = median_p(ln(I_{p,i} / I_{p,j}))` across all shared peptide ions
    let mut edges: Vec<(usize, usize, f64, f64)> = Vec::new();
    let mut buf = Vec::new();
    for i in 0..n_runs {
        for j in (i + 1)..n_runs {
            buf.clear();
            for row in matrix.values() {
                let vi = row.get(i).copied().unwrap_or(0.0);
                let vj = row.get(j).copied().unwrap_or(0.0);
                if vi > 0.0 && vj > 0.0 && vi.is_finite() && vj.is_finite() {
                    buf.push((vi / vj).ln());
                }
            }
            if !buf.is_empty() {
                let w = buf.len() as f64;
                edges.push((i, j, median_f64(&mut buf), w));
            }
        }
    }

    if edges.is_empty() {
        return vec![1.0; n_runs];
    }

    let mut visited = vec![false; n_runs];
    let mut log_scales = vec![0.0_f64; n_runs];
    for start in 0..n_runs {
        if visited[start] {
            continue;
        }
        let mut comp = vec![start];
        visited[start] = true;
        let mut q = 0_usize;
        while q < comp.len() {
            let u = comp[q];
            q += 1;
            for &(a, b, _, _) in &edges {
                if a == u && !visited[b] {
                    visited[b] = true;
                    comp.push(b);
                } else if b == u && !visited[a] {
                    visited[a] = true;
                    comp.push(a);
                }
            }
        }
        if comp.len() <= 1 {
            continue;
        }

        let m = comp.len();
        let mut local_of = vec![usize::MAX; n_runs];
        for (li, &g) in comp.iter().enumerate() {
            local_of[g] = li;
        }
        let dim = m - 1;
        let mut mat = vec![vec![0.0_f64; dim]; dim];
        let mut rhs = vec![0.0_f64; dim];
        for &(gi, gj, rij, w) in &edges {
            let li = local_of[gi];
            let lj = local_of[gj];
            if li == usize::MAX || lj == usize::MAX {
                continue;
            }
            if li > 0 {
                mat[li - 1][li - 1] += w;
                rhs[li - 1] += w * rij;
            }
            if lj > 0 {
                mat[lj - 1][lj - 1] += w;
                rhs[lj - 1] -= w * rij;
            }
            if li > 0 && lj > 0 {
                mat[li - 1][lj - 1] -= w;
                mat[lj - 1][li - 1] -= w;
            }
        }
        let mut comp_logs = vec![0.0_f64; m];
        if let Some(sol) = solve_dense_symmetric(&mut mat, &mut rhs) {
            for k in 0..dim {
                comp_logs[k + 1] = sol[k].clamp(-20.0, 20.0);
            }
        }
        let mean_log = comp_logs.iter().sum::<f64>() / (m as f64);
        for (li, &g) in comp.iter().enumerate() {
            log_scales[g] = comp_logs[li] - mean_log;
        }
    }

    let scales: Vec<f64> = log_scales.iter().map(|&ls| ls.exp()).collect();
    for row in matrix.values_mut() {
        for (r, slot) in row.iter_mut().take(n_runs).enumerate() {
            if *slot > 0.0 && scales[r] > 0.0 {
                *slot /= scales[r];
            }
        }
    }
    scales
}

pub fn solve_maxlfq_profile(
    peptide_intensities_by_run: &[Vec<f64>],
    min_ratio_count: usize,
) -> Vec<f64> {
    let n_runs = peptide_intensities_by_run.first().map_or(0, Vec::len);
    if n_runs == 0 {
        return Vec::new();
    }
    let min_req = min_ratio_count.max(1);

    let mut raw_run_sums = vec![0.0_f64; n_runs];
    for pep_row in peptide_intensities_by_run {
        for (r, &val) in pep_row.iter().take(n_runs).enumerate() {
            if val > 0.0 && val.is_finite() {
                raw_run_sums[r] += val;
            }
        }
    }

    if n_runs == 1 {
        return raw_run_sums;
    }

    // Compute pairwise median log-ratios `r_{i,j} = median_p(ln(I_{p,i} / I_{p,j}))` for `i < j`
    let mut edges: Vec<(usize, usize, f64)> = Vec::new();
    let mut buf = Vec::with_capacity(peptide_intensities_by_run.len());
    for i in 0..n_runs {
        for j in (i + 1)..n_runs {
            buf.clear();
            for pep_row in peptide_intensities_by_run {
                let vi = pep_row.get(i).copied().unwrap_or(0.0);
                let vj = pep_row.get(j).copied().unwrap_or(0.0);
                if vi > 0.0 && vj > 0.0 && vi.is_finite() && vj.is_finite() {
                    buf.push((vi / vj).ln());
                }
            }
            if buf.len() >= min_req {
                edges.push((i, j, median_f64(&mut buf)));
            }
        }
    }

    // Partition runs with non-zero intensity into connected components under `edges`
    let mut visited = vec![false; n_runs];
    let mut lfq = vec![0.0_f64; n_runs];

    for start in 0..n_runs {
        if visited[start] || raw_run_sums[start] <= 0.0 {
            visited[start] = true;
            continue;
        }
        let mut comp = vec![start];
        visited[start] = true;
        let mut q_idx = 0_usize;
        while q_idx < comp.len() {
            let u = comp[q_idx];
            q_idx += 1;
            for &(a, b, _) in &edges {
                if a == u && !visited[b] {
                    visited[b] = true;
                    comp.push(b);
                } else if b == u && !visited[a] {
                    visited[a] = true;
                    comp.push(a);
                }
            }
        }

        if comp.len() == 1 {
            // Cox et al. 2014 (MaxLFQ): in multi-run experiments (`n_runs > 1`), any run lacking
            // at least `min_ratio_count` shared peptide ratios to another run must receive 0 LFQ intensity (C5).
            lfq[comp[0]] = 0.0;
            continue;
        }

        // Solve least-squares Laplacian `min sum_{(i,j)} ((s_i - s_j) - r_{i,j})^2` with `s_{comp[0]} = 0`
        let m = comp.len();
        let mut local_of = vec![usize::MAX; n_runs];
        for (li, &g) in comp.iter().enumerate() {
            local_of[g] = li;
        }

        let dim = m - 1; // unknowns `s_1 .. s_{m-1}` (`s_0 = 0`)
        let mut mat = vec![vec![0.0_f64; dim]; dim];
        let mut rhs = vec![0.0_f64; dim];

        for &(gi, gj, rij) in &edges {
            let li = local_of[gi];
            let lj = local_of[gj];
            if li == usize::MAX || lj == usize::MAX {
                continue;
            }
            // Residual: `(s_li - s_lj) - rij`
            if li > 0 {
                mat[li - 1][li - 1] += 1.0;
                rhs[li - 1] += rij;
            }
            if lj > 0 {
                mat[lj - 1][lj - 1] += 1.0;
                rhs[lj - 1] -= rij;
            }
            if li > 0 && lj > 0 {
                mat[li - 1][lj - 1] -= 1.0;
                mat[lj - 1][li - 1] -= 1.0;
            }
        }

        let mut log_s = vec![0.0_f64; m];
        if let Some(sol) = solve_dense_symmetric(&mut mat, &mut rhs) {
            for k in 0..dim {
                log_s[k + 1] = sol[k].clamp(-50.0, 50.0);
            }
        }

        let rel: Vec<f64> = log_s.iter().map(|&s| s.exp()).collect();
        let rel_sum: f64 = rel.iter().sum();
        let comp_raw_total: f64 = comp.iter().map(|&g| raw_run_sums[g]).sum();
        let scale = if rel_sum > 0.0 {
            comp_raw_total / rel_sum
        } else {
            0.0
        };
        for (li, &g) in comp.iter().enumerate() {
            lfq[g] = rel[li] * scale;
        }
    }

    lfq
}

#[cfg(test)]
mod tests {
    use super::*;
    use mq_andromeda::RawPsmHit;
    use mq_core::{PeptideId, ScanNumber};
    use mq_fdr::PsmCandidate;
    use mq_ms1::Ms1Feature;

    #[test]
    fn maxlfq_recovers_exact_2x_and_4x_fold_changes_with_missing_peptides() {
        // 3 runs with true relative protein abundances 1 : 2 : 4, even when each run misses a peptide!
        let pep_matrix = vec![
            vec![1.0e6, 2.0e6, 4.0e6],
            vec![5.0e5, 1.0e6, 0.0], // missing in run 2
            vec![0.0, 6.0e5, 1.2e6], // missing in run 0
            vec![2.0e5, 4.0e5, 8.0e5],
        ];
        let lfq = solve_maxlfq_profile(&pep_matrix, 1);
        assert_eq!(lfq.len(), 3);
        assert!(lfq[0] > 0.0);
        let r10 = lfq[1] / lfq[0];
        let r20 = lfq[2] / lfq[0];
        assert!(
            (r10 - 2.0).abs() < 1e-3,
            "expected 2.0x fold change, got {r10}"
        );
        assert!(
            (r20 - 4.0).abs() < 1e-3,
            "expected 4.0x fold change, got {r20}"
        );
    }

    #[test]
    fn mbr_aligns_rt_drift_and_transfers_unsequenced_ms1_feature_across_runs() {
        // Run 0 has 3 sequenced peptides at RT = 10, 20, 30 min; Run 1 has a +1.5 min RT shift
        // and only sequenced peptides 0 and 1, while peptide 2 exists only as an unsequenced 3D Ms1Feature at RT = 31.5 min!
        let make_vpsm = |id: u32, run: usize, pep: u32, mz: f64, rt: f64| ValidatedPsm {
            psm_id: id,
            candidate: PsmCandidate {
                raw_file_idx: run,
                rt_min: rt,
                precursor_intensity: 1.0e6,
                hit: RawPsmHit {
                    scan_number: ScanNumber(id + 1),
                    mod_peptide_idx: pep,
                    peptide_id: PeptideId(pep),
                    score: 120.0,
                    delta_score: 30.0,
                    matched_peaks: 10,
                    theo_neutral_mass: (mz - 1.007_276_466_6) * 2.0,
                    obs_mz: mz,
                    charge: 2,
                    is_second_peptide: false,
                },
                is_decoy: false,
                is_contaminant: false,
                is_modified: false,
                mass_error_ppm: 0.1,
                peptide_len: 8,
                missed_cleavages: 0,
                n_mods: 0,
                pep: 1e-5,
                q_value: 0.0,
                localizations: Vec::new(),
            },
        };

        let psms = vec![
            make_vpsm(0, 0, 0, 400.2000, 10.0),
            make_vpsm(1, 0, 1, 500.2500, 20.0),
            make_vpsm(2, 0, 2, 600.3000, 30.0),
            make_vpsm(3, 1, 0, 400.2000, 11.5),
            make_vpsm(4, 1, 1, 500.2500, 21.5),
        ];

        let fmap0 = Ms1FeatureMap::default();
        let fmap1 = Ms1FeatureMap {
            features: vec![Ms1Feature {
                id: 0,
                monoisotopic_mz: 600.3005, // +0.83 ppm
                neutral_mass: (600.3005 - 1.007_276_466_6) * 2.0,
                charge: 2,
                rt_apex_min: 31.45, // aligned from 30.0 + 1.5 = 31.5 min!
                rt_start_min: 31.2,
                rt_end_min: 31.7,
                intensity_sum: 3.75e6,
                intensity_apex: 1.2e6,
                n_isotopes: 3,
            }],
            ..Ms1FeatureMap::default()
        };
        let fmaps = vec![fmap0, fmap1];
        let psm_ints = assign_psm_ms1_intensities(&psms, &fmaps, 7.0, 0.3);
        let mat = match_between_runs_matrix(&psms, &psm_ints, &fmaps, 2, true, 4.5, 0.7);
        let pep2 = mat.get(&(2, 2)).expect("peptide 2 quantified");
        assert!(
            (pep2[1] - 3.75e6).abs() < 1.0,
            "expected MBR transfer 3.75e6, got {:?}",
            pep2
        );
    }

    #[test]
    fn c5_maxlfq_zeros_isolated_runs_below_min_ratio_count_and_applies_delayed_normalization() {
        // 1. Two runs sharing only 1 peptide row when min_ratio_count = 2 -> 0 valid ratio edges -> MUST output [0.0, 0.0]!
        let single_shared = vec![vec![1.0e6, 2.0e6]];
        let lfq_isolated = solve_maxlfq_profile(&single_shared, 2);
        assert_eq!(
            lfq_isolated,
            vec![0.0, 0.0],
            "runs with < min_ratio_count shared peptides must output 0.0 LFQ intensity, got {lfq_isolated:?}"
        );

        // 2. Delayed normalization: Run 1 has a 3.0x sample-loading excess across 20 background peptides,
        // while target protein is truly 1:1 (so unnormalized raw intensity in Run 1 is 3.0x!).
        let mut mat: FxHashMap<(u32, u8), Vec<f64>> = FxHashMap::default();
        for p in 0..20_u32 {
            mat.insert((p, 2), vec![1.0e6, 3.0e6]);
        }
        let scales = delayed_normalize_mbr_matrix(&mut mat, 2);
        assert_eq!(scales.len(), 2);
        let rows: Vec<Vec<f64>> = (0..3_u32).map(|p| mat[&(p, 2)].clone()).collect();
        let lfq_norm = solve_maxlfq_profile(&rows, 2);
        assert!(
            (lfq_norm[1] / lfq_norm[0] - 1.0).abs() < 1e-3,
            "delayed normalization must remove 3x global loading bias to recover 1:1 LFQ ratio, got {lfq_norm:?}"
        );
    }
}
