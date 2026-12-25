use mq_core::chem::C13_C12_DIFF;
use mq_core::{IsobaricLabelInfo, Tolerance};
use mq_io::MsScan;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct ReporterQuant {
    pub raw: Vec<f64>,
    pub corrected: Vec<f64>,
}

pub fn extract_raw_reporters(
    scan: &MsScan,
    channels: &[IsobaricLabelInfo],
    tol: Tolerance,
) -> Vec<f64> {
    let n_ch = channels.len();
    let mut out = vec![0.0_f64; n_ch];
    if n_ch == 0 || scan.mzs.is_empty() || scan.mzs.len() != scan.intensities.len() {
        return out;
    }

    let targets: Vec<Option<f64>> = channels
        .iter()
        .map(IsobaricLabelInfo::reporter_target_mz)
        .collect();

    for (c_idx, &maybe_target) in targets.iter().enumerate() {
        let Some(target_mz) = maybe_target else {
            continue;
        };
        let dm = tol.abs_da(target_mz);
        let min_mz = target_mz - dm;
        let max_mz = target_mz + dm;
        let lo = scan.mzs.partition_point(|&m| m < min_mz);
        let hi = scan.mzs.partition_point(|&m| m <= max_mz);

        let mut acc = 0.0_f64;
        for p in lo..hi {
            let obs_mz = scan.mzs[p];
            let my_dist = (obs_mz - target_mz).abs();
            // Ensure a peak between 6.3 mDa TMT10/16 N/C isotopologues is assigned only to its nearest channel
            let closer_other = targets.iter().enumerate().any(|(other_idx, &other_t)| {
                other_idx != c_idx
                    && other_t.is_some_and(|ot| (obs_mz - ot).abs() + 1e-12 < my_dist)
            });
            if !closer_other {
                acc += f64::from(scan.intensities[p]).max(0.0);
            }
        }
        out[c_idx] = acc;
    }

    out
}

fn solve_linear_system(a: &mut [Vec<f64>], b: &mut [f64]) -> Option<Vec<f64>> {
    let n = b.len();
    if n == 0 || a.len() != n {
        return Some(Vec::new());
    }

    for col in 0..n {
        let mut pivot_row = col;
        let mut max_abs = a[col][col].abs();
        for (r, row_vals) in a.iter().enumerate().skip(col + 1) {
            let v = row_vals[col].abs();
            if v > max_abs {
                max_abs = v;
                pivot_row = r;
            }
        }
        if max_abs < 1e-12 {
            return None;
        }
        if pivot_row != col {
            a.swap(col, pivot_row);
            b.swap(col, pivot_row);
        }

        let diag = a[col][col];
        let (top_rows, bottom_rows) = a.split_at_mut(col + 1);
        let pivot_slice = &top_rows[col][(col + 1)..n];
        for (offset, row) in bottom_rows.iter_mut().enumerate() {
            let r = col + 1 + offset;
            let factor = row[col] / diag;
            if factor.abs() == 0.0 {
                continue;
            }
            row[col] = 0.0;
            for (dst, &piv) in row[(col + 1)..n].iter_mut().zip(pivot_slice.iter()) {
                *dst -= factor * piv;
            }
            b[r] -= factor * b[col];
        }
    }

    let mut x = vec![0.0_f64; n];
    for i in (0..n).rev() {
        let mut rhs = b[i];
        for j in (i + 1)..n {
            rhs -= a[i][j] * x[j];
        }
        x[i] = rhs / a[i][i];
    }
    Some(x)
}

pub fn solve_isotopic_impurity_correction(raw: &[f64], channels: &[IsobaricLabelInfo]) -> Vec<f64> {
    let n = raw.len();
    if n == 0 || channels.len() != n || raw.iter().all(|&v| v <= 0.0) {
        return raw.iter().map(|&v| v.max(0.0)).collect();
    }

    let targets: Vec<Option<f64>> = channels
        .iter()
        .map(IsobaricLabelInfo::reporter_target_mz)
        .collect();
    let mut mat = vec![vec![0.0_f64; n]; n];

    for (j, ch) in channels.iter().enumerate() {
        let fm2 = (ch.cm2 / 100.0).max(0.0);
        let fm1 = (ch.cm1 / 100.0).max(0.0);
        let fp1 = (ch.cp1 / 100.0).max(0.0);
        let fp2 = (ch.cp2 / 100.0).max(0.0);
        let self_frac = (1.0 - (fm2 + fm1 + fp1 + fp2)).max(0.1);
        mat[j][j] = self_frac;

        if let Some(base_mz) = targets[j] {
            for (step, frac) in [(-2_i32, fm2), (-1, fm1), (1, fp1), (2, fp2)] {
                if frac <= 0.0 {
                    continue;
                }
                let sat_mz = base_mz + f64::from(step) * C13_C12_DIFF;
                // Find closest target channel within 0.05 Da of `sat_mz` (handles both 1-Da TMT6/iTRAQ
                // and 6.3-mDa N/C-series TMT10/16/18plex routing cleanly!)
                let mut best_i = None;
                let mut best_diff = 0.05_f64;
                for (i, &cand_mz_opt) in targets.iter().enumerate() {
                    if i == j {
                        continue;
                    }
                    if let Some(cand_mz) = cand_mz_opt {
                        let d = (cand_mz - sat_mz).abs();
                        if d < best_diff {
                            best_diff = d;
                            best_i = Some(i);
                        }
                    }
                }
                if let Some(dest) = best_i {
                    mat[dest][j] += frac;
                }
            }
        }
    }

    let mut rhs = raw.to_vec();
    match solve_linear_system(&mut mat, &mut rhs) {
        Some(sol) => sol
            .into_iter()
            .map(|v| if v.is_finite() { v.max(0.0) } else { 0.0 })
            .collect(),
        None => raw.iter().map(|&v| v.max(0.0)).collect(),
    }
}

pub fn extract_and_correct_reporters(
    scan: &MsScan,
    channels: &[IsobaricLabelInfo],
    tol: Tolerance,
) -> ReporterQuant {
    let raw = extract_raw_reporters(scan, channels, tol);
    let corrected = solve_isotopic_impurity_correction(&raw, channels);
    ReporterQuant { raw, corrected }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mq_core::ScanNumber;
    use mq_io::{FragMethod, MassAnalyzer, MsLevel};

    #[test]
    fn tmt6plex_extraction_and_isotopic_impurity_matrix_recover_true_channel_abundances() {
        let channels = vec![
            IsobaricLabelInfo {
                internal_label: "TMT6plex-Lys126".to_string(),
                terminal_label: "TMT6plex-Nter126".to_string(),
                cm2: 0.0,
                cm1: 0.0,
                cp1: 6.0,
                cp2: 0.2,
                tmt_like: true,
            },
            IsobaricLabelInfo {
                internal_label: "TMT6plex-Lys127".to_string(),
                terminal_label: "TMT6plex-Nter127".to_string(),
                cm2: 0.0,
                cm1: 1.0,
                cp1: 5.0,
                cp2: 0.1,
                tmt_like: true,
            },
            IsobaricLabelInfo {
                internal_label: "TMT6plex-Lys128".to_string(),
                terminal_label: "TMT6plex-Nter128".to_string(),
                cm2: 0.1,
                cm1: 1.5,
                cp1: 4.5,
                cp2: 0.0,
                tmt_like: true,
            },
        ];

        // True biological abundances: ch0 = 10000.0, ch1 = 2000.0, ch2 = 5000.0
        // Column-stochastic spillover:
        // obs0 = 0.938 * 10000 + 0.010 * 2000 + 0.001 * 5000 = 9380 + 20 + 5 = 9405.0
        // obs1 = 0.060 * 10000 + 0.939 * 2000 + 0.015 * 5000 = 600 + 1878 + 75 = 2553.0
        // obs2 = 0.002 * 10000 + 0.050 * 2000 + 0.939 * 5000 = 20 + 100 + 4695 = 4815.0
        let mzs: Vec<f64> = channels
            .iter()
            .map(|c| c.reporter_target_mz().expect("mz"))
            .collect();
        let scan = MsScan {
            scan_number: ScanNumber(1),
            ms_level: MsLevel::Ms2,
            rt_min: 10.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            precursor_mz: Some(500.0),
            precursor_charge: Some(2),
            precursor_intensity: 1e6,
            isolation_window: Some((499.3, 500.7)),
            mzs,
            intensities: vec![9405.0, 2553.0, 4815.0],
            ..MsScan::default()
        };

        let rq = extract_and_correct_reporters(&scan, &channels, Tolerance::ppm(20.0));
        assert_eq!(rq.raw.len(), 3);
        assert!((rq.raw[0] - 9405.0).abs() < 1e-3);
        assert!(
            (rq.corrected[0] - 10_000.0).abs() < 1.0,
            "got {:?}",
            rq.corrected
        );
        assert!(
            (rq.corrected[1] - 2_000.0).abs() < 1.0,
            "got {:?}",
            rq.corrected
        );
        assert!(
            (rq.corrected[2] - 5_000.0).abs() < 1.0,
            "got {:?}",
            rq.corrected
        );
    }
}
