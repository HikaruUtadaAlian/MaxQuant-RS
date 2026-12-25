use mq_andromeda::closest_index_m;
use mq_core::Tolerance;
use mq_io::{MsLevel, MsScan};

#[derive(Clone, Debug)]
pub struct DiaLibraryEntry {
    pub id: u32,
    pub precursor_mz: f64,
    pub charge: u8,
    pub fragment_mzs: Vec<f64>,
    pub fragment_rel_intensities: Vec<f64>,
    pub is_decoy: bool,
}

#[derive(Copy, Clone, Debug, PartialEq)]
pub struct DiaIdentification {
    pub entry_id: u32,
    pub apex_rt_min: f64,
    pub apex_intensity_sum: f64,
    pub cosine_similarity: f64,
    pub matched_fragments: usize,
    pub combined_score: f64,
    pub is_decoy: bool,
}

pub fn score_dia_library_entry(
    entry: &DiaLibraryEntry,
    dia_ms2_scans: &[MsScan],
    tol: Tolerance,
) -> Option<DiaIdentification> {
    let m = entry.fragment_mzs.len();
    if m == 0 || m != entry.fragment_rel_intensities.len() || dia_ms2_scans.is_empty() {
        return None;
    }

    let lib_norm: f64 = entry
        .fragment_rel_intensities
        .iter()
        .map(|&v| v * v)
        .sum::<f64>()
        .sqrt();
    if lib_norm <= 0.0 {
        return None;
    }

    let mut best: Option<DiaIdentification> = None;
    let mut obs_vec = vec![0.0_f64; m];

    for scan in dia_ms2_scans {
        if scan.ms_level != MsLevel::Ms2 || scan.mzs.is_empty() {
            continue;
        }
        // Filter DIA scans to the isolation window covering `entry.precursor_mz`
        if let Some((win_lo, win_hi)) = scan.isolation_window {
            if entry.precursor_mz < win_lo || entry.precursor_mz > win_hi {
                continue;
            }
        }

        obs_vec.fill(0.0);
        let mut matched = 0_usize;
        let mut intensity_sum = 0.0_f64;

        for (i, &frag_mz) in entry.fragment_mzs.iter().enumerate() {
            if let Some(p_idx) = closest_index_m(&scan.mzs, frag_mz) {
                if tol.matches(scan.mzs[p_idx], frag_mz) {
                    let val = f64::from(scan.intensities[p_idx]).max(0.0);
                    if val > 0.0 {
                        obs_vec[i] = val;
                        matched += 1;
                        intensity_sum += val;
                    }
                }
            }
        }

        if matched == 0 || intensity_sum <= 0.0 {
            continue;
        }

        let obs_norm = obs_vec.iter().map(|&v| v * v).sum::<f64>().sqrt();
        if obs_norm <= 0.0 {
            continue;
        }
        let dot: f64 = obs_vec
            .iter()
            .zip(entry.fragment_rel_intensities.iter())
            .map(|(&a, &b)| a * b)
            .sum();
        let cosine = (dot / (obs_norm * lib_norm)).clamp(0.0, 1.0);
        let combined_score = cosine * (matched as f64) * (1.0 + intensity_sum.max(1.0).log10());

        let replace = match best {
            None => true,
            Some(prev) => combined_score > prev.combined_score,
        };
        if replace {
            best = Some(DiaIdentification {
                entry_id: entry.id,
                apex_rt_min: scan.rt_min,
                apex_intensity_sum: intensity_sum,
                cosine_similarity: cosine,
                matched_fragments: matched,
                combined_score,
                is_decoy: entry.is_decoy,
            });
        }
    }

    best
}

#[cfg(test)]
mod tests {
    use super::*;
    use mq_core::ScanNumber;
    use mq_io::{FragMethod, MassAnalyzer, MsLevel};

    #[test]
    fn maxdia_xic_extractor_finds_coeluting_apex_and_separates_target_from_decoy() {
        let target = DiaLibraryEntry {
            id: 1,
            precursor_mz: 520.25,
            charge: 2,
            fragment_mzs: vec![310.15, 425.22, 612.34, 741.40],
            fragment_rel_intensities: vec![0.4, 1.0, 0.8, 0.5],
            is_decoy: false,
        };
        let decoy = DiaLibraryEntry {
            id: 2,
            precursor_mz: 520.25,
            charge: 2,
            fragment_mzs: vec![333.15, 455.22, 648.34, 799.40],
            fragment_rel_intensities: vec![0.4, 1.0, 0.8, 0.5],
            is_decoy: true,
        };

        let profile = [0.2_f32, 0.7, 1.0, 0.5, 0.1];
        let scans: Vec<MsScan> = profile
            .iter()
            .enumerate()
            .map(|(idx, &scale)| MsScan {
                scan_number: ScanNumber(idx as u32 + 1),
                ms_level: MsLevel::Ms2,
                rt_min: 20.0 + (idx as f64) * 0.1,
                analyzer: MassAnalyzer::Ftms,
                frag: FragMethod::Hcd,
                precursor_mz: Some(525.0),
                isolation_window: Some((512.5, 537.5)),
                mzs: vec![200.0, 310.1502, 425.2198, 612.3401, 741.3999, 900.0],
                intensities: vec![
                    500.0,
                    4000.0 * scale,
                    10_000.0 * scale,
                    8000.0 * scale,
                    5000.0 * scale,
                    400.0,
                ],
                ..MsScan::default()
            })
            .collect();

        let hit_t =
            score_dia_library_entry(&target, &scans, Tolerance::ppm(15.0)).expect("dia target");
        assert!((hit_t.apex_rt_min - 20.2).abs() < 1e-6);
        assert_eq!(hit_t.matched_fragments, 4);
        assert!(hit_t.cosine_similarity > 0.99);

        let hit_d = score_dia_library_entry(&decoy, &scans, Tolerance::ppm(15.0));
        assert!(hit_d.is_none() || hit_d.unwrap().combined_score < hit_t.combined_score * 0.1);
    }
}
