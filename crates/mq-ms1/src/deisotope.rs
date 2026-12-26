use mq_core::chem::{mz_to_neutral_mass, ISOTOPE_DIFF, MASS_PROTON, SULPHUR_SHIFT};
use mq_core::{MsmsAnalyzerParams, ScanNumber, Tolerance};
use mq_io::{AplSpectrum, FragMethod, MassAnalyzer, MsLevel, MsScan};
use rayon::prelude::*;

use crate::error::Ms1Error;

const PRECURSOR_EXCLUSION_HALF_WINDOW_DA: f64 = 1.5;
const MAX_ISOTOPE_CHAIN_LEN: usize = 12;

/// Deisotoped, charge-normalized (`MH+`), and `TopX / 100 Da`-ranked MS2 spectrum ready for Andromeda scoring.
#[derive(Clone, Debug, PartialEq)]
pub struct PreparedMs2Spectrum {
    pub scan_number: ScanNumber,
    pub rt_min: f64,
    pub analyzer: MassAnalyzer,
    pub frag: FragMethod,
    pub precursor_mz: f64,
    pub precursor_charge: u8,
    pub precursor_neutral_mass: f64,
    pub precursor_intensity: f64,
    pub inv_k0: Option<f64>,
    pub mzs: Vec<f64>,
    pub intensities: Vec<f32>,
    /// `0`-based (`0..topx as i32`) intensity rank within each `window_da` (`100 Da`) bin
    /// `[floor(mz / window_da) * window_da, ...)`. `0` is the #1 most intense peak in that bin.
    pub topx_ranks: Vec<i32>,
}

impl PreparedMs2Spectrum {
    /// Clones this prepared peaklist with a refined or Second-Peptide precursor `(m/z, charge, intensity)`.
    pub fn with_precursor(
        &self,
        precursor_mz: f64,
        precursor_charge: u8,
        precursor_intensity: f64,
    ) -> Self {
        let eff_z = if precursor_charge > 0 {
            precursor_charge
        } else {
            2
        };
        let eff_mz = if precursor_mz.is_finite() && precursor_mz > 0.0 {
            precursor_mz
        } else {
            0.0
        };
        let neutral_mass = if eff_mz > 0.0 {
            mz_to_neutral_mass(eff_mz, eff_z)
        } else {
            0.0
        };
        Self {
            scan_number: self.scan_number,
            rt_min: self.rt_min,
            analyzer: self.analyzer,
            frag: self.frag,
            precursor_mz: eff_mz,
            precursor_charge: eff_z,
            precursor_neutral_mass: neutral_mass,
            precursor_intensity,
            inv_k0: self.inv_k0,
            mzs: self.mzs.clone(),
            intensities: self.intensities.clone(),
            topx_ranks: self.topx_ranks.clone(),
        }
    }

    /// Produces a residual MS2 spectrum for Second-Peptide search by removing peaks matching
    /// any `matched_mzs` within `tol` and recomputing `0`-based `topx_ranks` per `window_da` bin.
    pub fn without_matched_peaks(
        &self,
        matched_mzs: &[f64],
        tol: Tolerance,
        topx: usize,
        window_da: f64,
    ) -> Self {
        let mut sorted_targets: Vec<f64> = matched_mzs
            .iter()
            .copied()
            .filter(|m| m.is_finite() && *m > 0.0)
            .collect();
        sorted_targets.sort_by(f64::total_cmp);

        let mut remaining: Vec<(f64, f32)> = Vec::with_capacity(self.mzs.len());
        let len = self.mzs.len().min(self.intensities.len());
        for i in 0..len {
            let mz = self.mzs[i];
            if !peak_matches_any_sorted(mz, &sorted_targets, tol) {
                remaining.push((mz, self.intensities[i]));
            }
        }

        let (mzs, intensities, topx_ranks) = partition_topx_per_window(&remaining, topx, window_da);

        Self {
            scan_number: self.scan_number,
            rt_min: self.rt_min,
            analyzer: self.analyzer,
            frag: self.frag,
            precursor_mz: self.precursor_mz,
            precursor_charge: self.precursor_charge,
            precursor_neutral_mass: self.precursor_neutral_mass,
            precursor_intensity: self.precursor_intensity,
            inv_k0: self.inv_k0,
            mzs,
            intensities,
            topx_ranks,
        }
    }
}

fn peak_matches_any_sorted(obs_mz: f64, sorted_targets: &[f64], tol: Tolerance) -> bool {
    if sorted_targets.is_empty() {
        return false;
    }
    let pos = sorted_targets.partition_point(|&t| t < obs_mz);
    if pos < sorted_targets.len() && tol.matches(obs_mz, sorted_targets[pos]) {
        return true;
    }
    if pos > 0 && tol.matches(obs_mz, sorted_targets[pos - 1]) {
        return true;
    }
    false
}

/// Computes the exact Stock MaxQuant `float32`-truncated sulfur-shift isotope tolerance:
/// `(double)(float)(Molecule.sulphurShift / charge)`.
#[inline]
pub fn sulphur_shift_tolerance(charge: u8) -> f64 {
    if charge == 0 {
        return 0.0;
    }
    ((SULPHUR_SHIFT / f64::from(charge)) as f32) as f64
}

/// Finds the first peak index `i > idx` in ascending-sorted `masses` matching the `+1` isotope step
/// `masses[idx] + ISOTOPE_DIFF / charge` within `errors[idx].max(sulphur_tol).max(errors[i])`,
/// matching Stock MaxQuant `SpectrumDeIsotoping.FindFirstFittingMass`.
pub fn find_first_fitting_mass(
    masses: &[f64],
    errors: &[f64],
    idx: usize,
    charge: u8,
) -> Option<usize> {
    if charge == 0 || idx >= masses.len() || errors.len() < masses.len() {
        return None;
    }
    let tail_len = masses.len() - (idx + 1);
    if tail_len == 0 {
        return None;
    }
    let z = f64::from(charge);
    let sulphur_tol = sulphur_shift_tolerance(charge);
    let target_mass = masses[idx] + ISOTOPE_DIFF / z;
    let base_err = errors[idx].max(sulphur_tol);

    if tail_len <= 64 {
        for i in (idx + 1)..masses.len() {
            let tol = base_err.max(errors[i]);
            if (target_mass - masses[i]).abs() <= tol {
                return Some(i);
            }
        }
        return None;
    }

    let max_err = errors[idx + 1..masses.len()]
        .iter()
        .copied()
        .fold(base_err, f64::max);
    find_first_fitting_mass_bounded(masses, errors, idx, charge, max_err)
}

#[inline]
pub(crate) fn find_first_fitting_mass_bounded(
    masses: &[f64],
    errors: &[f64],
    idx: usize,
    charge: u8,
    global_max_err: f64,
) -> Option<usize> {
    if charge == 0 || idx + 1 >= masses.len() || errors.len() < masses.len() {
        return None;
    }
    let z = f64::from(charge);
    let sulphur_tol = sulphur_shift_tolerance(charge);
    let target_mass = masses[idx] + ISOTOPE_DIFF / z;
    let base_err = errors[idx].max(sulphur_tol);
    let max_tol = base_err.max(global_max_err);

    let lower = target_mass - max_tol;
    let upper = target_mass + max_tol;
    let start = idx + 1 + masses[idx + 1..].partition_point(|&m| m < lower);

    for i in start..masses.len() {
        let m = masses[i];
        if m > upper {
            break;
        }
        let tol = base_err.max(errors[i]);
        if (target_mass - m).abs() <= tol {
            return Some(i);
        }
    }
    None
}

/// Collects all peak indices `i > idx` in ascending-sorted `masses` matching the `+1` isotope step
/// `masses[idx] + ISOTOPE_DIFF / charge`, matching Stock MaxQuant `SpectrumDeIsotoping.CollectFittingMasses`.
pub fn collect_fitting_masses(
    masses: &[f64],
    errors: &[f64],
    idx: usize,
    charge: u8,
) -> Vec<usize> {
    let Some(first) = find_first_fitting_mass(masses, errors, idx, charge) else {
        return Vec::new();
    };
    let z = f64::from(charge);
    let sulphur_tol = sulphur_shift_tolerance(charge);
    let target_mass = masses[idx] + ISOTOPE_DIFF / z;
    let base_err = errors[idx].max(sulphur_tol);

    let mut out = vec![first];
    for i in (first + 1)..masses.len() {
        let tol = base_err.max(errors[i]);
        if (target_mass - masses[i]).abs() <= tol {
            out.push(i);
        } else if masses[i] > target_mass && (masses[i] - target_mass) > tol && i > first + 16 {
            // Confirm remaining errors cannot reach target_mass
            let rem_max = errors[i..masses.len()]
                .iter()
                .copied()
                .fold(base_err, f64::max);
            if masses[i] - target_mass > rem_max {
                break;
            }
        }
    }
    out
}

/// Selects the closest unused fitting peak index `i > idx` matching `masses[idx] + ISOTOPE_DIFF / charge`.
#[inline]
pub(crate) fn best_unused_fitting_mass(
    masses: &[f64],
    errors: &[f64],
    used: &[bool],
    idx: usize,
    charge: u8,
    global_max_err: f64,
) -> Option<usize> {
    let first = find_first_fitting_mass_bounded(masses, errors, idx, charge, global_max_err)?;
    let z = f64::from(charge);
    let sulphur_tol = sulphur_shift_tolerance(charge);
    let target_mass = masses[idx] + ISOTOPE_DIFF / z;
    let base_err = errors[idx].max(sulphur_tol);
    let upper = target_mass + base_err.max(global_max_err);

    let mut best_idx = None;
    let mut best_diff = f64::INFINITY;

    for i in first..masses.len() {
        let m = masses[i];
        if m > upper {
            break;
        }
        if used[i] {
            continue;
        }
        let tol = base_err.max(errors[i]);
        let diff = (target_mass - m).abs();
        if diff <= tol && diff < best_diff {
            best_diff = diff;
            best_idx = Some(i);
        }
    }

    best_idx
}

/// Fallible validated MS2 deisotoping and `TopX / 100 Da` peaklist preparation.
pub fn try_deisotope_ms2_to_peaklist(
    scan: &MsScan,
    params: &MsmsAnalyzerParams,
    tmt_reporter_cutoff_mz: Option<f64>,
) -> Result<PreparedMs2Spectrum, Ms1Error> {
    if scan.mzs.len() != scan.intensities.len() {
        return Err(Ms1Error::PeakLengthMismatch {
            scan: scan.scan_number,
            mzs_len: scan.mzs.len(),
            intensities_len: scan.intensities.len(),
        });
    }
    if scan
        .precursor_mz
        .filter(|m| m.is_finite() && *m > 0.0)
        .is_none()
    {
        return Err(Ms1Error::MissingPrecursorMz(scan.scan_number));
    }
    if matches!(scan.precursor_charge, Some(0)) {
        return Err(Ms1Error::InvalidCharge(0));
    }
    if !(params.window_da.is_finite() && params.window_da > 0.0) {
        return Err(Ms1Error::InvalidWindowWidth(params.window_da));
    }
    if !(params.deisotoping_tol.value.is_finite() && params.deisotoping_tol.value > 0.0) {
        return Err(Ms1Error::InvalidTolerance(params.deisotoping_tol.value));
    }

    Ok(deisotope_ms2_to_peaklist(
        scan,
        params,
        tmt_reporter_cutoff_mz,
    ))
}

/// Deisotopes an MS2 `MsScan`, surgically removing configured isobaric reporter ion peaks
/// (`target_mz` and `target_mz + ISOTOPE_DIFF` within `±exclusion_half_da`) while preserving
/// nearby diagnostic ions (such as `acK*` at `126.09134 Da`) and low-mass `y_1` / `a_2` ions.
pub fn deisotope_ms2_excluding_reporters(
    scan: &MsScan,
    params: &MsmsAnalyzerParams,
    reporter_target_mzs: &[f64],
    exclusion_half_da: f64,
) -> PreparedMs2Spectrum {
    if reporter_target_mzs.is_empty() || !(exclusion_half_da.is_finite() && exclusion_half_da > 0.0)
    {
        return deisotope_ms2_to_peaklist(scan, params, None);
    }

    let is_reporter_peak = |mz: f64| -> bool {
        reporter_target_mzs.iter().any(|&rep_mz| {
            (mz - rep_mz).abs() <= exclusion_half_da
                || (mz - (rep_mz + ISOTOPE_DIFF)).abs() <= exclusion_half_da
        })
    };

    let len = scan.mzs.len().min(scan.intensities.len());
    let mut mzs = Vec::with_capacity(len);
    let mut intensities = Vec::with_capacity(len);
    for i in 0..len {
        let mz = scan.mzs[i];
        if !is_reporter_peak(mz) {
            mzs.push(mz);
            intensities.push(scan.intensities[i]);
        }
    }

    let mut clean_scan = scan.clone();
    clean_scan.mzs = mzs;
    clean_scan.intensities = intensities;
    deisotope_ms2_to_peaklist(&clean_scan, params, None)
}

/// Deisotopes an MS2 `MsScan`, shifts multiply-charged fragment envelopes to singly-charged `MH+`,
/// removes residual precursor (`±1.5 Da`) and optional TMT/iTRAQ reporter ions (`< cutoff`), and
/// prepares `0`-based `TopX` intensity ranks per `100 Da` interval sorted ascending by `m/z`.
pub fn deisotope_ms2_to_peaklist(
    scan: &MsScan,
    params: &MsmsAnalyzerParams,
    tmt_reporter_cutoff_mz: Option<f64>,
) -> PreparedMs2Spectrum {
    let precursor_charge = scan.precursor_charge.filter(|&z| z > 0).unwrap_or(2);
    let precursor_mz = scan
        .precursor_mz
        .filter(|m| m.is_finite() && *m > 0.0)
        .unwrap_or(0.0);
    let precursor_neutral_mass = if precursor_mz > 0.0 {
        mz_to_neutral_mass(precursor_mz, precursor_charge)
    } else {
        0.0
    };
    let cutoff_mz = tmt_reporter_cutoff_mz.filter(|c| c.is_finite() && *c > 0.0);

    // 1. Collect valid finite positive peaks, excluding TMT/iTRAQ reporter region and raw precursor window
    let len = scan.mzs.len().min(scan.intensities.len());
    let mut raw_peaks: Vec<(f64, f32)> = Vec::with_capacity(len);
    for i in 0..len {
        let mz = scan.mzs[i];
        let intensity = scan.intensities[i];
        if !(mz.is_finite() && mz > 0.0 && intensity.is_finite() && intensity > 0.0) {
            continue;
        }
        if cutoff_mz.is_some_and(|cut| mz < cut) {
            continue;
        }
        if precursor_mz > 0.0 && (mz - precursor_mz).abs() <= PRECURSOR_EXCLUSION_HALF_WINDOW_DA {
            continue;
        }
        raw_peaks.push((mz, intensity));
    }

    if !raw_peaks.windows(2).all(|w| w[0].0 <= w[1].0) {
        raw_peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    }

    // 2. Optional MS2 isotope envelope collapsing & higher-charge -> MH+ normalization
    let filtered_peaks = if params.deisotoping && raw_peaks.len() >= 2 {
        let collapsed = collapse_ms2_isotopes(&raw_peaks, precursor_charge, params);
        let mut post: Vec<(f64, f32)> = collapsed
            .into_iter()
            .filter(|&(mz, _)| {
                let above_cut = cutoff_mz.is_none_or(|cut| mz >= cut);
                let outside_prec = precursor_mz <= 0.0
                    || (mz - precursor_mz).abs() > PRECURSOR_EXCLUSION_HALF_WINDOW_DA;
                above_cut && outside_prec
            })
            .collect();
        post.sort_by(|a, b| a.0.total_cmp(&b.0));
        post
    } else {
        raw_peaks
    };

    // 3. Partition into window_da (100.0 Da) intervals and rank TopX (0-based)
    let (mzs, intensities, topx_ranks) =
        partition_topx_per_window(&filtered_peaks, params.topx, params.window_da);

    PreparedMs2Spectrum {
        scan_number: scan.scan_number,
        rt_min: scan.rt_min,
        analyzer: scan.analyzer,
        frag: scan.frag,
        precursor_mz,
        precursor_charge,
        precursor_neutral_mass,
        precursor_intensity: scan.precursor_intensity,
        inv_k0: scan.inv_k0,
        mzs,
        intensities,
        topx_ranks,
    }
}

fn collapse_ms2_isotopes(
    sorted_peaks: &[(f64, f32)],
    precursor_charge: u8,
    params: &MsmsAnalyzerParams,
) -> Vec<(f64, f32)> {
    let n = sorted_peaks.len();
    let mzs: Vec<f64> = sorted_peaks.iter().map(|p| p.0).collect();
    let ints: Vec<f32> = sorted_peaks.iter().map(|p| p.1).collect();
    let errors: Vec<f64> = mzs
        .iter()
        .map(|&m| params.deisotoping_tol.abs_da(m).max(0.0))
        .collect();
    let global_max_err = errors.iter().copied().fold(0.0_f64, f64::max);

    let max_frag_z = if params.higher_charges {
        if precursor_charge >= 2 {
            precursor_charge.saturating_sub(1).max(2)
        } else {
            1
        }
    } else {
        1
    };

    let mut used = vec![false; n];
    let mut out: Vec<(f64, f32)> = Vec::with_capacity(n);
    let mut chain = Vec::with_capacity(MAX_ISOTOPE_CHAIN_LEN);

    for z in (1..=max_frag_z).rev() {
        for m0_idx in 0..n {
            if used[m0_idx] {
                continue;
            }

            let int0 = f64::from(ints[m0_idx]);
            let approx_neutral = (mzs[m0_idx] - MASS_PROTON).max(50.0) * f64::from(z);
            let lambda = approx_neutral * 0.00055;
            let min_m1_ratio = if z > 1 {
                (0.12 * lambda).clamp(0.02, 0.06)
            } else {
                0.01
            };

            let Some(m1_idx) =
                best_unused_fitting_mass(&mzs, &errors, &used, m0_idx, z, global_max_err)
            else {
                continue;
            };

            let int1 = f64::from(ints[m1_idx]);
            // Allow up to 1.4x intensity rise from M0 -> M1 for heavy fragments, then monotonic decay
            if !(int1 >= min_m1_ratio * int0 && int1 <= 1.4 * int0) {
                continue;
            }

            chain.clear();
            chain.push(m0_idx);
            chain.push(m1_idx);

            let mut curr_idx = m1_idx;
            let mut prev_int = int1;
            while chain.len() < MAX_ISOTOPE_CHAIN_LEN {
                let Some(next_idx) =
                    best_unused_fitting_mass(&mzs, &errors, &used, curr_idx, z, global_max_err)
                else {
                    break;
                };
                let next_int = f64::from(ints[next_idx]);
                if next_int <= prev_int && next_int >= 0.005 * int0 {
                    chain.push(next_idx);
                    curr_idx = next_idx;
                    prev_int = next_int;
                } else {
                    break;
                }
            }

            let mut sum_intensity = 0.0_f64;
            for &idx in &chain {
                used[idx] = true;
                sum_intensity += f64::from(ints[idx]);
            }

            let out_mz = if z > 1 && params.higher_charges {
                (mzs[m0_idx] - MASS_PROTON) * f64::from(z) + MASS_PROTON
            } else {
                mzs[m0_idx]
            };

            out.push((out_mz, sum_intensity as f32));
        }
    }

    for i in 0..n {
        if !used[i] {
            out.push((mzs[i], ints[i]));
        }
    }

    out
}

/// Partitions ascending-`m/z` peaks into `[floor(mz / window_da) * window_da, ...)` intervals,
/// retains up to `topx` most intense peaks per window, assigns `0`-based `topx_ranks` (`0..k`),
/// and outputs `(mzs, intensities, topx_ranks)` sorted ascending by `m/z`.
fn partition_topx_per_window(
    sorted_peaks: &[(f64, f32)],
    topx: usize,
    window_da: f64,
) -> (Vec<f64>, Vec<f32>, Vec<i32>) {
    if topx == 0 || sorted_peaks.is_empty() {
        return (Vec::new(), Vec::new(), Vec::new());
    }
    let eff_window = if window_da.is_finite() && window_da > 0.0 {
        window_da
    } else {
        100.0
    };

    let mut out_mzs = Vec::with_capacity(sorted_peaks.len());
    let mut out_ints = Vec::with_capacity(sorted_peaks.len());
    let mut out_ranks = Vec::with_capacity(sorted_peaks.len());
    let mut bin_buf: Vec<(f64, f32, i32)> = Vec::new();

    let mut run_start = 0_usize;
    while run_start < sorted_peaks.len() {
        let bin_id = (sorted_peaks[run_start].0 / eff_window).floor() as i64;
        let mut run_end = run_start + 1;
        while run_end < sorted_peaks.len()
            && ((sorted_peaks[run_end].0 / eff_window).floor() as i64) == bin_id
        {
            run_end += 1;
        }

        bin_buf.clear();
        for &(mz, intensity) in &sorted_peaks[run_start..run_end] {
            bin_buf.push((mz, intensity, 0));
        }

        // Sort descending by intensity, breaking ties deterministically by ascending m/z
        bin_buf.sort_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.total_cmp(&b.0)));
        bin_buf.truncate(topx);

        for (rank, entry) in bin_buf.iter_mut().enumerate() {
            entry.2 = rank as i32;
        }

        // Re-sort kept TopX peaks in this 100 Da interval ascending by m/z
        bin_buf.sort_by(|a, b| a.0.total_cmp(&b.0));

        for &(mz, intensity, rank) in &bin_buf {
            out_mzs.push(mz);
            out_ints.push(intensity);
            out_ranks.push(rank);
        }

        run_start = run_end;
    }

    (out_mzs, out_ints, out_ranks)
}

/// Converts a pre-deisotoped Stock MaxQuant `.apl` `AplSpectrum` into a `PreparedMs2Spectrum`
/// with `0`-based `TopX` ranks per `window_da` (`100.0 Da`) interval.
pub fn prepared_ms2_from_apl(
    apl: &AplSpectrum,
    analyzer: MassAnalyzer,
    frag: FragMethod,
    topx: usize,
    window_da: f64,
) -> PreparedMs2Spectrum {
    let precursor_charge = if apl.charge > 0 { apl.charge } else { 2 };
    let precursor_mz = if apl.precursor_mz.is_finite() && apl.precursor_mz > 0.0 {
        apl.precursor_mz
    } else {
        0.0
    };
    let precursor_neutral_mass = if precursor_mz > 0.0 {
        mz_to_neutral_mass(precursor_mz, precursor_charge)
    } else {
        0.0
    };

    let len = apl.mzs.len().min(apl.intensities.len());
    let mut peaks: Vec<(f64, f32)> = Vec::with_capacity(len);
    for i in 0..len {
        let mz = apl.mzs[i];
        let intensity = apl.intensities[i];
        if mz.is_finite() && mz > 0.0 && intensity.is_finite() && intensity > 0.0 {
            peaks.push((mz, intensity));
        }
    }
    if !peaks.windows(2).all(|w| w[0].0 <= w[1].0) {
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    }

    let (mzs, intensities, topx_ranks) = partition_topx_per_window(&peaks, topx, window_da);

    PreparedMs2Spectrum {
        scan_number: ScanNumber(apl.scan_number),
        rt_min: 0.0,
        analyzer,
        frag,
        precursor_mz,
        precursor_charge,
        precursor_neutral_mass,
        precursor_intensity: 0.0,
        inv_k0: None,
        mzs,
        intensities,
        topx_ranks,
    }
}

/// Deisotopes and prepares all MS2 scans in `scans` in parallel across `rayon`.
pub fn prepare_ms2_spectra_parallel(
    scans: &[MsScan],
    params_for_analyzer: impl Fn(MassAnalyzer) -> MsmsAnalyzerParams + Sync,
    tmt_reporter_cutoff_mz: Option<f64>,
) -> Vec<PreparedMs2Spectrum> {
    scans
        .par_iter()
        .filter(|s| s.ms_level == MsLevel::Ms2)
        .map(|scan| {
            let params = params_for_analyzer(scan.analyzer);
            deisotope_ms2_to_peaklist(scan, &params, tmt_reporter_cutoff_mz)
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use mq_core::chem::{ISOTOPE_DIFF, MASS_PROTON};
    use mq_io::MsLevel;

    #[test]
    fn find_first_fitting_mass_obeys_exact_float32_sulphur_shift_truncation_boundary() {
        let m0 = 500.0_f64;
        // Per-peak errors (1 ppm = 0.0005 Da) are smaller than sulphur_tol (~0.0036..0.0109 Da),
        // so sulphur_tol governs the match boundary.
        let tol_1ppm = Tolerance::ppm(1.0);

        // 1. Charge z = 1: IEEE-754 f32 cast rounds UP relative to f64 SULPHUR_SHIFT
        //    (0.010913535952568054 vs 0.010913535600000301)!
        let f64_tol_z1 = SULPHUR_SHIFT / 1.0;
        let f32_tol_z1 = ((SULPHUR_SHIFT / 1.0) as f32) as f64;
        assert!(f32_tol_z1 > f64_tol_z1);
        assert_eq!(sulphur_shift_tolerance(1).to_bits(), f32_tol_z1.to_bits());

        let target_z1 = m0 + ISOTOPE_DIFF;
        // Peak strictly between f64_tol_z1 and f32_tol_z1 MUST match (exact C# parity; naive f64 fails!).
        let m_between_z1 = target_z1 + 0.5 * (f64_tol_z1 + f32_tol_z1);
        assert!((m_between_z1 - target_z1).abs() > f64_tol_z1);
        assert!((m_between_z1 - target_z1).abs() < f32_tol_z1);
        let masses_accept_z1 = [m0, m_between_z1];
        let errors_accept_z1 = [tol_1ppm.abs_da(m0), tol_1ppm.abs_da(m_between_z1)];
        assert_eq!(
            find_first_fitting_mass(&masses_accept_z1, &errors_accept_z1, 0, 1),
            Some(1),
            "peak between f64 and f32 sulphur_tol at z=1 must be accepted like C# Stock MaxQuant"
        );

        // Peak just outside f32_tol_z1 MUST be rejected!
        let m_outside_z1 = target_z1 + f32_tol_z1 + 1e-11;
        let masses_reject_z1 = [m0, m_outside_z1];
        let errors_reject_z1 = [tol_1ppm.abs_da(m0), tol_1ppm.abs_da(m_outside_z1)];
        assert_eq!(
            find_first_fitting_mass(&masses_reject_z1, &errors_reject_z1, 0, 1),
            None
        );

        // 2. Charge z = 3: IEEE-754 f32 cast rounds DOWN relative to f64 (SULPHUR_SHIFT / 3.0)
        //    (0.003637845083051920 vs 0.0036378452000001003)!
        let f64_tol_z3 = SULPHUR_SHIFT / 3.0;
        let f32_tol_z3 = ((SULPHUR_SHIFT / 3.0) as f32) as f64;
        assert!(f32_tol_z3 < f64_tol_z3);
        assert_eq!(sulphur_shift_tolerance(3).to_bits(), f32_tol_z3.to_bits());

        let target_z3 = m0 + ISOTOPE_DIFF / 3.0;
        // Peak strictly between f32_tol_z3 and f64_tol_z3 MUST be rejected (exact C# parity; naive f64 fails!).
        let m_between_z3 = target_z3 + 0.5 * (f32_tol_z3 + f64_tol_z3);
        assert!((m_between_z3 - target_z3).abs() > f32_tol_z3);
        assert!((m_between_z3 - target_z3).abs() < f64_tol_z3);
        let masses_reject_z3 = [m0, m_between_z3];
        let errors_reject_z3 = [tol_1ppm.abs_da(m0), tol_1ppm.abs_da(m_between_z3)];
        assert_eq!(
            find_first_fitting_mass(&masses_reject_z3, &errors_reject_z3, 0, 3),
            None,
            "peak between f32 and f64 sulphur_tol at z=3 must be rejected like C# Stock MaxQuant"
        );

        // Peak just inside f32_tol_z3 MUST match!
        let m_inside_z3 = target_z3 + f32_tol_z3 - 1e-12;
        let masses_accept_z3 = [m0, m_inside_z3];
        let errors_accept_z3 = [tol_1ppm.abs_da(m0), tol_1ppm.abs_da(m_inside_z3)];
        assert_eq!(
            find_first_fitting_mass(&masses_accept_z3, &errors_accept_z3, 0, 3),
            Some(1)
        );
    }

    #[test]
    fn deisotope_ms2_collapses_c13_shifts_z2_to_mh_plus_removes_tmt_and_precursor_and_ranks_topx() {
        // Precursor: z = 3 at m/z 600.3000 -> max_frag_z = 2 when higher_charges = true.
        let precursor_mz = 600.3000_f64;
        let precursor_charge = 3_u8;

        // 1) TMT6plex reporter ions < 136.0 Da (must be removed when cutoff = Some(136.0))
        let tmt_126 = (126.127726, 95_000.0_f32);
        let tmt_131 = (131.138180, 88_000.0_f32);

        // 2) Singly-charged y-ion in [100, 200) Da bin: M0=175.1190, M1=175.1190+ISOTOPE_DIFF
        //    Summed intensity = 4000 + 400 = 4400
        let y1_m0 = (175.1190_f64, 4_000.0_f32);
        let y1_m1 = (175.1190_f64 + ISOTOPE_DIFF, 400.0_f32);

        // Additional peaks in [100, 200) Da bin to verify TopX=3 ranking after TMT exclusion:
        let b1_a = (147.1128_f64, 9_000.0_f32); // rank 0 in [100, 200)
        let b1_b = (158.0924_f64, 1_500.0_f32); // rank 2 in [100, 200)
        let b1_c = (185.1285_f64, 600.0_f32); // rank 3 -> dropped when topx = 3!

        // 3) Doubly-charged fragment envelope (z=2) around m/z 420.2100:
        //    M0 = 420.2100 (int 5000), M1 = 420.2100 + ISOTOPE_DIFF/2 (int 6500 = 1.3x rise <= 1.4x!),
        //    M2 = 420.2100 + ISOTOPE_DIFF (int 2200, monotonic decay).
        //    Should collapse & shift to MH+ = (420.2100 - MASS_PROTON) * 2 + MASS_PROTON = 839.4127235334
        //    with summed intensity = 5000 + 6500 + 2200 = 13700!
        let z2_m0_mz = 420.2100_f64;
        let z2_expected_mh = (z2_m0_mz - MASS_PROTON) * 2.0 + MASS_PROTON;
        let z2_m0 = (z2_m0_mz, 5_000.0_f32);
        let z2_m1 = (z2_m0_mz + ISOTOPE_DIFF / 2.0, 6_500.0_f32);
        let z2_m2 = (z2_m0_mz + ISOTOPE_DIFF, 2_200.0_f32);

        // 4) Residual precursor peaks within ±1.5 Da of 600.3000 (must be removed!)
        let prec_p0 = (600.3000_f64, 120_000.0_f32);
        let prec_p1 = (600.6343_f64, 90_000.0_f32);
        let prec_flank = (601.7500_f64, 30_000.0_f32); // |601.75 - 600.30| = 1.45 <= 1.5 -> removed!

        // 5) Other peaks in [800, 900) Da bin alongside shifted z2_expected_mh (~839.41):
        let y7_a = (812.4150_f64, 20_000.0_f32); // #1 in [800, 900) -> rank 0
                                                 // z2_expected_mh (839.4127, int 13700)   // #2 in [800, 900) -> rank 1
        let y7_b = (875.4620_f64, 7_000.0_f32); // #3 in [800, 900) -> rank 2
        let y7_c = (890.4800_f64, 2_000.0_f32); // #4 in [800, 900) -> dropped (topx = 3)

        let raw_peaks = vec![
            tmt_126, tmt_131, b1_a, b1_b, y1_m0, y1_m1, b1_c, z2_m0, z2_m1, z2_m2, prec_p0,
            prec_p1, prec_flank, y7_a, y7_b, y7_c,
        ];

        let scan = MsScan {
            scan_number: ScanNumber(42),
            ms_level: MsLevel::Ms2,
            rt_min: 18.5,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(precursor_mz),
            precursor_charge: Some(precursor_charge),
            precursor_intensity: 500_000.0,
            isolation_window: Some((599.6, 601.0)),
            inv_k0: Some(0.98),
            mzs: raw_peaks.iter().map(|p| p.0).collect(),
            intensities: raw_peaks.iter().map(|p| p.1).collect(),
        };

        let mut params = MsmsAnalyzerParams::default_ftms();
        params.topx = 3;
        params.window_da = 100.0;

        let prep = deisotope_ms2_to_peaklist(&scan, &params, Some(136.0));

        assert_eq!(prep.scan_number, ScanNumber(42));
        assert_eq!(prep.precursor_charge, 3);
        assert!((prep.precursor_mz - precursor_mz).abs() < 1e-12);
        assert_eq!(prep.inv_k0, Some(0.98));

        // Output m/z must be strictly ascending
        assert!(prep.mzs.windows(2).all(|w| w[0] < w[1]));

        // TMT reporters (< 136 Da) and precursor region (±1.5 Da around 600.3) must be absent
        assert!(prep.mzs.iter().all(|&m| m >= 136.0));
        assert!(prep.mzs.iter().all(|&m| (m - precursor_mz).abs() > 1.5));
        // Raw z=2 peaks around 420.21 must have been moved to ~839.41
        assert!(prep.mzs.iter().all(|&m| (m - 420.21).abs() > 2.0));

        // Expected 6 kept peaks: 3 in [100, 200) and 3 in [800, 900)
        assert_eq!(prep.mzs.len(), 6);
        assert_eq!(prep.intensities.len(), 6);
        assert_eq!(prep.topx_ranks.len(), 6);

        // Bin [100, 200): (147.1128, 9000, rank 0), (158.0924, 1500, rank 2), (175.1190, 4400, rank 1)
        assert!((prep.mzs[0] - 147.1128).abs() < 1e-9);
        assert!((prep.intensities[0] - 9_000.0).abs() < 1e-3);
        assert_eq!(prep.topx_ranks[0], 0);

        assert!((prep.mzs[1] - 158.0924).abs() < 1e-9);
        assert!((prep.intensities[1] - 1_500.0).abs() < 1e-3);
        assert_eq!(prep.topx_ranks[1], 2);

        assert!((prep.mzs[2] - 175.1190).abs() < 1e-9);
        assert!((prep.intensities[2] - 4_400.0).abs() < 1e-3);
        assert_eq!(prep.topx_ranks[2], 1);

        // Bin [800, 900): (812.4150, 20000, rank 0), (z2_expected_mh, 13700, rank 1), (875.4620, 7000, rank 2)
        assert!((prep.mzs[3] - 812.4150).abs() < 1e-9);
        assert!((prep.intensities[3] - 20_000.0).abs() < 1e-3);
        assert_eq!(prep.topx_ranks[3], 0);

        assert!((prep.mzs[4] - z2_expected_mh).abs() < 1e-9);
        assert!((prep.intensities[4] - 13_700.0).abs() < 1e-3);
        assert_eq!(prep.topx_ranks[4], 1);

        assert!((prep.mzs[5] - 875.4620).abs() < 1e-9);
        assert!((prep.intensities[5] - 7_000.0).abs() < 1e-3);
        assert_eq!(prep.topx_ranks[5], 2);
    }

    #[test]
    fn prepared_ms2_from_apl_preserves_predeisotoped_peaks_and_assigns_0based_topx_ranks() {
        let apl = AplSpectrum {
            header: "RawFile: run01 Index: 777 Precursor: 0".to_string(),
            raw_file: Some("run01".to_string()),
            scan_number: 777,
            precursor_mz: 512.2718,
            charge: 2,
            mzs: vec![210.11, 235.14, 260.17, 290.20, 512.28],
            intensities: vec![100.0, 900.0, 400.0, 700.0, 350.0],
        };

        let prep = prepared_ms2_from_apl(&apl, MassAnalyzer::Ftms, FragMethod::Hcd, 3, 100.0);
        assert_eq!(prep.scan_number, ScanNumber(777));
        assert_eq!(prep.precursor_charge, 2);
        assert!((prep.precursor_mz - 512.2718).abs() < 1e-12);
        // .apl peak near precursor_mz (512.28) is preserved because Stock MaxQuant already filtered .apl!
        assert_eq!(prep.mzs, vec![235.14, 260.17, 290.20, 512.28]);
        assert_eq!(prep.topx_ranks, vec![0, 2, 1, 0]);
    }

    #[test]
    fn try_deisotope_ms2_validates_errors_cleanly() {
        let params = MsmsAnalyzerParams::default_ftms();
        let missing_prec = MsScan {
            ms_level: MsLevel::Ms2,
            precursor_mz: None,
            ..MsScan::default()
        };
        assert_eq!(
            try_deisotope_ms2_to_peaklist(&missing_prec, &params, None),
            Err(Ms1Error::MissingPrecursorMz(ScanNumber(1)))
        );

        let mismatch = MsScan {
            ms_level: MsLevel::Ms2,
            precursor_mz: Some(500.0),
            mzs: vec![200.0, 300.0],
            intensities: vec![100.0],
            ..MsScan::default()
        };
        assert_eq!(
            try_deisotope_ms2_to_peaklist(&mismatch, &params, None),
            Err(Ms1Error::PeakLengthMismatch {
                scan: ScanNumber(1),
                mzs_len: 2,
                intensities_len: 1,
            })
        );
    }

    #[test]
    fn deisotope_ms2_shifts_z2_fragment_on_z2_precursor_when_higher_charges_enabled() {
        // On z = 2 precursors (like Stock Scan 7611 & 4961), large y_{L-1}(2+) fragments can retain 2+ charge!
        let z2_frag_m0 = 520.2600_f64;
        let expected_mh_plus = (z2_frag_m0 - MASS_PROTON) * 2.0 + MASS_PROTON;
        let scan = MsScan {
            scan_number: ScanNumber(7611),
            ms_level: MsLevel::Ms2,
            rt_min: 22.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(700.3500),
            precursor_charge: Some(2),
            precursor_intensity: 200_000.0,
            isolation_window: None,
            inv_k0: None,
            mzs: vec![z2_frag_m0, z2_frag_m0 + ISOTOPE_DIFF / 2.0],
            intensities: vec![12_000.0, 6_000.0],
        };
        let params = MsmsAnalyzerParams::default_ftms();
        let prep = deisotope_ms2_to_peaklist(&scan, &params, None);
        assert_eq!(prep.mzs.len(), 1);
        assert!(
            (prep.mzs[0] - expected_mh_plus).abs() < 1e-6,
            "expected z=2 fragment on z=2 precursor to shift to MH+ {expected_mh_plus}, got {}",
            prep.mzs[0]
        );
    }

    #[test]
    fn deisotope_ms2_excluding_reporters_strips_tmt_channels_and_preserves_ack_diagnostic_ion() {
        // Real Scan 9775 pattern: acK* at 126.09124, TMT6-126..131 + C13 132.1415, y1(P) at 116.0707
        let reporters = [
            126.127726, 127.124761, 128.134436, 129.131471, 130.141145, 131.138180,
        ];
        let scan = MsScan {
            scan_number: ScanNumber(9775),
            ms_level: MsLevel::Ms2,
            rt_min: 30.0,
            analyzer: MassAnalyzer::Ftms,
            frag: FragMethod::Hcd,
            is_centroided: true,
            precursor_mz: Some(732.3851),
            precursor_charge: Some(3),
            precursor_intensity: 500_000.0,
            isolation_window: None,
            inv_k0: None,
            mzs: vec![
                116.07066, // y1(P) - preserve
                126.09124, // acK* diagnostic - preserve!
                126.12760, // TMT6-126 - strip
                127.12450, // TMT6-127 - strip
                131.13788, // TMT6-131 - strip
                132.10190, // y1(I/L) - preserve!
                132.14150, // TMT6-131 C13 - strip
                143.11790, // acK immonium - preserve
            ],
            intensities: vec![
                15_000.0, 29_210.0, 335_000.0, 325_000.0, 432_000.0, 18_000.0, 25_000.0, 22_000.0,
            ],
        };
        let mut params = MsmsAnalyzerParams::default_ftms();
        params.topx = 12;
        let prep = deisotope_ms2_excluding_reporters(&scan, &params, &reporters, 0.015);
        assert!(
            prep.mzs.iter().any(|&m| (m - 126.09124).abs() < 1e-4),
            "acK* diagnostic ion 126.09124 must be preserved, got {:?}",
            prep.mzs
        );
        assert!(
            prep.mzs.iter().any(|&m| (m - 116.07066).abs() < 1e-4),
            "low-mass y1(P) 116.07066 must be preserved"
        );
        assert!(
            prep.mzs.iter().any(|&m| (m - 132.10190).abs() < 1e-4),
            "y1(I/L) 132.10190 must be preserved"
        );
        assert!(
            !prep.mzs.iter().any(|&m| (m - 126.12760).abs() < 1e-3),
            "TMT6-126 reporter peak must be excluded, got {:?}",
            prep.mzs
        );
        assert!(
            !prep.mzs.iter().any(|&m| (m - 132.14150).abs() < 1e-3),
            "TMT6-131 C13 peak must be excluded, got {:?}",
            prep.mzs
        );
    }
}
