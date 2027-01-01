use mq_core::chem::{mz_to_neutral_mass, neutral_mass_to_mz, ISOTOPE_DIFF};
use mq_core::{MsmsAnalyzerParams, ScanNumber, Tolerance};
use mq_io::{FragMethod, MassAnalyzer, MsLevel, MsScan, RawRun};
use mq_ms1::{deisotope_ms2_to_peaklist, detect_ms1_features_3d, CalPoint, MassRecalibrator};

#[test]
fn end_to_end_ms1_3d_refinement_second_peptide_recalibration_and_ms2_deisotoping_flow() {
    // Simulate a systematic +6.8 ppm + nonlinear RT/m/z drifted Orbitrap TMT6plex LC-MS/MS run
    let drift_ppm =
        |mz: f64, rt: f64| -> f64 { 6.8 + 1.9 * (rt / 12.0).sin() + 1.2 * ((mz - 600.0) / 400.0) };

    // True neutral masses of Primary Peptide P1 (z=3) and Co-Isolated Second Peptide P2 (z=2)
    // Both have realistic tryptic peptide mass defects passing Stock `IsSuitableMass` (`|deficit| < 0.25`).
    let p1_true_neutral = 1798.8912_f64; // true z=3 m/z ≈ 600.6377
    let p2_true_neutral = 1198.6254_f64; // true z=2 m/z ≈ 600.3200 (-0.32 Th inside ±0.7 Th!)
    let p1_true_mz = neutral_mass_to_mz(p1_true_neutral, 3);
    let p2_true_mz = neutral_mass_to_mz(p2_true_neutral, 2);

    let mut scans = Vec::new();
    let mut scan_id = 1_u32;

    // 7 MS1 scans spanning RT = 24.7 ..= 25.3 min around MS2 trigger at 25.02 min
    for k in 0..7 {
        let rt = 24.7 + f64::from(k) * 0.1;
        let obs_p1 = p1_true_mz * (1.0 + drift_ppm(p1_true_mz, rt) * 1e-6);
        let obs_p2 = p2_true_mz * (1.0 + drift_ppm(p2_true_mz, rt) * 1e-6);

        let dt = (rt - 25.0) / 0.18;
        let w = (-0.5 * dt * dt).exp() as f32;

        let mut peaks = [
            (obs_p1, 90_000.0 * w),
            (obs_p1 + ISOTOPE_DIFF / 3.0, 88_000.0 * w),
            (obs_p1 + 2.0 * ISOTOPE_DIFF / 3.0, 42_000.0 * w),
            (obs_p2, 28_000.0 * w),
            (obs_p2 + ISOTOPE_DIFF / 2.0, 18_000.0 * w),
            (obs_p2 + 2.0 * ISOTOPE_DIFF / 2.0, 6_000.0 * w),
        ];
        peaks.sort_by(|a, b| a.0.total_cmp(&b.0));

        scans.push(MsScan {
            scan_number: ScanNumber(scan_id),
            ms_level: MsLevel::Ms1,
            rt_min: rt,
            analyzer: MassAnalyzer::Ftms,
            is_centroided: true,
            mzs: peaks.iter().map(|p| p.0).collect(),
            intensities: peaks.iter().map(|p| p.1).collect(),
            ..MsScan::default()
        });
        scan_id += 1;
    }

    // Chimeric TMT6plex MS2 scan triggered on P1 (with +4 ppm extra trigger error on top of instrument drift)
    let ms2_rt = 25.02_f64;
    let p1_obs_at_ms2 = p1_true_mz * (1.0 + drift_ppm(p1_true_mz, ms2_rt) * 1e-6);
    let trigger_mz = p1_obs_at_ms2 * (1.0 + 4.0 * 1e-6);

    // Fragment ions: TMT reporters (126..131), P1 fragment (265.13, z=1, >= 250 Da) + P1 fragment (410.22, z=2 -> MH+ ~819.43),
    // and P2 fragment (332.18, z=1)
    let z2_frag_mz = 410.2200_f64;
    let ms2_scan = MsScan {
        scan_number: ScanNumber(scan_id),
        ms_level: MsLevel::Ms2,
        rt_min: ms2_rt,
        analyzer: MassAnalyzer::Ftms,
        frag: FragMethod::Hcd,
        is_centroided: true,
        precursor_mz: Some(trigger_mz),
        isolation_target_mz: None,
        precursor_charge: Some(3),
        precursor_intensity: 50_000.0,
        isolation_window: Some((trigger_mz - 0.7, trigger_mz + 0.7)),
        inv_k0: None,
        mzs: vec![
            126.127726,
            127.124761,
            265.1300,
            265.1300 + ISOTOPE_DIFF,
            332.1800,
            z2_frag_mz,
            z2_frag_mz + ISOTOPE_DIFF / 2.0,
            trigger_mz,
        ],
        intensities: vec![
            150_000.0, 140_000.0, 12_000.0, 1_800.0, 9_500.0, 15_000.0, 8_000.0, 75_000.0,
        ],
    };
    scans.push(ms2_scan.clone());

    let run = RawRun {
        name: "chimeric_tmt_run".to_string(),
        scans,
        ms1_peak_bounds: Vec::new(),
    };

    // Stage A: 3D MS1 feature detection + precursor refinement + Second-Peptide discovery
    let fmap = detect_ms1_features_3d(&run, 7.0);
    assert_eq!(fmap.features.len(), 2);

    let (refined_p1, sec_peps) = fmap.refine_and_find_second_peptides(&ms2_scan, None);
    let (p1_refined_obs_mz, p1_z, _p1_int) = refined_p1.expect("primary precursor refined");
    assert_eq!(p1_z, 3);
    assert_eq!(sec_peps.len(), 1);
    let (p2_obs_mz, p2_z, p2_int) = sec_peps[0];
    assert_eq!(p2_z, 2);

    // Stage B: Fit 2D MassRecalibrator across 80 First-Search calibration hits from the same drift curve
    let mut cal_points = Vec::with_capacity(80);
    for i in 0..80_usize {
        let rt = 10.0 + (i as f64) * 0.4;
        let theo = 400.0 + ((i * 53) % 61) as f64 * 10.0;
        let obs = theo * (1.0 + drift_ppm(theo, rt) * 1e-6);
        cal_points.push(CalPoint {
            obs_mz: obs,
            theo_mz: theo,
            rt_min: rt,
            weight: 100.0,
        });
    }
    let recal = MassRecalibrator::fit(&cal_points);

    // Recalibrate both P1 and co-isolated Second Peptide P2 -> both must recover true neutral mass within 0.35 ppm!
    let p1_recal_mz = recal.recalibrate_mz(p1_refined_obs_mz, ms2_rt);
    let p2_recal_mz = recal.recalibrate_mz(p2_obs_mz, ms2_rt);
    let p1_ppm_err =
        ((mz_to_neutral_mass(p1_recal_mz, p1_z) - p1_true_neutral) / p1_true_neutral).abs() * 1e6;
    let p2_ppm_err =
        ((mz_to_neutral_mass(p2_recal_mz, p2_z) - p2_true_neutral) / p2_true_neutral).abs() * 1e6;
    assert!(
        p1_ppm_err < 0.35 && p2_ppm_err < 0.35,
        "expected recalibrated P1 & P2 within 0.35 ppm, got p1={p1_ppm_err:.4} ppm, p2={p2_ppm_err:.4} ppm"
    );

    // Stage C: Prepare TMT MS2 peaklist (`RemovePrecursor` runs on ETD `[4993, 5030]`) and subtract P1 matched peaks for Second-Peptide search!
    let mut etd_ms2_scan = ms2_scan.clone();
    etd_ms2_scan.frag = FragMethod::Etd;
    let params = MsmsAnalyzerParams::default_ftms();
    let prep_p1 = deisotope_ms2_to_peaklist(&etd_ms2_scan, &params, Some(136.0)).with_precursor(
        p1_recal_mz,
        p1_z,
        ms2_scan.precursor_intensity,
    );
    let z2_frag_mh_plus =
        (z2_frag_mz - mq_core::chem::MASS_PROTON) * 2.0 + mq_core::chem::MASS_PROTON;
    assert_eq!(prep_p1.mzs.len(), 3); // 265.13, 332.18, and MH+-shifted z2_frag_mz (819.4327)
    assert!((prep_p1.mzs[2] - z2_frag_mh_plus).abs() < 2e-4);

    let prep_p2 = prep_p1
        .without_matched_peaks(
            &[265.1300, z2_frag_mh_plus],
            Tolerance::ppm(20.0),
            params.topx,
            params.window_da,
        )
        .with_precursor(p2_recal_mz, p2_z, p2_int);
    assert_eq!(prep_p2.mzs.len(), 1);
    assert!((prep_p2.mzs[0] - 332.1800).abs() < 1e-6);
    assert_eq!(prep_p2.topx_ranks, vec![0]);
    assert_eq!(prep_p2.precursor_charge, 2);
}
