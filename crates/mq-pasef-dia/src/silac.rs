use mq_ms1::Ms1FeatureMap;

#[derive(Copy, Clone, Debug, PartialEq)]
pub struct SilacPairRatio {
    pub light_intensity: f64,
    pub heavy_intensity: f64,
    pub ratio_h_over_l: f64,
}

#[inline]
pub fn compute_silac_heavy_shift(seq: &[u8], k_shift: f64, r_shift: f64) -> f64 {
    let mut total = 0.0_f64;
    for &b in seq {
        if b == b'K' {
            total += k_shift;
        } else if b == b'R' {
            total += r_shift;
        }
    }
    total
}

pub fn pair_silac_features(
    features: &Ms1FeatureMap,
    light_mz: f64,
    charge: u8,
    rt_min: f64,
    heavy_delta_da: f64,
    ppm_tol: f64,
    rt_tol_min: f64,
) -> Option<SilacPairRatio> {
    if charge == 0 || heavy_delta_da <= 0.0 || light_mz <= 0.0 {
        return None;
    }
    let heavy_mz = light_mz + heavy_delta_da / f64::from(charge);
    let f_light =
        features.find_best_feature(light_mz, Some(charge), rt_min, ppm_tol, rt_tol_min)?;
    let f_heavy = features.find_best_feature(
        heavy_mz,
        Some(charge),
        f_light.rt_apex_min,
        ppm_tol,
        rt_tol_min,
    )?;
    if (f_light.rt_apex_min - f_heavy.rt_apex_min).abs() > rt_tol_min
        || f_light.intensity_sum <= 0.0
        || f_heavy.intensity_sum <= 0.0
    {
        return None;
    }
    Some(SilacPairRatio {
        light_intensity: f_light.intensity_sum,
        heavy_intensity: f_heavy.intensity_sum,
        ratio_h_over_l: f_heavy.intensity_sum / f_light.intensity_sum,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use mq_ms1::Ms1Feature;

    #[test]
    fn silac_heavy_light_feature_pairing_computes_exact_arg10_lys8_ratio() {
        let seq = b"AKPEPR"; // 1 K (+8.0141988), 1 R (+10.0082686) => +18.0224674 Da
        let shift = compute_silac_heavy_shift(seq, 8.014_198_8, 10.008_268_6);
        assert!((shift - 18.022_467_4).abs() < 1e-6);

        let light_mz = 350.2000;
        let heavy_mz = light_mz + shift / 2.0;
        let fmap = Ms1FeatureMap {
            features: vec![
                Ms1Feature {
                    id: 0,
                    monoisotopic_mz: light_mz,
                    neutral_mass: 698.385,
                    charge: 2,
                    rt_apex_min: 18.20,
                    rt_start_min: 18.0,
                    rt_end_min: 18.4,
                    intensity_sum: 2.0e6,
                    intensity_apex: 8.0e5,
                    n_isotopes: 3,
                },
                Ms1Feature {
                    id: 1,
                    monoisotopic_mz: heavy_mz,
                    neutral_mass: 716.408,
                    charge: 2,
                    rt_apex_min: 18.22,
                    rt_start_min: 18.02,
                    rt_end_min: 18.42,
                    intensity_sum: 6.0e6,
                    intensity_apex: 2.4e6,
                    n_isotopes: 3,
                },
            ],
            ..Ms1FeatureMap::default()
        };

        let pair =
            pair_silac_features(&fmap, light_mz, 2, 18.21, shift, 7.0, 0.15).expect("silac pair");
        assert!((pair.ratio_h_over_l - 3.0).abs() < 1e-5);
    }
}
