use std::fs;
use std::path::Path;

use anyhow::{Context, Result};
use rustc_hash::{FxHashMap, FxHashSet};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct SiteComparisonReport {
    pub our_sites: usize,
    pub ref_sites: usize,
    pub site_count_ratio: f64,
    pub our_class_i_sites: usize,
    pub ref_class_i_sites: usize,
    pub class_i_recall_pct: f64,
    pub class_i_precision_pct: f64,
    pub class_i_overlap_pct: f64,
    pub window_15mer_recall_pct: f64,
    pub window_15mer_precision_pct: f64,
    pub window_15mer_f1_pct: f64,
    pub window_15mer_overlap_pct: f64,
    pub window_15mer_jaccard_pct: f64,
    pub window_31mer_overlap_pct: f64,
    pub protein_pos_recall_pct: f64,
    pub protein_pos_precision_pct: f64,
    pub protein_pos_overlap_pct: f64,
    pub protein_pos_jaccard_pct: f64,
    pub shared_sites_for_corr: usize,
    pub score_pearson_r: f64,
    pub loc_prob_pearson_r: f64,
}

#[derive(Clone, Debug)]
struct ParsedSiteRecord {
    coord_key: (String, u32),
    all_coords: Vec<(String, u32)>,
    all_win31: Vec<String>,
    all_win15: Vec<String>,
    loc_prob: f64,
    score: f64,
}

fn normalize_accession(raw: &str) -> String {
    let trimmed = raw.trim();
    let no_con = trimmed.strip_prefix("CON__").unwrap_or(trimmed);
    let parts: Vec<&str> = no_con.split('|').collect();
    if parts.len() >= 3 && (parts[0] == "sp" || parts[0] == "tr") && !parts[1].is_empty() {
        parts[1].to_string()
    } else {
        no_con.to_string()
    }
}

fn extract_center_15mer(win31: &str) -> String {
    let bytes = win31.as_bytes();
    if bytes.len() >= 15 {
        let center = bytes.len() / 2;
        String::from_utf8_lossy(&bytes[(center - 7)..=(center + 7)]).into_owned()
    } else {
        win31.to_string()
    }
}

fn parse_sites_tsv(path: &Path) -> Result<Vec<ParsedSiteRecord>> {
    let content = fs::read_to_string(path)
        .with_context(|| format!("failed to read Sites table {}", path.display()))?;
    let mut lines = content.lines();
    let Some(header_line) = lines.next() else {
        return Ok(Vec::new());
    };

    let headers: Vec<&str> = header_line
        .trim_start_matches('\u{feff}')
        .split('\t')
        .collect();
    let find_col = |names: &[&str]| -> Option<usize> {
        headers.iter().position(|h| {
            let ht = h.trim();
            names.iter().any(|n| ht.eq_ignore_ascii_case(n))
        })
    };

    let col_rev = find_col(&["Reverse"]);
    let col_con = find_col(&["Potential contaminant", "Contaminant"]);
    let col_prots = find_col(&["Proteins"]);
    let col_lead = find_col(&["Protein", "Leading proteins"]);
    let col_pos = find_col(&["Positions within proteins", "Position"]);
    let col_pos_single = find_col(&["Position"]);
    let col_win = find_col(&["Sequence window"]);
    let col_prob = find_col(&["Localization prob"]);
    let col_score = find_col(&["Score"]);

    let mut out = Vec::new();
    for raw_line in lines {
        if raw_line.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = raw_line.split('\t').collect();
        let get = |idx_opt: Option<usize>| -> &str {
            idx_opt
                .and_then(|i| cols.get(i).copied())
                .unwrap_or("")
                .trim()
        };

        if get(col_rev) == "+" || get(col_con) == "+" {
            continue;
        }

        let prots_raw = get(col_prots);
        let lead_raw = get(col_lead);
        let primary_prots_str = if !prots_raw.is_empty() {
            prots_raw
        } else {
            lead_raw
        };
        if primary_prots_str.is_empty() {
            continue;
        }

        let prot_tokens: Vec<&str> = primary_prots_str
            .split(';')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .collect();
        if prot_tokens.is_empty()
            || prot_tokens
                .iter()
                .all(|p| p.starts_with("REV__") || p.starts_with("CON__"))
        {
            continue;
        }

        let pos_raw = get(col_pos);
        let pos_tokens: Vec<u32> = pos_raw
            .split(';')
            .filter_map(|s| s.trim().parse::<u32>().ok())
            .collect();

        let mut all_coords = Vec::new();
        for (p_str, &pos_val) in prot_tokens.iter().zip(pos_tokens.iter()) {
            if !p_str.starts_with("REV__") && !p_str.starts_with("CON__") {
                all_coords.push((normalize_accession(p_str), pos_val));
            }
        }
        if all_coords.is_empty() {
            let lead_acc = lead_raw
                .split(';')
                .map(str::trim)
                .find(|s| !s.is_empty() && !s.starts_with("REV__") && !s.starts_with("CON__"))
                .map(normalize_accession)
                .unwrap_or_else(|| normalize_accession(prot_tokens[0]));
            let fallback_pos = get(col_pos_single)
                .parse::<u32>()
                .ok()
                .or_else(|| pos_tokens.first().copied())
                .unwrap_or(0);
            all_coords.push((lead_acc, fallback_pos));
        }

        let coord_key = all_coords[0].clone();
        let win_field = get(col_win);
        let mut all_win31 = Vec::new();
        let mut all_win15 = Vec::new();
        for token in win_field.split(';') {
            let w31 = token.trim().to_ascii_uppercase();
            if !w31.is_empty() {
                let w15 = extract_center_15mer(&w31);
                if !all_win31.contains(&w31) {
                    all_win31.push(w31);
                }
                if !w15.is_empty() && !all_win15.contains(&w15) {
                    all_win15.push(w15);
                }
            }
        }
        let loc_prob = get(col_prob).parse::<f64>().unwrap_or(0.0);
        let score = get(col_score).parse::<f64>().unwrap_or(0.0);

        out.push(ParsedSiteRecord {
            coord_key,
            all_coords,
            all_win31,
            all_win15,
            loc_prob,
            score,
        });
    }

    Ok(out)
}

fn pearson_r(pairs: &[(f64, f64)]) -> f64 {
    if pairs.len() < 2 {
        return if pairs.len() == 1 { 1.0 } else { 0.0 };
    }
    let n = pairs.len() as f64;
    let mx = pairs.iter().map(|p| p.0).sum::<f64>() / n;
    let my = pairs.iter().map(|p| p.1).sum::<f64>() / n;
    let mut num = 0.0_f64;
    let mut dx2 = 0.0_f64;
    let mut dy2 = 0.0_f64;
    for &(x, y) in pairs {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    let denom = (dx2 * dy2).sqrt();
    if denom <= 1e-15 {
        1.0
    } else {
        (num / denom).clamp(-1.0, 1.0)
    }
}

fn paralog_aware_window_metrics(
    ours: &[&ParsedSiteRecord],
    refs: &[&ParsedSiteRecord],
    use_w15: bool,
) -> (f64, f64, f64, f64, f64) {
    if ours.is_empty() && refs.is_empty() {
        return (100.0, 100.0, 100.0, 100.0, 100.0);
    }
    let mut our_pool: FxHashSet<&str> = FxHashSet::default();
    for r in ours {
        let list = if use_w15 { &r.all_win15 } else { &r.all_win31 };
        for w in list {
            our_pool.insert(w.as_str());
        }
    }
    let mut ref_pool: FxHashSet<&str> = FxHashSet::default();
    for r in refs {
        let list = if use_w15 { &r.all_win15 } else { &r.all_win31 };
        for w in list {
            ref_pool.insert(w.as_str());
        }
    }
    let our_hit = ours
        .iter()
        .filter(|r| {
            let list = if use_w15 { &r.all_win15 } else { &r.all_win31 };
            list.iter().any(|w| ref_pool.contains(w.as_str()))
        })
        .count();
    let ref_hit = refs
        .iter()
        .filter(|r| {
            let list = if use_w15 { &r.all_win15 } else { &r.all_win31 };
            list.iter().any(|w| our_pool.contains(w.as_str()))
        })
        .count();
    let inter = our_hit.min(ref_hit) as f64;
    let recall = if refs.is_empty() {
        0.0
    } else {
        100.0 * (ref_hit as f64) / (refs.len() as f64)
    };
    let precision = if ours.is_empty() {
        0.0
    } else {
        100.0 * (our_hit as f64) / (ours.len() as f64)
    };
    let f1 = if precision + recall <= 0.0 {
        0.0
    } else {
        2.0 * precision * recall / (precision + recall)
    };
    let min_sz = ours.len().min(refs.len());
    let overlap = if min_sz == 0 {
        0.0
    } else {
        100.0 * inter / (min_sz as f64)
    };
    let union_sz = ours.len() + refs.len() - (inter as usize);
    let jaccard = if union_sz == 0 {
        0.0
    } else {
        100.0 * inter / (union_sz as f64)
    };
    (recall, precision, f1, overlap, jaccard)
}

pub fn compare_sites_files(our_path: &Path, ref_path: &Path) -> Result<SiteComparisonReport> {
    let ours = parse_sites_tsv(our_path)?;
    let refs = parse_sites_tsv(ref_path)?;

    let our_sites = ours.len();
    let ref_sites = refs.len();
    let site_count_ratio = if ref_sites == 0 {
        0.0
    } else {
        (our_sites as f64) / (ref_sites as f64)
    };

    let our_refs_all: Vec<&ParsedSiteRecord> = ours.iter().collect();
    let ref_refs_all: Vec<&ParsedSiteRecord> = refs.iter().collect();
    let (w15_recall, w15_precision, w15_f1, w15_overlap, w15_jaccard) =
        paralog_aware_window_metrics(&our_refs_all, &ref_refs_all, true);
    let (_, _, _, w31_overlap, _) =
        paralog_aware_window_metrics(&our_refs_all, &ref_refs_all, false);

    let our_class_i_rows: Vec<&ParsedSiteRecord> =
        ours.iter().filter(|r| r.loc_prob >= 0.75).collect();
    let ref_class_i_rows: Vec<&ParsedSiteRecord> =
        refs.iter().filter(|r| r.loc_prob >= 0.75).collect();
    let our_class_i_sites = our_class_i_rows.len();
    let ref_class_i_sites = ref_class_i_rows.len();
    let (class_i_recall_pct, class_i_precision_pct, _, class_i_overlap_pct, _) =
        paralog_aware_window_metrics(&our_class_i_rows, &ref_class_i_rows, true);

    // Coordinate comparison (counting a match if primary coord matches OR any shared paralog coord matches)
    let mut ref_all_coords: FxHashSet<&(String, u32)> = FxHashSet::default();
    for r in &refs {
        for c in &r.all_coords {
            ref_all_coords.insert(c);
        }
    }
    let mut our_all_coords: FxHashSet<&(String, u32)> = FxHashSet::default();
    for r in &ours {
        for c in &r.all_coords {
            our_all_coords.insert(c);
        }
    }
    let our_matched_by_coord = ours
        .iter()
        .filter(|r| r.all_coords.iter().any(|c| ref_all_coords.contains(c)))
        .count();
    let ref_matched_by_coord = refs
        .iter()
        .filter(|r| r.all_coords.iter().any(|c| our_all_coords.contains(c)))
        .count();
    let inter_coord = our_matched_by_coord.min(ref_matched_by_coord) as f64;
    let protein_pos_recall_pct = if ref_sites == 0 {
        0.0
    } else {
        100.0 * (ref_matched_by_coord as f64) / (ref_sites as f64)
    };
    let protein_pos_precision_pct = if our_sites == 0 {
        0.0
    } else {
        100.0 * (our_matched_by_coord as f64) / (our_sites as f64)
    };
    let min_rows = our_sites.min(ref_sites);
    let protein_pos_overlap_pct = if min_rows == 0 {
        0.0
    } else {
        100.0 * inter_coord / (min_rows as f64)
    };
    let union_rows = our_sites + ref_sites - (inter_coord as usize);
    let protein_pos_jaccard_pct = if union_rows == 0 {
        0.0
    } else {
        100.0 * inter_coord / (union_rows as f64)
    };

    // Shared-site Score and Localization-prob Pearson correlations (matched by any shared paralog 15-mer window)
    let mut ref_by_w15: FxHashMap<&str, (f64, f64)> = FxHashMap::default();
    for r in &refs {
        for w in &r.all_win15 {
            ref_by_w15
                .entry(w.as_str())
                .and_modify(|cur| {
                    if r.score > cur.0 {
                        *cur = (r.score, r.loc_prob);
                    }
                })
                .or_insert((r.score, r.loc_prob));
        }
        let _ = &r.coord_key;
    }
    let mut score_pairs = Vec::new();
    let mut prob_pairs = Vec::new();
    for o in &ours {
        if let Some(&(rs, rp)) = o.all_win15.iter().find_map(|w| ref_by_w15.get(w.as_str())) {
            score_pairs.push((o.score, rs));
            prob_pairs.push((o.loc_prob, rp));
        }
    }

    Ok(SiteComparisonReport {
        our_sites,
        ref_sites,
        site_count_ratio,
        our_class_i_sites,
        ref_class_i_sites,
        class_i_recall_pct,
        class_i_precision_pct,
        class_i_overlap_pct,
        window_15mer_recall_pct: w15_recall,
        window_15mer_precision_pct: w15_precision,
        window_15mer_f1_pct: w15_f1,
        window_15mer_overlap_pct: w15_overlap,
        window_15mer_jaccard_pct: w15_jaccard,
        window_31mer_overlap_pct: w31_overlap,
        protein_pos_recall_pct,
        protein_pos_precision_pct,
        protein_pos_overlap_pct,
        protein_pos_jaccard_pct,
        shared_sites_for_corr: score_pairs.len(),
        score_pearson_r: pearson_r(&score_pairs),
        loc_prob_pearson_r: pearson_r(&prob_pairs),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::path::PathBuf;

    #[test]
    fn compare_sites_files_matches_paralog_sequence_windows_regardless_of_paralog_ordering() {
        let dir = std::env::temp_dir().join("mq_compare_paralog_test");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("mkdir");
        let ours_p = dir.join("ours.txt");
        let refs_p = dir.join("refs.txt");

        // Same Histone H2B K48ac site (_VLK(ac)QVHPDTGISSK_) with paralogs ordered O60814;Q96A08 vs Q96A08;O60814
        let header = "Proteins\tPositions within proteins\tProtein\tPosition\tSequence window\tLocalization prob\tScore\tReverse\tPotential contaminant\n";
        fs::write(
            &ours_p,
            format!(
                "{header}O60814;Q96A08\t47;48\tO60814\t47\t________VYVYKVLKQVHPDTG________;________IYIYKVLKQVHPDTG________\t1\t166.24\t\t\n"
            ),
        )
        .expect("write ours");
        fs::write(
            &refs_p,
            format!(
                "{header}Q96A08;O60814\t48;47\tQ96A08\t48\t________IYIYKVLKQVHPDTG________;________VYVYKVLKQVHPDTG________\t1\t166.45\t\t\n"
            ),
        )
        .expect("write refs");

        let rep = compare_sites_files(&ours_p, &refs_p).expect("compare");
        assert_eq!(rep.our_sites, 1);
        assert_eq!(rep.ref_sites, 1);
        assert!(
            (rep.window_15mer_overlap_pct - 100.0).abs() < 1e-6,
            "paralog-reordered Histone H2B site must achieve 100% 15-mer overlap, got {}",
            rep.window_15mer_overlap_pct
        );
        assert!((rep.class_i_overlap_pct - 100.0).abs() < 1e-6);
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn compare_sites_reports_bidirectional_recall_precision_and_f1_metrics() {
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../target")
            .join(format!("mq_compare_bidir_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("mkdir");
        let ours_p = dir.join("ours.txt");
        let refs_p = dir.join("refs.txt");

        let header = "Proteins\tPositions within proteins\tProtein\tPosition\tSequence window\tLocalization prob\tScore\tReverse\tPotential contaminant\n";
        // Ours has 2 sites (A and B); Ref has 4 sites (A, B, C, D) -> Precision = 100%, Recall = 50%, F1 = 66.6667%
        fs::write(
            &ours_p,
            format!(
                "{header}P00001\t10\tP00001\t10\t_______AAAAAAA_K_AAAAAAA_______\t0.99\t150.0\t\t\n\
                 P00002\t20\tP00002\t20\t_______BBBBBBB_K_BBBBBBB_______\t0.95\t120.0\t\t\n"
            ),
        )
        .expect("ours");
        fs::write(
            &refs_p,
            format!(
                "{header}P00001\t10\tP00001\t10\t_______AAAAAAA_K_AAAAAAA_______\t0.99\t148.0\t\t\n\
                 P00002\t20\tP00002\t20\t_______BBBBBBB_K_BBBBBBB_______\t0.95\t118.0\t\t\n\
                 P00003\t30\tP00003\t30\t_______CCCCCCC_K_CCCCCCC_______\t0.90\t90.0\t\t\n\
                 P00004\t40\tP00004\t40\t_______DDDDDDD_K_DDDDDDD_______\t0.88\t85.0\t\t\n"
            ),
        )
        .expect("refs");

        let rep = compare_sites_files(&ours_p, &refs_p).expect("compare");
        assert!((rep.window_15mer_precision_pct - 100.0).abs() < 1e-6);
        assert!((rep.window_15mer_recall_pct - 50.0).abs() < 1e-6);
        assert!((rep.window_15mer_f1_pct - 66.666_666_666_7).abs() < 1e-4);
        assert!((rep.protein_pos_precision_pct - 100.0).abs() < 1e-6);
        assert!((rep.protein_pos_recall_pct - 50.0).abs() < 1e-6);
        assert!((rep.class_i_precision_pct - 100.0).abs() < 1e-6);
        assert!((rep.class_i_recall_pct - 50.0).abs() < 1e-6);
        let _ = fs::remove_dir_all(&dir);
    }
}
