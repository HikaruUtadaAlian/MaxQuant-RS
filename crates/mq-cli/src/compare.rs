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
    pub class_i_overlap_pct: f64,
    pub window_15mer_recall_pct: f64,
    pub window_15mer_overlap_pct: f64,
    pub window_15mer_jaccard_pct: f64,
    pub window_31mer_overlap_pct: f64,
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
    win31: String,
    win15: String,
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
        let win31 = win_field
            .split(';')
            .next()
            .unwrap_or("")
            .trim()
            .to_ascii_uppercase();
        let win15 = extract_center_15mer(&win31);
        let loc_prob = get(col_prob).parse::<f64>().unwrap_or(0.0);
        let score = get(col_score).parse::<f64>().unwrap_or(0.0);

        out.push(ParsedSiteRecord {
            coord_key,
            all_coords,
            win31,
            win15,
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

fn set_metrics<T: Eq + std::hash::Hash>(a: &FxHashSet<T>, b: &FxHashSet<T>) -> (f64, f64, f64) {
    if a.is_empty() && b.is_empty() {
        return (100.0, 100.0, 100.0);
    }
    let inter = a.intersection(b).count() as f64;
    let recall = if b.is_empty() {
        0.0
    } else {
        100.0 * inter / (b.len() as f64)
    };
    let min_sz = a.len().min(b.len());
    let overlap = if min_sz == 0 {
        0.0
    } else {
        100.0 * inter / (min_sz as f64)
    };
    let union_sz = a.len() + b.len() - (inter as usize);
    let jaccard = if union_sz == 0 {
        0.0
    } else {
        100.0 * inter / (union_sz as f64)
    };
    (recall, overlap, jaccard)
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

    let our_w15: FxHashSet<&str> = ours
        .iter()
        .map(|r| r.win15.as_str())
        .filter(|w| !w.is_empty())
        .collect();
    let ref_w15: FxHashSet<&str> = refs
        .iter()
        .map(|r| r.win15.as_str())
        .filter(|w| !w.is_empty())
        .collect();
    let (w15_recall, w15_overlap, w15_jaccard) = set_metrics(&our_w15, &ref_w15);

    let our_w31: FxHashSet<&str> = ours
        .iter()
        .map(|r| r.win31.as_str())
        .filter(|w| !w.is_empty())
        .collect();
    let ref_w31: FxHashSet<&str> = refs
        .iter()
        .map(|r| r.win31.as_str())
        .filter(|w| !w.is_empty())
        .collect();
    let (_, w31_overlap, _) = set_metrics(&our_w31, &ref_w31);

    let our_class_i_w15: FxHashSet<&str> = ours
        .iter()
        .filter(|r| r.loc_prob >= 0.75 && !r.win15.is_empty())
        .map(|r| r.win15.as_str())
        .collect();
    let ref_class_i_w15: FxHashSet<&str> = refs
        .iter()
        .filter(|r| r.loc_prob >= 0.75 && !r.win15.is_empty())
        .map(|r| r.win15.as_str())
        .collect();
    let our_class_i_sites = ours.iter().filter(|r| r.loc_prob >= 0.75).count();
    let ref_class_i_sites = refs.iter().filter(|r| r.loc_prob >= 0.75).count();
    let (_, class_i_overlap_pct, _) = set_metrics(&our_class_i_w15, &ref_class_i_w15);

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

    // Shared-site Score and Localization-prob Pearson correlations (matched by 15-mer window or primary coord)
    let mut ref_by_w15: FxHashMap<&str, (f64, f64)> = FxHashMap::default();
    for r in &refs {
        if !r.win15.is_empty() {
            ref_by_w15
                .entry(r.win15.as_str())
                .and_modify(|cur| {
                    if r.score > cur.0 {
                        *cur = (r.score, r.loc_prob);
                    }
                })
                .or_insert((r.score, r.loc_prob));
        } else {
            let _ = &r.coord_key;
        }
    }
    let mut score_pairs = Vec::new();
    let mut prob_pairs = Vec::new();
    for o in &ours {
        if let Some(&(rs, rp)) = ref_by_w15.get(o.win15.as_str()) {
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
        class_i_overlap_pct,
        window_15mer_recall_pct: w15_recall,
        window_15mer_overlap_pct: w15_overlap,
        window_15mer_jaccard_pct: w15_jaccard,
        window_31mer_overlap_pct: w31_overlap,
        protein_pos_overlap_pct,
        protein_pos_jaccard_pct,
        shared_sites_for_corr: score_pairs.len(),
        score_pearson_r: pearson_r(&score_pairs),
        loc_prob_pearson_r: pearson_r(&prob_pairs),
    })
}
