use std::fs;
use std::path::Path;

use regex::Regex;
use rustc_hash::FxHashSet;
use serde::{Deserialize, Serialize};

use crate::error::CoreError;
use crate::mqpar::{FastaFileConfig, MqPar};
use crate::types::ProteinId;

/// Built-in core MaxQuant contaminant proteins (`CON__` prefix).
const BUILTIN_CONTAMINANTS: &[(&str, &str, &str, &str)] = &[
    (
        "CON__P00761",
        "TRYP",
        "CON__P00761 sp|P00761|TRYP_PIG Trypsin OS=Sus scrofa GN=TRYP",
        "FPTDDDDKIVGGYTCAANSIPYQVSLNSGSHFCGGSLINSQWVVSAAHCYKSRIQVRLGEHNIDVLEGNEQFINAAKIITHPNFNGNTLDNDIMLIKLSSPATLNSRVATVSLPRSCAAAGTECLISGWGNTKSSGSSYPSLLQCLKAPVLSDSSCKSSYPGQITGNMICVGFLEGGKDSCQGDSGGPVVCNGQLQGIVSWGYGCAQKNKPGVYTKVCNYVNWIQQTIAAN",
    ),
    (
        "CON__P02769",
        "ALB",
        "CON__P02769 sp|P02769|ALBU_BOVIN Albumin OS=Bos taurus GN=ALB",
        "MKWVTFISLLLLFSSAYSRGVFRRDTHKSEIAHRFKDLGEEHFKGLVLIAFSQYLQQCPFDEHVKLVNELTEFAKTCVADESHAGCEKSLHTLFGDELCKVASLRETYGDMADCCEKQEPERNECFLSHKDDSPDLPKLKPDPNTLCDEFKADEKKFWGKYLYEIARRHPYFYAPELLYYANKYNGVFQECCQAEDKGACLLPKIETMREKVLASSARQRLRCASIQKFGERALKAWSVARLSQKFPKAEFVEVTKLVTDLTKVHKECCHGDLLECADDRADLAKYICDNQDTISSKLKECCDKPLLEKSHCIAEVEKDAIPENLPPLTADFAEDKDVCKNYQEAKDAFLGSFLYEYSRRHPEYAVSVLLRLAKEYEATLEECCAKDDPHACYSTVFDKLKHLVDEPQNLIKQNCDQFEKLGEYGFQNALIVRYTRKVPQVSTPTLVEVSRSLGKVGTRCCTKPESERMPCTEDYLSLILNRLCVLHEKTPVSEKVTKCCTESLVNRRPCFSALTPDETYVPKAFDEKLFTFHADICTLPDTEKQIKKQTALVELLKHKPKATEEQLKTVMENFVAFVDKCCAADDKEACFAVEGPKLVVSTQTALA",
    ),
    (
        "CON__P04264",
        "KRT1",
        "CON__P04264 sp|P04264|K2C1_HUMAN Keratin, type II cytoskeletal 1 OS=Homo sapiens GN=KRT1",
        "MSRQFSSRSGYRSGGGFSSGSAGIINYQRRTTSSSTRRSGGGGGRFSSCGGGGGSFGAGGGFGSRSLVNLGGSKSISISVARGGGRGSGFGGGYGGGGFGGGGFGGGGFGGGGIGGGGFGGFGSGGGGFGGGGFGGGGYGGGYGPVCPPGGIQEVTINQSLLQPLNVEIDPEIQKVKSREREQIKSLNNQFASFIDKVRFLEQQNQVLQTKWELLQQVDTSTRTHNLEPYFESFINNLRRRVDQLKSDQSRLDSELKNMQDMVEDYRNKYEDEINKRTNAENEFVTIKKDVDGAYMTKVDLQAKLDNLQQEIDFLTALYQAELSQMQTQISETNVILSMDNNRSLDLDSIIAEVKAQNEDIAQKSSK",
    ),
    (
        "CON__P35527",
        "KRT9",
        "CON__P35527 sp|P35527|K1C9_HUMAN Keratin, type I cytoskeletal 9 OS=Homo sapiens GN=KRT9",
        "MSCRQFSSSYLSRSGGGGGGGLGSGGSIRSSYSRFSSSGGGGGGGRFSSSSGYGGGSSRVCGRGGGGSFGYSYGGGSGGGFSASSLGGGFGGGSRGFGGASGGGYSSSGGFGGGFGGGSGGGFGGGYGSGFGGFGGFGGGAGGGDGGILTANEKSTMQELNSRLASYLDKVQALEEANNDLENKIQDWYDKKGPAAIQKNYSPYYNTIDDLKDQIVDLTVGNNKTLLDIDNTRMTLDDFRIKFEMEQNLRQGVDADINGLRQVLDNLTMEKSDLEMQYETLQEELMALKKNHKEEMSQLTGQNSGDVNVEINVAPGKDLTKTLNDMRQEYEQLIAKNRKDIENQYETQITQIEHEVSSSGQEVQSSAKEVTQLRHGVQELEIELQSQLSKKAALEKSLEDTKNRYCGQLQMIQEQISNLEAQITDVRQEIECQNQEYSLLLSIKMRLEKEIETYHNLLEGGQEDFESSGAGKIGLGGRGGSGGSYGRGSRGGSGGSYGGGGSGGGYGGGSGSRGGSGGSYGGGSGSGGGSGGGYGGGSGGGHSGGSGGGHSGGSGGNYGGGSGSGGGSGGGYGGGSGSRGGSGGSHGGGSGFGGESGGSYGGGEEASGSGGGYGGGSGKSSHS",
    ),
    (
        "CON__P13645",
        "KRT10",
        "CON__P13645 sp|P13645|K1C10_HUMAN Keratin, type I cytoskeletal 10 OS=Homo sapiens GN=KRT10",
        "MSVRSSSYRSGGGFSSGSAGIINYQRRTSSSTRRSGGGGGRFSSCGGGGGSFGAGGGFGSRSLVNLGGSKSISISVARGGGRGSGFGGGYGGGGFGGGGFGGGGFGGGGIGGGGFGGFGSGGGGFGGGGFGGGGYGGGSSGGGSSGGGYGGGSSSGGHKSSSSGSVGESSSKGPRY",
    ),
];

/// Reverses `seq` and shifts each special cleavage amino acid (e.g. `b"KR"`) one position
/// toward index `0`, matching Stock MaxQuant `DecoyStrategyRevert("KR").ProcessProtein(seq, false)`.
pub fn revert_protein_kr(seq: &[u8], special_aas: &[u8]) -> Vec<u8> {
    let mut rev: Vec<u8> = seq.iter().copied().rev().collect();
    if special_aas.is_empty() {
        return rev;
    }
    for i in 1..rev.len() {
        if special_aas.contains(&rev[i]) {
            rev.swap(i, i - 1);
        }
    }
    rev
}

/// Metadata for a single protein stored inside `ProteinArena`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ProteinMeta {
    pub id: ProteinId,
    pub accession: String,
    pub gene_name: Option<String>,
    pub header: String,
    pub offset: u32,
    pub len: u32,
    pub is_decoy: bool,
    pub is_contaminant: bool,
}

/// Flat contiguous byte arena storing all target, contaminant (`CON__`),
/// and reverted decoy (`REV__`) protein sequences.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct ProteinArena {
    pub proteins: Vec<ProteinMeta>,
    pub seq_bytes: Vec<u8>,
}

impl ProteinArena {
    pub fn from_fasta_str(
        fasta_text: &str,
        identifier_parse_rule: Option<&str>,
        include_contaminants: bool,
        decoy_special_aas: Option<&[u8]>,
    ) -> Result<Self, CoreError> {
        let id_regex = compile_optional_rule(identifier_parse_rule)?;
        let mut arena = Self::default();
        let mut seen_accessions = FxHashSet::default();

        arena.append_fasta_records(fasta_text, id_regex.as_ref(), &mut seen_accessions)?;
        arena.finalize_contaminants_and_decoys(
            include_contaminants,
            decoy_special_aas,
            &mut seen_accessions,
        );

        Ok(arena)
    }

    pub fn from_fasta_files<P: AsRef<Path>>(
        paths: &[P],
        identifier_parse_rule: Option<&str>,
        include_contaminants: bool,
        decoy_special_aas: Option<&[u8]>,
    ) -> Result<Self, CoreError> {
        let id_regex = compile_optional_rule(identifier_parse_rule)?;
        let mut arena = Self::default();
        let mut seen_accessions = FxHashSet::default();

        for path_ref in paths {
            let path = path_ref.as_ref();
            let content = fs::read_to_string(path).map_err(|source| CoreError::Io {
                path: Some(path.to_path_buf()),
                source,
            })?;
            arena.append_fasta_records(&content, id_regex.as_ref(), &mut seen_accessions)?;
        }

        arena.finalize_contaminants_and_decoys(
            include_contaminants,
            decoy_special_aas,
            &mut seen_accessions,
        );

        Ok(arena)
    }

    pub fn from_fasta_configs(
        configs: &[FastaFileConfig],
        include_contaminants: bool,
        decoy_special_aas: Option<&[u8]>,
    ) -> Result<Self, CoreError> {
        Self::from_fasta_configs_with_contaminants_path(
            configs,
            include_contaminants,
            None,
            decoy_special_aas,
        )
    }

    pub fn from_fasta_configs_with_contaminants_path(
        configs: &[FastaFileConfig],
        include_contaminants: bool,
        contaminants_fasta_path: Option<&Path>,
        decoy_special_aas: Option<&[u8]>,
    ) -> Result<Self, CoreError> {
        let mut arena = Self::default();
        let mut seen_accessions = FxHashSet::default();

        for cfg in configs {
            let rule_opt = if cfg.identifier_parse_rule.trim().is_empty() {
                None
            } else {
                Some(cfg.identifier_parse_rule.as_str())
            };
            let id_regex = compile_optional_rule(rule_opt)?;
            let content = fs::read_to_string(&cfg.path).map_err(|source| CoreError::Io {
                path: Some(cfg.path.clone()),
                source,
            })?;
            arena.append_fasta_records(&content, id_regex.as_ref(), &mut seen_accessions)?;
        }

        if include_contaminants {
            if let Some(cpath) = contaminants_fasta_path {
                if cpath.is_file() {
                    if let Ok(c_text) = fs::read_to_string(cpath) {
                        arena.append_contaminant_fasta_str(&c_text, &mut seen_accessions);
                    }
                }
            }
        }

        arena.finalize_contaminants_and_decoys(
            include_contaminants,
            decoy_special_aas,
            &mut seen_accessions,
        );

        Ok(arena)
    }

    pub fn from_mqpar(mqpar: &MqPar) -> Result<Self, CoreError> {
        let decoy_aas = if mqpar.decoy_mode.eq_ignore_ascii_case("revert")
            || mqpar.decoy_mode.eq_ignore_ascii_case("reverse")
        {
            Some(mqpar.special_aas.as_bytes())
        } else {
            None
        };
        Self::from_fasta_configs(&mqpar.fasta_files, mqpar.include_contaminants, decoy_aas)
    }

    fn append_fasta_records(
        &mut self,
        fasta_text: &str,
        id_regex: Option<&Regex>,
        seen_accessions: &mut FxHashSet<String>,
    ) -> Result<(), CoreError> {
        let clean = fasta_text.trim_start_matches('\u{feff}');
        let mut current_header: Option<String> = None;
        let mut current_offset: usize = 0;

        for raw_line in clean.lines() {
            let line = raw_line.trim();
            if line.is_empty() || line.starts_with(';') {
                continue;
            }
            if let Some(rest) = line.strip_prefix('>') {
                if let Some(prev_hdr) = current_header.take() {
                    self.commit_record(prev_hdr, current_offset, id_regex, seen_accessions);
                }
                current_header = Some(rest.trim().to_string());
                current_offset = self.seq_bytes.len();
            } else if current_header.is_some() {
                for b in line.bytes() {
                    if b.is_ascii_alphabetic() {
                        self.seq_bytes.push(b.to_ascii_uppercase());
                    }
                }
            } else {
                return Err(CoreError::InvalidFasta(
                    "encountered sequence line before any '>' FASTA header".to_string(),
                ));
            }
        }

        if let Some(last_hdr) = current_header.take() {
            self.commit_record(last_hdr, current_offset, id_regex, seen_accessions);
        }

        Ok(())
    }

    fn commit_record(
        &mut self,
        header: String,
        offset: usize,
        id_regex: Option<&Regex>,
        seen_accessions: &mut FxHashSet<String>,
    ) {
        let len = self.seq_bytes.len().saturating_sub(offset);
        if len == 0 {
            return;
        }
        let accession = extract_accession(&header, id_regex);
        let gene_name = extract_gene_name(&header);
        let is_decoy = accession.starts_with("REV__");
        let is_contaminant = accession.starts_with("CON__")
            || accession
                .strip_prefix("REV__")
                .is_some_and(|s| s.starts_with("CON__"));
        seen_accessions.insert(accession.clone());
        let id = ProteinId(self.proteins.len() as u32);
        self.proteins.push(ProteinMeta {
            id,
            accession,
            gene_name,
            header,
            offset: offset as u32,
            len: len as u32,
            is_decoy,
            is_contaminant,
        });
    }

    fn append_contaminant_fasta_str(
        &mut self,
        fasta_text: &str,
        seen_accessions: &mut FxHashSet<String>,
    ) {
        let clean = fasta_text.trim_start_matches('\u{feff}');
        let mut cur_hdr: Option<String> = None;
        let mut cur_offset = 0_usize;

        let commit_con =
            |arena: &mut Self, hdr: String, offset: usize, seen: &mut FxHashSet<String>| {
                let len = arena.seq_bytes.len().saturating_sub(offset);
                if len == 0 {
                    return;
                }
                let raw_acc = extract_accession(&hdr, None);
                let acc = if raw_acc.starts_with("CON__") {
                    raw_acc
                } else {
                    format!("CON__{raw_acc}")
                };
                if seen.contains(&acc) {
                    arena.seq_bytes.truncate(offset);
                    return;
                }
                let gene_name = extract_gene_name(&hdr);
                let full_hdr = if hdr.starts_with("CON__") {
                    hdr
                } else {
                    format!("{acc} {hdr}")
                };
                seen.insert(acc.clone());
                let id = ProteinId(arena.proteins.len() as u32);
                arena.proteins.push(ProteinMeta {
                    id,
                    accession: acc,
                    gene_name,
                    header: full_hdr,
                    offset: offset as u32,
                    len: len as u32,
                    is_decoy: false,
                    is_contaminant: true,
                });
            };

        for raw_line in clean.lines() {
            let line = raw_line.trim();
            if line.is_empty() || line.starts_with(';') {
                continue;
            }
            if let Some(rest) = line.strip_prefix('>') {
                if let Some(prev) = cur_hdr.take() {
                    commit_con(self, prev, cur_offset, seen_accessions);
                }
                cur_hdr = Some(rest.trim().to_string());
                cur_offset = self.seq_bytes.len();
            } else if cur_hdr.is_some() {
                for b in line.bytes() {
                    if b.is_ascii_alphabetic() {
                        self.seq_bytes.push(b.to_ascii_uppercase());
                    }
                }
            }
        }
        if let Some(last) = cur_hdr.take() {
            commit_con(self, last, cur_offset, seen_accessions);
        }
    }

    fn finalize_contaminants_and_decoys(
        &mut self,
        include_contaminants: bool,
        decoy_special_aas: Option<&[u8]>,
        seen_accessions: &mut FxHashSet<String>,
    ) {
        if include_contaminants {
            for &(acc, gene, hdr, seq) in BUILTIN_CONTAMINANTS {
                if seen_accessions.contains(acc) {
                    continue;
                }
                let offset = self.seq_bytes.len();
                self.seq_bytes.extend_from_slice(seq.as_bytes());
                let id = ProteinId(self.proteins.len() as u32);
                seen_accessions.insert(acc.to_string());
                self.proteins.push(ProteinMeta {
                    id,
                    accession: acc.to_string(),
                    gene_name: Some(gene.to_string()),
                    header: hdr.to_string(),
                    offset: offset as u32,
                    len: seq.len() as u32,
                    is_decoy: false,
                    is_contaminant: true,
                });
            }
        }

        if let Some(special_aas) = decoy_special_aas {
            let forward_count = self.proteins.len();
            for idx in 0..forward_count {
                if self.proteins[idx].is_decoy {
                    continue;
                }
                let rev_acc = format!("REV__{}", self.proteins[idx].accession);
                if seen_accessions.contains(&rev_acc) {
                    continue;
                }
                let start = self.proteins[idx].offset as usize;
                let end = start + self.proteins[idx].len as usize;
                let rev_seq = revert_protein_kr(&self.seq_bytes[start..end], special_aas);
                let new_offset = self.seq_bytes.len();
                let new_len = rev_seq.len();
                self.seq_bytes.extend_from_slice(&rev_seq);

                let gene_name = self.proteins[idx].gene_name.clone();
                let is_contaminant = self.proteins[idx].is_contaminant;
                let rev_header = format!("REV__{}", self.proteins[idx].header);
                let id = ProteinId(self.proteins.len() as u32);
                seen_accessions.insert(rev_acc.clone());
                self.proteins.push(ProteinMeta {
                    id,
                    accession: rev_acc,
                    gene_name,
                    header: rev_header,
                    offset: new_offset as u32,
                    len: new_len as u32,
                    is_decoy: true,
                    is_contaminant,
                });
            }
        }
    }

    #[inline]
    pub fn entries(&self) -> &[ProteinMeta] {
        &self.proteins
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.proteins.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.proteins.is_empty()
    }

    #[inline]
    pub fn protein(&self, id: ProteinId) -> Option<&ProteinMeta> {
        self.proteins.get(id.0 as usize)
    }

    #[inline]
    pub fn sequence(&self, id: ProteinId) -> &[u8] {
        let Some(meta) = self.protein(id) else {
            return &[];
        };
        let s = meta.offset as usize;
        let e = s.saturating_add(meta.len as usize);
        self.seq_bytes.get(s..e).unwrap_or(&[])
    }

    /// Returns the 31-residue sequence window (`±15` around `pos_0based`),
    /// padded with `b'_'` beyond the protein N- or C-terminus.
    pub fn sequence_window_31(&self, id: ProteinId, pos_0based: usize) -> [u8; 31] {
        let seq = self.sequence(id);
        let mut out = [b'_'; 31];
        let center = pos_0based as isize;
        let len = seq.len() as isize;

        for (k, slot) in out.iter_mut().enumerate() {
            let idx = center + (k as isize) - 15;
            if idx >= 0 && idx < len {
                *slot = seq[idx as usize];
            }
        }
        out
    }
}

fn compile_optional_rule(rule: Option<&str>) -> Result<Option<Regex>, CoreError> {
    match rule {
        Some(r) if !r.trim().is_empty() => Ok(Some(Regex::new(r)?)),
        _ => Ok(None),
    }
}

fn extract_accession(header_no_gt: &str, id_regex: Option<&Regex>) -> String {
    if let Some(re) = id_regex {
        let with_gt = format!(">{header_no_gt}");
        if let Some(caps) = re.captures(&with_gt) {
            if let Some(m1) = caps.get(1) {
                let s = m1.as_str().trim();
                if !s.is_empty() {
                    return s.to_string();
                }
            }
            if let Some(m0) = caps.get(0) {
                let s = m0.as_str().trim_start_matches('>').trim();
                if !s.is_empty() {
                    return s.to_string();
                }
            }
        }
    }
    let first_tok = header_no_gt
        .split_whitespace()
        .next()
        .unwrap_or(header_no_gt);
    // If pipe-delimited UniProt sp|ACC|ID without regex match, extract middle accession
    let parts: Vec<&str> = first_tok.split('|').collect();
    if parts.len() >= 3 && (parts[0] == "sp" || parts[0] == "tr") && !parts[1].is_empty() {
        return parts[1].to_string();
    }
    first_tok.to_string()
}

fn extract_gene_name(header: &str) -> Option<String> {
    let idx = header.find("GN=")?;
    let after = &header[idx + 3..];
    let gene = after.split_whitespace().next()?.trim();
    if gene.is_empty() {
        None
    } else {
        Some(gene.to_string())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revert_protein_kr_matches_stock_maxquant_characterization() {
        assert_eq!(
            revert_protein_kr(b"MABCDKPEFGHRXYZ", b"KR"),
            b"ZYRXHGFEKPDCBAM"
        );
        assert_eq!(
            revert_protein_kr(b"MPEPTIDEKRACDEF", b"KR"),
            b"FEDCRKAEDITPEPM"
        );
        assert_eq!(revert_protein_kr(b"", b"KR"), b"");
        assert_eq!(revert_protein_kr(b"K", b"KR"), b"K");
        // "ABCKKKDEF" (segments 4,1,1,3) -> rev "FEDKKKCBA" -> swap each K left -> "FEKKKDCBA" (segments 3,1,1,4)
        assert_eq!(revert_protein_kr(b"ABCKKKDEF", b"KR"), b"FEKKKDCBA");
        assert_eq!(revert_protein_kr(b"MABCDK", b""), b"KDCBAM");
    }

    #[test]
    fn protein_arena_loads_uniprot_headers_contaminants_decoys_and_31mer_windows() {
        let fasta = "\
>sp|P12345|HIST_HUMAN Histone-like test protein OS=Homo sapiens GN=HIST1 PE=1 SV=1
MABCDKPEFG
HRXYZACDEF
>tr|Q99999|SHORT_HUMAN Short protein GN=SHRT1
MKACDR
";
        let arena =
            ProteinArena::from_fasta_str(fasta, Some(r">.*\|(.*)\|"), true, Some(b"KR")).unwrap();

        assert_eq!(arena.len(), 14);

        let p0 = arena.protein(ProteinId(0)).unwrap();
        assert_eq!(p0.accession, "P12345");
        assert_eq!(p0.gene_name.as_deref(), Some("HIST1"));
        assert!(!p0.is_decoy);
        assert!(!p0.is_contaminant);
        assert_eq!(arena.sequence(ProteinId(0)), b"MABCDKPEFGHRXYZACDEF");

        for con_acc in [
            "CON__P00761",
            "CON__P02769",
            "CON__P04264",
            "CON__P35527",
            "CON__P13645",
        ] {
            let con = arena
                .entries()
                .iter()
                .find(|p| p.accession == con_acc)
                .unwrap_or_else(|| panic!("missing builtin contaminant {con_acc}"));
            assert!(con.is_contaminant);
            assert!(!con.is_decoy);
            assert!(!arena.sequence(con.id).is_empty());
        }

        let rev_p0 = arena
            .entries()
            .iter()
            .find(|p| p.accession == "REV__P12345")
            .expect("missing REV__P12345");
        assert!(rev_p0.is_decoy);
        assert_eq!(
            arena.sequence(rev_p0.id),
            revert_protein_kr(b"MABCDKPEFGHRXYZACDEF", b"KR").as_slice()
        );

        let win_k5 = arena.sequence_window_31(ProteinId(0), 5);
        assert_eq!(&win_k5, b"__________MABCDKPEFGHRXYZACDEF_");
        assert_eq!(win_k5[15], b'K');

        let win_0 = arena.sequence_window_31(ProteinId(0), 0);
        assert_eq!(&win_0, b"_______________MABCDKPEFGHRXYZA");
        assert_eq!(win_0[15], b'M');

        let win_last = arena.sequence_window_31(ProteinId(0), 19);
        assert_eq!(&win_last, b"DKPEFGHRXYZACDEF_______________");
        assert_eq!(win_last[15], b'F');
    }

    #[test]
    fn from_fasta_configs_with_contaminants_path_loads_external_contaminants_with_con_prefix() {
        let dir = std::env::temp_dir().join("mq_core_ext_con_test");
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let target_f = dir.join("target.fasta");
        let con_f = dir.join("contaminants.fasta");
        fs::write(&target_f, ">sp|P00001|T1_HUMAN Test\nMPEPTIDEKR\n").unwrap();
        fs::write(
            &con_f,
            ">P02768|ALBU_HUMAN Serum albumin GN=ALB\nMKWVTFISLLFLFSSAYSR\n",
        )
        .unwrap();

        let cfg = FastaFileConfig {
            path: target_f,
            identifier_parse_rule: r">.*\|(.*)\|".to_string(),
            description_parse_rule: String::new(),
        };
        let arena = ProteinArena::from_fasta_configs_with_contaminants_path(
            &[cfg],
            true,
            Some(&con_f),
            Some(b"KR"),
        )
        .unwrap();

        assert!(arena
            .entries()
            .iter()
            .any(|p| p.accession.starts_with("CON__P02768") && p.is_contaminant && !p.is_decoy));
        assert!(arena
            .entries()
            .iter()
            .any(|p| p.accession.starts_with("REV__CON__P02768")
                && p.is_contaminant
                && p.is_decoy));
        let _ = fs::remove_dir_all(&dir);
    }
}
