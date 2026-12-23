//! Single-sample and multi-sample CSV/TSV expression matrix reader with explicit duplicate-gene collision handling.

use std::collections::BTreeMap;

use crate::normalize::InputScale;

/// Deterministic policy for duplicate gene symbols (e.g., Ensembl isoforms collapsing to one symbol).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CollisionPolicy {
    /// Sum raw counts across isoforms/rows.
    Sum,
    /// Take maximum expression for log-normalized or pre-scaled values.
    Max,
}

impl CollisionPolicy {
    pub fn for_scale(scale: InputScale) -> Self {
        match scale {
            InputScale::RawCounts { .. } => CollisionPolicy::Sum,
            InputScale::PreScaled01 | InputScale::Log2Cpm => CollisionPolicy::Max,
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CollisionWarning {
    pub gene: String,
    pub occurrences: usize,
    pub policy: CollisionPolicy,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SampleColumn {
    pub name: String,
    pub genes: BTreeMap<String, f64>,
    pub spatial_polarity: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ExpressionMatrix {
    pub samples: Vec<SampleColumn>,
    pub collisions: Vec<CollisionWarning>,
}

fn strip_quotes(s: &str) -> &str {
    let trimmed = s.trim();
    if trimmed.len() >= 2 && trimmed.starts_with('"') && trimmed.ends_with('"') {
        trimmed[1..trimmed.len() - 1].trim()
    } else {
        trimmed
    }
}

/// Parses a single-sample (`gene,value`) or multi-sample (`gene\tsample_a\tsample_b...`) delimited matrix.
/// Blank lines and `#` comment lines are skipped; UTF-8 BOMs and outer double quotes (e.g., R `write.csv`)
/// are stripped. Duplicate gene rows (case-insensitive) are aggregated using `policy` and reported in `collisions`.
pub fn parse_matrix(text: &str, policy: CollisionPolicy) -> Result<ExpressionMatrix, String> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut content_lines: Vec<(usize, &str)> = Vec::new();
    for (idx, raw) in text.lines().enumerate() {
        let trimmed = raw.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        content_lines.push((idx + 1, trimmed));
    }

    if content_lines.is_empty() {
        return Err("empty expression matrix".to_string());
    }

    let first_line = content_lines[0].1;
    let sep = if first_line.contains('\t') { '\t' } else { ',' };
    let first_cols: Vec<&str> = first_line.split(sep).map(strip_quotes).collect();
    if first_cols.len() < 2 {
        return Err(format!("line {}: expected at least 2 columns", content_lines[0].0));
    }

    // Detect header if second column is not a float (or first column is gene/symbol/feature).
    let has_header = first_cols[1].parse::<f64>().is_err()
        || first_cols[0].eq_ignore_ascii_case("gene")
        || first_cols[0].eq_ignore_ascii_case("symbol")
        || first_cols[0].eq_ignore_ascii_case("feature");

    let (sample_names, data_start): (Vec<String>, usize) = if has_header {
        (first_cols[1..].iter().map(|s| (*s).to_string()).collect(), 1)
    } else {
        ((1..first_cols.len()).map(|i| format!("sample_{}", i)).collect(), 0)
    };

    let n_samples = sample_names.len();
    let mut samples: Vec<SampleColumn> = sample_names
        .into_iter()
        .map(|name| SampleColumn {
            name,
            genes: BTreeMap::new(),
            spatial_polarity: None,
        })
        .collect();

    // Track case-insensitive canonical key -> (first-seen display symbol, occurrence count)
    let mut seen_counts: BTreeMap<String, (String, usize)> = BTreeMap::new();

    for &(line_no, line) in &content_lines[data_start..] {
        let cols: Vec<&str> = line.split(sep).map(strip_quotes).collect();
        if cols.len() != n_samples + 1 {
            return Err(format!(
                "line {}: expected {} columns, found {}",
                line_no,
                n_samples + 1,
                cols.len()
            ));
        }
        let gene = cols[0];
        if gene.is_empty() {
            return Err(format!("line {}: empty gene symbol", line_no));
        }

        if gene.eq_ignore_ascii_case("SPATIAL_POLARITY") {
            for (s_idx, &val_str) in cols[1..].iter().enumerate() {
                if val_str.is_empty() || val_str.eq_ignore_ascii_case("NA") {
                    continue;
                }
                let val: f64 = val_str.parse().map_err(|_| {
                    format!("line {}: invalid float '{}' for SPATIAL_POLARITY", line_no, val_str)
                })?;
                if !val.is_finite() {
                    return Err(format!("line {}: non-finite SPATIAL_POLARITY", line_no));
                }
                samples[s_idx].spatial_polarity = Some(val.clamp(0.0, 1.0));
            }
            continue;
        }

        let canon = gene.to_ascii_uppercase();
        let entry = seen_counts
            .entry(canon)
            .or_insert_with(|| (gene.to_string(), 0));
        entry.1 += 1;
        let canonical_key = entry.0.clone();

        for (s_idx, &val_str) in cols[1..].iter().enumerate() {
            let val: f64 = val_str.parse().map_err(|_| {
                format!("line {}: invalid float '{}' for gene '{}'", line_no, val_str, gene)
            })?;
            if !val.is_finite() {
                return Err(format!("line {}: non-finite value '{}' for gene '{}'", line_no, val_str, gene));
            }
            let map = &mut samples[s_idx].genes;
            match map.get_mut(&canonical_key) {
                Some(existing) => match policy {
                    CollisionPolicy::Sum => *existing += val,
                    CollisionPolicy::Max => {
                        if val > *existing {
                            *existing = val;
                        }
                    }
                },
                None => {
                    map.insert(canonical_key.clone(), val);
                }
            }
        }
    }

    let collisions = seen_counts
        .into_values()
        .filter(|(_, c)| *c > 1)
        .map(|(gene, occurrences)| CollisionWarning { gene, occurrences, policy })
        .collect();

    Ok(ExpressionMatrix { samples, collisions })
}
