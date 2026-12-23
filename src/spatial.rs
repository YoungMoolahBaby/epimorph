//! Spot-level spatial transcriptomics gradient geometry engine (`R8`, `R9`).
//!
//! Defends Stage 3 Patterning against bulk-histogram-preserving spatial Goodhart attacks:
//! 1. Adaptive-bandwidth Moran's I (invariant to coordinate unit scaling and rigid transforms).
//! 2. Flat-field variance guard (rejects uniform ectopic overexpression without 0/0 NaN).
//! 3. Proximal-distal axis Spearman monotonicity for 5' HOX13 / WNT5A gradients.
//! 4. Epithelial SHH organizer domain localization AND negative distance-decay coupling
//!    for adjacent mesenchymal PTCH1/GLI1 responders (`cohn2011`).

use std::collections::BTreeMap;

use crate::{Evidence, Provenance};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpotCompartment {
    Epithelium,
    Mesenchyme,
    Other,
}

impl SpotCompartment {
    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "epithelium" | "urethral_epithelium" | "epidermis" => SpotCompartment::Epithelium,
            "mesenchyme" | "stroma" | "blastema" => SpotCompartment::Mesenchyme,
            _ => SpotCompartment::Other,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct SpatialSpot {
    pub id: String,
    /// Proximal-distal coordinate (larger = more distal).
    pub x: f64,
    /// Dorsal-ventral / medial-lateral coordinate.
    pub y: f64,
    pub compartment: SpotCompartment,
    pub genes: BTreeMap<String, f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SpatialDataset {
    pub spots: Vec<SpatialSpot>,
}

fn strip_quotes(s: &str) -> &str {
    let t = s.trim();
    if t.len() >= 2 && t.starts_with('"') && t.ends_with('"') {
        t[1..t.len() - 1].trim()
    } else {
        t
    }
}

/// Parses a spot-level spatial transcriptomics TSV/CSV:
/// Header: `spot_id, x, y, compartment, GENE1, GENE2, ...`
pub fn parse_spatial_spots(text: &str) -> Result<SpatialDataset, String> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut lines: Vec<(usize, &str)> = Vec::new();
    for (idx, raw) in text.lines().enumerate() {
        let trimmed = raw.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        lines.push((idx + 1, trimmed));
    }
    if lines.len() < 2 {
        return Err("spatial table requires a header and at least 1 spot row".to_string());
    }

    let sep = if lines[0].1.contains('\t') { '\t' } else { ',' };
    let header: Vec<&str> = lines[0].1.split(sep).map(strip_quotes).collect();
    if header.len() < 5 {
        return Err("spatial header requires spot_id, x, y, compartment, and >= 1 gene column".to_string());
    }
    let gene_cols: Vec<String> = header[4..].iter().map(|g| g.to_ascii_uppercase()).collect();

    let mut spots = Vec::with_capacity(lines.len() - 1);
    for &(line_no, line) in &lines[1..] {
        let cols: Vec<&str> = line.split(sep).map(strip_quotes).collect();
        if cols.len() != header.len() {
            return Err(format!(
                "line {}: expected {} columns, found {}",
                line_no,
                header.len(),
                cols.len()
            ));
        }
        let x: f64 = cols[1]
            .parse()
            .map_err(|_| format!("line {}: invalid x '{}'", line_no, cols[1]))?;
        let y: f64 = cols[2]
            .parse()
            .map_err(|_| format!("line {}: invalid y '{}'", line_no, cols[2]))?;
        if !x.is_finite() || !y.is_finite() {
            return Err(format!("line {}: non-finite coordinates", line_no));
        }
        let compartment = SpotCompartment::parse(cols[3]);
        let mut genes = BTreeMap::new();
        for (g_idx, &val_str) in cols[4..].iter().enumerate() {
            let v: f64 = val_str
                .parse()
                .map_err(|_| format!("line {}: invalid float '{}' for {}", line_no, val_str, gene_cols[g_idx]))?;
            if !v.is_finite() {
                return Err(format!("line {}: non-finite value for {}", line_no, gene_cols[g_idx]));
            }
            genes.insert(gene_cols[g_idx].clone(), v.clamp(0.0, 1.0));
        }
        spots.push(SpatialSpot {
            id: cols[0].to_string(),
            x,
            y,
            compartment,
            genes,
        });
    }

    Ok(SpatialDataset { spots })
}

/// Computes average-rank vector for Spearman correlation (handles scale-relative floating-point ties cleanly).
fn ranks(values: &[f64]) -> Vec<f64> {
    let n = values.len();
    if n == 0 {
        return Vec::new();
    }
    let mut indexed: Vec<(usize, f64)> = values.iter().copied().enumerate().collect();
    indexed.sort_by(|a, b| a.1.total_cmp(&b.1));
    let span = (indexed[n - 1].1 - indexed[0].1).abs().max(1.0);
    let tol = 1e-9 * span;

    let mut out = vec![0.0; n];
    let mut i = 0;
    while i < n {
        let mut j = i;
        while j + 1 < n && (indexed[j + 1].1 - indexed[i].1).abs() <= tol {
            j += 1;
        }
        let avg_rank = ((i + j) as f64) / 2.0 + 1.0;
        for item in &indexed[i..=j] {
            out[item.0] = avg_rank;
        }
        i = j + 1;
    }
    out
}

/// Pearson correlation over two slices (returns `None` if either slice has near-zero variance).
fn pearson(xs: &[f64], ys: &[f64]) -> Option<f64> {
    let n = xs.len();
    if n < 3 || n != ys.len() {
        return None;
    }
    let mx = xs.iter().sum::<f64>() / (n as f64);
    let my = ys.iter().sum::<f64>() / (n as f64);
    let mut num = 0.0;
    let mut vx = 0.0;
    let mut vy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        num += dx * dy;
        vx += dx * dx;
        vy += dy * dy;
    }
    if vx <= 1e-12 || vy <= 1e-12 {
        return None;
    }
    Some((num / (vx * vy).sqrt()).clamp(-1.0, 1.0))
}

/// Spearman rank correlation between `xs` and `ys`.
pub fn spearman(xs: &[f64], ys: &[f64]) -> Option<f64> {
    if xs.len() < 3 || xs.len() != ys.len() {
        return None;
    }
    pearson(&ranks(xs), &ranks(ys))
}

fn median_nearest_neighbor_distance(spots: &[SpatialSpot]) -> Option<f64> {
    if spots.len() < 2 {
        return None;
    }
    let mut nn_dists = Vec::with_capacity(spots.len());
    for i in 0..spots.len() {
        let mut best = f64::INFINITY;
        for j in 0..spots.len() {
            if i == j {
                continue;
            }
            let d = ((spots[i].x - spots[j].x).powi(2) + (spots[i].y - spots[j].y).powi(2)).sqrt();
            if d > 0.0 && d < best {
                best = d;
            }
        }
        if best.is_finite() {
            nn_dists.push(best);
        }
    }
    if nn_dists.is_empty() {
        return None;
    }
    nn_dists.sort_by(|a, b| a.total_cmp(b));
    let mid = nn_dists.len() / 2;
    if nn_dists.len() % 2 == 1 {
        Some(nn_dists[mid])
    } else {
        Some((nn_dists[mid - 1] + nn_dists[mid]) / 2.0)
    }
}

/// Computes adaptive k-nearest-neighbor (k=4, symmetrized) Gaussian-weighted Moran's I
/// (`sigma = median_nn_dist`, standard in spatial transcriptomics graphs like Squidpy/Seurat).
/// Invariant to uniform coordinate unit scaling, translation, and rotation.
/// Returns `None` if expression variance is flat (`< 1e-6`).
pub fn morans_i(spots: &[SpatialSpot], values: &[f64]) -> Option<f64> {
    let n = spots.len();
    if n < 4 || n != values.len() {
        return None;
    }
    let mean = values.iter().sum::<f64>() / (n as f64);
    let denom: f64 = values.iter().map(|v| (v - mean).powi(2)).sum();
    if denom / (n as f64) < 1e-6 {
        return None; // Flat field -> caller explicitly rejects as RejectedFlatField
    }
    let nn = median_nearest_neighbor_distance(spots)?;
    let two_sig2 = 2.0 * nn * nn;
    let k = 4usize.min(n - 1);

    // Build genuinely symmetrized kNN adjacency weights: w_sym(i, j) = max(w(i->j), w(j->i)).
    let mut weight_mat = vec![vec![0.0_f64; n]; n];
    for i in 0..n {
        let mut dists: Vec<(usize, f64)> = (0..n)
            .filter(|&j| j != i)
            .map(|j| {
                let d2 = (spots[i].x - spots[j].x).powi(2) + (spots[i].y - spots[j].y).powi(2);
                (j, d2)
            })
            .collect();
        dists.sort_by(|a, b| a.1.total_cmp(&b.1));
        let kth_d2 = dists[k - 1].1;
        let tie_cap = kth_d2 * (1.0 + 1e-9);
        for &(j, d2) in dists.iter().take_while(|&&(_, d2)| d2 <= tie_cap) {
            let w = (-d2 / two_sig2).exp();
            if w > weight_mat[i][j] {
                weight_mat[i][j] = w;
            }
            if w > weight_mat[j][i] {
                weight_mat[j][i] = w;
            }
        }
    }

    let mut w_sum = 0.0;
    let mut num = 0.0;
    for i in 0..n {
        let di = values[i] - mean;
        for j in 0..n {
            let w = weight_mat[i][j];
            if w > 0.0 {
                w_sum += w;
                num += w * di * (values[j] - mean);
            }
        }
    }
    if w_sum <= 1e-12 {
        return None;
    }
    Some((n as f64 / w_sum) * (num / denom))
}

#[derive(Clone, Debug, PartialEq)]
pub struct GeneSpatialMetrics {
    pub gene: &'static str,
    pub mean: f64,
    pub variance: f64,
    pub morans_i: Option<f64>,
    pub pd_spearman: Option<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub enum SpatialVerdict {
    Pass,
    RejectedInsufficientSpots { observed: usize, min_required: usize },
    RejectedMissingGenes(Vec<&'static str>),
    /// Uniform ectopic overexpression (near-zero variance across spots).
    RejectedFlatField { gene: &'static str, mean: f64, variance: f64 },
    /// Spatially shuffled / salt-and-pepper distribution failing Moran's I autocorrelation.
    RejectedLowAutocorrelation { gene: &'static str, morans_i: f64, min_required: f64 },
    /// Distal patterning morphogens fail proximal-distal monotonicity.
    RejectedGradientCollapse { gene: &'static str, pd_spearman: f64, min_required: f64 },
    /// SHH organizer is not localized to the urethral-plate epithelium compartment.
    RejectedOrganizerMislocalized { epi_shh: f64, mes_shh: f64, min_enrichment: f64 },
    /// Mesenchymal PTCH1/GLI1 responders do not decay with distance from the SHH+ epithelial organizer.
    RejectedResponderDecoupled { gene: &'static str, decay_spearman: f64, max_allowed: f64 },
}

#[derive(Clone, Debug, PartialEq)]
pub struct SpatialPatternAudit {
    pub spot_count: usize,
    pub gene_metrics: Vec<GeneSpatialMetrics>,
    pub epi_shh_mean: f64,
    pub mes_shh_mean: f64,
    pub ptch1_decay_spearman: Option<f64>,
    pub gli1_decay_spearman: Option<f64>,
    /// Verified spatial polarity score (`0.0..=1.0`) derived strictly from geometry (not hand-entered).
    pub derived_spatial_polarity: f64,
    pub verdict: SpatialVerdict,
    pub provenance: Provenance,
}

const REQUIRED_SPATIAL_GENES: &[&str] = &["SHH", "PTCH1", "GLI1", "WNT5A", "HOXA13", "HOXD13"];
const PD_GRADIENT_GENES: &[&str] = &["HOXA13", "HOXD13", "WNT5A"];
/// Smooth tissue-wide morphogen gradients audited with whole-tissue Moran's I.
/// (SHH is a sharp epithelial monolayer organizer audited by compartment enrichment;
/// PTCH1/GLI1 are audited with within-mesenchyme Moran's I + organizer distance decay.)
const TISSUE_AUTOCORR_GENES: &[&str] = &["WNT5A", "HOXA13", "HOXD13"];
const MESENCHYME_AUTOCORR_GENES: &[&str] = &["PTCH1", "GLI1"];

pub const SPATIAL_GEOMETRY_PROVENANCE: Provenance =
    Provenance::new(Evidence::Mammal, Evidence::Hypothesis, "cohn2011;rinn2006");

/// Computes 1D projections of spot coordinates onto the tissue's 2D major principal axis (PCA eigenvector),
/// making proximal-distal gradient detection invariant to arbitrary slide rotation, translation, and scaling.
fn major_axis_projections(spots: &[SpatialSpot]) -> Vec<f64> {
    let n = spots.len() as f64;
    let mx = spots.iter().map(|s| s.x).sum::<f64>() / n;
    let my = spots.iter().map(|s| s.y).sum::<f64>() / n;
    let mut cxx = 0.0;
    let mut cyy = 0.0;
    let mut cxy = 0.0;
    for s in spots {
        let dx = s.x - mx;
        let dy = s.y - my;
        cxx += dx * dx;
        cyy += dy * dy;
        cxy += dx * dy;
    }
    // Closed-form principal eigenvector of symmetric 2x2 covariance matrix [[cxx, cxy], [cxy, cyy]].
    let (ux, uy) = if cxy.abs() <= 1e-12 {
        if cxx >= cyy { (1.0, 0.0) } else { (0.0, 1.0) }
    } else {
        let trace = cxx + cyy;
        let diff = cxx - cyy;
        let lambda1 = 0.5 * (trace + (diff * diff + 4.0 * cxy * cxy).sqrt());
        let vx = cxy;
        let vy = lambda1 - cxx;
        let norm = (vx * vx + vy * vy).sqrt();
        if norm > 1e-12 { (vx / norm, vy / norm) } else { (1.0, 0.0) }
    };
    spots.iter().map(|s| (s.x - mx) * ux + (s.y - my) * uy).collect()
}

/// Evaluates Stage 3 genital tubercle spatial patterning geometry directly from spot coordinates.
pub fn evaluate_stage3_spatial(dataset: &SpatialDataset) -> SpatialPatternAudit {
    let spots = &dataset.spots;
    let empty_audit = |verdict: SpatialVerdict| SpatialPatternAudit {
        spot_count: spots.len(),
        gene_metrics: Vec::new(),
        epi_shh_mean: 0.0,
        mes_shh_mean: 0.0,
        ptch1_decay_spearman: None,
        gli1_decay_spearman: None,
        derived_spatial_polarity: 0.0,
        verdict,
        provenance: SPATIAL_GEOMETRY_PROVENANCE,
    };

    if spots.len() < 8 {
        return empty_audit(SpatialVerdict::RejectedInsufficientSpots {
            observed: spots.len(),
            min_required: 8,
        });
    }

    let mut missing = Vec::new();
    for &g in REQUIRED_SPATIAL_GENES {
        if spots.iter().any(|s| !s.genes.contains_key(g)) {
            missing.push(g);
        }
    }
    if !missing.is_empty() {
        return empty_audit(SpatialVerdict::RejectedMissingGenes(missing));
    }

    // Orient major PCA axis using HOXA13 so sign is canonical (distal = positive) regardless of slide rotation,
    // while requiring HOXD13 and WNT5A to share the exact same sign along that axis!
    let mut axis_proj = major_axis_projections(spots);
    let hoxa13_vals: Vec<f64> = spots.iter().map(|s| s.genes["HOXA13"]).collect();
    if spearman(&axis_proj, &hoxa13_vals).unwrap_or(0.0) < 0.0 {
        for p in &mut axis_proj {
            *p = -*p;
        }
    }
    let xs = axis_proj;
    let mut gene_metrics = Vec::new();
    let mut first_flat: Option<(&'static str, f64, f64)> = None;
    let mut first_low_i: Option<(&'static str, f64, f64)> = None;
    let mut first_low_pd: Option<(&'static str, f64)> = None;

    const MIN_TISSUE_MORANS_I: f64 = 0.45;
    const MIN_MESENCHYME_MORANS_I: f64 = 0.35;
    const MIN_PD_SPEARMAN: f64 = 0.65;
    const MIN_ORGANIZER_ENRICHMENT: f64 = 0.40;
    const MAX_DECAY_SPEARMAN: f64 = -0.55;

    // Partition compartments up front so mesenchymal responder Moran's I is not distorted
    // by the sharp basement-membrane boundary between epithelium and mesenchyme.
    let epi_spots: Vec<&SpatialSpot> = spots
        .iter()
        .filter(|s| s.compartment == SpotCompartment::Epithelium)
        .collect();
    let mes_spots_owned: Vec<SpatialSpot> = spots
        .iter()
        .filter(|s| s.compartment == SpotCompartment::Mesenchyme)
        .cloned()
        .collect();

    for &g in REQUIRED_SPATIAL_GENES {
        let vals: Vec<f64> = spots.iter().map(|s| s.genes[g]).collect();
        let mean = vals.iter().sum::<f64>() / (vals.len() as f64);
        let var = vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (vals.len() as f64);
        let mi = if MESENCHYME_AUTOCORR_GENES.contains(&g) && mes_spots_owned.len() >= 4 {
            let mvals: Vec<f64> = mes_spots_owned.iter().map(|s| s.genes[g]).collect();
            morans_i(&mes_spots_owned, &mvals)
        } else {
            morans_i(spots, &vals)
        };
        let pd = spearman(&xs, &vals);

        if var < 1e-6 && first_flat.is_none() {
            first_flat = Some((g, mean, var));
        }
        if TISSUE_AUTOCORR_GENES.contains(&g) {
            if let Some(i_val) = mi {
                if i_val < MIN_TISSUE_MORANS_I && first_low_i.is_none() {
                    first_low_i = Some((g, i_val, MIN_TISSUE_MORANS_I));
                }
            }
        } else if MESENCHYME_AUTOCORR_GENES.contains(&g) {
            if let Some(i_val) = mi {
                if i_val < MIN_MESENCHYME_MORANS_I && first_low_i.is_none() {
                    first_low_i = Some((g, i_val, MIN_MESENCHYME_MORANS_I));
                }
            }
        }
        if PD_GRADIENT_GENES.contains(&g) {
            let rho = pd.unwrap_or(0.0);
            if rho < MIN_PD_SPEARMAN && first_low_pd.is_none() {
                first_low_pd = Some((g, rho));
            }
        }

        gene_metrics.push(GeneSpatialMetrics {
            gene: g,
            mean,
            variance: var,
            morans_i: mi,
            pd_spearman: pd,
        });
    }

    let mes_spots: Vec<&SpatialSpot> = mes_spots_owned.iter().collect();

    let epi_shh_mean = if epi_spots.is_empty() {
        0.0
    } else {
        epi_spots.iter().map(|s| s.genes["SHH"]).sum::<f64>() / (epi_spots.len() as f64)
    };
    let mes_shh_mean = if mes_spots.is_empty() {
        0.0
    } else {
        mes_spots.iter().map(|s| s.genes["SHH"]).sum::<f64>() / (mes_spots.len() as f64)
    };

    // Distance from each mesenchymal spot to nearest SHH+ epithelial organizer spot
    let shh_organizers: Vec<&SpatialSpot> = epi_spots
        .iter()
        .copied()
        .filter(|s| s.genes["SHH"] >= 0.50)
        .collect();

    let (ptch1_decay, gli1_decay) = if !shh_organizers.is_empty() && mes_spots.len() >= 4 {
        let dists: Vec<f64> = mes_spots
            .iter()
            .map(|m| {
                shh_organizers
                    .iter()
                    .map(|o| ((m.x - o.x).powi(2) + (m.y - o.y).powi(2)).sqrt())
                    .fold(f64::INFINITY, f64::min)
            })
            .collect();
        let ptch1: Vec<f64> = mes_spots.iter().map(|m| m.genes["PTCH1"]).collect();
        let gli1: Vec<f64> = mes_spots.iter().map(|m| m.genes["GLI1"]).collect();
        (spearman(&dists, &ptch1), spearman(&dists, &gli1))
    } else {
        (None, None)
    };

    // Derive conservative spatial polarity score from the three geometric axes.
    let autocorr_total = (TISSUE_AUTOCORR_GENES.len() + MESENCHYME_AUTOCORR_GENES.len()) as f64;
    let avg_mi = gene_metrics
        .iter()
        .filter(|m| TISSUE_AUTOCORR_GENES.contains(&m.gene) || MESENCHYME_AUTOCORR_GENES.contains(&m.gene))
        .filter_map(|m| m.morans_i)
        .sum::<f64>()
        / autocorr_total;
    let avg_pd = gene_metrics
        .iter()
        .filter(|m| PD_GRADIENT_GENES.contains(&m.gene))
        .filter_map(|m| m.pd_spearman)
        .sum::<f64>()
        / (PD_GRADIENT_GENES.len() as f64);
    let avg_decay = match (ptch1_decay, gli1_decay) {
        (Some(p), Some(g)) => ((-p).max(0.0) + (-g).max(0.0)) / 2.0,
        _ => 0.0,
    };
    let derived_spatial_polarity =
        ((avg_mi.max(0.0) + avg_pd.max(0.0) + avg_decay) / 3.0).clamp(0.0, 1.0);

    let verdict = if let Some((gene, mean, variance)) = first_flat {
        SpatialVerdict::RejectedFlatField { gene, mean, variance }
    } else if let Some((gene, morans_i, min_required)) = first_low_i {
        SpatialVerdict::RejectedLowAutocorrelation {
            gene,
            morans_i,
            min_required,
        }
    } else if let Some((gene, pd_spearman)) = first_low_pd {
        SpatialVerdict::RejectedGradientCollapse {
            gene,
            pd_spearman,
            min_required: MIN_PD_SPEARMAN,
        }
    } else if epi_spots.is_empty() || (epi_shh_mean - mes_shh_mean) < MIN_ORGANIZER_ENRICHMENT {
        SpatialVerdict::RejectedOrganizerMislocalized {
            epi_shh: epi_shh_mean,
            mes_shh: mes_shh_mean,
            min_enrichment: MIN_ORGANIZER_ENRICHMENT,
        }
    } else if ptch1_decay.map_or(true, |r| r > MAX_DECAY_SPEARMAN) {
        SpatialVerdict::RejectedResponderDecoupled {
            gene: "PTCH1",
            decay_spearman: ptch1_decay.unwrap_or(0.0),
            max_allowed: MAX_DECAY_SPEARMAN,
        }
    } else if gli1_decay.map_or(true, |r| r > MAX_DECAY_SPEARMAN) {
        SpatialVerdict::RejectedResponderDecoupled {
            gene: "GLI1",
            decay_spearman: gli1_decay.unwrap_or(0.0),
            max_allowed: MAX_DECAY_SPEARMAN,
        }
    } else {
        SpatialVerdict::Pass
    };

    SpatialPatternAudit {
        spot_count: spots.len(),
        gene_metrics,
        epi_shh_mean,
        mes_shh_mean,
        ptch1_decay_spearman: ptch1_decay,
        gli1_decay_spearman: gli1_decay,
        derived_spatial_polarity,
        verdict,
        provenance: SPATIAL_GEOMETRY_PROVENANCE,
    }
}
