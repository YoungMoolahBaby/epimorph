//! Zero-dependency streaming 10x Genomics Cell Ranger MEX (`genes.tsv` + `matrix.mtx`) aggregator.
//!
//! Computes:
//! 1. Whole-sample pseudobulk gene counts across all cell barcodes in a sample.
//! 2. Marker-stratified compartment pseudobulk (`mesenchyme`, `epithelium`, `macrophage`,
//!    `endothelium`, `schwann_nerve`) directly from cell-level UMI counts, avoiding whole-tissue
//!    cellular dilution when auditing mesenchymal blastema or paracrine L-R axes.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

/// Reads a 10x `genes.tsv` / `features.tsv` (1-indexed rows in `matrix.mtx`).
/// Uses column 2 (gene symbol) when present, falling back to column 1.
pub fn read_mex_genes(path: &Path) -> Result<Vec<String>, String> {
    let file = File::open(path).map_err(|e| format!("open '{}': {}", path.display(), e))?;
    let reader = BufReader::new(file);
    let mut genes = Vec::new();
    for line in reader.lines() {
        let l = line.map_err(|e| format!("read '{}': {}", path.display(), e))?;
        let trimmed = l.trim_start_matches('\u{feff}').trim();
        if trimmed.is_empty() {
            continue;
        }
        let mut parts = trimmed.split('\t');
        let col1 = parts.next().unwrap_or("").trim();
        let col2 = parts.next().map(str::trim).filter(|s| !s.is_empty());
        genes.push(col2.unwrap_or(col1).to_string());
    }
    if genes.is_empty() {
        return Err(format!("no genes found in '{}'", path.display()));
    }
    Ok(genes)
}

#[derive(Clone, Debug)]
pub struct WholePseudobulk {
    pub total_cells: usize,
    pub total_umis: u64,
    pub counts: BTreeMap<String, u64>,
}

/// Streams a MatrixMarket coordinate file (`matrix.mtx`) and sums UMI counts per gene across all cells.
pub fn aggregate_mex_whole(genes_path: &Path, mtx_path: &Path) -> Result<WholePseudobulk, String> {
    let genes = read_mex_genes(genes_path)?;
    let file = File::open(mtx_path).map_err(|e| format!("open '{}': {}", mtx_path.display(), e))?;
    let reader = BufReader::new(file);

    let mut header_seen = false;
    let mut n_genes = 0usize;
    let mut n_cells = 0usize;
    let mut row_sums: Vec<u64> = vec![0; genes.len()];
    let mut total_umis: u64 = 0;

    for (line_no, line_res) in reader.lines().enumerate() {
        let line = line_res.map_err(|e| format!("read '{}': {}", mtx_path.display(), e))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('%') {
            continue;
        }
        let mut it = trimmed.split_whitespace();
        if !header_seen {
            n_genes = it
                .next()
                .and_then(|s| s.parse::<usize>().ok())
                .ok_or_else(|| format!("line {}: invalid nrows", line_no + 1))?;
            n_cells = it
                .next()
                .and_then(|s| s.parse::<usize>().ok())
                .ok_or_else(|| format!("line {}: invalid ncols", line_no + 1))?;
            if n_genes != genes.len() {
                return Err(format!(
                    "gene count mismatch: genes.tsv has {}, matrix.mtx header has {}",
                    genes.len(),
                    n_genes
                ));
            }
            header_seen = true;
            continue;
        }

        let row_1idx: usize = it
            .next()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| format!("line {}: invalid row index", line_no + 1))?;
        let col_1idx: usize = it
            .next()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| format!("line {}: invalid col index", line_no + 1))?;
        let val_str = it
            .next()
            .ok_or_else(|| format!("line {}: missing count value", line_no + 1))?;
        let count: u64 = val_str
            .parse::<u64>()
            .or_else(|_| val_str.parse::<f64>().map(|f| f.round().max(0.0) as u64))
            .map_err(|_| format!("line {}: invalid count '{}'", line_no + 1, val_str))?;

        if row_1idx == 0 || row_1idx > n_genes {
            return Err(format!("line {}: row {} out of bounds 1..={}", line_no + 1, row_1idx, n_genes));
        }
        if col_1idx == 0 || col_1idx > n_cells {
            return Err(format!("line {}: col {} out of bounds 1..={}", line_no + 1, col_1idx, n_cells));
        }
        row_sums[row_1idx - 1] += count;
        total_umis += count;
    }
    if !header_seen {
        return Err(format!("missing MatrixMarket size header in '{}'", mtx_path.display()));
    }

    let mut counts: BTreeMap<String, u64> = BTreeMap::new();
    for (g, c) in genes.into_iter().zip(row_sums.into_iter()) {
        *counts.entry(g).or_insert(0) += c;
    }

    Ok(WholePseudobulk {
        total_cells: n_cells,
        total_umis,
        counts,
    })
}

/// Canonical cell-type compartments inferred via mutually-competitive lineage marker scores.
pub const COMPARTMENTS: &[&str] = &[
    "mesenchyme",
    "epithelium",
    "macrophage",
    "endothelium",
    "schwann_nerve",
];

/// Canonical lineage classifier markers (case-insensitive MGI/HGNC symbols) chosen to be
/// strictly orthogonal to cell-cycle genes, Stage 2 blastema identity (`Prrx1`/`Msx1`/`Pdgfra`/`Lef1`/`Axin2`),
/// and paracrine L-R ligands/receptors so cell-type assignment never circularly biases downstream gates!
const COMPARTMENT_MARKERS: &[(&str, &[&str])] = &[
    // Stromal/fibroblast/mesenchymal lineage markers (disjoint from Prrx1/Msx1/Pdgfra/Lef1/Axin2)
    ("mesenchyme", &["COL1A2", "COL3A1", "LUM", "DCN", "DPT", "FBLN1", "TWIST2"]),
    // Keratinocyte / wound epidermis markers (disjoint from Krt17/Tp63/Dlx5/Wnt5a)
    ("epithelium", &["KRT14", "KRT5", "KRT15", "EPCAM", "CDH1"]),
    // Myeloid / macrophage lineage markers (disjoint from Mrc1/Arg1/Il10/Tgfb3)
    ("macrophage", &["ADGRE1", "CD68", "CSF1R", "C1QA", "C1QB", "LYZ2"]),
    // Vascular endothelial markers (disjoint from Kdr/Vegfa)
    ("endothelium", &["PECAM1", "CDH5", "CLDN5", "VWF", "EMCN"]),
    // Schwann cell / peripheral glia markers (disjoint from Pdgfa/Osm/Nrg1/Ntrk1)
    ("schwann_nerve", &["SOX10", "PLP1", "MPZ", "MBP", "NGFR", "S100B"]),
];

#[derive(Clone, Debug)]
pub struct CompartmentPseudobulk {
    pub total_cells: usize,
    pub compartment_cells: BTreeMap<String, usize>,
    pub compartment_umis: BTreeMap<String, u64>,
    pub counts: BTreeMap<String, BTreeMap<String, u64>>,
}

/// Two-pass streaming compartment stratifier over a 10x Cell Ranger MEX triplet:
/// - Pass 1: scores each cell barcode across canonical lineage markers (assigning each cell with
///   marker UMI sum >= 2 to its dominant compartment, avoiding circular selection on target genes).
/// - Pass 2: aggregates full genome-wide UMI counts per compartment!
pub fn aggregate_mex_compartments(
    genes_path: &Path,
    mtx_path: &Path,
) -> Result<CompartmentPseudobulk, String> {
    let genes = read_mex_genes(genes_path)?;
    let n_genes = genes.len();

    // Map row_0idx -> compartment index (0..5) if row is a lineage classifier marker.
    let mut marker_row: Vec<Option<usize>> = vec![None; n_genes];
    for (r_idx, g) in genes.iter().enumerate() {
        let up = g.to_ascii_uppercase();
        for (c_idx, &(_, markers)) in COMPARTMENT_MARKERS.iter().enumerate() {
            if markers.contains(&up.as_str()) {
                marker_row[r_idx] = Some(c_idx);
                break;
            }
        }
    }

    // Pass 1: classify each cell barcode.
    let file1 = File::open(mtx_path).map_err(|e| format!("open '{}': {}", mtx_path.display(), e))?;
    let reader1 = BufReader::new(file1);
    let mut header_seen = false;
    let mut n_cells = 0usize;
    let mut cell_scores: Vec<[u32; 5]> = Vec::new();

    for (line_no, line_res) in reader1.lines().enumerate() {
        let line = line_res.map_err(|e| format!("read '{}': {}", mtx_path.display(), e))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('%') {
            continue;
        }
        let mut it = trimmed.split_whitespace();
        if !header_seen {
            let hdr_genes: usize = it
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| format!("line {}: invalid nrows", line_no + 1))?;
            n_cells = it
                .next()
                .and_then(|s| s.parse().ok())
                .ok_or_else(|| format!("line {}: invalid ncols", line_no + 1))?;
            if hdr_genes != n_genes {
                return Err(format!(
                    "gene count mismatch: genes.tsv has {}, matrix.mtx header has {}",
                    n_genes, hdr_genes
                ));
            }
            cell_scores = vec![[0u32; 5]; n_cells];
            header_seen = true;
            continue;
        }
        let row_1idx: usize = it
            .next()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| format!("line {}: invalid row", line_no + 1))?;
        if row_1idx == 0 || row_1idx > n_genes {
            return Err(format!("line {}: row {} out of bounds 1..={}", line_no + 1, row_1idx, n_genes));
        }
        let col_1idx: usize = it
            .next()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| format!("line {}: invalid col", line_no + 1))?;
        if col_1idx == 0 || col_1idx > n_cells {
            return Err(format!("line {}: col {} out of bounds 1..={}", line_no + 1, col_1idx, n_cells));
        }
        if let Some(c_idx) = marker_row[row_1idx - 1] {
            let val_str = it.next().unwrap_or("0");
            let count: u32 = val_str
                .parse::<u32>()
                .or_else(|_| val_str.parse::<f64>().map(|f| f.round().max(0.0) as u32))
                .unwrap_or(0);
            cell_scores[col_1idx - 1][c_idx] = cell_scores[col_1idx - 1][c_idx].saturating_add(count);
        }
    }
    if !header_seen {
        return Err(format!("missing MatrixMarket size header in '{}'", mtx_path.display()));
    }

    let mut cell_comp: Vec<Option<usize>> = vec![None; n_cells];
    let mut comp_cell_counts = [0usize; 5];
    for (cell_idx, scores) in cell_scores.iter().enumerate() {
        let mut best_c = 0usize;
        let mut best_s = 0u32;
        let mut second_s = 0u32;
        for (c, &s) in scores.iter().enumerate() {
            if s > best_s {
                second_s = best_s;
                best_s = s;
                best_c = c;
            } else if s > second_s {
                second_s = s;
            }
        }
        // Require >= 2 marker UMIs and strict dominance (best >= 2 * second) to avoid doublets/ambiguous cells.
        if best_s >= 2 && best_s >= second_s.saturating_mul(2) {
            cell_comp[cell_idx] = Some(best_c);
            comp_cell_counts[best_c] += 1;
        }
    }

    // Pass 2: sum full genome-wide UMI counts per compartment.
    let mut comp_row_sums: Vec<[u64; 5]> = vec![[0u64; 5]; n_genes];
    let mut comp_umis = [0u64; 5];

    let file2 = File::open(mtx_path).map_err(|e| format!("open '{}': {}", mtx_path.display(), e))?;
    let reader2 = BufReader::new(file2);
    header_seen = false;
    for line_res in reader2.lines() {
        let line = line_res.map_err(|e| format!("read '{}': {}", mtx_path.display(), e))?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('%') {
            continue;
        }
        if !header_seen {
            header_seen = true;
            continue;
        }
        let mut it = trimmed.split_whitespace();
        let row_1idx: usize = match it.next().and_then(|s| s.parse().ok()) {
            Some(v) if v >= 1 && v <= n_genes => v,
            _ => continue,
        };
        let col_1idx: usize = match it.next().and_then(|s| s.parse().ok()) {
            Some(v) if v >= 1 && v <= n_cells => v,
            _ => continue,
        };
        if let Some(c_idx) = cell_comp[col_1idx - 1] {
            let val_str = it.next().unwrap_or("0");
            let count: u64 = val_str
                .parse::<u64>()
                .or_else(|_| val_str.parse::<f64>().map(|f| f.round().max(0.0) as u64))
                .unwrap_or(0);
            comp_row_sums[row_1idx - 1][c_idx] += count;
            comp_umis[c_idx] += count;
        }
    }

    let mut compartment_cells = BTreeMap::new();
    let mut compartment_umis = BTreeMap::new();
    let mut counts: BTreeMap<String, BTreeMap<String, u64>> = BTreeMap::new();
    for (c_idx, &cname) in COMPARTMENTS.iter().enumerate() {
        compartment_cells.insert(cname.to_string(), comp_cell_counts[c_idx]);
        compartment_umis.insert(cname.to_string(), comp_umis[c_idx]);
        counts.insert(cname.to_string(), BTreeMap::new());
    }

    for (r_idx, g) in genes.into_iter().enumerate() {
        for (c_idx, &cname) in COMPARTMENTS.iter().enumerate() {
            let v = comp_row_sums[r_idx][c_idx];
            *counts.get_mut(cname).unwrap().entry(g.clone()).or_insert(0) += v;
        }
    }

    Ok(CompartmentPseudobulk {
        total_cells: n_cells,
        compartment_cells,
        compartment_umis,
        counts,
    })
}
