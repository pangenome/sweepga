// Tree-based sparsification for PAF alignments
// Port of allwave's knn_graph module for filtering existing alignments.
//
// The sparsification enum lives in `knn_graph` (unified grammar; see
// `knn_graph::SparsificationStrategy`). This module exposes the
// alignment-level helper (`tree_keep_ranks`) that consume the already-parsed `k_nearest`/`k_farthest`/`random_fraction`
// fields.

use std::collections::{HashMap, HashSet};

/// Extract PanSN genome prefix from sequence name
/// Example: "HG002#1#chr1" -> "HG002#1#"
fn extract_genome_prefix(seq_name: &str) -> String {
    // Look for PanSN format: genome#haplotype#chromosome
    let parts: Vec<&str> = seq_name.split('#').collect();
    if parts.len() >= 2 {
        format!("{}#{}#", parts[0], parts[1])
    } else {
        // Fallback: use whole name as genome
        seq_name.to_string()
    }
}

/// PAF alignment record (minimal fields needed for filtering)
#[derive(Debug, Clone)]
#[allow(dead_code)]
pub(crate) struct PafAlignment {
    pub query_name: String,
    pub target_name: String,
    pub matches: u64,
    pub block_length: u64,
    pub identity: f64,
}

/// Build genome-pair identity matrix from PAF alignments
/// Returns map of (genome1, genome2) -> weighted average identity
pub(crate) fn build_identity_matrix(alignments: &[PafAlignment]) -> HashMap<(String, String), f64> {
    let mut genome_pairs: HashMap<(String, String), (f64, f64)> = HashMap::new();

    for aln in alignments {
        let query_genome = extract_genome_prefix(&aln.query_name);
        let target_genome = extract_genome_prefix(&aln.target_name);

        // Skip self-comparisons
        if query_genome == target_genome {
            continue;
        }

        // Canonical key (sorted order)
        let key = if query_genome < target_genome {
            (query_genome, target_genome)
        } else {
            (target_genome, query_genome)
        };

        // Accumulate total matches and total block length for weighted calculation
        let entry = genome_pairs.entry(key).or_insert((0.0, 0.0));
        entry.0 += aln.matches as f64;
        entry.1 += aln.block_length as f64;
    }

    // Calculate weighted average ANI for each genome pair
    genome_pairs
        .into_iter()
        .map(|(key, (total_matches, total_length))| {
            let identity = if total_length > 0.0 {
                total_matches / total_length
            } else {
                0.0
            };
            (key, identity)
        })
        .collect()
}

/// Select k-nearest and k-farthest neighbors for each genome
/// Returns set of (genome1, genome2) pairs to keep (canonical order)
pub(crate) fn select_tree_pairs(
    identity_matrix: &HashMap<(String, String), f64>,
    k_nearest: usize,
    k_farthest: usize,
    random_fraction: f64,
) -> HashSet<(String, String)> {
    use std::collections::hash_map::DefaultHasher;
    use std::hash::{Hash, Hasher};

    // Collect all unique genomes
    let mut genomes = HashSet::new();
    for (g1, g2) in identity_matrix.keys() {
        genomes.insert(g1.clone());
        genomes.insert(g2.clone());
    }

    let mut selected_pairs = HashSet::new();

    // For each genome, select k-nearest and k-farthest neighbors
    for genome in &genomes {
        // Get all pairs involving this genome
        let mut neighbors: Vec<(&String, f64)> = identity_matrix
            .iter()
            .filter_map(|((g1, g2), &identity)| {
                if g1 == genome {
                    Some((g2, identity))
                } else if g2 == genome {
                    Some((g1, identity))
                } else {
                    None
                }
            })
            .collect();

        // Sort by identity (descending for nearest, ascending for farthest)
        neighbors.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap());

        // Select k-nearest (highest identity)
        for (neighbor, _) in neighbors.iter().take(k_nearest) {
            let pair = if genome < *neighbor {
                (genome.clone(), (*neighbor).clone())
            } else {
                ((*neighbor).clone(), genome.clone())
            };
            selected_pairs.insert(pair);
        }

        // Select k-farthest (lowest identity)
        if k_farthest > 0 {
            neighbors.reverse();
            for (neighbor, _) in neighbors.iter().take(k_farthest) {
                let pair = if genome < *neighbor {
                    (genome.clone(), (*neighbor).clone())
                } else {
                    ((*neighbor).clone(), genome.clone())
                };
                selected_pairs.insert(pair);
            }
        }
    }

    // Add random pairs using hash-based selection (deterministic but pseudo-random)
    if random_fraction > 0.0 {
        let threshold = (random_fraction * u64::MAX as f64) as u64;

        for (pair, _) in identity_matrix.iter() {
            // Hash the genome pair names (order-independent for canonical pairs)
            let mut hasher = DefaultHasher::new();
            pair.0.hash(&mut hasher);
            pair.1.hash(&mut hasher);
            let hash_value = hasher.finish();

            // Keep pair if hash is below threshold
            if hash_value <= threshold {
                selected_pairs.insert(pair.clone());
            }
        }
    }

    selected_pairs
}

/// Filter PAF alignments using tree-based sparsification
/// Returns indices of alignments to keep
pub(crate) fn filter_tree_based(
    alignments: &[PafAlignment],
    k_nearest: usize,
    k_farthest: usize,
    random_fraction: f64,
) -> Vec<usize> {
    // Build identity matrix from alignments
    let identity_matrix = build_identity_matrix(alignments);

    // Select genome pairs to keep
    let selected_pairs =
        select_tree_pairs(&identity_matrix, k_nearest, k_farthest, random_fraction);

    // Filter alignments based on selected pairs
    let mut keep_indices = Vec::new();
    for (i, aln) in alignments.iter().enumerate() {
        let query_genome = extract_genome_prefix(&aln.query_name);
        let target_genome = extract_genome_prefix(&aln.target_name);

        // Skip self-comparisons
        if query_genome == target_genome {
            continue;
        }

        // Check if this pair is selected
        let pair = if query_genome < target_genome {
            (query_genome, target_genome)
        } else {
            (target_genome, query_genome)
        };

        if selected_pairs.contains(&pair) {
            keep_indices.push(i);
        }
    }

    keep_indices
}

/// Ranks of the records that tree sparsification keeps: records between the
/// genome pairs chosen from the identity matrix of `metadata`.
pub fn tree_keep_ranks(
    metadata: &[crate::paf_filter::RecordMeta],
    k_nearest: usize,
    k_farthest: usize,
    random_fraction: f64,
) -> HashSet<usize> {
    let alignments: Vec<PafAlignment> = metadata
        .iter()
        .map(|m| PafAlignment {
            query_name: m.query_name.clone(),
            target_name: m.target_name.clone(),
            matches: m.matches,
            block_length: m.block_length,
            identity: m.identity,
        })
        .collect();
    filter_tree_based(&alignments, k_nearest, k_farthest, random_fraction)
        .into_iter()
        .map(|i| metadata[i].rank)
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_extract_genome_prefix() {
        assert_eq!(extract_genome_prefix("HG002#1#chr1"), "HG002#1#");
        assert_eq!(extract_genome_prefix("HG002#2#chr2"), "HG002#2#");
        assert_eq!(extract_genome_prefix("NA12878#1#chrX"), "NA12878#1#");
        assert_eq!(extract_genome_prefix("simple"), "simple");
    }
}
