#!/usr/bin/env python3
"""Islands clustering engine for the T6SS pipeline (Crusoe version).

This script identifies genomic islands where queries for Type VI Secretion System
(T6SS) structural genes co-occur within a maximum distance threshold of 12 kb.
It processes neighbors.tsv and uses a metadata file to map genome IDs to organism
names, outputting islands.tsv and summary.tsv.
"""

import sys
import logging
import argparse
import pandas as pd
from typing import Dict, List, Set, Tuple

# Set up logging to stdout
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[logging.StreamHandler(sys.stdout)]
)
logger = logging.getLogger("islands_finder")

# The 13 target structural genes for T6SS
STRUCTURAL_GENES: List[str] = [
    "HCP", "TssA", "TssB", "TssC", "TssE", "TssF",
    "TssG", "TssH", "TssI", "TssJ", "TssK", "TssL", "TssM"
]


def map_query_to_structural_gene(query_raw: str) -> str:
    """Maps a raw HMMER query name to its canonical T6SS structural gene name.

    Args:
        query_raw: The raw query string (e.g. 'T6SS_VipA', 'TssI_alignment.1').

    Returns:
        The matching canonical structural gene name, or the cleaned raw query.
    """
    if not query_raw:
        return ""
    q = str(query_raw).split(".")[0].strip()
    
    mapping = {
        "T6SS_HCP": "HCP",
        "T6SS_VipA": "TssB",
        "T6SS_TssF": "TssF",
        "T6SS_TssG": "TssG",
        "TssI_alignment": "TssI",
        "T6SS-SciN": "TssJ",
        "T6SS-SciN PF12790": "TssJ",
        "TssK_alignment": "TssK",
        "TssL_alignment": "TssL",
        "TssM_alignment": "TssM"
    }
    
    if q in mapping:
        return mapping[q]
        
    for gene in STRUCTURAL_GENES:
        if gene.lower() in q.lower():
            return gene
            
    return q


def load_metadata(metadata_path: str) -> Dict[str, str]:
    """Loads the genome metadata mapping from a TSV file.

    Args:
        metadata_path: Path to the metadata TSV file.

    Returns:
        A dictionary mapping Assembly Accession (genome ID) to Organism Name.

    Raises:
        FileNotFoundError: If the metadata file does not exist.
        ValueError: If the metadata file is missing required columns.
    """
    logger.info("Loading metadata from %s", metadata_path)
    try:
        df = pd.read_csv(metadata_path, sep="\t")
    except FileNotFoundError as err:
        logger.error("Metadata file not found: %s", metadata_path)
        raise err
    except Exception as err:
        logger.error("Error reading metadata file: %s", str(err))
        raise err

    # Support flexible naming: 'Assembly Accession'/'genome' and 'Organism Name'/'organisms'/'organism'
    acc_col = "Assembly Accession" if "Assembly Accession" in df.columns else "genome"
    org_col = "Organism Name" if "Organism Name" in df.columns else (
        "organisms" if "organisms" in df.columns else (
            "organism" if "organism" in df.columns else "org"
        )
    )

    if acc_col not in df.columns or org_col not in df.columns:
        err_msg = (
            f"Metadata file missing key columns. Found: {df.columns.tolist()}"
        )
        logger.error(err_msg)
        raise ValueError(err_msg)

    # Filter out empty or null mappings
    df_clean = df.dropna(subset=[acc_col, org_col])
    mapping = dict(zip(df_clean[acc_col].astype(str), df_clean[org_col].astype(str)))
    logger.info("Successfully loaded metadata mapping for %d genomes", len(mapping))
    return mapping


def load_neighbors(neighbors_path: str) -> pd.DataFrame:
    """Loads the neighbors TSV file containing genomic context.

    Args:
        neighbors_path: Path to the neighbors.tsv file.

    Returns:
        A pandas DataFrame containing neighbors data.

    Raises:
        FileNotFoundError: If the file does not exist.
        ValueError: If the file is empty or missing required columns.
    """
    logger.info("Loading neighbors from %s", neighbors_path)
    try:
        df = pd.read_csv(neighbors_path, sep="\t")
    except FileNotFoundError as err:
        logger.error("Neighbors file not found: %s", neighbors_path)
        raise err
    except Exception as err:
        logger.error("Error reading neighbors file: %s", str(err))
        raise err

    if df.empty:
        logger.warning("Neighbors file is empty: %s", neighbors_path)
        return df

    # Check for core columns needed for logic
    required_cols = ["genome", "contig", "start", "end", "pid", "queries", "neoff"]
    missing = [c for c in required_cols if c not in df.columns]
    if missing:
        err_msg = f"Neighbors file missing required columns: {missing}"
        logger.error(err_msg)
        raise ValueError(err_msg)

    logger.info("Successfully loaded %d neighbor records", len(df))
    return df


def cluster_islands(
    df: pd.DataFrame,
    metadata_map: Dict[str, str],
    max_dist: int = 12000,
    hmmer_path: str = None
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Clusters target structural genes into islands and evaluates completeness.

    Args:
        df: The neighbors DataFrame.
        metadata_map: Mapping from genome IDs to organism names.
        max_dist: Maximum distance in bp to cluster consecutive target genes.
        hmmer_path: Optional path to hmmer.tsv to extract HMM match coverage.

    Returns:
        A tuple of (islands_df, summary_df).
    """
    if df.empty:
        logger.warning("Empty input DataFrame. Returning empty results.")
        return pd.DataFrame(), pd.DataFrame()

    # Load HMM coverage if available
    coverage_map: Dict[Tuple[str, str], str] = {}
    if hmmer_path:
        import os
        logger.info("Loading HMM coverage from %s", hmmer_path)
        try:
            hmmer_df = pd.read_csv(hmmer_path, sep="\t")
            if "genome" in hmmer_df.columns and "pid" in hmmer_df.columns and "coverage" in hmmer_df.columns:
                coverage_map = dict(
                    zip(
                        zip(hmmer_df["genome"].astype(str), hmmer_df["pid"].astype(str)),
                        hmmer_df["coverage"].astype(str)
                    )
                )
        except Exception as err:
            logger.warning("Could not load coverage from hmmer file: %s", str(err))

    # Identify target genes (HMMER query hits) using neoff == 0
    target_rows = df[df["neoff"] == 0]
    target_gene_map: Dict[Tuple[str, str, str, int, int], str] = {}
    
    for _, row in target_rows.iterrows():
        key = (row["genome"], row["contig"], row["pid"], int(row["start"]), int(row["end"]))
        # Support comma-separated queries by checking if any matches STRUCTURAL_GENES after mapping
        if pd.notna(row["queries"]):
            q_list = [q.strip() for q in str(row["queries"]).split(",")]
            for q in q_list:
                mapped_g = map_query_to_structural_gene(q)
                if mapped_g in STRUCTURAL_GENES:
                    target_gene_map[key] = mapped_g
                    break

    # Get unique genes in the dataset to avoid redundancy from overlapping contexts
    unique_genes_df = df.drop_duplicates(subset=["genome", "contig", "pid", "start", "end"]).copy()
    
    # Restructure target genes into a DataFrame for easier grouping
    target_genes_list = []
    for key, q in target_gene_map.items():
        genome, contig, pid, start, end = key
        target_genes_list.append({
            "genome": genome,
            "contig": contig,
            "pid": pid,
            "start": start,
            "end": end,
            "query": q
        })
    target_df = pd.DataFrame(target_genes_list)

    islands_records: List[pd.DataFrame] = []
    summary_records: List[Dict[str, any]] = []

    # Process genome by genome
    all_genomes = df["genome"].unique()
    for gen in all_genomes:
        organism = metadata_map.get(gen, "Unknown Organism")
        gen_targets = target_df[target_df["genome"] == gen]
        
        complete_count = 0
        incomplete_count = 0
        island_counter = 0

        # Group by contig within genome
        for contig, group in gen_targets.groupby("contig"):
            sorted_targets = group.sort_values("start").to_dict("records")
            
            # Group consecutive target genes into clusters based on the distance threshold
            clusters: List[List[Dict[str, any]]] = []
            current_cluster: List[Dict[str, any]] = []
            
            for tg in sorted_targets:
                if not current_cluster:
                    current_cluster.append(tg)
                else:
                    prev_tg = current_cluster[-1]
                    dist = tg["start"] - prev_tg["end"]
                    if dist <= max_dist:
                        current_cluster.append(tg)
                    else:
                        clusters.append(current_cluster)
                        current_cluster = [tg]
            if current_cluster:
                clusters.append(current_cluster)

            # Analyze completeness of each island and extract all nested genes
            for cluster in clusters:
                island_counter += 1
                island_id = f"{gen}_{island_counter}"

                # Calculate completeness
                present_queries = {tg["query"] for tg in cluster}
                missing_genes = [g for g in STRUCTURAL_GENES if g not in present_queries]

                if len(missing_genes) == 0:
                    completeness = "Complete"
                    missing_str = "Complete"
                    complete_count += 1
                else:
                    completeness = "Incomplete"
                    missing_str = ";".join(missing_genes)
                    incomplete_count += 1

                # Define coordinate range of the island
                island_start = min(tg["start"] for tg in cluster)
                island_end = max(tg["end"] for tg in cluster)

                # Extract all genes (both target and non-target) that fall within this range
                contig_genes = unique_genes_df[
                    (unique_genes_df["genome"] == gen) &
                    (unique_genes_df["contig"] == contig) &
                    (unique_genes_df["start"] >= island_start) &
                    (unique_genes_df["end"] <= island_end)
                ].sort_values("start").copy()

                # Add metadata columns
                contig_genes["island"] = island_id
                contig_genes["organism"] = organism
                contig_genes["completness"] = completeness
                contig_genes["missing"] = missing_str

                # Add query and coverage columns
                queries_col = []
                coverages_col = []
                for _, g_row in contig_genes.iterrows():
                    g_key = (gen, contig, g_row["pid"], int(g_row["start"]), int(g_row["end"]))
                    if g_key in target_gene_map:
                        queries_col.append(target_gene_map[g_key])
                        cov_key = (str(gen), str(g_row["pid"]))
                        coverages_col.append(coverage_map.get(cov_key, "N/A"))
                    else:
                        queries_col.append("accessory")
                        coverages_col.append("N/A")
                contig_genes["query"] = queries_col
                contig_genes["coverage"] = coverages_col

                # Assign 1-based order within the island
                contig_genes = contig_genes.reset_index(drop=True)
                contig_genes["order"] = contig_genes.index + 1

                # Rename coordinate column 'end' to 'stop'
                contig_genes = contig_genes.rename(columns={"end": "stop"})

                islands_records.append(contig_genes)

        summary_records.append({
            "genome": gen,
            "organism": organism,
            "complete": complete_count,
            "incomplete": incomplete_count
        })

    # Concatenate all island records
    if islands_records:
        final_islands_df = pd.concat(islands_records, ignore_index=True)
        # Select and order columns strictly as requested
        output_cols = [
            "genome", "organism", "island", "order", "pid", "gene",
            "query", "coverage", "product", "start", "stop", "strand", "frame", "locus_tag",
            "completness", "missing"
        ]
        # Keep only existing columns that are requested, filling missing ones if any
        final_islands_df = final_islands_df.reindex(columns=output_cols)
    else:
        final_islands_df = pd.DataFrame(columns=[
            "genome", "organism", "island", "order", "pid", "gene",
            "query", "coverage", "product", "start", "stop", "strand", "frame", "locus_tag",
            "completness", "missing"
        ])

    final_summary_df = pd.DataFrame(summary_records)
    logger.info("Clustering completed: found %d complete and %d incomplete islands across %d genomes",
                final_summary_df["complete"].sum(), final_summary_df["incomplete"].sum(), len(all_genomes))
    return final_islands_df, final_summary_df


def write_outputs(df_islands: pd.DataFrame, df_summary: pd.DataFrame, out_islands: str, out_summary: str) -> None:
    """Writes the results DataFrames to TSV files.

    Args:
        df_islands: Detailed islands DataFrame.
        df_summary: High-level summary DataFrame.
        out_islands: Path to write islands.tsv.
        out_summary: Path to write summary.tsv.

    Raises:
        IOError: If files cannot be written.
    """
    logger.info("Writing islands details to %s", out_islands)
    try:
        df_islands.to_csv(out_islands, sep="\t", index=False)
        logger.info("Successfully wrote islands detail TSV")
    except Exception as err:
        logger.error("Failed to write islands detail TSV: %s", str(err))
        raise err

    logger.info("Writing summary to %s", out_summary)
    try:
        df_summary.to_csv(out_summary, sep="\t", index=False)
        logger.info("Successfully wrote summary TSV")
    except Exception as err:
        logger.error("Failed to write summary TSV: %s", str(err))
        raise err


def main() -> None:
    """Main execution block of the script."""
    parser = argparse.ArgumentParser(
        description="Identify genomic islands for T6SS structural genes (Crusoe)."
    )
    parser.add_argument(
        "-i", "--input", required=True,
        help="Path to input neighbors.tsv file"
    )
    parser.add_argument(
        "-m", "--metadata", required=True,
        help="Path to metadata file (e.g. burkholderia_genomes_ncbi.txt)"
    )
    parser.add_argument(
        "-o", "--output-islands", required=True,
        help="Path to write output islands.tsv"
    )
    parser.add_argument(
        "-s", "--output-summary", required=True,
        help="Path to write output summary.tsv"
    )
    parser.add_argument(
        "-d", "--max-dist", type=int, default=12000,
        help="Maximum distance threshold in bp (default: 12000)"
    )
    parser.add_argument(
        "--hmmer", required=False, default=None,
        help="Path to HMMER results TSV to extract HMM coverage"
    )

    args = parser.parse_args()

    try:
        metadata_map = load_metadata(args.metadata)
        df_neighbors = load_neighbors(args.input)
        df_islands, df_summary = cluster_islands(
            df_neighbors, metadata_map, args.max_dist, args.hmmer
        )
        write_outputs(df_islands, df_summary, args.output_islands, args.output_summary)
        logger.info("Workflow finished successfully.")
    except Exception as err:
        logger.error("Execution failed: %s", str(err))
        sys.exit(1)


if __name__ == "__main__":
    main()
