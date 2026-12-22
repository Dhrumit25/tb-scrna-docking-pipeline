from __future__ import annotations

from pathlib import Path

import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests


def read_gmt(path: str | Path) -> dict[str, set[str]]:
    """Read a GMT gene-set file without needing an internet service."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"GMT file not found: {path}")
    gene_sets: dict[str, set[str]] = {}
    for line_no, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            raise ValueError(f"Invalid GMT line {line_no}: expected name, description, genes")
        gene_sets[parts[0]] = {gene for gene in parts[2:] if gene}
    if not gene_sets:
        raise ValueError(f"No gene sets found in {path}")
    return gene_sets


def hypergeometric_enrichment(
    query_genes: list[str],
    background_genes: list[str],
    gene_sets: dict[str, set[str]],
    min_overlap: int = 2,
) -> pd.DataFrame:
    """Over-representation analysis with an explicit tested-gene background.

    The background matters: using every gene in a database when only a subset
    was measured can make pathways look artificially enriched.
    """
    background = set(background_genes)
    query = [gene for gene in dict.fromkeys(query_genes) if gene in background]
    if not query:
        return pd.DataFrame(
            columns=[
                "term", "overlap", "query_size", "term_size_in_background",
                "background_size", "p_value", "fdr_bh", "genes",
            ]
        )
    rows = []
    for term, genes in gene_sets.items():
        term_in_background = genes & background
        overlap = sorted(set(query) & term_in_background)
        if len(overlap) < min_overlap or not term_in_background:
            continue
        # sf(k-1) is P(X >= k), the usual one-sided enrichment tail.
        p_value = hypergeom.sf(
            len(overlap) - 1, len(background), len(term_in_background), len(query)
        )
        rows.append(
            {
                "term": term,
                "overlap": len(overlap),
                "query_size": len(query),
                "term_size_in_background": len(term_in_background),
                "background_size": len(background),
                "p_value": float(p_value),
                "genes": ";".join(overlap),
            }
        )
    if not rows:
        return pd.DataFrame(
            columns=[
                "term", "overlap", "query_size", "term_size_in_background",
                "background_size", "p_value", "fdr_bh", "genes",
            ]
        )
    result = pd.DataFrame(rows)
    result["fdr_bh"] = multipletests(result["p_value"], method="fdr_bh")[1]
    return result.sort_values(["fdr_bh", "p_value", "term"]).reset_index(drop=True)
