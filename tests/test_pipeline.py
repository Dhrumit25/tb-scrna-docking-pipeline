from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from tb_pipeline.config import GninaConfig, GninaTarget, ScrnaConfig
from tb_pipeline.demo import make_demo_adata, write_demo_gmt
from tb_pipeline.enrichment import hypergeometric_enrichment, read_gmt
from tb_pipeline.gnina import build_jobs, write_manifest
from tb_pipeline.io import load_input
from tb_pipeline.scrna import run_scrna


def test_scrna_config_rejects_bad_thresholds() -> None:
    with pytest.raises(ValueError, match="max_genes"):
        ScrnaConfig(min_genes=100, max_genes=100).validate()


def test_csv_loading_genes_by_cells(tmp_path: Path) -> None:
    path = tmp_path / "counts.csv"
    pd.DataFrame(
        {"cell1": [1, 0, 3], "cell2": [0, 2, 1]},
        index=["GENE1", "GENE2", "MT-1"],
    ).to_csv(path)
    adata = load_input(path)
    assert adata.shape == (2, 3)
    assert list(adata.obs_names) == ["cell1", "cell2"]
    assert list(adata.var_names) == ["GENE1", "GENE2", "MT-1"]


def test_enrichment_uses_background(tmp_path: Path) -> None:
    gmt = write_demo_gmt(tmp_path / "sets.gmt")
    result = hypergeometric_enrichment(
        [f"MAC{i:02d}" for i in range(15)],
        [f"MAC{i:02d}" for i in range(30)] + [f"GENE{i:03d}" for i in range(100)],
        read_gmt(gmt),
    )
    assert result.iloc[0]["term"] == "MACROPHAGE_PROGRAMME"
    assert result.iloc[0]["fdr_bh"] < 0.05


def test_gnina_dry_run_plan(tmp_path: Path) -> None:
    ligand_dir = tmp_path / "ligands"
    ligand_dir.mkdir()
    (ligand_dir / "drug_a.pdbqt").write_text("placeholder\n", encoding="utf-8")
    (ligand_dir / "drug_b.pdbqt").write_text("placeholder\n", encoding="utf-8")
    receptor = tmp_path / "receptor.pdbqt"
    receptor.write_text("placeholder\n", encoding="utf-8")
    config = GninaConfig(
        ligand_dir=str(ligand_dir),
        output_dir=str(tmp_path / "out"),
        targets=[GninaTarget("InhA", str(receptor), (1.0, 2.0, 3.0))],
    )
    jobs = build_jobs(config, tmp_path)
    assert len(jobs) == 2
    assert "--center_x" in jobs[0].command
    manifest = write_manifest(jobs, tmp_path / "manifest.csv")
    assert "drug_a" in manifest.read_text(encoding="utf-8")


def test_demo_end_to_end(tmp_path: Path) -> None:
    gmt = write_demo_gmt(tmp_path / "demo.gmt")
    config = ScrnaConfig(
        min_genes=80,
        max_genes=1000,
        max_mito_percent=20.0,
        n_top_genes=250,
        n_pcs=20,
        groupby="true_group",
        group_a="macrophage_like",
        group_b="t_cell_like",
        enrichment_gmt=str(gmt),
    )
    summary = run_scrna(make_demo_adata(), tmp_path / "results", config)
    assert summary["cells_after_qc"] > 200
    assert summary["clusters"] >= 3
    assert (tmp_path / "results" / "processed.h5ad").is_file()
    assert (tmp_path / "results" / "figures" / "umap_leiden.png").is_file()
    assert (tmp_path / "results" / "tables" / "cluster_markers.csv").is_file()
    assert (tmp_path / "results" / "tables" / "group_deg.csv").is_file()
    assert (tmp_path / "results" / "tables" / "enrichment.csv").is_file()
    saved = json.loads((tmp_path / "results" / "run_summary.json").read_text())
    assert saved["clusters"] == summary["clusters"]
