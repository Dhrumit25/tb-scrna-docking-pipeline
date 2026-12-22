from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

from .config import ScrnaConfig, load_gnina_config, load_scrna_config
from .demo import make_demo_adata, write_demo_gmt
from .gnina import build_jobs, run_jobs, write_manifest
from .io import load_input
from .scrna import run_scrna


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="tb-pipeline",
        description="Reusable scRNA-seq processing and GNINA docking workflow.",
    )
    parser.add_argument("--verbose", action="store_true", help="Show debug logging")
    sub = parser.add_subparsers(dest="command", required=True)

    demo = sub.add_parser("demo", help="Run the full scRNA workflow on synthetic data")
    demo.add_argument("--output-dir", default="results/demo")

    scrna = sub.add_parser("scrna", help="Process 10x, h5ad, or count CSV data")
    scrna.add_argument(
        "--input",
        required=True,
        help="10x folder, parent of samples, .h5ad, or .csv",
    )
    scrna.add_argument("--output-dir", default="results/scrna")
    scrna.add_argument("--config", help="YAML config; see examples/scrna.yaml")
    scrna.add_argument(
        "--csv-orientation",
        choices=["genes_by_cells", "cells_by_genes"],
        default="genes_by_cells",
    )

    gnina = sub.add_parser("gnina", help="Plan or run GNINA docking jobs")
    gnina.add_argument("--config", required=True, help="YAML config; see examples/gnina.yaml")
    gnina.add_argument("--dry-run", action="store_true", help="Write commands without docking")
    gnina.add_argument("--overwrite", action="store_true", help="Redo existing outputs")
    gnina.add_argument("--manifest", help="Manifest CSV path")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
    )
    try:
        if args.command == "demo":
            output = Path(args.output_dir)
            gmt = write_demo_gmt(output / "demo_gene_sets.gmt")
            config = ScrnaConfig(
                min_genes=80,
                max_genes=1000,
                max_mito_percent=20.0,
                n_top_genes=250,
                n_pcs=20,
                n_neighbors=15,
                groupby="true_group",
                group_a="macrophage_like",
                group_b="t_cell_like",
                enrichment_gmt=str(gmt),
            )
            summary = run_scrna(make_demo_adata(), output, config)
            print(json.dumps(summary, indent=2, default=str))
            return 0

        if args.command == "scrna":
            config = load_scrna_config(args.config)
            adata = load_input(args.input, args.csv_orientation)
            summary = run_scrna(adata, args.output_dir, config)
            print(json.dumps(summary, indent=2, default=str))
            return 0

        if args.command == "gnina":
            config_path = Path(args.config).resolve()
            config = load_gnina_config(config_path)
            jobs = build_jobs(config, base_dir=config_path.parent)
            manifest = Path(args.manifest) if args.manifest else (
                config_path.parent / config.output_dir / "gnina_manifest.csv"
            )
            write_manifest(jobs, manifest)
            print(f"Planned {len(jobs)} GNINA jobs. Manifest: {manifest}")
            if args.dry_run:
                for job in jobs[:5]:
                    print(" ".join(job.command))
                if len(jobs) > 5:
                    print(f"... and {len(jobs) - 5} more jobs")
                return 0
            completed = run_jobs(jobs, config.gnina_binary, overwrite=args.overwrite)
            print(f"Completed {completed} new GNINA jobs.")
            return 0
    except (FileNotFoundError, ValueError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
