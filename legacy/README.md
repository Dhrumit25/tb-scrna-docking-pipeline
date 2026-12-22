# Legacy original-project scripts

The scripts under `original-project/` are preserved for provenance. They are
the phased, project-specific workflow that preceded the reusable
`tb-pipeline` package in `src/tb_pipeline/`.

They are **not the supported entry point** for new users because they contain
project-specific paths, intermediate filenames, manual cluster/state labels,
and assumptions tied to the original GSE296399 analysis. The two original
GNINA runners were identical copies; they are retained here to show how the
screen was originally organised, while new work should use the single
configurable runner:

```bash
tb-pipeline gnina --config examples/gnina.yaml --dry-run
```

The duplicate receptor PDBQT files that were inside the old `inha_screen/`
and `ethr_screen/` folders were removed during the rebuild because they were
byte-identical to the canonical copies in `receptors/`. No other legacy
script content was rewritten in the move.

Before reusing any legacy result, check sample metadata, cluster annotations,
marker evidence, receptor preparation, docking boxes, and ligand provenance
against the source data and primary literature.
