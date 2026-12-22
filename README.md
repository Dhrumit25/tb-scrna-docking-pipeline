# TB scRNA-seq and docking pipeline

**Single-cell RNA-seq analysis pipeline with Scanpy, plus GNINA molecular docking for tuberculosis drug repurposing**

[![CI](https://github.com/Dhrumit25/tb-scrna-docking-pipeline/actions/workflows/ci.yml/badge.svg)](https://github.com/Dhrumit25/tb-scrna-docking-pipeline/actions/workflows/ci.yml)

A reusable single-cell RNA-seq analysis pipeline for Scanpy scRNA-seq QC, clustering, UMAP, marker genes, differential expression and enrichment, developed alongside GNINA molecular docking against the tuberculosis targets InhA and EthR. It is a host–pathogen transcriptomics and drug-repurposing project example: the scRNA-seq and docking modules can also be run independently on other datasets and targets.

## Start here

**New to GitHub/Python? Start here:** read the
[beginner guide](docs/beginner_guide.md). It explains, in plain steps, how to
download the project as a ZIP, install Python, open a terminal, run the demo,
find the output pictures/tables, and fix common errors.

**Already comfortable with Python and the terminal?** Go straight to
[Quick start](#quick-start) below.

A reusable workflow for exploratory single-cell RNA-seq processing and
configurable GNINA docking. It grew out of a B.Tech project on host macrophage
states in tuberculosis granulomas and computational repurposing of
FDA-approved compounds against the *Mycobacterium tuberculosis* targets InhA
and EthR.

The repository is designed so another student can clone it, run a synthetic
demo immediately, then point the same commands at their own 10x, `.h5ad`, or
count-CSV data. Docking is planned through one configurable runner rather than
separate copied scripts for every target.

> **Scope:** This is exploratory research code, not clinical guidance. The
> scRNA-seq component is a beginner-level host-response analysis following
> established Scanpy workflows. Docking and molecular dynamics were the main
> hands-on components of the original project. Computational hits require
> experimental validation.

## Who is this for? Common use cases

- Students learning **Scanpy scRNA-seq analysis**: QC filtering, normalisation, PCA, Leiden clustering, UMAP, marker genes, DEG and enrichment.
- Researchers exploring **host–pathogen transcriptomics**, using tuberculosis granuloma immune cells as the worked example.
- Computational drug-discovery students interested in **GNINA molecular docking** and tuberculosis drug repurposing against InhA and EthR.
- Anyone who wants a synthetic demo first, then the same commands on their own 10x, `.h5ad` or count-CSV data.

Companion tools: prepare protein/ligand PDBQT files with
[protein-ligand-prep-pipeline](https://github.com/Dhrumit25/protein-ligand-prep-pipeline),
then run AutoDock Vina or GNINA batch docking with
[vina-gnina-docking-pipeline](https://github.com/Dhrumit25/vina-gnina-docking-pipeline).


## How the two modules fit together

scRNA-seq and docking are different methods. This repository keeps both
because they were two sides of one tuberculosis host–pathogen project, not
because one automatically feeds the other.

```text
MODULE A: HOST SIDE                    BRIDGE                    MODULE B: PATHOGEN SIDE

Human granuloma scRNA-seq      Biological interpretation       M. tuberculosis proteins
        |                       and literature rationale        InhA and EthR
        v                                |                                |
Macrophage/immune-cell states            |                                v
Markers and pathways                     |                       GNINA compound screening
        |                                |                                |
"How are human immune cells              |                       "Which compounds might
 responding during infection?"           |                        bind bacterial targets?"
```

| Part | Main question | Input | Output |
| --- | --- | --- | --- |
| **Module A: host scRNA-seq** | How do human immune cells respond in TB granulomas? | 10x, `.h5ad`, or count-CSV expression data | QC plots, processed data, clusters, UMAPs, markers, optional DEG/enrichment |
| **Bridge** | How should the host context and bacterial-target rationale be interpreted together? | Literature, disease biology, and careful human judgement | Biological hypotheses; no automatic target list |
| **Module B: pathogen docking** | Which compounds might bind bacterial InhA/EthR? | Prepared receptor/ligand PDBQT files and GNINA config | Docking manifest and GNINA outputs |

![Workflow: Module A host scRNA-seq analysis and Module B pathogen GNINA docking are connected only by biological interpretation, not automatic data flow.](docs/assets/workflow.svg)

*The two modules side by side. Interpretation connects them; data does not flow automatically from one to the other.*

**Important:** InhA and EthR are _Mycobacterium tuberculosis_ proteins chosen
from pathogen biology and drug-resistance rationale. They were not direct
outputs of the human scRNA-seq analysis, and human differentially expressed
genes do not automatically become docking targets.

You may run either module independently. Running scRNA-seq is not required
before docking, and running docking is not required after scRNA-seq.

### What this repository is / is not

**It is** a reusable record of a TB host–pathogen project with two independent
modules: exploratory human scRNA-seq analysis and configurable GNINA docking
for prepared bacterial receptors/ligands.

**It is not** an automatic host-to-target discovery pipeline, clinical
guidance, proof that a screened compound treats TB, or an automated
ligand/protein PDBQT-preparation tool. For preparation, use the companion
[protein-ligand-prep-pipeline](https://github.com/Dhrumit25/protein-ligand-prep-pipeline);
for general Vina/GNINA batch docking, use
[vina-gnina-docking-pipeline](https://github.com/Dhrumit25/vina-gnina-docking-pipeline).

Read the [project overview](docs/project_overview.md) for the plain-English
architecture, bridge, inputs/outputs, why both modules stay in one repository
for now, and future integration ideas.

## What it does

### scRNA-seq

- Loads one 10x sample, a folder containing multiple 10x samples, an `.h5ad`
  file, or a count CSV.
- Calculates detected genes, total counts, and mitochondrial percentage.
- Writes QC tables and violin/scatter plots before filtering.
- Applies explicit, configurable cell and gene filters.
- Normalizes, log-transforms, selects highly variable genes, scales, and runs
  PCA, neighbours, Leiden clustering, and UMAP.
- Writes UMAP, PCA-variance, and marker-heatmap figures.
- Finds cluster markers with Wilcoxon tests.
- Optionally compares two metadata groups.
- Optionally performs offline hypergeometric enrichment against a GMT file
  supplied by the user, using the measured genes as the background.
- Saves `processed.h5ad`, CSV tables, PNG figures, and `run_summary.json`.

### Docking

- Uses one GNINA runner for any number of targets and ligands.
- Validates receptor files, ligand files, target names, and docking boxes.
- Writes a manifest of every planned command.
- Supports `--dry-run`, so the plan can be checked on a machine without GNINA.
- Skips completed outputs unless `--overwrite` is requested.

GNINA itself, prepared ligand libraries, raw expression data, and molecular
dynamics trajectories are not distributed here. Their licences, size, and
provenance need to be handled by the user.

## FAQ

### Can I use the scRNA-seq pipeline for a disease other than tuberculosis?

Yes. The Scanpy workflow accepts 10x, `.h5ad` or count-CSV data and performs QC, clustering, UMAP, markers, optional DEG and enrichment. Change the QC thresholds, metadata groups, marker interpretation and enrichment gene sets for your tissue, species and experiment.

### Does scRNA-seq automatically find docking targets?

No. In this project, InhA and EthR were chosen from *Mycobacterium tuberculosis* biology and drug-resistance rationale. Human differentially expressed genes do not automatically become bacterial docking targets; the bridge is biological interpretation.

### Can I run only docking, without scRNA-seq?

Yes. The GNINA module runs independently on prepared receptor/ligand PDBQT files. For general single-ligand or batch AutoDock Vina/GNINA docking, the companion [vina-gnina-docking-pipeline](https://github.com/Dhrumit25/vina-gnina-docking-pipeline) may be simpler.

### How do I prepare ligands and proteins for docking?

Use [protein-ligand-prep-pipeline](https://github.com/Dhrumit25/protein-ligand-prep-pipeline) to convert SMILES to PDBQT and prepare receptor PDBQT files, then inspect protonation, cofactors and the docking box before screening.

### Does a good GNINA score prove a compound treats tuberculosis?

No. Docking is a computational hypothesis. Poses need inspection, followed by molecular dynamics and experimental validation before any biological claim.


## Repository layout

- `docs/project_overview.md` — plain-English explanation of the host
  scRNA-seq module, biological bridge, pathogen docking module, and honest
  scope.
- `docs/beginner_guide.md` — plain-English setup, demo, data, docking, and
  troubleshooting guide for new GitHub/Python users.
- `src/tb_pipeline/` — supported reusable scRNA-seq and GNINA package.
- `examples/` — editable scRNA-seq and GNINA YAML configurations.
- `tests/` — config, input, enrichment, GNINA-planning, and demo tests.
- `receptors/`, `reference_ligands/`, `rawstructure/`, `docking_boxes/` —
  small 4TZK/5MYT structure inputs; see
  [`docs/structure_provenance.md`](docs/structure_provenance.md).
- `legacy/original-project/` — original phased project scripts preserved for
  provenance, not the supported entry point. See
  [`legacy/README.md`](legacy/README.md).

## Quick start

Python 3.10-3.12 is supported.

```bash
git clone https://github.com/Dhrumit25/tb-scrna-docking-pipeline.git
cd tb-scrna-docking-pipeline
python -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
python -m pip install --upgrade pip
python -m pip install -e .
```

Run the synthetic demo:

```bash
tb-pipeline demo --output-dir results/demo
```

The demo contains planted expression programmes and deliberately poor-quality
cells. It verifies installation and generates every major output type, but it
is **not biological data** and its clusters must not be interpreted as results.

![UMAP plot of the synthetic demo data coloured by Leiden cluster: 246 cells after QC in 3 clusters. Demo data only, not biological results.](docs/assets/demo-umap.svg)

*Actual output of the synthetic demo (`results/demo/figures/umap_leiden.png`
is the same plot as a PNG). The three clusters are planted programmes in
fake data — a check that the pipeline runs, not a finding.*

## Run your own scRNA-seq data

### 10x data

One sample:

```text
data/sample_1/
├── matrix.mtx.gz
├── barcodes.tsv.gz
└── features.tsv.gz
```

Several samples:

```text
data/
├── sample_1/
│   ├── matrix.mtx.gz
│   ├── barcodes.tsv.gz
│   └── features.tsv.gz
└── sample_2/
    ├── matrix.mtx.gz
    ├── barcodes.tsv.gz
    └── features.tsv.gz
```

```bash
tb-pipeline scrna \
  --input data \
  --config examples/scrna.yaml \
  --output-dir results/my_dataset
```

### h5ad or CSV

```bash
tb-pipeline scrna --input counts.h5ad --output-dir results/my_dataset
tb-pipeline scrna --input counts.csv --output-dir results/my_dataset
```

CSV input defaults to genes as rows and cells as columns. Add
`--csv-orientation cells_by_genes` if your file is already transposed.

### Outputs

```text
results/my_dataset/
├── processed.h5ad
├── run_summary.json
├── figures/
│   ├── qc_violin.png
│   ├── qc_scatter.png
│   ├── pca_variance.png
│   ├── umap_leiden.png
│   ├── umap_sample.png
│   └── marker_heatmap.png
└── tables/
    ├── cell_qc_before_filtering.csv
    ├── cell_metadata_processed.csv
    ├── cluster_counts.csv
    ├── cluster_markers.csv
    ├── group_deg.csv          # only when two groups are configured
    └── enrichment.csv         # only when a GMT file is configured
```

Inspect the QC plots before accepting the default thresholds. The defaults
(500-6,000 genes, at most 10% mitochondrial counts, genes in at least three
cells) came from the final TB project report; another tissue, chemistry, or
sequencing depth may need different cutoffs.

## Differential expression and enrichment

To compare two groups, add metadata columns and settings like these to the
YAML config:

```yaml
scrna:
  groupby: condition
  group_a: case
  group_b: control
  enrichment_gmt: gene_sets.gmt
```

The enrichment step is offline. Supply a GMT file obtained from a source whose
terms permit your use. The tested background is the set of genes remaining in
the processed object, not every gene in the external database.

Cell-level Wilcoxon tests are useful for exploration and marker ranking, but
thousands of cells from a few donors are not thousands of independent
biological replicates. For publication-grade condition comparisons, use a
design that accounts for donor/sample structure, such as pseudobulk analysis.

## GNINA docking

Copy and edit the example config:

```bash
cp examples/gnina.yaml gnina.yaml
```

Set the receptor paths, verified docking-box centres, ligand directory, and
GNINA binary. Then inspect the plan first:

```bash
tb-pipeline gnina --config gnina.yaml --dry-run
```

Run it only after checking the manifest:

```bash
tb-pipeline gnina --config gnina.yaml
```

The example centres are the recorded co-crystallised-ligand centres for the
prepared 4TZK and 5MYT receptors. Re-derive them if receptor preparation,
chain selection, or the coordinate frame changes. Verify protonation, charges,
cofactors, retained waters, stereochemistry, and ligand provenance before
screening.

## Original project summary

The final project report describes:

- Reanalysis of GEO dataset `GSE296399`: four granuloma biopsies from three
  patients, 29,500 cells before QC and 9,693 cells after QC.
- Seventeen Leiden populations and a 3,006-cell monocyte/macrophage subset.
- Diffusion pseudotime and pySCENIC regulon analysis in the report. Those
  specialised analyses are documented as project context/future extensions;
  the reusable CLI in this repository focuses on the robust QC-to-markers core
  that other students can run on new data.
- GNINA screening of 2,189 FDA-approved compounds against wild-type InhA,
  three InhA resistance-associated mutant structures, and wild-type EthR:
  10,945 dockings and 31 putative dual-target hits.
- Nebivolol as the only compound reported to pass the affinity threshold on
  all five receptors, followed by molecular dynamics and
  MM-GBSA/MM-PBSA assessment for the EthR complex.

These are computational hypotheses. They do not demonstrate antibacterial
activity, target engagement in cells, safety, or clinical usefulness.

### Original major project results

Selected figures from the original major-project report — real-data UMAPs,
the docking-score heatmap, the nebivolol pose and the EthR
MM-GBSA/MM-PBSA comparison, each with sources and limitations — are on the
[project results page](docs/project_results.md). Figures are from a
five-member B.Tech project team guided by Dr. Mitun Chakraborty at Parul
University. They are report results, separate from the synthetic demo
output shown in the quick start above.

<img src="docs/assets/project/fig-4-3-umap-leiden-clusters.svg" alt="UMAP of 9,693 quality-filtered TB granuloma cells from GEO GSE296399, coloured by Leiden cluster (17 clusters). Original project result, not demo data." width="640">

*Original project result: UMAP of 9,693 quality-filtered granuloma cells
(GEO GSE296399) coloured by Leiden cluster. See the
[project results page](docs/project_results.md) for all figures and
captions.*

See [`docs/methods_and_scope.md`](docs/methods_and_scope.md) for what was
completed, what was removed from the original ambitious protocol, and what
remains future work.

## Tests

```bash
python -m pip install -e ".[dev]"
python -m pytest
ruff check .
```

The test suite covers config validation, CSV loading, offline enrichment,
GNINA command planning, and a complete synthetic scRNA-seq run.

## Data, credit, and licence

- Cite the original GEO study and follow GEO/data-use terms for `GSE296399`.
- Cite RCSB PDB records and the primary structure papers for receptors used.
- Cite Scanpy, AnnData, Leiden, GNINA, and other software used to generate
  results or figures.
- Do not redistribute DrugBank/FDA-derived ligand files unless the source
  licence allows it.
- Figures on the [project results page](docs/project_results.md) are from a
  five-member B.Tech project team guided by Dr. Mitun Chakraborty at Parul
  University.

This repository is released under the [MIT License](LICENSE). The licence
covers the repository code and documentation; third-party data, structures,
ligand files, and software remain subject to their own terms.
