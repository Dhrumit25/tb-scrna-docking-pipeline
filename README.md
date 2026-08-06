# Tuberculosis scRNA-seq and docking workflow

Research code for exploratory analysis of macrophage states in the
`GSE296399` single-cell RNA-seq dataset, alongside structure preparation and
GNINA screening for the *M. tuberculosis* targets InhA (4TZK) and EthR (5MYT).
This repository contains code, configuration, documentation, and small
structure-preparation inputs. It does not contain raw expression matrices,
ligand libraries, or generated analysis and screening outputs.

## Important scope

The transcriptomic results are hypothesis-generating research outputs, not
clinical guidance. Biological annotations, metadata, target choices, and
docking conclusions must be independently checked against the original data,
PDB records, and primary literature before use in a report or manuscript.

## Repository layout

- `TB_scRNA_pipeline/` — phased scRNA-seq and target-prioritization scripts.
- `rawstructure/`, `receptors/`, `reference_ligands/`, `docking_boxes/` —
  structural preparation inputs and small derived files for 4TZK and 5MYT.
- `inha_screen/`, `ethr_screen/` — GNINA screening scripts and configurations.

## Setup

Use Python 3.10 or newer in a clean virtual environment, then install the
analysis dependencies:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

Download the 10x-formatted matrices for `GSE296399` separately, and place
them at `GSE296399_RAW/<sample_id>/` so each sample folder contains
`matrix.mtx.gz`, `barcodes.tsv.gz`, and `features.tsv.gz`.

## Run the single-cell workflow

Run the phases from the project root, checking each phase's documentation and
outputs before continuing:

```powershell
python .\TB_scRNA_pipeline\phase1_scrna_pipeline.py
python .\TB_scRNA_pipeline\phase2_macrophage_analysis.py
python .\TB_scRNA_pipeline\phase2_macrophage_cleanup.py
python .\TB_scRNA_pipeline\phase3_deg_enrichment.py
python .\TB_scRNA_pipeline\phase3_published_reference_validation.py
python .\TB_scRNA_pipeline\phase3_visualizations.py
python .\TB_scRNA_pipeline\phase4_host_response_prioritization.py
python .\TB_scRNA_pipeline\phase4_pathogen_target_prep.py
```

See the phase guides in `TB_scRNA_pipeline/` for interpretation notes and
required manual checks.

## Docking workflow

The docking scripts expect GNINA and a locally prepared ligand directory. By
default, ligands are read from `fda_ligands/pdbqt/`, which is intentionally not
versioned. Set these optional environment variables when your installation is
elsewhere:

```powershell
$env:GNINA_PATH = "C:\path\to\gnina.exe"
$env:LIGAND_DIR = "C:\path\to\prepared_ligands"
python .\inha_screen\run_gnina_screening.py
python .\ethr_screen\run_gnina_screening.py
```

Before screening, verify the receptor, docking box, cofactor state, and ligand
library provenance. Do not redistribute a ligand library unless its licence
allows it.

## Data and provenance

- Raw and processed single-cell data are excluded to keep the repository small
  and reproducible. Retrieve the source data from the relevant GEO record and
  follow its usage terms.
- FDA/DrugBank-derived ligand files and all split or converted ligand files are
  excluded. Obtain them directly from their source and follow the applicable
  licence.
- Cite the original GEO study, RCSB PDB records (4TZK and 5MYT), GNINA, and any
  software packages used in analyses or figures.

## Before making the repository public

Choose and add a licence that matches how others may use your code. Until a
licence is added, normal copyright restrictions apply.
