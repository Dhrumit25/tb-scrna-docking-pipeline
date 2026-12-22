# Project overview: why scRNA-seq and docking are in one repository

## The short answer

This repository contains **two independent computational modules** about the
same disease problem: tuberculosis (TB).

```text
MODULE A: HOST SIDE                    BRIDGE                    MODULE B: PATHOGEN SIDE

Human granuloma scRNA-seq      Biological interpretation       Mycobacterium tuberculosis
        |                       and literature rationale        proteins InhA and EthR
        v                                |                                |
Macrophage/immune-cell states            |                                v
Markers and pathways                     |                       GNINA compound screening
        |                                |                                |
"How are human immune cells              |                       "Which compounds might
 responding during infection?"           |                        bind bacterial targets?"
                                         |
                         The modules share TB context.
                    They are not one automatic data pipeline.
```

You may run either module on its own:

- Running scRNA-seq is **not required** before docking.
- Running docking is **not required** after scRNA-seq.
- The output of the scRNA-seq module does **not automatically become** the
  input to the docking module.

Keeping both modules here preserves the structure of the original TB project:
one side studied the human immune response, and the other side searched for
compounds that might inhibit bacterial proteins. They belong to one
host–pathogen story, even though the software tasks are different.

## Module A: host scRNA-seq

### Question

**How do human immune cells, especially macrophage-related populations,
respond in the tuberculosis granuloma environment?**

Single-cell RNA sequencing (scRNA-seq) measures gene expression in individual
cells. In this project, the reusable workflow helps a student:

1. Load 10x, `.h5ad`, or count-CSV data.
2. Check cell quality using detected genes, total counts, and mitochondrial
   percentage.
3. Remove poor-quality cells using explicit thresholds.
4. Normalize the data and select highly variable genes.
5. Run PCA, neighbour-graph construction, Leiden clustering, and UMAP.
6. Find marker genes for each cluster.
7. Optionally compare two groups and run offline pathway/gene-set enrichment.
8. Save processed data, tables, figures, and a run summary.

### Inputs

- One 10x sample folder, several 10x sample folders, an `.h5ad` file, or a
  count CSV.
- A YAML configuration file containing QC and analysis settings.
- Optionally, metadata for two-group comparison and a GMT gene-set file for
  enrichment.

### Outputs

- `processed.h5ad`
- QC violin and scatter plots
- PCA-variance, UMAP, and marker-heatmap figures
- Cell metadata, cluster counts, cluster markers, and optional differential
  expression/enrichment tables
- `run_summary.json`

These outputs describe **human host-cell states and gene-expression patterns**.
They do not directly identify a bacterial protein for docking.

## The bridge between the modules

The bridge is **biological interpretation**, not an automatic software step.

The scRNA-seq side provides disease context. It can show which immune-cell
states are present, which host genes and pathways change, and what kind of
infection environment the bacterium may be experiencing.

The docking side asks a different question: which bacterial proteins are
important enough to inhibit, and which compounds might bind them?

In this project, **InhA and EthR are proteins from _Mycobacterium
tuberculosis_**, the bacterium that causes TB. They were selected from
pathogen biology, drug-resistance relevance, and literature rationale. They
were **not direct outputs of the human scRNA-seq analysis**.

This distinction matters:

| Statement | Is it correct? |
| --- | --- |
| Human macrophage states help describe the infection environment. | Yes. |
| Host marker genes and pathways can generate biological hypotheses. | Yes, with careful validation. |
| A human differentially expressed gene automatically becomes a docking target. | No. |
| InhA and EthR were automatically discovered by the scRNA-seq workflow. | No. |
| InhA and EthR are bacterial targets chosen for compound screening. | Yes. |
| A good docking score proves a compound kills TB bacteria. | No. |

A careful future study could connect the sides more directly. For example, it
could combine host pathway analysis, bacterial target evidence, compound
effects on infected cells, and laboratory validation. That integrated
host-to-target discovery workflow is **future work**, not something this
repository currently claims to automate.

## Module B: pathogen docking with GNINA

### Question

**Which compounds might bind selected _M. tuberculosis_ proteins?**

Molecular docking predicts how a small molecule might fit into a protein
binding site. This repository provides one configurable GNINA runner for
multiple prepared receptors and ligands.

### Inputs

- Prepared receptor PDBQT files, such as the included InhA/EthR structure
  inputs.
- Prepared ligand PDBQT files supplied by the user.
- A YAML configuration file containing receptor paths, ligand directory,
  docking-box centres and sizes, GNINA settings, and output location.
- A GNINA installation for real docking runs.

### Outputs

- A manifest listing every planned docking job and command.
- GNINA output files for completed jobs.
- Clear errors when GNINA, receptors, ligands, or configuration values are
  missing or invalid.

The `--dry-run` option only checks and records the plan. It does not perform
docking. A docking score is a computational prediction, not proof of
antibacterial activity, safety, or clinical usefulness.

## What this repository is

- A reusable, documented record of a TB host–pathogen computational project.
- A beginner-friendly scRNA-seq workflow for exploratory host-response
  analysis.
- A configurable GNINA planning/running workflow for prepared receptors and
  ligands.
- A place to learn how QC, clustering, markers, enrichment, docking
  configuration, manifests, and honest limitations fit into a research
  project.
- Two modules that can be used independently or studied together as one
  disease-context project.

## What this repository is not

- It is not one automatic pipeline where human scRNA-seq results directly
  choose bacterial docking targets.
- It is not clinical guidance or a drug-discovery claim.
- It does not prove that nebivolol or any other screened compound treats TB.
- It does not include raw GEO expression data, a prepared FDA-drug ligand
  library, GNINA itself, or molecular-dynamics trajectories.
- It does not yet automate ligand/protein cleaning, protonation, charge
  assignment, geometry optimisation, or PDBQT preparation. That preparation
  workflow is a parked future idea.
- It does not package every analysis from the original report, such as
  pySCENIC or diffusion pseudotime, as one-command reusable features.

## Why keep both modules in one repository?

For now, one repository is the clearer choice because:

1. **One disease story:** both modules came from the same TB project.
2. **Honest provenance:** readers can see what was actually done and how the
   host and pathogen questions were related.
3. **Easier learning:** a student can compare gene-expression analysis with
   structure-based compound screening without hunting through separate
   projects.
4. **Shared documentation:** scope, limitations, citation, licence, and
   structure provenance can be maintained together.
5. **Independent use remains possible:** clear module boundaries prevent the
   false impression that one module must feed the other.

Splitting the repository would make sense later if either module grows into a
general tool with its own users, releases, and maintenance needs. For example:

- A general scRNA-seq student workflow could become its own repository.
- A general docking-preparation and GNINA workflow could become its own
  repository, especially if ligand/protein PDBQT preparation is added.
- The TB project repository could then remain as the disease-specific record
  linking those tools to InhA, EthR, and granuloma host-response context.

Until then, splitting would add maintenance work and could hide the original
project connection.

## Future integration ideas

These are ideas only. They are **not implemented claims**:

- Map host pathways to infection stages and compare them with bacterial
  survival mechanisms.
- Build an evidence table for possible bacterial targets using literature,
  essentiality, resistance mutations, structure availability, and druggability.
- Add ligand/protein preparation: cleaning, protonation, charges, geometry
  optimisation, stereochemistry checks, and PDBQT conversion with a full
  provenance report.
- Combine docking with molecular dynamics, binding-energy estimates, ADMET
  checks, and selectivity analysis.
- Test prioritised compounds in infected-cell or bacterial assays through
  experimental collaborators.
- Use host transcriptomics after compound treatment to ask whether a compound
  changes macrophage state, while separately measuring bacterial killing.

Each future step would need its own validation. A visually connected diagram
is not evidence that the biology is connected in the claimed way.

## Honest scope

The scRNA-seq component is beginner-level, exploratory host-response analysis
following established Scanpy workflows. Docking and molecular dynamics were
the main hands-on components of the original project. All computational hits
and biological interpretations require independent checking and experimental
validation.

For setup instructions, read the [beginner guide](beginner_guide.md). For
completed-versus-deferred project methods, read
[methods and scope](methods_and_scope.md).
