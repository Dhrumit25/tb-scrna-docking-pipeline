# Project results (B.Tech major project)

These figures are from the final report of the B.Tech group project
*In Silico Repurposing of FDA-Approved Drugs as Dual-Target Inhibitors Against
Drug-Resistant Mycobacterium tuberculosis* (Parul University, October 2026).
Figures are from a five-member B.Tech project team guided by
Dr. Mitun Chakraborty at Parul University.

They are **report results**, not output of the synthetic demo in the README.
The reusable code in this repository covers the Scanpy QC-to-markers core and
a configurable GNINA runner; pseudotime, pySCENIC, pose visualisation,
molecular dynamics and MM-GBSA/MM-PBSA were report analyses and are not
packaged here. All conclusions are computational hypotheses. No MIC, binding
or in-vivo assay was performed; experimental validation is required before
any therapeutic claim.

## Host scRNA-seq (public data re-analysis)

Data: NCBI GEO **GSE296399** (Pyle et al., 2025,
DOI [10.1128/mbio.01559-25](https://doi.org/10.1128/mbio.01559-25)) — four TB
granuloma biopsies from three patients, 29,500 cells before QC, 9,693 after
QC (500–6,000 genes/cell, ≤10% mitochondrial reads). Exploratory,
beginner-level host-response analysis following established Scanpy workflows.
One sample contributes most cells and no batch correction was applied, so
composition and cluster sizes should be read cautiously. Clusters are
exploratory groupings, not validated biology.

![UMAP of 9,693 quality-filtered granuloma cells coloured by Leiden cluster (17 clusters).](assets/project/fig-4-3-umap-leiden-clusters.svg)

*Figure 1 (report Figure 4.3). UMAP embedding of all quality-filtered cells,
coloured by Leiden cluster assignment (17 clusters). Data: GSE296399
(Pyle et al., 2025).*

![Same UMAP coloured by marker-annotated cell type, including three macrophage/monocyte-lineage populations.](assets/project/fig-4-4-umap-annotated-cell-types.svg)

*Figure 2 (report Figure 4.4). The same embedding annotated by canonical
marker genes as 17 lung/immune populations, including
monocyte/inflammatory macrophage, alveolar macrophage and activated
macrophage/dendritic-cell populations. The annotation was interpretive
report work based on marker genes; the repository CLI computes markers but
does not auto-annotate cell types. Some labels overlap in the plot.*

## GNINA docking screen

2,189 FDA-approved compounds were docked with GNINA against wild-type InhA
(RCSB PDB 4TZK), three InhA resistance mutants (2AQK S94A, 2AQH I21V,
2AQI I47T) and wild-type EthR (5MYT) — 10,945 dockings, 31 putative
dual-target hits. Compound identities are ChEMBL records. Docking scores
are computational estimates, not measured binding and not proof that a
compound binds or inhibits either target. Some high scorers were excluded
from lead selection on pharmacological/safety grounds. The full screen,
compound library and prepared ligands are not distributed in this
repository, so the screen is not reproducible from the repository alone.

![Heatmap of Vina affinity scores for the top-15 dual-target hits across five receptor structures; nebivolol row outlined.](assets/project/fig-4-17-docking-score-heatmap.svg)

*Figure 3 (report Figure 4.17). Vina binding-affinity scores (kcal/mol) for
the top-15 dual-target hits across all five receptors (4TZK, 2AQK, 2AQH,
2AQI, 5MYT). Nebivolol (CHEMBL434394, outlined) was the only compound
passing the affinity threshold on all five structures (−8.80 to
−9.85 kcal/mol). Scores are docking estimates, not binding proof.*

![Docked pose of nebivolol in wild-type InhA: protein surface, pocket close-up and 2D interaction diagram.](assets/project/fig-4-19a-nebivolol-inha-pose.svg)

*Figure 4 (report Figure 4.19a). Docked pose of nebivolol (CHEMBL434394)
in wild-type InhA (4TZK, Vina score −8.80 kcal/mol): whole-protein surface,
binding-pocket close-up and 2D interaction diagram. A docked pose is a
model, not an experimental structure. The nebivolol stereoisomer and
protonation form used are not specified here, and pose visualisation is
report work, not a feature of this repository.*

## Binding free-energy estimate (EthR only)

![Bar chart comparing MM-GBSA (−48.5) and MM-PBSA (−2.8) estimates for EthR-nebivolol.](assets/project/fig-4-27-ethr-mm-gbsa-mm-pbsa.svg)

*Figure 5 (report Figure 4.27). MM-GBSA and MM-PBSA estimates for the
EthR–nebivolol complex (AmberTools MMPBSA.py, 10 snapshots, mean ± SD,
entropy omitted, so these are enthalpy-like estimates, not full free
energies). MM-GBSA gave −48.5 ± 3.2 kcal/mol and MM-PBSA −2.8 ± 2.6
kcal/mol. The two methods disagree strongly and MM-PBSA is close to zero
relative to its SD, so this is weak, method-dependent evidence — reported
here for completeness, not as proof of binding. EthR only: no
MM-GBSA/MM-PBSA was computed for InhA.*

## Limitations

- Single public dataset, three patients, one dominant sample, no batch
  correction, no healthy/time-course comparison; host analysis is
  exploratory.
- Host scRNA-seq and pathogen docking are independent modules joined by
  biological interpretation, not automatic target discovery. Human
  differentially expressed genes did not become docking targets; InhA and
  EthR were chosen from pathogen biology and drug-resistance rationale.
- One compound (nebivolol) was carried to molecular dynamics and
  free-energy analysis; the other 30 hits are unvalidated, and no
  known-inhibitor positive control was docked.
- The nebivolol stereoisomer/protonation form and structure-preparation
  provenance are not fully documented, so the exact simulated form should
  not be assumed.
- Figures are group-project report figures; dataset, structures and
  compound data remain under their original sources' terms (GEO/Pyle et
  al., RCSB PDB, ChEMBL). The repository MIT licence covers code and
  documentation only.
