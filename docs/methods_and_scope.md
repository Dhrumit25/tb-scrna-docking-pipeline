# Methods, scope, and limitations

This note separates completed project work from methods that were planned,
removed, or left for future work. It exists so the repository does not claim
more than the evidence supports.

## Completed in the final project report

- Public scRNA-seq reanalysis of `GSE296399` with Scanpy.
- QC using 500-6,000 detected genes per cell, mitochondrial reads at most 10%,
  and genes detected in at least three cells.
- Scrublet doublet scoring on merged data; the report states that no cells
  crossed the chosen threshold.
- Normalization to 10,000 counts, log transformation, 2,000 highly variable
  genes, scaling, 50 PCs, a 15-neighbour graph, Leiden resolution 0.5, UMAP,
  and manual annotation supported by Wilcoxon markers.
- A 3,006-cell monocyte/macrophage subset, diffusion pseudotime, pySCENIC
  regulon states, enrichment, and host-response prioritisation.
- GNINA screening of 2,189 FDA-approved compounds against five receptor
  structures, producing 10,945 dockings.
- AMBER molecular dynamics for nebivolol complexes and MM-GBSA/MM-PBSA for
  the EthR complex.

The reusable CLI implements the general QC, preprocessing, clustering, marker,
optional group-DEG, and offline-enrichment core. It does not pretend that the
specialised pySCENIC, pseudotime, host-response scoring, or MD analyses are
one-command features until their inputs, parameters, and outputs are packaged
and tested to the same standard.

## Removed or deferred from the original protocol

The first protocol was too large for a four-to-five-month undergraduate
project. The redesigned plan removed or made optional:

- Monocle3 trajectory inference as a mandatory step.
- Training a graph neural network / graph attention network from scratch.
- Enhanced-sampling MD with REST2 and metadynamics.
- Free-energy-surface reconstruction.
- Complex R/Cytoscape host-pathogen network integration.
- MD follow-up for a large top-20 compound set.

pySCENIC and diffusion pseudotime were nevertheless reported in the final
project. They should be described as completed report analyses, while the
other items above remain future work unless independently reproduced.

## Important limitations

- Four biopsies from three patients cannot support broad clinical claims.
- Cell-level tests can exaggerate significance because cells from the same
  donor are correlated. Donor-aware or pseudobulk analysis is needed for
  robust condition comparisons.
- Manual cell-type labels and macrophage-state names need marker evidence and
  independent checking.
- Host transcriptomics can support biological context; it does not prove that
  a docked compound acts on InhA or EthR in infected cells.
- Docking scores are ranking tools, not measured binding affinities.
- The stereoisomeric form of nebivolol used for docking was not recorded in
  the available project files, according to the final report.
- MM-GBSA/MM-PBSA values are method-dependent and omitted entropy in the
  reported EthR calculation.
- Nebivolol remains a computational hypothesis until MIC, binding, cytotoxicity,
  and resistance assays are performed.

## Future work

1. Package the pySCENIC and diffusion-pseudotime steps with versioned inputs,
   parameters, figures, and tests.
2. Add donor-aware pseudobulk differential expression.
3. Add redocking validation and pose-recovery metrics for each receptor.
4. Record ligand stereochemistry, protonation, charges, and library provenance.
5. Add MD input templates and analysis scripts without distributing large
   trajectories.
6. Validate candidate compounds experimentally before making drug claims.
