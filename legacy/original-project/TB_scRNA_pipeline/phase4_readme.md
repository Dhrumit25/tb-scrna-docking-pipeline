# Phase 4: Target prioritization — two separate tracks

This phase does not mix human and pathogen biology in one table. It produces two
independent outputs that get integrated later, in Phase 6, alongside docking and
MD results.

## Track A — Host-response targets (`phase4_host_response_prioritization.py`)

- Input: the Phase 3 clean macrophage DEG and enrichment results
  (`phase3_deg_enrichment_results/`).
- Cross-references the significant DEGs of each macrophage state against curated,
  literature-based gene panels: hypoxia/HIF-1, TNF/NF-kB inflammation,
  angiogenesis, lipid handling, granuloma/ECM remodelling, and the
  kynurenine/IDO1 axis.
- Output is explicitly labeled a **hypothesis-generating shortlist**. Nothing in
  this track is a docking target — it is biological justification for *why*
  a host-directed candidate might matter.
- Every gene panel is a starting list, not a validated final set. Review and
  extend it against current literature before treating the output as final.

Run from PowerShell:

```powershell
python .\phase4_host_response_prioritization.py
```

## Track B — Pathogen docking target preparation (`phase4_pathogen_target_prep.py`)

- Prepares InhA and EthR for structure-based docking, as your mentor's protocol
  specifies. This is the M. tuberculosis side, and it does not touch the
  human/macrophage data at all.
- The script does **not** invent PDB IDs, resistance-variant identities, or
  co-crystallized ligand names. Those must come from you looking them up on
  RCSB PDB / UniProt / the primary literature and filling in the metadata
  table at the top of the script. Guessing structure identifiers here would be
  a bigger error than for a marker gene — an unverified PDB ID risks docking
  against the wrong protein state (e.g., wrong resistance variant, wrong
  oligomeric form, wrong bound cofactor).
- The script only *validates* what you place in `raw_structures/`: it parses
  each downloaded PDB file, lists chains and all HETATM residue names it
  actually finds, and writes an inventory table. You then compare that
  inventory against the paper/PDB entry you meant to download. It never labels
  a bound ligand for you.
- It also does basic Lipinski-style pre-filtering of your FDA-approved drug
  library (if RDKit is installed) so the docking library is a defensible,
  reproducible drug-like subset rather than "all of DrugBank."

Run from PowerShell:

```powershell
python .\phase4_pathogen_target_prep.py
```

## Why the separation matters (as you noted)

- Host-response track → tells you *which biology* is worth targeting and gives
  you a defensible paragraph in the Discussion about macrophage state and
  granuloma remodelling.
- Pathogen track → tells you *what actually binds InhA/EthR*, using real
  M. tuberculosis structures, independent of the human scRNA-seq data.
- They are combined only in Phase 6, when you rank final candidates by both
  biological relevance and binding data. Keeping them apart until then avoids
  the common mistake of docking a human gene product against a bacterial
  target, or claiming binding evidence supports a transcriptomic hypothesis
  before either side has been checked independently.

## Before trusting any output from either script

1. Track A: open `host_response_candidate_targets.csv` and manually check the
   `panel_category` assignment for each gene against a current source — panel
   membership here is a starting heuristic, not a citation.
2. Track B: open `structure_inventory.csv` and confirm, by eye, that the chains
   and HETATM codes match what you expect for the specific PDB entry you
   intended to download (correct organism, correct resistance variant if any,
   correct bound ligand). Do not proceed to docking prep until this matches.
