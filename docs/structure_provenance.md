# Structure-file provenance

The small structure files retained in this repository are derived from two
Protein Data Bank entries:

| Target | PDB entry | Structure | Co-crystallised ligand in the retained reference file |
| --- | --- | --- | --- |
| InhA | [4TZK](https://www.rcsb.org/structure/4TZK) | *Mycobacterium tuberculosis* enoyl reductase (InhA) complex | `641` |
| EthR | [5MYT](https://www.rcsb.org/structure/5MYT) | *Mycobacterium tuberculosis* transcriptional repressor EthR complex | `ZQC` |

Directories:

- `rawstructure/` — retained PDB-format entry files with their original
  headers.
- `receptors/` — prepared receptor PDB and PDBQT files used by the example
  GNINA configuration.
- `reference_ligands/` — extracted co-crystallised reference ligands in PDB
  and PDBQT formats.
- `docking_boxes/` — recorded co-crystallised-ligand centre coordinates.

PDB archive data files are available under the CC0 1.0 Universal public
domain dedication according to the wwPDB/RCSB PDB usage policy:
<https://www.rcsb.org/pages/usage-policy>. Attribution to the original
structure authors and citation of the PDB entries are still expected in
scientific work.

The exact historical preparation commands for every retained derived file
were not recorded completely enough to claim a fully reproducible receptor
preparation. Before a new screen, verify chain selection, missing residues,
protonation, charges, cofactors, retained waters, alternate locations, and
docking-box centre against the current PDB entry and primary paper. The
legacy receptor-preparation script is preserved under
`legacy/original-project/TB_scRNA_pipeline/phase4_receptor_prep.py` for
inspection, but its output should be independently checked before reuse.
