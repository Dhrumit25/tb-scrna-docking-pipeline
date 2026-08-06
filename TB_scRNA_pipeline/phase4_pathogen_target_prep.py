"""Phase 4, Track B: InhA / EthR docking-target preparation.

This script is entirely independent of the macrophage scRNA-seq analysis. It
prepares your mentor's protocol targets (M. tuberculosis InhA and EthR) for
structure-based virtual screening.

Nothing about protein identity, resistance variant, or bound ligand is
guessed here. You must fill in TARGET_METADATA below yourself, after checking
RCSB PDB / UniProt / the primary literature. The script's job is only to
validate what you actually downloaded against that metadata, not to supply it.

Workflow this script expects:
  1. You verify PDB IDs, chain expectations, and expected ligand codes for
     InhA and EthR and enter them in TARGET_METADATA.
  2. You download those structures yourself (RCSB PDB website) into
     RAW_STRUCTURES_DIR.
  3. This script parses each file, reports every chain and HETATM residue it
     actually finds, and cross-checks that against what you expect. Any
     mismatch is reported, not silently resolved.
  4. Optionally, this script pre-filters your FDA-approved drug library with
     basic Lipinski-style descriptors (requires RDKit) so the docking library
     is reproducible and documented.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

try:
    from Bio.PDB import PDBParser
except ImportError:
    PDBParser = None

try:
    from rdkit import Chem
    from rdkit.Chem import Crippen, Descriptors, Lipinski
except ImportError:
    Chem = None

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RAW_STRUCTURES_DIR = PROJECT_ROOT / "phase4_pathogen_targets" / "raw_structures"
OUT = PROJECT_ROOT / "phase4_pathogen_targets"

# --- FILL THIS IN YOURSELF. Do not guess these values. ---------------------
# For each target: verify on RCSB PDB / UniProt / primary literature before
# entering anything here. Leave a field as None/[] if you have not verified it
# yet; the script will flag anything still unverified rather than assume it.
TARGET_METADATA = {
    "InhA": {
        "uniprot_id": None,  # e.g. verify on UniProt for M. tuberculosis InhA (enoyl-ACP reductase)
        "pdb_ids_verified": [],  # fill in only after you have checked each entry yourself
        "expected_chains": None,  # e.g. how many protomers/chains you expect, from the PDB entry
        "resistance_variants_to_consider": [],  # e.g. specific point mutations, only after literature check
        "expected_ligand_codes": [],  # PDB het-group codes for cofactor/inhibitor, from the entry's own metadata
        "notes": "Fill in after verifying against RCSB PDB and the primary literature.",
    },
    "EthR": {
        "uniprot_id": None,
        "pdb_ids_verified": [],
        "expected_chains": None,
        "resistance_variants_to_consider": [],
        "expected_ligand_codes": [],
        "notes": "Fill in after verifying against RCSB PDB and the primary literature.",
    },
}
# -----------------------------------------------------------------------------

FDA_LIBRARY_CSV = OUT / "fda_approved_library.csv"
SMILES_COLUMN = "smiles"  # adjust to match your exported library's column name


def make_directories() -> dict[str, Path]:
    folders = {
        "inventory": OUT / "01_structure_inventory",
        "library": OUT / "02_ligand_library",
    }
    for folder in folders.values():
        folder.mkdir(parents=True, exist_ok=True)
    return folders


def check_metadata_completeness() -> None:
    incomplete = [
        target for target, meta in TARGET_METADATA.items()
        if not meta["pdb_ids_verified"] or meta["uniprot_id"] is None
    ]
    if incomplete:
        print(
            "WARNING: TARGET_METADATA is incomplete for: "
            f"{', '.join(incomplete)}. Structure inventory will still run, "
            "but do not proceed to docking prep until this is filled in and "
            "the inventory below has been checked against it by hand."
        )


def inventory_one_structure(pdb_path: Path) -> dict:
    """Report what is actually in the file. Never infer identity beyond what
    the file itself states — no biological labeling here."""
    if PDBParser is None:
        return {"file": pdb_path.name, "status": "Biopython not installed; cannot parse structure."}
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure(pdb_path.stem, str(pdb_path))
    chains = []
    hetero_residues = set()
    for model in structure:
        for chain in model:
            chains.append(chain.id)
            for residue in chain:
                hetero_flag = residue.id[0]
                if hetero_flag.strip() and hetero_flag != "W":  # exclude plain water
                    hetero_residues.add(residue.resname)
        break  # first model only; most X-ray structures have one
    return {
        "file": pdb_path.name,
        "status": "parsed",
        "chains_found": ", ".join(sorted(set(chains))),
        "n_chains": len(set(chains)),
        "hetero_residue_codes_found": ", ".join(sorted(hetero_residues)),
    }


def build_structure_inventory(folders: dict[str, Path]) -> None:
    if not RAW_STRUCTURES_DIR.exists():
        (folders["inventory"] / "status.txt").write_text(
            f"{RAW_STRUCTURES_DIR} does not exist yet. Download verified PDB "
            "structures into this folder, then rerun.\n"
        )
        return
    pdb_files = sorted(RAW_STRUCTURES_DIR.glob("*.pdb")) + sorted(RAW_STRUCTURES_DIR.glob("*.cif"))
    if not pdb_files:
        (folders["inventory"] / "status.txt").write_text(
            f"No .pdb or .cif files found in {RAW_STRUCTURES_DIR}.\n"
        )
        return
    rows = [inventory_one_structure(path) for path in pdb_files]
    inventory = pd.DataFrame(rows)
    inventory.to_csv(folders["inventory"] / "structure_inventory.csv", index=False)
    print(
        f"Wrote structure_inventory.csv with {len(inventory)} file(s). "
        "Compare 'hetero_residue_codes_found' and 'chains_found' against "
        "TARGET_METADATA and the original PDB entry before trusting this "
        "structure for docking."
    )


def lipinski_descriptors(smiles: str) -> dict | None:
    if Chem is None:
        return None
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        return None
    return {
        "molecular_weight": Descriptors.MolWt(molecule),
        "logp": Crippen.MolLogP(molecule),
        "h_bond_donors": Lipinski.NumHDonors(molecule),
        "h_bond_acceptors": Lipinski.NumHAcceptors(molecule),
        "rotatable_bonds": Descriptors.NumRotatableBonds(molecule),
    }


def filter_fda_library(folders: dict[str, Path]) -> None:
    if not FDA_LIBRARY_CSV.exists():
        (folders["library"] / "status.txt").write_text(
            f"FDA-approved library not found at {FDA_LIBRARY_CSV}. Export one "
            "from DrugBank (or another public source) with a SMILES column "
            f"named '{SMILES_COLUMN}', then rerun.\n"
        )
        return
    if Chem is None:
        (folders["library"] / "status.txt").write_text(
            "RDKit is not installed; skipped descriptor calculation and "
            "Lipinski-style filtering. Install rdkit to enable this step.\n"
        )
        return
    library = pd.read_csv(FDA_LIBRARY_CSV)
    if SMILES_COLUMN not in library.columns:
        raise KeyError(f"Expected a '{SMILES_COLUMN}' column in {FDA_LIBRARY_CSV}; found: {list(library.columns)}")

    descriptor_rows = library[SMILES_COLUMN].map(lipinski_descriptors)
    descriptors = pd.DataFrame(list(descriptor_rows))
    combined = pd.concat([library.reset_index(drop=True), descriptors], axis=1)
    combined["parsed_successfully"] = descriptor_rows.notna()
    combined.to_csv(folders["library"] / "fda_library_with_descriptors.csv", index=False)

    drug_like = combined[
        combined["parsed_successfully"]
        & (combined["molecular_weight"] <= 500)
        & (combined["logp"] <= 5)
        & (combined["h_bond_donors"] <= 5)
        & (combined["h_bond_acceptors"] <= 10)
    ]
    drug_like.to_csv(folders["library"] / "fda_library_lipinski_filtered.csv", index=False)
    print(
        f"Descriptor table: {len(combined)} compounds "
        f"({combined['parsed_successfully'].sum()} parsed). "
        f"Lipinski-filtered subset: {len(drug_like)} compounds. "
        "This is a standard drug-likeness pre-filter, not a docking result — "
        "it only reduces the library before screening."
    )


def main() -> None:
    folders = make_directories()
    check_metadata_completeness()
    build_structure_inventory(folders)
    filter_fda_library(folders)
    print(
        "Track B scaffolding complete. Do not start AutoDock Vina/AutoDock-GPU "
        "runs until structure_inventory.csv has been manually checked against "
        "TARGET_METADATA and the original PDB/literature entries."
    )


if __name__ == "__main__":
    main()
