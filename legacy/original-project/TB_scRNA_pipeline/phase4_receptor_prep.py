#!/usr/bin/env python3
"""Prepare InhA (4TZK) and EthR (5MYT) receptors for GNINA docking.

The script intentionally treats the downloaded PDB files as structural data,
not as text.  Biopython is used for every selection and PDB write operation,
which preserves the original residue numbering, insertion codes, atom serial
numbers, and chain identifiers.  Open Babel then generates GNINA-compatible
PDBQT files.

Expected project layout (the default is the directory containing this script)::

    project_root/
    ├── rawstructure/4TZK.pdb
    ├── rawstructure/5MYT.pdb
    ├── receptors/
    ├── reference_ligands/
    └── docking_boxes/

Example (from WSL or a terminal where ``obabel`` is on PATH)::

    python3 phase4_receptor_prep.py \
        --project-dir /path/to/RNA

The default protonation pH (7.4) is supplied to Open Babel deliberately.
Record the pH and Open Babel version in the methods section of the manuscript.
"""

from __future__ import annotations

import argparse
import csv
import logging
import math
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence
from uuid import uuid4

from Bio.PDB import PDBIO, PDBParser, Select
from Bio.PDB.Atom import Atom, DisorderedAtom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure


# PDB ligand/cofactor residue names are compared after stripping PDB padding.
WATER_RESIDUE_NAMES = frozenset({"HOH", "WAT", "DOD", "H2O"})


class StructurePreparationError(RuntimeError):
    """Raised when a PDB file does not meet the defined preparation rules."""


class OpenBabelConversionError(RuntimeError):
    """Raised when Open Babel fails to create a valid PDBQT file."""


@dataclass(frozen=True)
class TargetConfig:
    """Immutable selection rules for one protein--native-ligand complex."""

    pdb_id: str
    protein_name: str
    chain_id: str
    ligand_resname: str
    cofactor_resname: str | None = None


@dataclass(frozen=True)
class ProjectPaths:
    """Filesystem locations used by this script, rooted at one project."""

    root: Path
    raw_structures: Path
    receptors: Path
    reference_ligands: Path
    docking_boxes: Path
    log_file: Path

    @classmethod
    def from_root(cls, root: Path) -> "ProjectPaths":
        """Construct project paths without creating any input directory."""
        resolved_root = root.expanduser().resolve()
        return cls(
            root=resolved_root,
            raw_structures=resolved_root / "rawstructure",
            receptors=resolved_root / "receptors",
            reference_ligands=resolved_root / "reference_ligands",
            docking_boxes=resolved_root / "docking_boxes",
            log_file=resolved_root / "prep_log.txt",
        )

    def create_output_directories(self) -> None:
        """Create the required deliverable directories when they are absent."""
        for directory in (
            self.receptors,
            self.reference_ligands,
            self.docking_boxes,
        ):
            directory.mkdir(parents=True, exist_ok=True)


@dataclass(frozen=True)
class PreparedTarget:
    """Validated structural selections and metadata for one target."""

    config: TargetConfig
    structure: Structure
    receptor_residues: tuple[Residue, ...]
    ligand_residue: Residue
    water_count: int
    alternate_locations_selected: int
    centroid: tuple[float, float, float]


@dataclass(frozen=True)
class TargetResult:
    """Summary written to the log and docking-box-centers CSV."""

    target: str
    ligand: str
    chain_id: str
    water_count: int
    centroid: tuple[float, float, float]


class ResidueSelect(Select):
    """Tell Biopython PDBIO to write exactly a specified set of residues.

    PDBIO normally expands disordered atoms into every alternate location.
    Docking requires one coordinate set, so ``accept_atom`` writes only the
    selected highest-occupancy conformer established by
    ``select_primary_altlocs``.
    """

    def __init__(self, residues: Iterable[Residue]) -> None:
        super().__init__()
        self._residue_ids = frozenset(id(residue) for residue in residues)

    def accept_residue(self, residue: Residue) -> int:
        """Keep only residues selected for the receptor or native ligand."""
        return int(id(residue) in self._residue_ids)

    def accept_atom(self, atom: Atom) -> int:
        """Exclude non-selected alternate locations without changing IDs."""
        parent = atom.get_parent()
        if isinstance(parent, DisorderedAtom):
            return int(parent.selected_child is atom)
        return 1


TARGETS: tuple[TargetConfig, ...] = (
    TargetConfig(
        pdb_id="4TZK",
        protein_name="InhA",
        chain_id="A",
        ligand_resname="641",
        cofactor_resname="NAD",
    ),
    TargetConfig(
        pdb_id="5MYT",
        protein_name="EthR",
        chain_id="A",
        ligand_resname="ZQC",
    ),
)


def configure_logging(log_file: Path) -> logging.Logger:
    """Configure a fresh file and console log for this preparation run."""
    logger = logging.getLogger("phase4_receptor_prep")
    logger.setLevel(logging.DEBUG)
    logger.propagate = False

    # This also makes calling ``main`` from an interactive Python session safe.
    for handler in logger.handlers[:]:
        logger.removeHandler(handler)
        handler.close()

    formatter = logging.Formatter(
        "%(asctime)s | %(levelname)s | %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )
    file_handler = logging.FileHandler(log_file, mode="w", encoding="utf-8")
    file_handler.setLevel(logging.DEBUG)
    file_handler.setFormatter(formatter)
    console_handler = logging.StreamHandler()
    console_handler.setLevel(logging.INFO)
    console_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    logger.addHandler(console_handler)
    return logger


def normalise_resname(residue: Residue) -> str:
    """Return the residue name in a PDB-comparison-safe form."""
    return residue.get_resname().strip().upper()


def describe_residue(residue: Residue) -> str:
    """Format a residue identity for precise, actionable exception messages."""
    chain = residue.get_parent()
    hetero_flag, sequence_number, insertion_code = residue.id
    insertion_suffix = insertion_code.strip()
    return (
        f"{normalise_resname(residue)} in chain {chain.id!r}, residue "
        f"{sequence_number}{insertion_suffix} (hetero flag {hetero_flag!r})"
    )


def load_single_model_structure(
    pdb_path: Path,
    pdb_id: str,
) -> tuple[Structure, Model]:
    """Parse a PDB and reject ambiguous multi-model structures.

    GNINA receptor preparation requires one unambiguous conformation.
    Rejecting NMR/multi-model entries is safer than silently choosing model 0.
    """
    if not pdb_path.is_file():
        raise StructurePreparationError(
            f"Required input PDB is missing: {pdb_path}"
        )

    parser = PDBParser(PERMISSIVE=False, QUIET=True)
    try:
        structure = parser.get_structure(pdb_id, str(pdb_path))
    except Exception as exc:  # Biopython raises several parser-specific types.
        raise StructurePreparationError(
            f"Biopython could not parse {pdb_path}: {exc}"
        ) from exc

    models = list(structure.get_models())
    if len(models) != 1:
        raise StructurePreparationError(
            f"{pdb_path.name} contains {len(models)} models. One model is "
            "required for a reproducible docking receptor."
        )
    return structure, models[0]


def get_required_chain(model: Model, chain_id: str, pdb_path: Path) -> Chain:
    """Return a required chain or identify available chains in the error."""
    try:
        return model[chain_id]
    except KeyError as exc:
        available = ", ".join(repr(chain.id) for chain in model.get_chains())
        raise StructurePreparationError(
            f"Expected protein chain {chain_id!r} was not found in "
            f"{pdb_path.name}. "
            f"Available chains: {available or '<none>'}."
        ) from exc


def get_protein_residues(
    chain: Chain,
    target: TargetConfig,
) -> tuple[Residue, ...]:
    """Return amino acids, including common modified residues such as MSE."""
    residues = tuple(
        residue
        for residue in chain.get_residues()
        if is_aa(residue, standard=False)
    )
    if not residues:
        raise StructurePreparationError(
            f"No amino-acid residues were found in required chain "
            f"{target.chain_id!r} "
            f"for {target.pdb_id} ({target.protein_name})."
        )
    return residues


def get_unique_residue(
    chain: Chain,
    requested_resname: str,
    role: str,
    target: TargetConfig,
) -> Residue:
    """Find one named ligand/cofactor in the requested protein chain.

    Restricting the search to the selected chain prevents a ligand attached to
    a crystallographic symmetry mate or different biological subunit from being
    used accidentally.
    """
    requested = requested_resname.strip().upper()
    matches = tuple(
        residue
        for residue in chain.get_residues()
        if normalise_resname(residue) == requested
    )
    if not matches:
        raise StructurePreparationError(
            f"Required {role} {requested!r} was not found in chain "
            f"{target.chain_id!r} of {target.pdb_id}."
        )
    if len(matches) != 1:
        found = "; ".join(describe_residue(residue) for residue in matches)
        raise StructurePreparationError(
            f"Expected exactly one {role} {requested!r} in chain "
            f"{target.chain_id!r} of {target.pdb_id}, but found "
            f"{len(matches)}: "
            f"{found}. Resolve this ambiguity before docking."
        )
    return matches[0]


def is_water(residue: Residue) -> bool:
    """Recognise conventional crystallographic water residue names."""
    return normalise_resname(residue) in WATER_RESIDUE_NAMES


def count_waters(model: Model) -> int:
    """Count source-model waters deliberately absent from all outputs."""
    return sum(1 for residue in model.get_residues() if is_water(residue))


def select_primary_altlocs(residues: Iterable[Residue]) -> int:
    """Select one highest-occupancy alternate location per disordered atom.

    Selecting the primary location is deterministic: equal occupancies are
    broken by the alphabetically first alternate-location label.  The PDB atom
    serial number itself is never changed.
    """
    selected_count = 0
    seen_residue_ids: set[int] = set()
    for residue in residues:
        if id(residue) in seen_residue_ids:
            continue
        seen_residue_ids.add(id(residue))
        for atom in residue.get_list():
            if not isinstance(atom, DisorderedAtom):
                continue
            alternatives = atom.disordered_get_list()
            selected_atom = min(
                alternatives,
                key=lambda candidate: (
                    -(candidate.get_occupancy() or 0.0),
                    candidate.get_altloc() or " ",
                ),
            )
            atom.disordered_select(selected_atom.get_altloc())
            selected_count += 1
    return selected_count


def calculate_centroid(
    ligand: Residue,
    target: TargetConfig,
) -> tuple[float, float, float]:
    """Calculate an arithmetic centroid from ligand atom coordinates."""
    coordinate_sum = [0.0, 0.0, 0.0]
    atom_count = 0
    for atom in ligand.get_atoms():
        x_coord, y_coord, z_coord = (
            float(value) for value in atom.get_coord()
        )
        if not all(
            math.isfinite(value) for value in (x_coord, y_coord, z_coord)
        ):
            raise StructurePreparationError(
                f"Native ligand {target.ligand_resname!r} in {target.pdb_id} "
                "contains a non-finite atomic coordinate."
            )
        coordinate_sum[0] += x_coord
        coordinate_sum[1] += y_coord
        coordinate_sum[2] += z_coord
        atom_count += 1

    if atom_count == 0:
        raise StructurePreparationError(
            f"Native ligand {target.ligand_resname!r} in {target.pdb_id} "
            "has no atoms."
        )
    return (
        coordinate_sum[0] / atom_count,
        coordinate_sum[1] / atom_count,
        coordinate_sum[2] / atom_count,
    )


def validate_atom_serial_numbers(
    residues: Iterable[Residue],
    label: str,
) -> None:
    """Ensure serials are available before asking PDBIO to preserve them."""
    for residue in residues:
        for atom in residue.get_atoms():
            if not isinstance(atom.serial_number, int):
                raise StructurePreparationError(
                    f"Cannot preserve atom numbering for {label}: "
                    f"{describe_residue(residue)} has no integer atom serial "
                    "number."
                )


def prepare_target(config: TargetConfig, input_pdb: Path) -> PreparedTarget:
    """Parse, validate, and select all receptor/native-ligand components."""
    structure, model = load_single_model_structure(input_pdb, config.pdb_id)
    chain = get_required_chain(model, config.chain_id, input_pdb)
    protein_residues = get_protein_residues(chain, config)
    ligand = get_unique_residue(
        chain=chain,
        requested_resname=config.ligand_resname,
        role="native ligand",
        target=config,
    )

    receptor_residues = list(protein_residues)
    if config.cofactor_resname is not None:
        cofactor = get_unique_residue(
            chain=chain,
            requested_resname=config.cofactor_resname,
            role="required cofactor",
            target=config,
        )
        receptor_residues.append(cofactor)

    # A duplicate residue would make centroid/count logs misleading, so fail
    # loudly instead of implicitly de-duplicating.
    receptor_ids = [id(residue) for residue in receptor_residues]
    if len(receptor_ids) != len(set(receptor_ids)):
        raise StructurePreparationError(
            f"Receptor selection for {config.pdb_id} contains duplicate "
            "residues."
        )
    if id(ligand) in set(receptor_ids):
        raise StructurePreparationError(
            f"selection for {config.pdb_id}."
            f"Native ligand {describe_residue(ligand)} is also in the "
            f"receptor selection for {config.pdb_id}."
            f"selection for {config.pdb_id}."
        )

    all_selected_residues = tuple(receptor_residues) + (ligand,)
    alternate_locations_selected = select_primary_altlocs(
        all_selected_residues
    )
    validate_atom_serial_numbers(
        receptor_residues,
        f"{config.pdb_id} receptor",
    )
    validate_atom_serial_numbers((ligand,), f"{config.pdb_id} native ligand")
    centroid = calculate_centroid(ligand, config)

    return PreparedTarget(
        config=config,
        structure=structure,
        receptor_residues=tuple(receptor_residues),
        ligand_residue=ligand,
        water_count=count_waters(model),
        alternate_locations_selected=alternate_locations_selected,
        centroid=centroid,
    )


def temporary_path(destination: Path) -> Path:
    """Return a unique sibling temporary path retaining the output suffix."""
    return destination.with_name(
        f".{destination.stem}.{uuid4().hex}.tmp{destination.suffix}"
    )


def write_clean_pdb(
    structure: Structure,
    selected_residues: Sequence[Residue],
    output_path: Path,
) -> None:
    """Write selected residues with Biopython, preserving atom numbers."""
    pdb_writer = PDBIO()
    pdb_writer.set_structure(structure)
    try:
        pdb_writer.save(
            str(output_path),
            select=ResidueSelect(selected_residues),
            preserve_atom_numbering=True,
        )
    except Exception as exc:
        raise StructurePreparationError(
            f"Biopython could not write clean PDB {output_path}: {exc}"
        ) from exc

    if not output_path.is_file() or output_path.stat().st_size == 0:
        raise StructurePreparationError(
            f"Biopython produced an empty PDB file: {output_path}"
        )


def resolve_obabel(executable: str) -> str:
    """Find the requested Open Babel executable before overwriting outputs."""
    supplied_path = Path(executable).expanduser()
    if supplied_path.is_file():
        return str(supplied_path)
    located = shutil.which(executable)
    if located is None:
        raise OpenBabelConversionError(
            f"Open Babel executable {executable!r} was not found. Install "
            "Open Babel and add 'obabel' to PATH, or supply "
            "--obabel-executable with its path."
        )
    return located


def convert_pdb_to_pdbqt(
    obabel_executable: str,
    input_pdb: Path,
    output_pdbqt: Path,
    rigid: bool,
    ph: float,
    logger: logging.Logger,
) -> None:
    """Convert a PDB to PDBQT and surface Open Babel diagnostics on failure.

    ``-p`` produces pH-appropriate explicit hydrogens, Gasteiger charges are
    calculated for docking, and PDBQT options ``p``/``n`` preserve original
    atom indices/names.  The ``r`` output option is used only for the receptor,
    so the native ligand retains its torsion tree for GNINA.
    """
    output_options = "pn" + ("r" if rigid else "") + "h"
    command = [
        obabel_executable,
        "-ipdb",
        str(input_pdb),
        "-opdbqt",
        "-O",
        str(output_pdbqt),
        "-p",
        f"{ph:g}",
        "--partialcharge",
        "gasteiger",
        f"-x{output_options}",
    ]
    logger.debug("Open Babel command: %s", subprocess.list2cmdline(command))

    try:
        completed = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
    except OSError as exc:
        logger.error(
            "Open Babel could not be started for %s: %s",
            input_pdb,
            exc,
        )
        raise OpenBabelConversionError(
            f"Could not start Open Babel for {input_pdb}: {exc}"
        ) from exc

    if completed.stdout.strip():
        logger.debug(
            "Open Babel stdout for %s: %s",
            input_pdb.name,
            completed.stdout.strip(),
        )
    if completed.stderr.strip():
        logger.debug(
            "Open Babel stderr for %s: %s",
            input_pdb.name,
            completed.stderr.strip(),
        )

    if completed.returncode != 0:
        details = (
            completed.stderr.strip()
            or completed.stdout.strip()
            or "no diagnostic text"
        )
        logger.error(
            "Open Babel conversion FAILED for %s (exit code %s): %s",
            input_pdb.name,
            completed.returncode,
            details,
        )
        raise OpenBabelConversionError(
            f"Open Babel failed converting {input_pdb.name} to PDBQT "
            f"(exit code {completed.returncode}): {details}"
        )
    if not output_pdbqt.is_file() or output_pdbqt.stat().st_size == 0:
        logger.error(
            "Open Babel returned success but produced no PDBQT for %s.",
            input_pdb.name,
        )
        raise OpenBabelConversionError(
            f"for {input_pdb.name}."
            "Open Babel returned success but did not create a non-empty "
            f"PDBQT file for {input_pdb.name}."
            f"for {input_pdb.name}."
        )

    logger.info("Open Babel conversion succeeded: %s", output_pdbqt.name)


def write_and_convert(
    structure: Structure,
    selected_residues: Sequence[Residue],
    pdb_output: Path,
    pdbqt_output: Path,
    rigid: bool,
    obabel_executable: str,
    ph: float,
    logger: logging.Logger,
) -> None:
    """Atomically publish clean PDB/PDBQT files after successful conversion.

    Existing final files are left untouched if PDB writing or Open Babel
    conversion fails.  This prevents a failed rerun from silently replacing a
    usable result with a partial file.
    """
    temporary_pdb = temporary_path(pdb_output)
    temporary_pdbqt = temporary_path(pdbqt_output)
    try:
        write_clean_pdb(structure, selected_residues, temporary_pdb)
        convert_pdb_to_pdbqt(
            obabel_executable=obabel_executable,
            input_pdb=temporary_pdb,
            output_pdbqt=temporary_pdbqt,
            rigid=rigid,
            ph=ph,
            logger=logger,
        )
        temporary_pdb.replace(pdb_output)
        temporary_pdbqt.replace(pdbqt_output)
        logger.info("Wrote clean PDB: %s", pdb_output)
        logger.info("Wrote GNINA PDBQT: %s", pdbqt_output)
    finally:
        # ``Path.replace`` removes temporary names after success; missing_ok
        # handles that path and all error paths without masking the cause.
        temporary_pdb.unlink(missing_ok=True)
        temporary_pdbqt.unlink(missing_ok=True)


def write_docking_box_csv(
    results: Sequence[TargetResult],
    output_path: Path,
) -> None:
    """Write native-ligand centroid coordinates in reproducible CSV form."""
    temporary_csv = temporary_path(output_path)
    try:
        with temporary_csv.open("w", newline="", encoding="utf-8") as csv_file:
            writer = csv.DictWriter(
                csv_file,
                fieldnames=(
                    "Target",
                    "Ligand",
                    "Center_X",
                    "Center_Y",
                    "Center_Z",
                ),
            )
            writer.writeheader()
            for result in results:
                center_x, center_y, center_z = result.centroid
                writer.writerow(
                    {
                        "Target": result.target,
                        "Ligand": result.ligand,
                        "Center_X": f"{center_x:.6f}",
                        "Center_Y": f"{center_y:.6f}",
                        "Center_Z": f"{center_z:.6f}",
                    }
                )
        temporary_csv.replace(output_path)
    finally:
        temporary_csv.unlink(missing_ok=True)


def process_target(
    prepared: PreparedTarget,
    paths: ProjectPaths,
    obabel_executable: str,
    ph: float,
    logger: logging.Logger,
) -> TargetResult:
    """Write receptor/native-ligand files and log relevant details."""
    config = prepared.config
    receptor_pdb = paths.receptors / f"{config.pdb_id}_receptor.pdb"
    receptor_pdbqt = paths.receptors / f"{config.pdb_id}_receptor.pdbqt"
    ligand_pdb = (
        paths.reference_ligands
        / f"{config.pdb_id}_{config.ligand_resname}.pdb"
    )
    ligand_pdbqt = (
        paths.reference_ligands
        / f"{config.pdb_id}_{config.ligand_resname}.pdbqt"
    )

    logger.info(
        "Processing %s (%s) from chain %s.",
        config.pdb_id,
        config.protein_name,
        config.chain_id,
    )
    logger.info(
        "Native ligand extracted: %s",
        describe_residue(prepared.ligand_residue),
    )
    if config.cofactor_resname is not None:
        logger.info(
            "Required cofactor retained in receptor: %s",
            config.cofactor_resname,
        )
    else:
        logger.info(
            "No cofactor retained; receptor contains protein residues only."
        )
    logger.info("Waters removed from source model: %d", prepared.water_count)
    logger.info(
        "Ligand centroid for %s_%s: X=%.6f, Y=%.6f, Z=%.6f",
        config.pdb_id,
        config.ligand_resname,
        *prepared.centroid,
    )
    if prepared.alternate_locations_selected:
        logger.info(
            "Selected highest-occupancy coordinates for %d "
            "alternate-location atom(s).",
            prepared.alternate_locations_selected,
        )

    # A receptor is rigid in PDBQT; native ligand retains torsions.
    write_and_convert(
        structure=prepared.structure,
        selected_residues=prepared.receptor_residues,
        pdb_output=receptor_pdb,
        pdbqt_output=receptor_pdbqt,
        rigid=True,
        obabel_executable=obabel_executable,
        ph=ph,
        logger=logger,
    )
    write_and_convert(
        structure=prepared.structure,
        selected_residues=(prepared.ligand_residue,),
        pdb_output=ligand_pdb,
        pdbqt_output=ligand_pdbqt,
        rigid=False,
        obabel_executable=obabel_executable,
        ph=ph,
        logger=logger,
    )
    return TargetResult(
        target=config.pdb_id,
        ligand=config.ligand_resname,
        chain_id=config.chain_id,
        water_count=prepared.water_count,
        centroid=prepared.centroid,
    )


def parse_arguments() -> argparse.Namespace:
    """Parse options while keeping the requested layout as the default."""
    script_directory = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(
        description="Prepare 4TZK and 5MYT receptors/native ligands for GNINA."
    )
    parser.add_argument(
        "--project-dir",
        type=Path,
        default=script_directory,
        help=(
            "Directory containing rawstructure/. Defaults to the directory "
            "containing this script."
        ),
    )
    parser.add_argument(
        "--obabel-executable",
        default="obabel",
        help="Open Babel executable name or absolute path (default: obabel).",
    )
    parser.add_argument(
        "--ph",
        type=float,
        default=7.4,
        help="Protonation pH passed to Open Babel (default: 7.4).",
    )
    arguments = parser.parse_args()
    if not math.isfinite(arguments.ph) or not 0.0 <= arguments.ph <= 14.0:
        parser.error("--ph must be a finite value between 0 and 14.")
    return arguments


def main() -> int:
    """Run preparation and return a shell-friendly completion status."""
    arguments = parse_arguments()
    paths = ProjectPaths.from_root(arguments.project_dir)
    paths.create_output_directories()
    logger = configure_logging(paths.log_file)

    try:
        obabel_executable = resolve_obabel(arguments.obabel_executable)
        logger.info("Project directory: %s", paths.root)
        logger.info("Open Babel executable: %s", obabel_executable)
        logger.info("Open Babel protonation pH: %.2f", arguments.ph)

        # Validate every input and structural component before publishing.
        # A missing NAD/ligand therefore fails early and cleanly.
        prepared_targets = []
        for config in TARGETS:
            input_pdb = paths.raw_structures / f"{config.pdb_id}.pdb"
            logger.info("Validating input PDB: %s", input_pdb)
            prepared_targets.append(prepare_target(config, input_pdb))

        results = [
            process_target(
                prepared=prepared,
                paths=paths,
                obabel_executable=obabel_executable,
                ph=arguments.ph,
                logger=logger,
            )
            for prepared in prepared_targets
        ]
        csv_path = paths.docking_boxes / "docking_box_centers.csv"
        write_docking_box_csv(results, csv_path)
        logger.info("Wrote docking-box centers: %s", csv_path)
        logger.info(
            "Preparation completed successfully for %d targets.",
            len(results),
        )
        return 0
    except (StructurePreparationError, OpenBabelConversionError) as exc:
        logger.error("Preparation aborted: %s", exc)
        return 1
    except Exception:
        # Preserve an unexpected traceback in prep_log.txt for reproducibility.
        logger.exception("Unexpected fatal error during preparation.")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
