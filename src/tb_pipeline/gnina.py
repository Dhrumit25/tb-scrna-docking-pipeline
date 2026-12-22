from __future__ import annotations

import csv
import logging
import shlex
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

from .config import GninaConfig, GninaTarget

LOGGER = logging.getLogger(__name__)


@dataclass(frozen=True)
class GninaJob:
    target: str
    ligand: Path
    output: Path
    log: Path
    command: list[str]


def build_jobs(config: GninaConfig, base_dir: str | Path = ".") -> list[GninaJob]:
    """Build every target-ligand command without running GNINA.

    Separating planning from execution makes the workflow testable on machines
    without GNINA and lets users inspect exactly what would run.
    """
    config.validate()
    base = Path(base_dir)
    ligand_dir = _resolve(base, config.ligand_dir)
    output_dir = _resolve(base, config.output_dir)
    if not ligand_dir.is_dir():
        raise FileNotFoundError(f"Ligand directory not found: {ligand_dir}")
    ligands = sorted(ligand_dir.glob(config.ligand_glob))
    if not ligands:
        raise FileNotFoundError(
            f"No ligands matching {config.ligand_glob!r} in {ligand_dir}"
        )

    jobs: list[GninaJob] = []
    for target in config.targets:
        receptor = Path(target.receptor)
        if not receptor.is_absolute():
            receptor = (base / receptor).resolve()
        if not receptor.is_file():
            raise FileNotFoundError(f"Receptor for {target.name} not found: {receptor}")
        for ligand in ligands:
            stem = ligand.name
            for suffix in (".pdbqt", ".sdf", ".mol2", ".pdb"):
                if stem.lower().endswith(suffix):
                    stem = stem[: -len(suffix)]
                    break
            output = output_dir / target.name / f"{stem}_docked.sdf"
            log = output_dir / target.name / f"{stem}.log"
            command = _command(config, target, receptor, ligand.resolve(), output)
            jobs.append(GninaJob(target.name, ligand.resolve(), output, log, command))
    return jobs


def _resolve(base: Path, value: str) -> Path:
    path = Path(value)
    return path if path.is_absolute() else (base / path).resolve()


def _command(
    config: GninaConfig,
    target: GninaTarget,
    receptor: Path,
    ligand: Path,
    output: Path,
) -> list[str]:
    return [
        config.gnina_binary,
        "--receptor", str(receptor),
        "--ligand", str(ligand),
        "--center_x", str(target.center[0]),
        "--center_y", str(target.center[1]),
        "--center_z", str(target.center[2]),
        "--size_x", str(target.size[0]),
        "--size_y", str(target.size[1]),
        "--size_z", str(target.size[2]),
        "--exhaustiveness", str(config.exhaustiveness),
        "--num_modes", str(config.num_modes),
        "--seed", str(config.seed),
        "--out", str(output),
        *config.extra_args,
    ]


def write_manifest(jobs: list[GninaJob], path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["target", "ligand", "output", "log", "command"]
        )
        writer.writeheader()
        for job in jobs:
            writer.writerow(
                {
                    "target": job.target,
                    "ligand": str(job.ligand),
                    "output": str(job.output),
                    "log": str(job.log),
                    "command": shlex.join(job.command),
                }
            )
    return path


def run_jobs(jobs: list[GninaJob], binary: str, overwrite: bool = False) -> int:
    """Run planned jobs, skipping completed outputs unless overwrite is set."""
    resolved = shutil.which(binary) if "/" not in binary else binary
    if not resolved or not Path(resolved).exists():
        raise FileNotFoundError(
            f"GNINA binary not found: {binary}. Install GNINA or use --dry-run "
            "to inspect the planned commands."
        )
    completed = 0
    for job in jobs:
        if job.output.exists() and not overwrite:
            LOGGER.info("Skipping existing output: %s", job.output)
            continue
        job.output.parent.mkdir(parents=True, exist_ok=True)
        LOGGER.info("Docking %s against %s", job.ligand.name, job.target)
        with job.log.open("w", encoding="utf-8") as log_handle:
            subprocess.run(
                job.command,
                check=True,
                stdout=log_handle,
                stderr=subprocess.STDOUT,
                text=True,
            )
        completed += 1
    return completed
