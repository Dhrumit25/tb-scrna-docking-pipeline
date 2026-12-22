from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import yaml


@dataclass
class ScrnaConfig:
    """Settings for one scRNA-seq run.

    Defaults deliberately mirror the final TB report where that is sensible:
    500-6,000 detected genes, at most 10% mitochondrial counts, genes seen in
    at least three cells, 2,000 highly variable genes, 50 PCs, 15 neighbours,
    and Leiden resolution 0.5. They are starting points, not universal rules;
    users should inspect the QC plots for their own dataset before filtering.
    """

    min_genes: int = 500
    max_genes: int = 6000
    max_mito_percent: float = 10.0
    min_cells_per_gene: int = 3
    target_sum: float = 10_000.0
    n_top_genes: int = 2000
    n_pcs: int = 50
    n_neighbors: int = 15
    leiden_resolution: float = 0.5
    random_seed: int = 42
    mito_prefixes: tuple[str, ...] = ("MT-", "mt-", "Mt-")
    groupby: str | None = None
    group_a: str | None = None
    group_b: str | None = None
    marker_top_n: int = 25
    enrichment_gmt: str | None = None
    enrichment_top_n: int = 200

    def validate(self) -> None:
        if self.min_genes < 0 or self.max_genes <= self.min_genes:
            raise ValueError("max_genes must be greater than min_genes >= 0")
        if not 0 <= self.max_mito_percent <= 100:
            raise ValueError("max_mito_percent must be between 0 and 100")
        if self.min_cells_per_gene < 1:
            raise ValueError("min_cells_per_gene must be at least 1")
        if self.target_sum <= 0:
            raise ValueError("target_sum must be positive")
        if self.n_top_genes < 10 or self.n_pcs < 2 or self.n_neighbors < 2:
            raise ValueError("n_top_genes, n_pcs and n_neighbors are too small")
        if bool(self.group_a) != bool(self.group_b):
            raise ValueError("group_a and group_b must be supplied together")
        if self.group_a and not self.groupby:
            raise ValueError("groupby is required when comparing two groups")

    def to_dict(self) -> dict[str, Any]:
        data = asdict(self)
        data["mito_prefixes"] = list(self.mito_prefixes)
        return data


@dataclass
class GninaTarget:
    name: str
    receptor: str
    center: tuple[float, float, float]
    size: tuple[float, float, float] = (20.0, 20.0, 20.0)


@dataclass
class GninaConfig:
    gnina_binary: str = "gnina"
    ligand_dir: str = "ligands"
    ligand_glob: str = "*.pdbqt"
    output_dir: str = "results/gnina"
    exhaustiveness: int = 8
    num_modes: int = 9
    seed: int = 42
    extra_args: list[str] = field(default_factory=list)
    targets: list[GninaTarget] = field(default_factory=list)

    def validate(self) -> None:
        if not self.targets:
            raise ValueError("GNINA config needs at least one target")
        names = [target.name for target in self.targets]
        if len(names) != len(set(names)):
            raise ValueError("GNINA target names must be unique")
        if self.exhaustiveness < 1 or self.num_modes < 1:
            raise ValueError("exhaustiveness and num_modes must be positive")
        for target in self.targets:
            if len(target.center) != 3 or len(target.size) != 3:
                raise ValueError(f"target {target.name}: center and size need 3 values")
            if any(value <= 0 for value in target.size):
                raise ValueError(f"target {target.name}: box size values must be positive")


def load_yaml(path: str | Path) -> dict[str, Any]:
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Config file not found: {path}")
    with path.open(encoding="utf-8") as handle:
        data = yaml.safe_load(handle) or {}
    if not isinstance(data, dict):
        raise ValueError(f"Config must be a YAML mapping: {path}")
    return data


def load_scrna_config(path: str | Path | None) -> ScrnaConfig:
    if path is None:
        config = ScrnaConfig()
    else:
        raw = load_yaml(path)
        section = raw.get("scrna", raw)
        if not isinstance(section, dict):
            raise ValueError("The scrna config section must be a mapping")
        unknown = set(section) - set(ScrnaConfig.__dataclass_fields__)
        if unknown:
            raise ValueError(f"Unknown scRNA config keys: {sorted(unknown)}")
        if "mito_prefixes" in section:
            section["mito_prefixes"] = tuple(section["mito_prefixes"])
        config = ScrnaConfig(**section)
    config.validate()
    return config


def load_gnina_config(path: str | Path) -> GninaConfig:
    raw = load_yaml(path)
    section = raw.get("gnina", raw)
    if not isinstance(section, dict):
        raise ValueError("The gnina config section must be a mapping")
    targets = []
    for item in section.pop("targets", []):
        if not isinstance(item, dict):
            raise ValueError("Each GNINA target must be a mapping")
        item = dict(item)
        item["center"] = tuple(float(v) for v in item["center"])
        if "size" in item:
            item["size"] = tuple(float(v) for v in item["size"])
        targets.append(GninaTarget(**item))
    unknown = set(section) - (set(GninaConfig.__dataclass_fields__) - {"targets"})
    if unknown:
        raise ValueError(f"Unknown GNINA config keys: {sorted(unknown)}")
    config = GninaConfig(**section, targets=targets)
    config.validate()
    return config
