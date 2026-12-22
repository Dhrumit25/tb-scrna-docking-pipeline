#!/usr/bin/env python3

import os
import glob
import subprocess
import csv
import re
from pathlib import Path

# =======================
# USER SETTINGS
# =======================
# =======================
# USER SETTINGS
# =======================

BASE = Path(__file__).resolve().parent
PROJECT_ROOT = BASE.parent

GNINA = os.environ.get("GNINA_PATH", os.path.expanduser("~/gnina"))

RECEPTOR = str(BASE / "4TZK_receptor.pdbqt")
CONFIG = str(BASE / "config.txt")

LIGAND_DIR = os.environ.get("LIGAND_DIR", str(PROJECT_ROOT / "fda_ligands" / "pdbqt"))

OUTPUT_DIR = str(BASE / "results")

# =======================

# =======================

POSE_DIR = os.path.join(OUTPUT_DIR, "poses")
LOG_DIR = os.path.join(OUTPUT_DIR, "logs")

os.makedirs(POSE_DIR, exist_ok=True)
os.makedirs(LOG_DIR, exist_ok=True)

ligands = sorted(glob.glob(os.path.join(LIGAND_DIR, "*.pdbqt")))

print(f"\nFound {len(ligands)} ligands.\n")

csv_file = os.path.join(OUTPUT_DIR, "screening_results.csv")

already_done = set()

if os.path.exists(csv_file):
    with open(csv_file) as f:
        reader = csv.DictReader(f)
        for row in reader:
            already_done.add(row["Ligand"])

write_header = not os.path.exists(csv_file)

csvout = open(csv_file, "a", newline="")
writer = csv.writer(csvout)

if write_header:
    writer.writerow([
        "Ligand",
        "Vina_affinity",
        "CNN_pose_score",
        "CNN_affinity"
    ])

for idx, ligand in enumerate(ligands, start=1):

    ligand_name = Path(ligand).stem

    if ligand_name in already_done:
        print(f"[{idx}/{len(ligands)}] Skipping {ligand_name}")
        continue

    out_pose = os.path.join(POSE_DIR, ligand_name + "_out.pdbqt")
    out_log = os.path.join(LOG_DIR, ligand_name + ".log")

    print(f"[{idx}/{len(ligands)}] Docking {ligand_name}")

    cmd = [
        GNINA,
        "--receptor", RECEPTOR,
        "--ligand", ligand,
        "--config", CONFIG,
        "--out", out_pose,
        "--log", out_log
    ]

    try:

        subprocess.run(
            cmd,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=True
        )

        vina = None
        cnn_pose = None
        cnn_aff = None

        with open(out_log) as f:

            for line in f:

                m = re.match(
                    r"\s*1\s+(-?\d+\.\d+)\s+[-\d\.]+\s+(\d+\.\d+)\s+(\d+\.\d+)",
                    line
                )

                if m:
                    vina = float(m.group(1))
                    cnn_pose = float(m.group(2))
                    cnn_aff = float(m.group(3))
                    break

        writer.writerow([
            ligand_name,
            vina,
            cnn_pose,
            cnn_aff
        ])

        csvout.flush()

    except Exception:

        print("   Failed.")

csvout.close()

print("\nFinished.")
print("Results saved to:")
print(csv_file)
