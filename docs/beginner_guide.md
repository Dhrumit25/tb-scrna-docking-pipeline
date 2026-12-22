# Beginner guide: run this pipeline step by step

**New to GitHub, Python, or the terminal? Start here.**

You do not need to understand all the code first. Follow the steps in order,
run the small demo, and check that you get the expected pictures and tables.
After that, you can try your own data.

> **Important:** The demo uses fake data made by the computer. It only checks
> that the software works. It is not a biological result. This project is for
> exploratory research and learning, not clinical or medical decisions.

## 1. What are GitHub, a repository, a branch, and a pull request?

You only need these simple meanings:

- **GitHub** is a website where people store and share code.
- A **repository** (or “repo”) is one project folder stored on GitHub.
- The **`main` branch** is the normal public version of the project.
- Another **branch** is a separate edited copy. People use it to prepare and
  test changes without changing `main` immediately.
- A **pull request** (or “PR”) asks: “Should these branch changes be merged
  into `main`?”
- A **draft pull request** is not finished yet. Normal users do not need to
  review it.

If you only want to use the project, use the `main` branch after the changes
are merged. You do not need to understand the pull-request page or its red
and green lines.

### What is this project about?

This repository has **two independent modules** about tuberculosis (TB):

1. **Host scRNA-seq:** studies human immune cells in TB granulomas. It asks,
   “How are human immune cells responding during infection?”
2. **Pathogen docking:** uses GNINA to ask, “Which compounds might bind the
   bacterial proteins InhA and EthR?”

The bridge between them is biological interpretation and literature
rationale. The scRNA-seq results do **not** automatically choose InhA or EthR,
and you do not need to run one module before the other. InhA and EthR are
proteins from the TB bacterium, chosen because of pathogen biology and
drug-resistance relevance.

Read the [project overview](project_overview.md) if you want the simple
diagram and a fuller explanation of what the repository is and is not.

## 2. Download the project

Choose **one** of these two ways.

### Option A: Download ZIP — easiest, no Git needed

1. Open the repository page on GitHub.
2. Make sure the branch selector near the top-left says **`main`** if you want
   the normal public version.
3. Click the green **Code** button.
4. Click **Download ZIP**.
5. Find the downloaded ZIP file, usually in your **Downloads** folder.
6. Right-click it and choose **Extract All** on Windows, or double-click it
   on macOS.
7. Open the extracted folder. Its name will be similar to
   `tb-scrna-docking-pipeline-main`.

**You should see** files and folders such as `README.md`, `docs`, `examples`,
`src`, and `tests`.

Do not run commands inside the ZIP file itself. Extract it first.

### Option B: Clone with Git — only if Git is already installed

Open a terminal and run:

```bash
git clone https://github.com/Dhrumit25/tb-scrna-docking-pipeline.git
cd tb-scrna-docking-pipeline
```

“Clone” means “download a copy of the repository.”

## 3. Install Python

This project supports **Python 3.10, 3.11, or 3.12**.

### Windows

1. Go to <https://www.python.org/downloads/windows/>.
2. Download a Python 3.10, 3.11, or 3.12 installer.
3. Run the installer.
4. On the first installer screen, tick **“Add python.exe to PATH”** before
   clicking **Install Now**. This step is very important. Without it, Windows
   may say that `python` is not recognized.
5. When installation finishes, close any old PowerShell or Command Prompt
   windows and open a new one.

Check the installation in PowerShell or Command Prompt:

```powershell
py --version
python --version
```

**You should see** something like `Python 3.12.x`. One of the two commands is
enough. On many Windows computers, `py` works even when `python` does not.

In the Windows commands below, use `py` if `python` does not work. For
example, replace `python -m venv .venv` with `py -m venv .venv`.

### macOS

1. Go to <https://www.python.org/downloads/macos/>.
2. Download and install Python 3.10, 3.11, or 3.12.
3. Open the **Terminal** app.
4. Check the version:

```bash
python3 --version
```

**You should see** something like `Python 3.12.x`.

On macOS, use `python3` in the commands below if `python` does not work or
points to a different Python.

### Linux

Install Python 3.10–3.12 using your distribution’s package manager, or use an
existing supported Python. Then check:

```bash
python3 --version
```

You may also need your distribution’s Python virtual-environment package. For
example, some Debian/Ubuntu systems need `python3-venv`.

## 4. Open a terminal inside the project folder

A **terminal** is a window where you type commands. PowerShell and Command
Prompt are Windows terminals. Terminal is the macOS/Linux app.

### Windows PowerShell

1. Open the extracted project folder in File Explorer.
2. Click in the folder’s address bar.
3. Type `powershell` and press **Enter**.

PowerShell should open with the project folder already selected.

### Windows Command Prompt

1. Open the extracted project folder in File Explorer.
2. Click in the folder’s address bar.
3. Type `cmd` and press **Enter**.

### macOS Terminal

1. Open the extracted project folder in Finder.
2. Right-click or Control-click inside the folder.
3. Choose **Services → New Terminal at Folder** if that option is available.

If that menu is not available, open Terminal and type `cd `, drag the project
folder into the Terminal window, then press **Enter**.

### Check that you are in the right folder

Windows PowerShell:

```powershell
dir
```

Windows Command Prompt:

```bat
dir
```

macOS/Linux:

```bash
ls
```

**You should see** `README.md`, `docs`, `examples`, `src`, and `tests`. If you
do not see them, you are probably in the wrong folder.

## 5. Create and activate a virtual environment

A **virtual environment** is a private Python folder for this project. It
keeps this project’s packages separate from other Python projects. You create
it once. You activate it each time you open a new terminal to work on the
project.

### Windows PowerShell

Create it:

```powershell
python -m venv .venv
```

If `python` does not work, use:

```powershell
py -m venv .venv
```

Activate it:

```powershell
.\.venv\Scripts\Activate.ps1
```

**You should see** `(.venv)` at the beginning of the PowerShell prompt.

If PowerShell says running scripts is disabled, do not panic. You have two
simple choices:

1. Use **Command Prompt** instead and follow the Command Prompt steps below.
2. Or allow local scripts for your own Windows user account:

   ```powershell
   Set-ExecutionPolicy -Scope CurrentUser RemoteSigned
   ```

   Then run the activation command again. This changes a PowerShell setting
   for your user account; only do it if you understand and are comfortable
   with that change.

### Windows Command Prompt

Create it:

```bat
python -m venv .venv
```

If needed, use `py -m venv .venv` instead.

Activate it:

```bat
.venv\Scripts\activate.bat
```

**You should see** `(.venv)` at the beginning of the prompt.

### macOS/Linux

Create it:

```bash
python3 -m venv .venv
```

Activate it:

```bash
source .venv/bin/activate
```

**You should see** `(.venv)` at the beginning of the prompt.

### Leaving the virtual environment

When you finish working, you can type:

```bash
deactivate
```

This is optional. Closing the terminal also ends the session. Next time, open
a terminal in the project folder and activate `.venv` again.

## 6. Install this project

Make sure `(.venv)` is visible in the prompt. Then run:

```bash
python -m pip install --upgrade pip
python -m pip install -e .
```

On macOS/Linux, replace `python` with `python3` if needed. On Windows,
replace it with `py` if needed.

The first install can take several minutes because scientific Python packages
such as Scanpy are large. Internet access is required.

**You should see** messages ending with something like:

```text
Successfully installed ... tb-scrna-docking-pipeline ...
```

Check that the command is available:

```bash
tb-pipeline --help
```

**You should see** three commands listed: `demo`, `scrna`, and `gnina`.

If `tb-pipeline` is not found, try:

```bash
python -m tb_pipeline --help
```

Use `python -m tb_pipeline` instead of `tb-pipeline` in the later commands.

## 7. Run the demo first

Run:

```bash
tb-pipeline demo --output-dir results/demo
```

Or, if the short command is not found:

```bash
python -m tb_pipeline demo --output-dir results/demo
```

The demo creates fake single-cell data, removes deliberately poor-quality
fake cells, clusters the remaining cells, and makes pictures and tables.

**You should see** progress messages and, near the end, a JSON summary. JSON
is structured text. You do not need to understand every line. The important
checkpoint is that the command finishes without an `Error:` message.

### Where are the demo outputs?

Open this folder inside the project:

```text
results/demo/
```

You should find:

```text
results/demo/
├── processed.h5ad
├── run_summary.json
├── figures/
│   ├── qc_violin.png
│   ├── qc_scatter.png
│   ├── pca_variance.png
│   ├── umap_leiden.png
│   ├── umap_sample.png
│   └── marker_heatmap.png
└── tables/
    ├── cell_qc_before_filtering.csv
    ├── cell_metadata_processed.csv
    ├── cluster_counts.csv
    ├── cluster_markers.csv
    ├── group_deg.csv
    └── enrichment.csv
```

- Open a **PNG** file by double-clicking it. PNG files are pictures.
- Open a **CSV** file with Excel, LibreOffice Calc, or a text editor. CSV
  files are tables.
- `processed.h5ad` is a processed single-cell data file for Python/Scanpy. It
  is not meant to be opened like a picture.
- `run_summary.json` is a small text summary of the run.

Start by opening:

1. `results/demo/figures/qc_violin.png`
2. `results/demo/figures/umap_leiden.png`
3. `results/demo/figures/marker_heatmap.png`
4. `results/demo/tables/cluster_counts.csv`

If those files exist and open, your installation works.

### Running the demo again

You can run the demo again. Files with the same names in `results/demo/` will
be replaced. If you want to keep an old run, use a new output folder:

```bash
tb-pipeline demo --output-dir results/demo_second_run
```

## 8. Run your own scRNA-seq data

Only do this after the demo works.

### Step 1: Put your data in a clear place

Create a folder named `data` inside the project folder, or use a path to data
stored somewhere else. Do not rename files unless you know the format expects
the new names.

#### 10x data: one sample

A standard 10x sample folder looks like this:

```text
data/
└── sample_1/
    ├── matrix.mtx.gz
    ├── barcodes.tsv.gz
    └── features.tsv.gz
```

Run:

```bash
tb-pipeline scrna --input data/sample_1 --config examples/scrna.yaml --output-dir results/my_dataset
```

#### 10x data: several samples

```text
data/
├── sample_1/
│   ├── matrix.mtx.gz
│   ├── barcodes.tsv.gz
│   └── features.tsv.gz
└── sample_2/
    ├── matrix.mtx.gz
    ├── barcodes.tsv.gz
    └── features.tsv.gz
```

Run:

```bash
tb-pipeline scrna --input data --config examples/scrna.yaml --output-dir results/my_dataset
```

#### `.h5ad` data

Put the file in the project folder or give its path:

```bash
tb-pipeline scrna --input counts.h5ad --config examples/scrna.yaml --output-dir results/my_dataset
```

#### Count CSV data

By default, the CSV must have **genes as rows** and **cells as columns**:

```bash
tb-pipeline scrna --input counts.csv --config examples/scrna.yaml --output-dir results/my_dataset
```

If your CSV has **cells as rows** and **genes as columns**, add:

```bash
tb-pipeline scrna --input counts.csv --csv-orientation cells_by_genes --config examples/scrna.yaml --output-dir results/my_dataset
```

### Step 2: Understand the config file

A **config** file is a settings file. This project uses YAML, a plain-text
settings format. The example is:

```text
examples/scrna.yaml
```

You can open it in Notepad, TextEdit, VS Code, or another text editor.

The most important starting settings are:

- `min_genes: 500` — remove cells with fewer than 500 detected genes.
- `max_genes: 6000` — remove cells with more than 6,000 detected genes.
- `max_mito_percent: 10.0` — remove cells where more than 10% of counts are
  mitochondrial.
- `min_cells_per_gene: 3` — keep genes detected in at least three cells.

These values came from the original TB project. They are **starting points,
not universal rules**. A different tissue, chemistry, species, or sequencing
depth may need different values.

Always inspect these output pictures before trusting the filtering:

```text
results/my_dataset/figures/qc_violin.png
results/my_dataset/figures/qc_scatter.png
```

If almost all cells are removed, the thresholds may be wrong for your data.
Copy `examples/scrna.yaml` to a new file, change the copy, and use that copy
in the command. Keeping the original example unchanged makes it easier to
start again.

### Step 3: Check your outputs

Your results will be in the folder after `--output-dir`, for example:

```text
results/my_dataset/
```

Look at:

- `figures/qc_violin.png` and `figures/qc_scatter.png` — quality-control
  pictures.
- `figures/umap_leiden.png` — cells plotted by similarity and coloured by
  cluster.
- `figures/marker_heatmap.png` — marker-gene patterns by cluster.
- `tables/cluster_counts.csv` — number of cells in each cluster.
- `tables/cluster_markers.csv` — marker genes for each cluster.
- `processed.h5ad` — processed data for later Python/Scanpy work.
- `run_summary.json` — run settings and summary counts.

`group_deg.csv` appears only when two comparison groups are configured.
`enrichment.csv` appears only when an enrichment GMT file is configured.

Running scRNA-seq again with the same `--output-dir` replaces files with the
same names. Use a new output folder name if you want to keep both runs.

## 9. GNINA docking: check the plan before docking

Docking is more advanced than the demo. Read this section slowly.

This repository includes one runner that can plan or run many GNINA docking
jobs. It does **not** include:

- the GNINA program itself;
- a prepared ligand library;
- automatic ligand preparation;
- automatic protein preparation;
- automatic conversion of ligands/proteins to PDBQT.

You must already have GNINA installed and prepared receptor/ligand PDBQT
files. Preparation includes choices such as protonation, charges,
stereochemistry, waters, and cofactors. Wrong preparation can produce a
nice-looking but meaningless docking score.

### Step 1: Prepare your files and settings

The example settings file is:

```text
examples/gnina.yaml
```

Copy it to `gnina.yaml` in the project folder, then edit the copy.

Windows PowerShell:

```powershell
Copy-Item examples\gnina.yaml gnina.yaml
```

Windows Command Prompt:

```bat
copy examples\gnina.yaml gnina.yaml
```

macOS/Linux:

```bash
cp examples/gnina.yaml gnina.yaml
```

In `gnina.yaml`, check:

- `gnina_binary` — where the GNINA program is.
- `ligand_dir` — the folder containing your prepared ligand `.pdbqt` files.
- `output_dir` — where docking outputs should go.
- each target’s `receptor` — prepared receptor PDBQT path.
- each target’s `center` — docking-box centre.
- each target’s `size` — docking-box size.

The example centres belong to the prepared InhA 4TZK and EthR 5MYT receptors
in this repository. Do not reuse them blindly for a different receptor,
chain, preparation method, or coordinate frame.

### Step 2: Always do a dry run first

```bash
tb-pipeline gnina --config gnina.yaml --dry-run
```

A **dry run** means: “Write the plan, but do not actually dock.”

**You should see** a message like:

```text
Planned 4 GNINA jobs. Manifest: .../results/gnina/gnina_manifest.csv
```

The exact number depends on how many ligands and targets you configured.

### Step 3: Open the manifest

A **manifest** is a table listing every planned job. Open:

```text
results/gnina/gnina_manifest.csv
```

Check that the receptor files, ligand files, centres, box sizes, and output
paths are the ones you intended.

### Step 4: Run docking only after checking

```bash
tb-pipeline gnina --config gnina.yaml
```

If an output file already exists, the runner skips that job. To redo existing
outputs, add `--overwrite`:

```bash
tb-pipeline gnina --config gnina.yaml --overwrite
```

Only use `--overwrite` when you are sure you do not need the old outputs.

## 10. Common errors and fixes

### “python is not recognized” or “python: command not found”

Python is not installed, or Windows cannot find it.

- On Windows, try `py --version`.
- If `py` works, use `py` instead of `python`.
- If neither works, reinstall Python and tick **“Add python.exe to PATH.”**
- Close and reopen the terminal after installing Python.
- On macOS/Linux, try `python3 --version` and use `python3`.

### “pip is not found”

Do not run plain `pip` first. Use Python to run pip:

```bash
python -m pip --version
```

On Windows, try `py -m pip --version`. On macOS/Linux, try
`python3 -m pip --version`.

Also make sure the virtual environment is activated and `(.venv)` is visible.

### PowerShell blocks activation

If you see a message about scripts being disabled or execution policy, use
Command Prompt activation instead:

```bat
.venv\Scripts\activate.bat
```

Or, if you are comfortable changing your own user setting, run:

```powershell
Set-ExecutionPolicy -Scope CurrentUser RemoteSigned
```

Then activate again:

```powershell
.\.venv\Scripts\Activate.ps1
```

### “No such file or directory” or “file not found”

Usually one of these is wrong:

1. The terminal is open in the wrong folder.
2. The file name is spelled differently.
3. The data is not where the command says it is.

Check the current folder with `dir` on Windows or `ls` on macOS/Linux. You
should see `README.md`, `examples`, and `src`. Then check that your input path
matches the real folder/file name exactly.

### Package installation fails

Try these steps in order:

1. Confirm Python is 3.10, 3.11, or 3.12.
2. Confirm `(.venv)` is visible in the prompt.
3. Confirm you are in the project folder.
4. Check your internet connection.
5. Run the install command again and read the last error lines carefully.

```bash
python -m pip install --upgrade pip
python -m pip install -e .
```

Do not install random packages from an error message unless you know why they
are needed. Copy the exact error when asking for help.

### “tb-pipeline is not recognized” or “command not found”

First activate the virtual environment again. Then try:

```bash
python -m tb_pipeline --help
```

If that works, replace `tb-pipeline` with `python -m tb_pipeline` in every
command. For example:

```bash
python -m tb_pipeline demo --output-dir results/demo
```

If neither works, the package probably did not install into the active
virtual environment. Repeat the installation step while `(.venv)` is visible.

### The output folder already exists

For the demo and scRNA-seq commands, existing files with the same names are
replaced. Use a new `--output-dir` name to keep an older run.

For GNINA, existing docking outputs are skipped unless you add
`--overwrite`.

### Almost all cells were removed

The QC thresholds are probably too strict for your dataset. Open the QC
pictures, compare them with the thresholds in your YAML config, and adjust a
copy of the config. Do not keep changing thresholds only to make a prettier
UMAP. The goal is to remove poor-quality cells while keeping real biology.

## 11. Small glossary

- **Terminal:** A window where you type commands.
- **Command:** One instruction typed in the terminal, followed by Enter.
- **Folder/path:** A folder is a container for files. A path is the address of
  a file or folder, such as `results/demo/figures/umap_leiden.png`.
- **Package:** A bundle of Python code that can be installed and reused.
- **Virtual environment:** A private Python folder for one project.
- **Config/YAML:** A plain-text settings file. YAML is the format used here.
- **QC:** Quality control. In scRNA-seq, QC checks whether cells look usable
  or poor-quality.
- **UMAP:** A picture that places similar cells near each other. It is useful
  for exploration, but distances in a UMAP should not be over-interpreted.
- **Cluster:** A group of cells with similar gene-expression patterns.
- **Marker gene:** A gene that helps describe or distinguish a cluster.
- **PDBQT:** A prepared structure file format used by docking programs such as
  GNINA/AutoDock-style workflows. It contains atom/coordinate information and
  docking-related properties such as charges and atom types.
- **Dry run:** A practice run that writes the plan without doing the real
  docking work.
- **Manifest:** A table listing planned jobs and their inputs/outputs.

## 12. Safety and scientific limits

- The demo data are fake. Do not report demo clusters as biology.
- Inspect QC plots for every real dataset.
- Cell-level marker tests are exploratory. Thousands of cells from a few
  donors are not thousands of independent patients or biological replicates.
- Docking scores are predictions, not proof that a compound works.
- Computational hits need experimental validation.
- Check licences and citation requirements for data, structures, ligand
  files, and software you use.

## 13. The shortest successful path

If you only want to confirm that the project works:

1. Download ZIP from the green **Code** button and extract it.
2. Install Python 3.10–3.12. On Windows, tick **“Add python.exe to PATH.”**
3. Open a terminal inside the extracted project folder.
4. Create and activate `.venv`.
5. Run `python -m pip install -e .`.
6. Run `tb-pipeline demo --output-dir results/demo`.
7. Open `results/demo/figures/umap_leiden.png`.

If that picture opens, you have successfully run the pipeline demo.
