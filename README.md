# Protein Residue Interaction Matrix

A Python tool to compute **time-averaged residue--residue electrostatic interaction matrices** for proteins from molecular dynamics trajectories, and to visualize them as both static heatmaps and an **interactive HTML map**.

This code is designed for **protein-only all-to-all residue interaction analysis** over a chosen time window of an MD trajectory.

## What this code does

Given a protein trajectory and topology, the script builds a residue-by-residue matrix where each matrix element represents the **time-averaged electrostatic interaction energy** between two residues.

It supports three residue interaction modes:

- **`sc-sc`**: sidechain vs sidechain
- **`bb-bb`**: backbone vs backbone
- **`all-all`**: all selected atoms in one residue vs all selected atoms in another residue

In addition to the electrostatic interaction matrix, the script also computes a **time-averaged distance matrix** so you can compare energetic coupling with geometric proximity.

The main output is an **interactive HTML heatmap** where hovering over a matrix element shows exactly **which two residues** are involved and what their interaction value is. This makes it much easier to inspect important residue pairs than a plain numeric matrix alone.

---

## Why the interactive map is important

A standard matrix file or static heatmap is useful for bulk analysis, but it can be difficult to tell exactly which residues correspond to a particular hotspot.

The interactive HTML map solves that problem.

When you open the HTML file in a browser and move your mouse over any matrix element, you can directly see:

- residue `i`
- residue `j`
- their electrostatic interaction value
- or their average distance value

This is especially useful when:

- looking for strongly interacting residue pairs
- identifying long-range electrostatic couplings
- comparing interaction strength with spatial separation
- screening candidate residues for mutation or mechanistic analysis

If Plotly is available in your Python environment, the script writes a self-contained HTML file that can be opened in any browser.

---

## Features

- Reads trajectories with **MDAnalysis**
- Computes **time-averaged electrostatic residue interaction matrices**
- Computes **time-averaged residue distance matrices**
- Supports **minimum-image periodic boundary conditions** when box information is present
- Supports a user-selected time window via `--tmin` and `--tmax`
- Provides three interaction modes: `sc-sc`, `bb-bb`, `all-all`
- Writes numeric output as `.dat` files
- Generates static heatmaps
- Generates an **interactive HTML heatmap** for direct residue-pair inspection
- Includes `--verbose` and progress bar controls

---

## Inputs

### Required inputs

- A trajectory file: `.xtc` or `.trr`
- A topology file: typically `.tpr` (preferred)
- An ITP directory containing:
  - `protein.itp`

### Why `protein.itp` is needed

The script needs atomic charges and atom definitions for protein atoms. These are obtained from the topology when possible, and `protein.itp` acts as a robust source for atom metadata if needed.

### Recommended setup

Use:

- `XTC/TRR + TPR`
- plus a directory containing `protein.itp`

This is the most reliable workflow.

---

## Outputs

For a given mode, the script writes:

### Numeric matrix files

- `MODE_timeavg_electrostatic.dat`
- `MODE_timeavg_distance.dat`

These are square residue-by-residue matrices.

### Pair-list files

- `MODE_timeavg_electrostatic_pairs.dat`
- `MODE_timeavg_distance_pairs.dat`

These list residue pairs explicitly in row format. They are useful for sorting, filtering, and scripting.

### Visualization files

- `MODE_timeavg_interactive.html`
- `MODE_timeavg_overview.png`

The HTML file is the most informative output for direct inspection.

### Metadata

- `metadata.json`

Contains run parameters and summary information.

---

## Residue interaction modes

### 1. `sc-sc`
Only sidechain atoms of one residue interact with sidechain atoms of another residue.

Backbone atoms are excluded.

### 2. `bb-bb`
Only backbone atoms interact.

Backbone is defined as:

- `N`
- `CA`
- `C`
- `O`
- `BB` (for MARTINI systems)

### 3. `all-all`
All selected atoms of one residue interact with all selected atoms of another residue.

This is the full residue-level interaction mode.

---

## Electrostatics model

The script computes electrostatic interactions residue-pair by residue-pair.

Supported modes:

- **`cutoff`**: direct Coulomb calculation with a hard cutoff
- **`ewald`**: direct-space Ewald-style electrostatics with a hard cutoff

The energy is reported in:

- **kJ/mol**

The code is consistent with GROMACS-style units:

- length: **nm**
- time: **ps**
- charge: **e**
- energy: **kJ/mol**

---

## Distance matrix definition

For each residue pair in each frame, the script computes the **minimum interatomic distance** between the two selected atom groups.

Then it averages that minimum distance over all analyzed frames.

So the distance matrix tells you how close two residues are, on average, in 3D space over the chosen trajectory segment.

---

## Time averaging

The matrix elements are **time-averaged** over the selected trajectory window.

You can restrict the analysis using:

- `--tmin` in ps
- `--tmax` in ps

Only frames satisfying:

`tmin <= time <= tmax`

are included in the averaging.

---

## Installation

Create a Python environment and install the required packages.

### Minimal requirements

```bash
pip install numpy pandas matplotlib scipy tqdm MDAnalysis
```

### For interactive HTML heatmaps

```bash
pip install plotly
```

If Plotly is not installed, the script will still write:

- numeric `.dat` files
- static `.png` heatmaps

but the interactive HTML file will not be written.

---

## Usage

### Basic example

```bash
python protein_interaction_matrix.py \
  --traj md.xtc \
  --top topol.tpr \
  --itp-dir ./itp_files \
  --mode sc-sc \
  --cutoff 1.2 \
  --electrostatics ewald \
  --tmin 1000 \
  --tmax 6000 \
  --outdir matrix_out
```

### Verbose run

```bash
python protein_interaction_matrix.py \
  --traj md.xtc \
  --top topol.tpr \
  --itp-dir ./itp_files \
  --mode all-all \
  --cutoff 1.2 \
  --electrostatics cutoff \
  --tmin 0 \
  --tmax 5000 \
  --verbose \
  --outdir matrix_out
```

### Disable progress bar

```bash
python protein_interaction_matrix.py \
  --traj md.xtc \
  --top topol.tpr \
  --itp-dir ./itp_files \
  --mode bb-bb \
  --cutoff 1.2 \
  --electrostatics ewald \
  --no-progress \
  --outdir matrix_out
```

---

## Command-line arguments

| Argument | Meaning |
|---|---|
| `--traj` | Trajectory file (`.xtc` or `.trr`) |
| `--top` | Topology file, preferably `.tpr` |
| `--itp-dir` | Directory containing `protein.itp` |
| `--mode` | Interaction mode: `sc-sc`, `bb-bb`, or `all-all` |
| `--cutoff` | Electrostatics cutoff in nm |
| `--electrostatics` | `cutoff` or `ewald` |
| `--tmin` | Minimum analysis time in ps |
| `--tmax` | Maximum analysis time in ps |
| `--outdir` | Output directory |
| `--verbose` | Print detailed log messages |
| `--no-progress` | Disable progress bar |

---

## File format details

### Matrix `.dat` files

These are square matrices with residue labels as rows and columns.

They are intended for:

- numerical analysis
- plotting in external software
- inspection in text editors or notebooks

### Pair-list `.dat` files

These files are easier to parse programmatically and easier to sort by value.

Typical columns include residue identifiers and the corresponding interaction or distance value.

### Interactive HTML file

This is the most user-friendly way to inspect the matrix.

Open it in a browser by:

- double-clicking the file, or
- from terminal:

```bash
xdg-open MODE_timeavg_interactive.html
```

On macOS:

```bash
open MODE_timeavg_interactive.html
```

On Windows:

```bash
start MODE_timeavg_interactive.html
```

When you hover over a cell, the browser shows the residue pair and the value at that point.

This makes it much easier to identify hotspots than reading row and column indices manually.

---

## Example workflow

A practical workflow is:

1. Run the script in `sc-sc` mode
2. Open the interactive HTML map
3. Identify strong sidechain-sidechain electrostatic hotspots
4. Compare against the distance matrix
5. Repeat for `bb-bb` or `all-all` if needed

This allows you to distinguish:

- strong but local contacts
- long-range electrostatic couplings
- backbone-driven interactions
- sidechain-driven interactions

---

## Notes on interpretation

- Strong electrostatic interactions often correspond to nearby charged or polar residues
- A strong interaction combined with a small average minimum distance usually indicates persistent contact
- A strong interaction at a larger average distance may indicate longer-range electrostatic coupling
- Comparing `sc-sc`, `bb-bb`, and `all-all` can help identify whether the interaction is primarily sidechain-driven or backbone-driven

---

## Limitations

- Current version is **electrostatics only**
- LJ interactions are intentionally disabled in this branch
- Results depend on the quality of the topology and atom charge assignment
- For best results, use a consistent `TPR + trajectory` pair from the same simulation
- The interactive HTML output requires Plotly

---

## Troubleshooting

### Interactive HTML not written

You may see:

```text
Plotly not available; interactive HTML not written.
```

Install Plotly:

```bash
pip install plotly
```

Then rerun the script.

### All matrix elements are zero

Possible causes:

- cutoff too small
- wrong topology/trajectory combination
- time window excludes all frames
- residue selections are empty for the chosen mode

### Distances look strange

Check:

- trajectory and topology belong to the same system
- periodic box dimensions are present
- residue selections are non-empty

---

## Summary

This script is intended to make **protein residue interaction analysis** more transparent and easier to inspect.

The key advantage is the combination of:

- a **time-averaged electrostatic interaction matrix**
- a matching **distance matrix**
- and an **interactive HTML heatmap** where hovering reveals exactly which residue pair you are looking at

For exploratory analysis, the interactive map is the most powerful output in the workflow.
