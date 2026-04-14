#!/usr/bin/env python3
"""
protein_interaction_matrix.py

Time-averaged residue-residue electrostatic interaction matrices for a protein.

Modes:
  1) sc-sc   : sidechain-sidechain
  2) bb-bb   : backbone-backbone
  3) all-all : all protein atoms vs all protein atoms

Outputs:
  - electrostatic interaction matrix (.dat)
  - average minimum-distance matrix (.dat)
  - interactive HTML heatmap with both matrices side-by-side and hover labels
  - optional static PNG overview

Notes:
  - Uses MDAnalysis for trajectory reading.
  - Coordinates/box are converted from Angstrom to nm before energetics.
  - Energies are in kJ/mol.
  - Distances are in nm.
  - Coulomb can be cutoff or direct-space Ewald with a hard cutoff.
  - Matrix elements are time-averaged over the selected tmin/tmax window.
  - Diagonal is zero.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array

# Optional plotting imports
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    HAVE_PLOTLY = True
except Exception:
    HAVE_PLOTLY = False

try:
    from tqdm import tqdm
    HAVE_TQDM = True
except Exception:
    HAVE_TQDM = False

COULOMB_K = 138.935456  # kJ mol^-1 nm e^-2
BACKBONE_NAMES = {"N", "CA", "C", "O", "OXT", "BB"}
SECTION_RE = re.compile(r"^\s*\[\s*(.+?)\s*\]\s*$")
COMMENT_RE = re.compile(r"[;#].*$")


@dataclass
class ProteinAtomTemplate:
    resnr: int
    residue: str
    atomname: str
    atomtype: str
    charge: float


def fmt_num(x: float) -> str:
    if x is None or (isinstance(x, float) and (math.isnan(x) or math.isinf(x))):
        return "nan"
    ax = abs(x)
    if ax == 0:
        return "0.0000"
    if 1e-3 <= ax < 1e4:
        return f"{x:.4f}"
    return f"{x:.3e}"


def vprint(verbose: bool, msg: str) -> None:
    if verbose:
        print(msg, flush=True)


def read_text_lines(path: Path) -> List[str]:
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        return fh.readlines()


def strip_comment(line: str) -> str:
    return COMMENT_RE.sub("", line).strip()


def parse_ffnonbonded_atomtypes(path: Path, verbose: bool = False) -> Dict[str, Tuple[float, float]]:
    """Parse sigma (nm) and epsilon (kJ/mol) from [ atomtypes ]."""
    lines = read_text_lines(path)
    section = None
    atomtypes: Dict[str, Tuple[float, float]] = {}

    for raw in lines:
        m = SECTION_RE.match(raw)
        if m:
            section = m.group(1).strip().lower()
            continue
        line = strip_comment(raw)
        if not line or section != "atomtypes":
            continue
        parts = line.split()
        if len(parts) < 7:
            continue
        name = parts[0]
        try:
            # GROMACS atomtypes often end with sigma epsilon in [ atomtypes ]
            sigma = float(parts[-2])
            epsilon = float(parts[-1])
        except ValueError:
            continue
        atomtypes[name] = (sigma, epsilon)

    vprint(verbose, f"Parsed {len(atomtypes)} atomtypes from {path.name}")
    return atomtypes


def parse_protein_itp_atoms(path: Path, verbose: bool = False) -> List[ProteinAtomTemplate]:
    """Parse [ atoms ] from protein.itp into a sequential template.

    Expected columns in GROMACS [ atoms ]:
      nr type resnr residue atom cgnr charge mass ...
    """
    lines = read_text_lines(path)
    section = None
    templates: List[ProteinAtomTemplate] = []

    for raw in lines:
        m = SECTION_RE.match(raw)
        if m:
            section = m.group(1).strip().lower()
            continue
        line = strip_comment(raw)
        if not line or section != "atoms":
            continue
        parts = line.split()
        if len(parts) < 7:
            continue
        try:
            _nr = int(parts[0])
            atomtype = parts[1]
            resnr = int(parts[2])
            residue = parts[3]
            atomname = parts[4]
            charge = float(parts[6])
        except ValueError:
            continue
        templates.append(ProteinAtomTemplate(resnr, residue, atomname, atomtype, charge))

    if not templates:
        raise ValueError(f"No [ atoms ] records parsed from {path}")
    vprint(verbose, f"Parsed {len(templates)} protein atom templates from {path.name}")
    return templates


def assign_protein_charges_and_types(
    u: mda.Universe,
    protein_templates: List[ProteinAtomTemplate],
    verbose: bool = False,
) -> Tuple[np.ndarray, List[str]]:
    """Assign charges/types to protein atoms using topology if available, else protein.itp.

    Returns arrays for all atoms in universe; non-protein atoms remain zero/empty.
    """
    n_atoms = len(u.atoms)
    charges = np.zeros(n_atoms, dtype=float)
    atomtypes = ["" for _ in range(n_atoms)]

    protein = u.select_atoms("protein")
    if len(protein) == 0:
        raise ValueError("No protein atoms found in the topology.")

    topo_has_charges = hasattr(u.atoms, "charges") and u.atoms.charges is not None
    topo_has_types = hasattr(u.atoms, "types") and getattr(u.atoms, "types", None) is not None

    protein_charges_from_top = False
    protein_types_from_top = False

    if topo_has_charges:
        try:
            arr = np.asarray(protein.charges, dtype=float)
            if np.any(np.abs(arr) > 0) or np.all(np.isfinite(arr)):
                charges[protein.indices] = arr
                protein_charges_from_top = True
        except Exception:
            pass

    if topo_has_types:
        try:
            arr = list(map(str, protein.types))
            if len(arr) == len(protein):
                for idx, t in zip(protein.indices, arr):
                    atomtypes[idx] = t
                protein_types_from_top = True
        except Exception:
            pass

    if protein_charges_from_top and protein_types_from_top:
        vprint(verbose, "Using protein charges/types directly from topology.")
        return charges, atomtypes

    vprint(verbose, "Falling back to protein.itp for missing protein charges/types.")
    by_resindex: Dict[int, List[ProteinAtomTemplate]] = {}
    for t in protein_templates:
        by_resindex.setdefault(t.resnr, []).append(t)

    # Match residues in order of appearance among protein residues.
    protein_residues = list(protein.residues)
    itp_resnrs = sorted(by_resindex.keys())
    if len(itp_resnrs) != len(protein_residues):
        vprint(verbose, "Warning: number of protein residues in topology and protein.itp differ; matching by sequence order as far as possible.")

    n_match_res = min(len(itp_resnrs), len(protein_residues))
    unmatched_atoms = 0

    for ridx in range(n_match_res):
        res = protein_residues[ridx]
        tpl_atoms = by_resindex[itp_resnrs[ridx]]
        actual_atoms = list(res.atoms)
        if len(tpl_atoms) != len(actual_atoms):
            vprint(verbose, f"Residue size mismatch at resid {res.resid}; trying atomname-based fallback.")
            tpl_by_name: Dict[str, List[ProteinAtomTemplate]] = {}
            for ta in tpl_atoms:
                tpl_by_name.setdefault(ta.atomname, []).append(ta)
            used = set()
            for atom in actual_atoms:
                lst = tpl_by_name.get(atom.name, [])
                pick = None
                for j, cand in enumerate(lst):
                    key = (cand.atomname, j)
                    if key not in used:
                        pick = key
                        charges[atom.index] = cand.charge
                        atomtypes[atom.index] = cand.atomtype
                        used.add(key)
                        break
                if pick is None:
                    unmatched_atoms += 1
            continue

        for atom, tpl in zip(actual_atoms, tpl_atoms):
            charges[atom.index] = tpl.charge
            atomtypes[atom.index] = tpl.atomtype

    if unmatched_atoms:
        vprint(verbose, f"Warning: {unmatched_atoms} protein atoms could not be matched to protein.itp templates.")
    return charges, atomtypes


def minimum_image_box_nm(ts) -> Optional[np.ndarray]:
    if ts.dimensions is None or len(ts.dimensions) < 6:
        return None
    dims = np.asarray(ts.dimensions[:6], dtype=float)
    if np.all(dims[:3] > 0):
        return dims / 10.0  # Angstrom -> nm
    return None


def atom_group_for_mode(residue, mode: str):
    if mode == "sc-sc":
        return residue.atoms.select_atoms("not name N CA C O OXT")
    if mode == "bb-bb":
        return residue.atoms.select_atoms("name N CA C O OXT")
    if mode == "all-all":
        return residue.atoms
    raise ValueError(f"Unknown mode: {mode}")


def direct_space_ewald_factor(r_nm: np.ndarray, alpha: float) -> np.ndarray:
    # vectorized erfc(alpha * r) / r
    return np.vectorize(math.erfc)(alpha * r_nm) / r_nm


def pair_coulomb_energy(
    coords_i_nm: np.ndarray,
    qi: np.ndarray,
    coords_j_nm: np.ndarray,
    qj: np.ndarray,
    cutoff_nm: float,
    electrostatics: str,
    box_nm: Optional[np.ndarray],
    ewald_alpha: float,
) -> Tuple[float, float]:
    """Return electrostatic energy (kJ/mol) and minimum distance (nm)."""
    if len(coords_i_nm) == 0 or len(coords_j_nm) == 0:
        return 0.0, np.nan

    if box_nm is not None:
        dmat = distance_array(coords_i_nm, coords_j_nm, box=box_nm)
    else:
        dmat = distance_array(coords_i_nm, coords_j_nm)
    dmat = np.asarray(dmat, dtype=float)

    if dmat.size == 0:
        return 0.0, np.nan

    min_dist = float(np.min(dmat))
    mask = (dmat > 1e-12) & (dmat <= cutoff_nm)
    if not np.any(mask):
        return 0.0, min_dist

    qq = qi[:, None] * qj[None, :]
    r = dmat[mask]
    qq_sel = qq[mask]

    if electrostatics == "cutoff":
        e = COULOMB_K * np.sum(qq_sel / r)
    elif electrostatics == "ewald":
        e = COULOMB_K * np.sum(qq_sel * direct_space_ewald_factor(r, ewald_alpha))
    else:
        raise ValueError(f"Unknown electrostatics mode: {electrostatics}")

    return float(e), min_dist


def write_matrix_dat(path: Path, matrix: np.ndarray, labels: Sequence[str]) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("# " + "\t".join(["Resid"] + list(labels)) + "\n")
        for label, row in zip(labels, matrix):
            fh.write(label + "\t" + "\t".join(fmt_num(float(x)) for x in row) + "\n")


def write_pairlist_dat(path: Path, matrix: np.ndarray, labels: Sequence[str], what: str) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f"# resid_i_label\tresid_j_label\t{what}\n")
        n = len(labels)
        for i in range(n):
            for j in range(n):
                fh.write(f"{labels[i]}\t{labels[j]}\t{fmt_num(float(matrix[i, j]))}\n")


def save_png_heatmaps(interaction: np.ndarray, distance: np.ndarray, labels: Sequence[str], out_png: Path, title_prefix: str) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(14, 6), constrained_layout=True)

    im0 = axes[0].imshow(interaction, aspect="auto")
    axes[0].set_title(f"{title_prefix} Electrostatic interaction")
    axes[0].set_xlabel("Residue")
    axes[0].set_ylabel("Residue")
    fig.colorbar(im0, ax=axes[0], shrink=0.8, label="kJ/mol")

    im1 = axes[1].imshow(distance, aspect="auto")
    axes[1].set_title(f"{title_prefix} Average minimum distance")
    axes[1].set_xlabel("Residue")
    axes[1].set_ylabel("Residue")
    fig.colorbar(im1, ax=axes[1], shrink=0.8, label="nm")

    tick_step = max(1, len(labels) // 20)
    ticks = np.arange(0, len(labels), tick_step)
    tick_labels = [labels[i] for i in ticks]
    for ax in axes:
        ax.set_xticks(ticks)
        ax.set_xticklabels(tick_labels, rotation=90, fontsize=7)
        ax.set_yticks(ticks)
        ax.set_yticklabels(tick_labels, fontsize=7)

    fig.savefig(out_png, dpi=220)
    plt.close(fig)


def save_interactive_html(interaction: np.ndarray, distance: np.ndarray, labels: Sequence[str], out_html: Path, title_prefix: str) -> None:
    if not HAVE_PLOTLY:
        return

    n = len(labels)
    hover_text_inter = []
    hover_text_dist = []
    for i in range(n):
        row_i = []
        row_d = []
        for j in range(n):
            row_i.append(
                f"Residue i: {labels[i]}<br>Residue j: {labels[j]}<br>Electrostatic: {fmt_num(float(interaction[i,j]))} kJ/mol"
            )
            row_d.append(
                f"Residue i: {labels[i]}<br>Residue j: {labels[j]}<br>Avg min distance: {fmt_num(float(distance[i,j]))} nm"
            )
        hover_text_inter.append(row_i)
        hover_text_dist.append(row_d)

    fig = make_subplots(rows=1, cols=2, subplot_titles=(
        f"{title_prefix} Electrostatic interaction (kJ/mol)",
        f"{title_prefix} Average minimum distance (nm)",
    ))

    fig.add_trace(
        go.Heatmap(
            z=interaction,
            x=labels,
            y=labels,
            text=hover_text_inter,
            hoverinfo="text",
            colorbar=dict(title="kJ/mol", x=0.46),
        ),
        row=1,
        col=1,
    )

    fig.add_trace(
        go.Heatmap(
            z=distance,
            x=labels,
            y=labels,
            text=hover_text_dist,
            hoverinfo="text",
            colorbar=dict(title="nm", x=1.02),
        ),
        row=1,
        col=2,
    )

    fig.update_layout(
        title=title_prefix,
        width=1400,
        height=700,
        xaxis_tickangle=-90,
        xaxis2_tickangle=-90,
    )
    fig.write_html(str(out_html), include_plotlyjs="cdn")


def build_argparser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Time-averaged protein residue interaction and distance matrices (electrostatics only).")
    p.add_argument("--traj", required=True, help="Trajectory file (.xtc/.trr)")
    p.add_argument("--top", required=True, help="Topology file (.tpr preferred; .gro accepted)")
    p.add_argument("--itp-dir", required=True, help="Directory containing  protein.itp")
    p.add_argument("--mode", required=True, choices=["sc-sc", "bb-bb", "all-all"], help="Residue interaction mode")
    p.add_argument("--cutoff", type=float, required=True, help="Electrostatic cutoff in nm")
    p.add_argument("--electrostatics", choices=["cutoff", "ewald"], default="cutoff", help="Electrostatics model")
    p.add_argument("--ewald-alpha", type=float, default=3.5, help="Direct-space Ewald alpha in nm^-1")
    p.add_argument("--tmin", type=float, default=None, help="Minimum time in ps")
    p.add_argument("--tmax", type=float, default=None, help="Maximum time in ps")
    p.add_argument("--outdir", default="matrix_out", help="Output directory")
    p.add_argument("--verbose", action="store_true", help="Print detailed logs")
    p.add_argument("--no-progress", action="store_true", help="Disable progress bar")
    return p


def main() -> int:
    args = build_argparser().parse_args()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    itp_dir = Path(args.itp_dir)
    protein_itp_path = itp_dir / "protein.itp"
    if not protein_itp_path.exists():
        raise FileNotFoundError(f"Missing {protein_itp_path}")

    vprint(args.verbose, "Loading trajectory and topology with MDAnalysis...")
    u = mda.Universe(args.top, args.traj)

    protein_templates = parse_protein_itp_atoms(protein_itp_path, verbose=args.verbose)
    charges_all, _types_all = assign_protein_charges_and_types(u, protein_templates, verbose=args.verbose)

    protein = u.select_atoms("protein")
    residues = list(protein.residues)
    n_res = len(residues)
    if n_res == 0:
        raise ValueError("No protein residues found.")

    groups = []
    labels = []
    for res in residues:
        ag = atom_group_for_mode(res, args.mode)
        groups.append(ag)
        labels.append(f"{res.resid}:{res.resname}")

    valid = [len(g) > 0 for g in groups]
    keep_indices = [i for i, ok in enumerate(valid) if ok]
    if len(keep_indices) < n_res:
        vprint(args.verbose, f"Skipping {n_res - len(keep_indices)} residues with no atoms in mode {args.mode}.")
    groups = [groups[i] for i in keep_indices]
    labels = [labels[i] for i in keep_indices]
    n_res = len(groups)
    if n_res == 0:
        raise ValueError(f"No residues with atoms under mode {args.mode}.")

    interaction_sum = np.zeros((n_res, n_res), dtype=float)
    distance_sum = np.zeros((n_res, n_res), dtype=float)
    counts = np.zeros((n_res, n_res), dtype=int)

    frames = []
    for ts in u.trajectory:
        t = float(ts.time)
        if args.tmin is not None and t < args.tmin:
            continue
        if args.tmax is not None and t > args.tmax:
            continue
        frames.append(ts.frame)

    if not frames:
        raise ValueError("No frames selected by the requested tmin/tmax window.")

    vprint(args.verbose, f"Selected {len(frames)} frames for averaging.")

    iterable = frames
    if HAVE_TQDM and not args.no_progress:
        iterable = tqdm(frames, desc="Processing frames")

    for iframe in iterable:
        u.trajectory[iframe]
        box_nm = minimum_image_box_nm(u.trajectory.ts)
        coords_nm_all = np.asarray(u.atoms.positions, dtype=float) / 10.0  # Angstrom -> nm

        for i in range(n_res):
            gi = groups[i]
            idx_i = gi.indices
            coords_i = coords_nm_all[idx_i]
            qi = charges_all[idx_i]
            for j in range(i + 1, n_res):
                gj = groups[j]
                idx_j = gj.indices
                coords_j = coords_nm_all[idx_j]
                qj = charges_all[idx_j]

                e_coul, d_min = pair_coulomb_energy(
                    coords_i,
                    qi,
                    coords_j,
                    qj,
                    cutoff_nm=args.cutoff,
                    electrostatics=args.electrostatics,
                    box_nm=box_nm,
                    ewald_alpha=args.ewald_alpha,
                )

                interaction_sum[i, j] += e_coul
                interaction_sum[j, i] += e_coul
                if np.isfinite(d_min):
                    distance_sum[i, j] += d_min
                    distance_sum[j, i] += d_min
                    counts[i, j] += 1
                    counts[j, i] += 1

    n_frames = len(frames)
    interaction_avg = interaction_sum / float(n_frames)
    distance_avg = np.divide(distance_sum, counts, out=np.full_like(distance_sum, np.nan), where=counts > 0)
    np.fill_diagonal(interaction_avg, 0.0)
    np.fill_diagonal(distance_avg, 0.0)

    prefix = f"{args.mode}_timeavg"
    interaction_dat = outdir / f"{prefix}_electrostatic.dat"
    distance_dat = outdir / f"{prefix}_distance.dat"
    interaction_pairs_dat = outdir / f"{prefix}_electrostatic_pairs.dat"
    distance_pairs_dat = outdir / f"{prefix}_distance_pairs.dat"
    html_path = outdir / f"{prefix}_interactive.html"
    png_path = outdir / f"{prefix}_overview.png"
    metadata_path = outdir / "metadata.json"

    write_matrix_dat(interaction_dat, interaction_avg, labels)
    write_matrix_dat(distance_dat, distance_avg, labels)
    write_pairlist_dat(interaction_pairs_dat, interaction_avg, labels, "electrostatic_kJmol")
    write_pairlist_dat(distance_pairs_dat, distance_avg, labels, "avg_min_distance_nm")
    save_png_heatmaps(interaction_avg, distance_avg, labels, png_path, title_prefix=args.mode)
    save_interactive_html(interaction_avg, distance_avg, labels, html_path, title_prefix=args.mode)

    metadata = {
        "mode": args.mode,
        "electrostatics": args.electrostatics,
        "cutoff_nm": args.cutoff,
        "ewald_alpha_nm^-1": args.ewald_alpha,
        "tmin_ps": args.tmin,
        "tmax_ps": args.tmax,
        "n_frames": n_frames,
        "n_residues_in_matrix": n_res,
        "units": {
            "energy": "kJ/mol",
            "distance": "nm",
            "time": "ps",
            "length_internal_output": "nm",
        },
        "outputs": {
            "interaction_matrix": str(interaction_dat.name),
            "distance_matrix": str(distance_dat.name),
            "interaction_pairlist": str(interaction_pairs_dat.name),
            "distance_pairlist": str(distance_pairs_dat.name),
            "interactive_html": str(html_path.name) if HAVE_PLOTLY else None,
            "png_overview": str(png_path.name),
        },
    }
    with open(metadata_path, "w", encoding="utf-8") as fh:
        json.dump(metadata, fh, indent=2)

    print(f"Wrote outputs to: {outdir}")
    if HAVE_PLOTLY:
        print(f"Interactive residue-pair map: {html_path}")
    else:
        print("Plotly not available; interactive HTML not written.")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise
