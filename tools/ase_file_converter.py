#!/usr/bin/env python3
"""ase_file_converter: convert and manipulate atomic structures with ASE.

Written by Bora Karasulu. Requires ASE (>= 3.23) and NumPy.

This single-file command-line tool reads any structure/trajectory format
supported by ASE (or OVITO) and writes it to any ASE-supported format. On
the way it can modify the structure: change or scale the cell, wrap or
unwrap coordinates, swap elements, select atoms, build supercells, primitive
cells and surface slabs, add adsorbates, add the empty interstitial
(Wyckoff) sites, and it can produce special outputs (AIRSS seeds, LAMMPS
molecule files, k-point paths, sp/sp2/sp3 coordination analysis).

Quick examples::

    ase_file_converter.py -i POSCAR -ot cif                 # POSCAR -> POSCAR.cif
    ase_file_converter.py -i traj.xyz -ot vasp -all -sep    # every frame to its own file
    ase_file_converter.py -i Cu.cif -ot vasp -r 2 2 2       # Cu_2x2x2.vasp
    ase_file_converter.py -i Pt.cif -ot vasp -surf 1 1 1 -lay 4 -add CO -add_count 2

See ase_file_converter.md (next to this file) for the full documentation.

Optional dependencies (only imported when the matching option is used):
spglib (-prim, -kpath, -int, -itype vasp), seekpath (-kpath),
pymatgen (-ot cif), ovito (-ovito), matplotlib (-cr).
"""

import argparse
import os
import random
import re
import sys
import time
from fractions import Fraction

import numpy as np

import ase.io
from ase import Atom, Atoms
from ase.build import add_adsorbate, minimize_tilt, molecule, sort, surface
from ase.geometry import find_mic
from ase.neighborlist import neighbor_list

# Formats needing extra keyword arguments when written with ase.io.write.
WRITE_KWARGS = {
    "vasp": {"vasp5": True},
    "lammps-data": {"atom_style": "charge"},
}

# Options that only make sense for a single structure (not with -all).
SINGLE_STRUCTURE_ONLY = {
    "ifPrim": "-prim",
    "kpath": "-kpath",
    "rep": "-r",
    "interstices": "-int",
    "airss": "-airss",
    "molecule": "-molecule",
    "surface": "-surf",
    "adsorb": "-add",
}


# =============================================================================
# General helpers
# =============================================================================
def sorted_nicely(items):
    """Sort strings the way humans expect ('a2' before 'a10')."""

    def key(text):
        return [int(c) if c.isdigit() else c for c in re.split(r"([0-9]+)", text)]

    return sorted(items, key=key)


def as_frames(atoms):
    """Return a list of Atoms objects whether `atoms` is one Atoms or a list of them."""
    return [atoms] if isinstance(atoms, Atoms) else list(atoms)


def input_stem(path):
    """Input path without its extension(s), keeping its directory: 'run/POSCAR.vasp' -> 'run/POSCAR'."""
    directory, base = os.path.split(path)
    return os.path.join(directory, base.split(".")[0])


def output_extension(otype):
    """File extension for an output format: lammps-data -> data, extxyz -> xyz, pdb -> pdb."""
    if otype == "extxyz":
        return "xyz"
    if otype in ("pdb", "proteindatabank"):
        return "pdb"
    return otype.split("-")[-1]


def output_path(inpf, args, ext):
    """Output file path: <odir>/<outf or input stem>[_AxBxC].<ext>."""
    stem = args.outf if args.outf else input_stem(inpf)
    if args.rep:
        stem += "_%dx%dx%d" % tuple(args.rep)
    return os.path.join(args.odir, stem + "." + ext)


def min_dist_mic(r1, r2, cell):
    """Distance between two Cartesian points with the minimum-image convention (3D PBC)."""
    r1, r2 = np.asarray(r1, float), np.asarray(r2, float)
    if len(r1) == 4:  # tolerate (index, x, y, z) rows
        r1 = r1[1:4]
    if len(r2) == 4:
        r2 = r2[1:4]
    _, dist = find_mic(np.array([r1 - r2]), cell, pbc=True)
    return dist[0]


def ase_spacegroup(atoms, symprec):
    """ASE Spacegroup of `atoms`, determined with spglib."""
    import spglib
    from ase.spacegroup import Spacegroup

    data = spglib.get_symmetry_dataset((atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers), symprec=symprec)
    if data is None:
        raise RuntimeError("spglib could not determine the space group")
    return Spacegroup(data.number if hasattr(data, "number") else data["number"])


def read_atom_list(path):
    """Read atom indices (0-based) from a text file: whitespace/comma separated, '#' starts a comment."""
    indices = []
    with open(path) as f:
        for line in f:
            line = line.split("#")[0].replace(",", " ")
            indices.extend(int(tok) for tok in line.split())
    return indices


# =============================================================================
# Reading
# =============================================================================
def _last_line_with(path, key):
    """Last line of a text file that contains `key` (None if absent)."""
    last = None
    with open(path, errors="replace") as f:
        for line in f:
            if key in line:
                last = line
    return last


def read_outcar_energy(outcar):
    """Last 'free energy TOTEN' (eV) in an OUTCAR, or None."""
    line = _last_line_with(outcar, "free  energy   TOTEN  =")
    return float(line.split("=")[-1].split()[0]) if line else None


def read_outcar_pressure(outcar):
    """Last 'external pressure' in an OUTCAR, converted from kbar to GPa, or None."""
    line = _last_line_with(outcar, "external pressure =")
    return float(line.split("=")[1].split()[0]) / 10.0 if line else None


def read_with_ovito(inpf, index, read_all, skip):
    """Read a file with OVITO (e.g. LAMMPS dumps that ASE cannot parse) and convert to ASE."""
    from ovito.io import import_file
    from ovito.io.ase import ovito_to_ase

    pipeline = import_file(inpf)
    nframes = pipeline.source.num_frames
    if index is not None:
        return ovito_to_ase(pipeline.compute(index))
    if read_all:
        return [ovito_to_ase(pipeline.compute(frame)) for frame in range(0, nframes, skip)]
    return ovito_to_ase(pipeline.compute(nframes - 1))  # last frame


def read_vasp_with_metadata(inpf, index, symprec):
    """Read a VASP structure and attach energy, pressure, name and space group from the run's OUTCAR.

    The final structure and energy are taken from the VASP run in the input
    file's directory if ASE can restart from it; otherwise the input file is
    used and the energy/pressure are parsed from OUTCAR. The values are
    stored in atoms.info (energy in eV, pressure in GPa), which is used by
    the .res writer.
    """
    atoms = ase.io.read(inpf, format="vasp", index=index)
    directory = os.path.dirname(os.path.abspath(inpf))
    outcar = os.path.join(directory, "OUTCAR")
    energy = None
    try:
        from ase.calculators.vasp import Vasp

        calc = Vasp(restart=True, directory=directory)
        atoms = calc.get_atoms()
        energy = atoms.get_total_energy()
        print("VASP run was read successfully from OUTCAR.")
    except Exception:
        print("Could not restart the VASP run, parsing OUTCAR instead.")
        if os.path.isfile(outcar):
            energy = read_outcar_energy(outcar)

    pressure = atoms.info.get("pressure")
    if pressure is None and os.path.isfile(outcar):
        pressure = read_outcar_pressure(outcar)
    if energy is None or pressure is None:
        print("Warning: energy and/or pressure not found in %s" % outcar)

    atoms.info["energy"] = energy
    atoms.info["pressure"] = pressure
    atoms.info["name"] = os.path.basename(directory)
    if atoms.info.get("spacegroup") is None:
        atoms.info["spacegroup"] = str(ase_spacegroup(atoms, symprec).symbol).replace(" ", "")
    atoms.info["times_found"] = 1
    print("Ep: %s eV, P= %s GPa" % (energy, pressure))
    return atoms


def read_structures(inpf, args, index):
    """Read one structure (Atoms) or, with -all, a list of frames."""
    if args.useOvito:
        return read_with_ovito(inpf, args.index, args.ifAll, args.skip)
    if args.itype == "vasp" and not args.ifAll:
        return read_vasp_with_metadata(inpf, index, args.tol)
    return ase.io.read(inpf, format=args.itype, index=index)  # format=None: guessed from the file


# =============================================================================
# Per-frame structure operations (work on one Atoms object or each frame of -all)
# =============================================================================
def select_atoms(atoms, indices):
    """Keep only the atoms with the given (0-based) indices, in the given order."""
    return atoms[list(indices)]


def swap_elements(atoms, swaps):
    """Swap element types in place. Each swap is 'A,B:C' (A and B become C)."""
    for sw in swaps:
        src, dst = sw.split(":")
        src = src.split(",")
        symbols = atoms.get_chemical_symbols()
        atoms.set_chemical_symbols([dst if s in src else s for s in symbols])


def delete_outside_z(atoms, zmin, zmax):
    """Delete (in place) the atoms whose z coordinate is outside [zmin, zmax]."""
    print("Length before deletion: %d" % len(atoms))
    z = atoms.positions[:, 2]
    sel = np.where((z < zmin) | (z > zmax))[0]
    print("%d atoms to be deleted" % len(sel))
    del atoms[sel]
    print("Length after deletion: %d" % len(atoms))


def apply_frame_operations(frames, args, single):
    """Apply the cell, wrapping and composition operations to every frame (in place where possible).

    Order: atom selection, set cell / scale, wrap, element swaps.
    """
    indices = list(args.alist or [])
    if args.atfile:
        indices += read_atom_list(args.atfile)
    if indices:
        frames[:] = [select_atoms(fr, indices) for fr in frames]

    for fr in frames:
        if args.setcell:  # new cell lengths, positions untouched
            fr.set_cell(args.setcell, scale_atoms=False)
            fr.set_pbc(True)
            if single:
                fr.center()
        elif args.scale:  # scale cell and positions together
            fr.set_cell(fr.get_cell() * args.scale, scale_atoms=True)
            fr.set_pbc(True)

    if args.wrap:
        if single:
            print("wrapping...")
        for fr in frames:
            fr.wrap()

    if args.swaps:
        for fr in frames:
            swap_elements(fr, args.swaps)


def apply_late_frame_operations(frames, args):
    """Tilt minimisation and z-window selection (applied after surface/adsorbate building)."""
    for fr in frames:
        if args.min_tilt:
            minimize_tilt(fr, order=range(0, 3), fold_atoms=True)
        if args.zlim:
            delete_outside_z(fr, *args.zlim)


def unwrap_trajectory(frames):
    """Unwrap coordinates along a trajectory (in place), e.g. for MSD/VACF analysis.

    A jump of more than half a cell vector between consecutive frames is
    taken as a crossing of the periodic boundary. The first frame is the reference.
    """
    print("Unwrapping the coordinates as requested.")
    init = frames[0].get_scaled_positions()
    prev = init.copy()
    shifts = np.zeros_like(init)
    for fr in frames[1:]:
        cur = fr.get_scaled_positions(wrap=False)
        diff = cur - prev
        shifts += diff - np.where(np.abs(diff) > 0.5, np.sign(diff), 0.0)
        fr.set_scaled_positions(init + shifts)
        prev = cur


# =============================================================================
# Surfaces and adsorbates
# =============================================================================
def load_adsorbate(spec):
    """Adsorbate from an ASE molecule name (e.g. CO, flipped upside down), a formula (e.g. Li) or a file."""
    try:
        mol = molecule(spec)
        mol.rotate(180, "x", center="COP")
        return mol
    except Exception:
        pass
    try:
        return Atoms(spec)
    except Exception:
        return ase.io.read(spec)


def get_random_ab(cell, n, tol, max_tries=100):
    """Up to `n` random fractional (a, b) positions at least `tol` Angstrom apart (in-plane, with PBC)."""
    cell = np.asarray(cell)
    points = []
    while len(points) < n:
        for _ in range(max_tries):
            cand = np.random.rand(2)
            r_cand = cell.T @ np.array([cand[0], cand[1], 0.0])
            if all(min_dist_mic(r_cand, cell.T @ np.array([p[0], p[1], 0.0]), cell) >= tol for p in points):
                points.append(cand)
                break
        else:
            print("Not possible to add the adatoms with the given parameters: only %d of %d placed." % (len(points), n))
            break
    return np.array(points)


def orient_adsorbate(mol, ori):
    """Rotate about the centre of positions: randomly if `ori` is None, else by ori=(x, y, z) degrees."""
    if ori is None:
        axis = "xyz"[np.random.randint(3)]
        angle = 360 * np.random.random() - 180  # in [-180, 180)
        print("Random orientation of the adsorbate on the surface: ", axis, angle)
        mol.rotate(angle, axis, center="COP")
    else:
        for angle, axis in zip(ori, "xyz"):
            mol.rotate(angle, axis, center="COP")


def add_molecule_to_surface(slab, adsorbate, height, ntimes=1, nlayers=1, ab=None, tol=2.0, ori=None):
    """Place `ntimes` copies of `adsorbate` above the slab, repeated for `nlayers` layers.

    Each copy's first atom is placed `height` Angstrom above the topmost atom,
    at the fractional in-plane position `ab` (all copies at the same spot) or,
    if `ab` is None, at random positions at least `tol` Angstrom apart. The
    c axis is assumed to be along z. Each layer is stacked on top of the previous one.
    """
    new = slab.copy()
    for _ in range(nlayers):
        cell = new.cell.array
        frac_c = (new.positions[:, 2].max() + height) / cell[2, 2]
        sites = [ab] * ntimes if ab is not None else get_random_ab(cell, ntimes, tol)
        for a, b in sites:
            mol = adsorbate.copy()
            mol.translate(cell.T @ np.array([a, b, frac_c]) - mol.positions[0])
            orient_adsorbate(mol, ori)
            mol.set_cell(slab.cell)
            mol.pbc = slab.pbc
            mol.wrap()
            new += mol
    return new


def find_layers(atoms, tol=1e-2):
    """Group atom indices into layers of (nearly) equal z, sorted from bottom to top."""
    layers = {}
    for i, z in enumerate(atoms.positions[:, 2]):
        for key in layers:
            if abs(z - key) < tol:
                layers[key].append(i)
                break
        else:
            layers[z] = [i]
    for key in sorted(layers):
        print(key, layers[key])
    return [layers[key] for key in sorted(layers)]


def add_adsorbates_on_targets(atoms, adsorbate, targets, surface_layers, count, height):
    """Put adsorbates on top of randomly chosen surface atoms of the given element(s) (in place)."""
    layers = find_layers(atoms)
    print(layers)
    candidates = []
    for li in surface_layers:
        if -len(layers) <= li < len(layers):
            candidates.extend(atoms[i] for i in layers[li] if atoms[i].symbol in targets)
    if count > len(candidates):
        print("Cannot add more adatoms than the surface atoms, will only add %d adsorbate atoms/molecules" % len(candidates))
        count = len(candidates)
    for at in random.sample(candidates, count):
        print(at)
        ab = [at.position[0], at.position[1]]
        print(ab)
        add_adsorbate(atoms, adsorbate, height, ab, offset=None, mol_index=0)


def build_adsorbed_structure(atoms, args):
    """Handle the -add* options: returns the slab with the adsorbates, sorted by element."""
    adsorbate = load_adsorbate(args.adsorb)
    if args.adsorb_target:
        add_adsorbates_on_targets(atoms, adsorbate, args.adsorb_target, args.adsorb_slayers, args.adsorb_count, args.adsorb_height)
    else:
        atoms = add_molecule_to_surface(
            atoms,
            adsorbate,
            args.adsorb_height,
            ntimes=args.adsorb_count,
            nlayers=args.adsorb_nlayers,
            ab=args.adsorb_ab,
            tol=args.adsorb_tol,
            ori=args.adsorb_ori,
        )
    return sort(atoms)


# =============================================================================
# Symmetry: interstices, primitive cell, k-point path
# =============================================================================
def _wyckoff_coord_value(expr):
    """Constant part of a Wyckoff coordinate expression (x = y = z = 0): '-x+1/2' -> 0.5, '2x' -> 0, '1/4' -> 0.25."""
    total = Fraction(0)
    for sign, number, var in re.findall(r"([+-]?)([0-9./]*)([xyz]?)", expr.replace(" ", "")):
        if var or not number:  # variable terms vanish; skip empty matches
            continue
        total += -Fraction(number) if sign == "-" else Fraction(number)
    return float(total)


def read_wyckoff_file(path, sg_number):
    """Parse VESTA's wyckoff.dat and return {setting: {wyckoff letter: [representative coordinates]}} for one space group."""
    data, current, label, wyck = {}, {}, None, None
    with open(path) as f:
        for ln in f:
            if ln.startswith("#"):
                continue
            x = ln.split()
            if ln.strip() == "":  # blank line ends a space-group block
                if label is not None and int(label.split("-")[0]) == sg_number:
                    data[label] = current
                current = {}
            elif ln[0] == "(":
                for crd in x:
                    try:
                        current[wyck].append([_wyckoff_coord_value(c) for c in crd.strip("()").split(",")])
                    except Exception:
                        print("Error! :  ", label, wyck, crd)
            elif len(x) == 3:
                wyck = "%s%s" % (x[0], x[1])
                current[wyck] = []
            elif len(x) > 5:
                label = "%s-%s" % (x[0], x[1])
    if label is not None and current and int(label.split("-")[0]) == sg_number:
        data[label] = current  # file without a trailing blank line
    return data


def find_interstices(atoms, tol=1e-6, sg=None, verbose=False, wyckoff_file=None):
    """Add dummy 'X' atoms on all Wyckoff sites of the space group that are not occupied.

    The Wyckoff positions are read from VESTA's wyckoff.dat (default
    $HOME/wyckoff.dat, or $WYCKOFF_DAT). Only the first setting of the space
    group is used. Returns the structure with the X atoms appended.
    """
    from ase.spacegroup import Spacegroup

    SG = Spacegroup(sg) if sg else ase_spacegroup(atoms, tol)
    if verbose:
        print("Original space group: ", SG.no, SG.symbol)
    scpos = atoms.get_scaled_positions()
    if verbose:
        print("Original scaled/fractional positions: \n", scpos)

    wyckoff_file = wyckoff_file or os.environ.get("WYCKOFF_DAT", os.path.join(os.path.expanduser("~"), "wyckoff.dat"))
    if verbose:
        print("\nReading %s..." % wyckoff_file)
    data = read_wyckoff_file(wyckoff_file, SG.no)

    settings = sorted_nicely(data)
    if not settings:
        print("No Wyckoff data found for space group %d in %s" % (SG.no, wyckoff_file))
        return atoms
    setting = settings[0]  # only the first setting is used
    if verbose:
        print(setting)

    sites = []
    for w in sorted_nicely(data[setting]):
        if not data[setting][w]:
            continue
        equivalent = SG.equivalent_sites(data[setting][w][0], onduplicates="replace")[0]
        empty = [crd for crd in equivalent if not any(np.allclose(sc, crd) for sc in scpos)]
        if verbose and empty:
            print(w, [" ".join("%.3f" % y for y in crd) for crd in empty])
        sites.extend(empty)

    vacant = []
    for crd in np.unique(sites, axis=0) if sites else []:
        if any(np.allclose(crd, u) for u in vacant):  # np.unique can miss near-identical sites
            continue
        atoms.append(Atom("X", crd @ atoms.cell.array))  # fractional -> Cartesian
        vacant.append(crd)

    if verbose:
        print("\n%d unique vacancy sites detected." % len(vacant))
        for crd in vacant:
            print(crd)
        print(atoms)
    SG = ase_spacegroup(atoms, tol)
    print("\nNew space group after adding all interstices: ", SG.no, SG.symbol)
    if verbose:
        print("New scaled/fractional positions: \n", atoms.get_scaled_positions())
    return atoms


def spglib_cell(atoms):
    return (atoms.cell[:], atoms.get_scaled_positions(), atoms.numbers)


def primitive_cell(atoms, symprec):
    """Primitive cell from spglib (the input structure is returned if spglib fails)."""
    import spglib

    result = spglib.find_primitive(spglib_cell(atoms), symprec=symprec)
    if result is None:
        print("spglib could not find the primitive cell; keeping the input cell.")
        return atoms
    lattice, scaled_positions, numbers = result
    return Atoms(numbers=numbers, cell=lattice, scaled_positions=scaled_positions, pbc=True)


def print_kpath(cell, atoms, symprec):
    """Print the high-symmetry k-point path (seekpath) as a CASTEP PHONON_FINE_KPOINT_PATH block,
    followed by ASE's special points for the cell.

    Note: seekpath's coordinates refer to its standardised primitive cell.
    Points with a prime (') in their label are skipped.
    """
    import seekpath

    path_data = seekpath.get_path(cell, with_time_reversal=False, symprec=symprec)
    path, coords = path_data["path"], path_data["point_coords"]

    def line(label):
        c = coords[label]
        return "%s %s %s #%s" % (c[0], c[1], c[2], label)

    print("%BLOCK PHONON_FINE_KPOINT_PATH")
    for i, (start, end) in enumerate(path):
        if i == 0 and "'" not in start:
            print(line(start))
        if "'" not in end:
            print(line(end))
    print("%ENDBLOCK PHONON_FINE_KPOINT_PATH")

    try:
        from ase.dft.kpoints import get_special_points

        print(get_special_points(atoms.cell, eps=symprec))
    except Exception as ex:
        print("ASE could not determine the special k-points: %s" % ex)


# =============================================================================
# Analysis and special outputs
# =============================================================================
def coordination_analysis(frames, data_file, plot_file, cutoff=1.85, exclude_substrate=False):
    """Fraction of sp (2-fold), sp2 (3-fold), sp3 (4-fold) and other coordinated atoms in each frame.

    Two atoms are bonded if closer than `cutoff` (1.85 A suits C-C). With
    `exclude_substrate`, the atoms of the first frame are left out (e.g. a
    substrate in a deposition run). Writes a table to `data_file`, saves the
    plot to `plot_file` and shows it if a display is available.
    """
    substrate = np.arange(len(frames[0])) if exclude_substrate else np.array([], dtype=int)
    rows = []
    for st, ats in enumerate(frames):
        if st % 50 == 0:
            print(st, end=", ", flush=True)
        coord = np.bincount(neighbor_list("i", ats, cutoff), minlength=len(ats))
        keep = np.ones(len(ats), bool)
        keep[substrate[substrate < len(ats)]] = False
        c = coord[keep]
        sp, sp2, sp3 = np.sum(c == 2), np.sum(c == 3), np.sum(c == 4)
        oth = np.sum((c < 2) | (c > 4))
        tot = float(sp + sp2 + sp3 + oth)
        rows.append([st, sp3 / tot, sp2 / tot, sp / tot, oth / tot] if tot else [st, 0.0, 0.0, 0.0, 0.0])
    print()

    with open(data_file, "w") as f:
        f.write("#timeStep, sp3, sp2, sp, others\n")
        for b in rows:
            f.write("%8d %.3f %.3f %.3f %.3f \n" % tuple(b))
    print("Coordination data written to %s" % data_file)

    import matplotlib

    interactive = False
    if os.environ.get("DISPLAY") or sys.platform in ("darwin", "win32"):
        try:
            import tkinter  # noqa: F401

            matplotlib.use("TkAgg")  # TkAgg, as OVITO may set a Qt backend
            interactive = True
        except Exception:
            pass
    if not interactive:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rc("font", family="serif", size=18)
    plt.figure(figsize=(11.69, 8.27))
    rows = np.array(rows)
    for col, label in enumerate(["sp3", "sp2", "sp", "others"], start=1):
        plt.plot(rows[:, 0], rows[:, col], label=label)
    plt.legend()
    plt.ylim(0, 1)
    plt.savefig(plot_file)
    print("Coordination plot saved to %s" % plot_file)
    if interactive:
        plt.show()


def write_airss_seed(atoms, path):
    """AIRSS seed with all atoms fixed (NUM=1 POSAMP=0 ANGAMP=0 on the first atom), Cartesian positions."""
    group = "group" + str(len(atoms))
    with open(path, "w") as f:
        for i, at in enumerate(atoms):
            extra = "NUM=1 POSAMP=0 ANGAMP=0" if i == 0 else ""
            f.write("%-2s %12.8f %12.8f %12.8f #%s %% %s \n" % (at.symbol, *at.position, group, extra))


def write_lammps_molecule(atoms, path):
    """LAMMPS molecule file (Types and Coords sections), e.g. for deposit/pour simulations."""
    types, type_lines, coord_lines = {}, "", ""
    for i, at in enumerate(atoms, start=1):
        types.setdefault(at.symbol, len(types) + 1)
        type_lines += "%5d %5s\n" % (i, types[at.symbol])
        coord_lines += "%5d %12.8f %12.8f %12.8f\n" % (i, *at.position)
    with open(path, "w") as f:
        f.write("# %s\n\n" % atoms.get_chemical_formula())
        f.write("%d atoms\n\n" % len(atoms))
        f.write("Types\n\n" + type_lines + "\n\nCoords\n\n" + coord_lines)


# =============================================================================
# Writing
# =============================================================================
def write_res(outf, atoms):
    """SHELX .res file (AIRSS style), with the energy from atoms.info if known."""
    try:
        from ase.io.res import Res

        Res(atoms, energy=atoms.info.get("energy")).write_file(outf, write_info=False, significant_figures=6)
    except Exception:
        ase.io.write(outf, atoms, format="res")


def write_cif(outf, atoms, symprec):
    """CIF file with symmetry, via pymatgen if installed (plain ASE CIF otherwise)."""
    try:
        from pymatgen.io.ase import AseAtomsAdaptor
        from pymatgen.io.cif import CifWriter
    except ImportError:
        print("pymatgen not found, writing the CIF file with ASE (no symmetry).")
        ase.io.write(outf, atoms, format="cif")
        return
    structure = AseAtomsAdaptor.get_structure(atoms)
    CifWriter(structure, symprec=symprec, write_magmoms=False, significant_figures=8, angle_tolerance=5.0, refine_struct=False).write_file(outf)


def write_output(outf, atoms, otype, symprec):
    if otype == "res":
        write_res(outf, atoms)
    elif otype == "cif":
        write_cif(outf, atoms, symprec)
    else:
        ase.io.write(outf, atoms, format=otype, **WRITE_KWARGS.get(otype, {}))


def write_separate_frames(outf, frames, otype):
    """Each frame to <outf root>-<i>.<ext>."""
    root, ext = os.path.splitext(outf)
    for i, fr in enumerate(frames):
        ase.io.write("%s-%d%s" % (root, i, ext), fr, format=otype, **WRITE_KWARGS.get(otype, {}))


def move_to_group_dir(outf, natoms):
    """Move the output into Group-<natoms>/ (created in the current directory)."""
    group_dir = "Group-%d" % natoms
    os.makedirs(group_dir, exist_ok=True)
    os.replace(outf, os.path.join(group_dir, os.path.basename(outf)))


# =============================================================================
# Driver
# =============================================================================
def convert_streaming(inpf, outf, args, index):
    """-fast: read and write one frame at a time (low memory). Per-frame operations are applied."""
    frames = ase.io.iread(inpf, format=args.itype, index=index)
    if os.path.isfile(outf):
        os.remove(outf)
    n = 0
    for atoms in frames:
        n += 1
        batch = [atoms]
        apply_frame_operations(batch, args, single=False)
        apply_late_frame_operations(batch, args)
        ase.io.write(outf, batch[0], format=args.otype, append=True, **WRITE_KWARGS.get(args.otype, {}))
    print("%d steps were read from %s, skipping %d steps." % (n, inpf, args.skip), flush=True)


def process_file(inpf, args, ext, index):
    """Run the whole pipeline on one input file. Returns True if it counts as converted."""
    print(inpf)
    outf = output_path(inpf, args, ext)
    writes_outf = not (args.coord or args.airss or args.molecule)
    if writes_outf and os.path.isfile(outf):
        if not args.overwrite:
            print("%s already exists, skipping... " % outf)
            return False
        print("%s already exists, overwriting... " % outf)
    os.makedirs(os.path.dirname(outf) or ".", exist_ok=True)

    if args.fast:
        convert_streaming(inpf, outf, args, index)
        return True

    atoms = read_structures(inpf, args, index)
    single = isinstance(atoms, Atoms)
    frames = as_frames(atoms)
    if not single:
        print("%d steps were read from %s, skipping %d steps." % (len(frames), inpf, args.skip), flush=True)
        if args.unwrap:
            unwrap_trajectory(frames)

    apply_frame_operations(frames, args, single)
    if single:
        atoms = frames[0]
        if args.surface:
            atoms = sort(surface(lattice=atoms, indices=args.surface, layers=args.layers, vacuum=args.vacuum, periodic=True))
        if args.adsorb:
            atoms = build_adsorbed_structure(atoms, args)
        frames = [atoms]
    apply_late_frame_operations(frames, args)
    atoms = frames[0] if single else frames

    if args.coord:
        if single:
            print("Coordination analysis requires a trajectory (-all); skipped.")
            return False
        stem = input_stem(inpf)
        coordination_analysis(frames, stem + ".data", stem + "_coord.png", cutoff=args.cutoff, exclude_substrate=args.noSubs)
        return True

    # ---- single-structure operations (incompatible options with -all are rejected up front)
    if args.interstices:
        print("Adding the missing interstices as requested")
        atoms = find_interstices(atoms, tol=1e-6)

    if args.ifPrim or args.kpath:
        import spglib

        cell = spglib_cell(atoms)
        print("%s: SG=%s" % (inpf, spglib.get_spacegroup(cell, symprec=args.tol)))
        if args.ifPrim:
            atoms = primitive_cell(atoms, args.tol)
        if args.kpath:
            print_kpath(cell, atoms, args.tol)

    if args.rep:
        atoms = sort(atoms.repeat(args.rep))

    if args.airss:
        write_airss_seed(atoms, input_stem(inpf) + ".airss")
        return False
    if args.molecule:
        write_lammps_molecule(atoms, atoms.get_chemical_formula() + ".data")
        return False

    # ---- output
    if not single and len(frames) > 1:
        print("%d timesteps/geometries were written to %s" % (len(frames), outf))
        if args.separate:
            write_separate_frames(outf, frames, args.otype)
    write_output(outf, atoms, args.otype, args.tol)

    if args.group == "no":
        move_to_group_dir(outf, len(as_frames(atoms)[-1]))
    if args.view:
        from ase.visualize import view

        view(atoms)
    return True


def build_parser():
    p = argparse.ArgumentParser(description="Convert between atomic-structure file formats with ASE, optionally modifying the structure.")
    io = p.add_argument_group("input/output")
    io.add_argument("-i", "--inpf", type=str, nargs="*", required=True, help="Input file(s)")
    io.add_argument("-ot", "--otype", type=str, required=True, help="Output file type (any ASE format, e.g. vasp, cif, xyz, extxyz, res, lammps-data, pdb)")
    io.add_argument("-o", "--outf", type=str, help="Output file name without extension. Def: input name is used as root.")
    io.add_argument("-od", "-odir", "--odir", type=str, default="./", help="Output file directory. Def: ./")
    io.add_argument("-it", "--itype", type=str, help="Input file type. Def: determined automatically by ASE. 'vasp' also reads energy/pressure from OUTCAR.")
    io.add_argument("-ow", "--overwrite", action="store_true", help="Overwrite if output file exists. Def: No")
    io.add_argument("-ovito", "--useOvito", action="store_true", help="Use the OVITO io module to read the file (e.g. when ASE fails for LAMMPS dump files). Def: No")
    io.add_argument("-f", "--fast", action="store_true", help="Faster, low-memory conversion with the iterative iread, rather than keeping all timesteps in memory.")
    io.add_argument("-group", "--group", type=str, choices=["no"], help="Group the output files in directories. 'no': by total number of atoms (Group-<N>/).")
    io.add_argument("-v", "-view", "--view", action="store_true", help="View the final structure (ASE GUI)")

    tr = p.add_argument_group("trajectories")
    tr.add_argument("-all", "--ifAll", action="store_true", help="Consider all geometries in the input file (e.g. trajectories). Def: only the last one.")
    tr.add_argument("-ind", "--index", type=int, help="Index of the geometry to use in a multistep trajectory. Def: last one.")
    tr.add_argument("-skip", "--skip", type=int, default=1, help="Read every n-th step of a trajectory (with -all). Def: 1 (all steps)")
    tr.add_argument("-sep", "--separate", action="store_true", help="Also write each step into a separate file. Def: No")
    tr.add_argument("-uw", "--unwrap", action="store_true", help="Unwrap coordinates (for MSD, VACF) if the input is wrapped; requires -all. Def: No")

    st = p.add_argument_group("structure modification")
    st.add_argument("-alist", "--alist", nargs="*", type=int, default=None, help="Atom indices (0-based) to keep in the output, e.g. -alist 0 1 2. Def: all atoms.")
    st.add_argument("-atfile", "--atfile", type=str, help="File with atom indices (0-based) to keep in the output (combined with -alist).")
    st.add_argument("-wrap", "--wrap", action="store_true", help="Force all atoms back into the cell. Def: No")
    st.add_argument("-sw", "--swaps", nargs="*", type=str, default=None, help="Swap atom types, e.g. -sw Li:K Se,O:S V,N,As:P")
    st.add_argument("-sc", "--setcell", nargs=3, type=float, help="Set the cell lengths a b c (orthorhombic) without moving the atoms.")
    st.add_argument("-scale", "--scale", type=float, help="Scale the cell by this factor, scaling the atomic positions with it. Ignored with -sc.")
    st.add_argument("-r", "--rep", nargs=3, type=int, help="Repeat the structure in a, b, c, e.g. -r 2 2 1")
    st.add_argument("-mint", "--min_tilt", action="store_true", help="Minimise the tilt angles of the cell. Def: No")
    st.add_argument("-zlim", "--zlim", type=float, nargs=2, help="Keep only the atoms with zmin <= z <= zmax, e.g. -zlim 10.0 25.0")

    sy = p.add_argument_group("symmetry")
    sy.add_argument("-t", "--tol", type=float, default=1e-4, help="Symmetry tolerance. Def: 1e-4")
    sy.add_argument("-prim", "--ifPrim", action="store_true", help="Write the primitive cell instead of the supercell (requires spglib)")
    sy.add_argument("-kpath", "--kpath", action="store_true", help="Print the high-symmetry k-point path (requires seekpath).")
    sy.add_argument("-int", "--interstices", action="store_true", help="Add the missing interstices as X atoms (uses VESTA's wyckoff.dat in $HOME or $WYCKOFF_DAT). Def: No")

    sf = p.add_argument_group("surfaces and adsorbates")
    sf.add_argument("-surf", "--surface", nargs=3, type=int, help="Create a surface slab with these Miller indices, e.g. -surf 1 1 1")
    sf.add_argument("-vac", "--vacuum", default=15.0, type=float, help="Vacuum (A) on each side of the slab (with -surf). Def: 15")
    sf.add_argument("-lay", "--layers", default=1, type=int, help="Number of layers in the slab (with -surf). Def: 1")
    sf.add_argument("-add", "--adsorb", type=str, help="Add an adsorbate: ASE molecule name, formula or file, e.g. -add CO or -add CO.xyz")
    sf.add_argument("-add_height", "--adsorb_height", default=2.0, type=float, help="Height (A) of the adsorbate above the surface. Def: 2.0")
    sf.add_argument("-add_target", "--adsorb_target", nargs="*", type=str, help="Element(s) of the surface atoms to put adsorbates on. Def: random positions")
    sf.add_argument("-add_count", "--adsorb_count", default=1, type=int, help="Number of adsorbates to add (per layer). Def: 1")
    sf.add_argument("-add_nlayers", "--adsorb_nlayers", type=int, default=1, help="Number of layers of adsorbates to add (random/-add_ab placement). Def: 1")
    sf.add_argument("-add_slayers", "--adsorb_slayers", type=int, nargs="*", default=[-1, -2], help="Indices of the atomic layers searched for -add_target atoms. Def: -1 -2 (two topmost)")
    sf.add_argument("-add_tol", "--adsorb_tol", type=float, default=2.0, help="Minimum in-plane distance (A) between random adsorbates. Def: 2.0")
    sf.add_argument("-add_ab", "--adsorb_ab", nargs=2, type=float, help="Fractional a b position of the adsorbate. Def: random")
    sf.add_argument("-add_ori", "--adsorb_ori", nargs=3, type=float, help="Rotation angles (deg) of the adsorbate about x, y, z; -add_ori 0 0 0 keeps it as is. Def: random")

    an = p.add_argument_group("analysis and special outputs")
    an.add_argument("-cr", "--coord", action="store_true", help="sp/sp2/sp3 coordination analysis of a trajectory (requires -all)")
    an.add_argument("-cut", "--cutoff", type=float, default=1.85, help="Bond cutoff (A) for -cr. Def: 1.85 (C-C)")
    an.add_argument("-ns", "--noSubs", action="store_true", help="Leave out the substrate (atoms of the first frame) in the -cr analysis.")
    an.add_argument("-airss", "--airss", action="store_true", help="Write the geometry as an AIRSS seed (<input>.airss)")
    an.add_argument("-molecule", "--molecule", action="store_true", help="Write a LAMMPS molecule file (<formula>.data) for deposit/pour simulations.")
    return p


def validate_args(parser, args):
    if args.unwrap and not args.ifAll:
        parser.error("Unwrapping of the atomic coordinates (-uw) requires a multi-step/trajectory input (-all)")
    if args.ifAll:
        bad = [flag for attr, flag in SINGLE_STRUCTURE_ONLY.items() if getattr(args, attr)]
        if bad:
            parser.error("%s cannot be used with a multi-step/trajectory input (-all)" % ", ".join(bad))
    if args.fast and args.unwrap:
        parser.error("-uw cannot be used with -fast")
    if args.coord and not args.ifAll:
        print("Warning: -cr requires -all; nothing will be analysed.")


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    validate_args(parser, args)
    start = time.time()

    if args.ifPrim or args.kpath:
        print("Symmetry is determined using tol = %f" % args.tol)

    ext = output_extension(args.otype)
    if args.otype == "pdb":
        args.otype = "proteindatabank"

    if args.ifAll:
        index = "::%d" % args.skip
    else:
        index = args.index  # None -> last geometry

    count = 0
    for inpf in args.inpf:
        if process_file(inpf, args, ext, index):
            count += 1

    print("Total of %d file(s) converted into %s format." % (count, args.otype))
    print("Elapsed time: %.2f sec." % (time.time() - start))
    return 0


if __name__ == "__main__":
    sys.exit(main())
