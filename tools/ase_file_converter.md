# ase_file_converter.py

`ase_file_converter.py` is a single-file command-line tool for converting atomic structures and trajectories between file formats with [ASE](https://wiki.fysik.dtu.dk/ase/). It can also modify the structure along the way: change or scale the cell, wrap or unwrap coordinates, swap elements, select atoms, build supercells, primitive cells and surface slabs, add adsorbates and fill in the empty Wyckoff sites. It can also produce special outputs: AIRSS seeds, LAMMPS molecule files, k-point paths and sp/sp2/sp3 coordination analyses.

Author: Bora Karasulu.

## Requirements

| Package | Needed for |
|---|---|
| Python ≥ 3.8, NumPy, ASE ≥ 3.23 | everything |
| spglib | `-prim`, `-kpath`, `-int`, `-it vasp` (space group) |
| seekpath | `-kpath` |
| pymatgen | `-ot cif` with symmetry (otherwise ASE's plain CIF writer is used) |
| ovito | `-ovito` |
| matplotlib (+ tkinter for a window) | `-cr` |

The optional packages are imported only when the matching option is used.

```bash
pip install ase spglib            # minimum for most uses
pip install seekpath pymatgen matplotlib ovito   # optional
```

## Usage

```bash
python ase_file_converter.py -i INPUT [INPUT ...] -ot OUTPUT_TYPE [options]
```

`-ot` takes any format name that `ase.io.write` accepts (`vasp`, `cif`, `xyz`, `extxyz`, `res`, `lammps-data`, `pdb`, `castep-cell`, `traj`, ...). The input format is guessed from the file name unless you give `-it`.

### Output file name

By default the output is `<odir>/<input name without extension>.<ext>`, for example `run1/CONTCAR.vasp` → `./run1/CONTCAR.vasp`. The extension is the last `-`-separated part of the format name (`lammps-data` → `.data`, `castep-cell` → `.cell`); `extxyz` gives `.xyz` and `pdb` gives `.pdb`.

- `-o NAME` replaces the input name, so the output is `<odir>/NAME.<ext>`.
- `-od DIR` writes into `DIR`, which is created if needed.
- `-r a b c` adds `_axbxc` to the name, e.g. `Cu_2x2x2.vasp`.
- If the output already exists, the file is skipped unless you pass `-ow`.

## Processing pipeline

The operations are applied in this order. Each step runs only if its option is given.

1. **Read**: with ASE, OVITO (`-ovito`) or ASE plus the OUTCAR (`-it vasp`). This gives the last geometry, the one at `-ind`, or every `-skip`-th one with `-all`.
2. **Unwrap** (`-uw`, trajectories only).
3. **Select atoms** (`-alist`, `-atfile`).
4. **Cell**: `-sc` or `-scale`.
5. **Wrap** (`-wrap`).
6. **Swap elements** (`-sw`).
7. **Surface slab** (`-surf`), then **adsorbates** (`-add ...`).
8. **Minimise tilt** (`-mint`), then **z window** (`-zlim`).
9. **Coordination analysis** (`-cr`): writes its own files and stops here.
10. **Interstices** (`-int`), then **symmetry** (`-prim`, `-kpath`), then **supercell** (`-r`).
11. **Special outputs** (`-airss` or `-molecule`): written instead of the normal output.
12. **Write** the output (and the per-frame files with `-sep`), then **group** (`-group`) and **view** (`-v`).

Steps 3–6 and 8 run on every frame of a trajectory, including in `-f` (fast) mode.

## Options

### Input/output

| Option | Description |
|---|---|
| `-i`, `--inpf` | Input file(s). Several files are processed one after another. |
| `-ot`, `--otype` | Output format (required). |
| `-o`, `--outf` | Output name, without the extension. |
| `-od`, `-odir`, `--odir` | Output directory (default `./`). |
| `-it`, `--itype` | Input format. Default: guessed by ASE. `vasp` also reads the energy, pressure, name and space group of the run (see [VASP runs](#vasp-runs)). |
| `-ow`, `--overwrite` | Overwrite existing output files. |
| `-ovito`, `--useOvito` | Read with OVITO, e.g. LAMMPS dumps that ASE cannot parse. |
| `-f`, `--fast` | Low-memory streaming conversion: reads and writes one frame at a time with `ase.io.iread`. Spell it `-f` or `--fast`; `-fast` is read as `-f -a -s -t`. |
| `-group no` | Move each output into `Group-<number of atoms>/`. |
| `-v`, `-view`, `--view` | Open the final structure in the ASE GUI. |

### Trajectories

| Option | Description |
|---|---|
| `-all`, `--ifAll` | Use every geometry in the file. Default: only the last one. |
| `-ind`, `--index` | Use this geometry (0-based; negative values count from the end). |
| `-skip` | With `-all`, use every n-th geometry. |
| `-sep`, `--separate` | Also write each geometry to `<output root>-<i>.<ext>`. |
| `-uw`, `--unwrap` | Unwrap the coordinates (for MSD/VACF). Needs `-all`. A jump of more than half a cell vector between consecutive frames counts as a boundary crossing. |

`-prim`, `-kpath`, `-r`, `-int`, `-airss`, `-molecule`, `-surf` and `-add` need a single structure. The script stops with an error if you combine them with `-all`.

### Structure modification

| Option | Description |
|---|---|
| `-alist i j k ...` | Keep only these atoms (0-based indices, in this order). |
| `-atfile FILE` | Keep the atoms listed in `FILE`: integers separated by spaces, commas or newlines, with `#` starting a comment. Combined with `-alist`. |
| `-wrap` | Put all atoms back into the cell. |
| `-sw A:B ...` | Swap elements: `-sw Li:K Se,O:S` turns Li into K, and Se and O into S. |
| `-sc a b c` | Set an orthorhombic cell with these lengths without moving the atoms. Periodic boundaries are switched on, and a single structure is centred in the new cell. |
| `-scale f` | Scale the cell and the atomic positions by `f`. Ignored if `-sc` is also given. |
| `-r a b c` | Build an a×b×c supercell, sorted by element. |
| `-mint` | Minimise the tilt angles of the cell (`ase.build.minimize_tilt`). |
| `-zlim zmin zmax` | Delete the atoms with z outside [zmin, zmax]. |

### Symmetry

| Option | Description |
|---|---|
| `-t`, `--tol` | Symmetry tolerance for spglib (default 1e-4). |
| `-prim` | Write the primitive cell found by spglib. |
| `-kpath` | Print the high-symmetry path from seekpath as a CASTEP `%BLOCK PHONON_FINE_KPOINT_PATH`, then ASE's special points. Points with a prime (') in their label are skipped. seekpath's coordinates refer to its standardised primitive cell. |
| `-int` | Add an `X` atom on every unoccupied Wyckoff site of the structure's space group (first setting only). The Wyckoff positions come from VESTA's `wyckoff.dat` in `$HOME`, or from the file named by the `WYCKOFF_DAT` environment variable. The space group is found with a fixed tolerance of 1e-6. |

### Surfaces and adsorbates

| Option | Description |
|---|---|
| `-surf h k l` | Cut a slab with these Miller indices (`ase.build.surface`). |
| `-lay N` | Number of layers in the slab (default 1). |
| `-vac d` | Vacuum on each side of the slab, in Å (default 15). |
| `-add SPEC` | Adsorbate. The script tries `SPEC` in this order: an ASE molecule name (`CO`, `H2O`, ...; the molecule is flipped by 180° about x), a chemical formula (`Li`), then a file name (`mol.xyz`). |
| `-add_height h` | Height of the adsorbate's first atom above the topmost atom, in Å (default 2). |
| `-add_count n` | Number of adsorbates (per layer). |
| `-add_target El ...` | Put the adsorbates on top of randomly chosen surface atoms of these elements. |
| `-add_slayers i ...` | The atomic layers, counted bottom to top, that are searched for target atoms. Default `-1 -2`, the two topmost layers. Layers are groups of atoms whose z coordinates agree to 0.01 Å. |
| `-add_ab a b` | Fractional in-plane position of the adsorbate. All `-add_count` copies go to this spot. |
| `-add_tol d` | Minimum in-plane distance between randomly placed adsorbates, in Å (default 2). |
| `-add_nlayers n` | Stack n layers of adsorbates. Each layer starts `-add_height` above the current top atom. |
| `-add_ori x y z` | Rotation about x, y and z, in degrees. `0 0 0` keeps the adsorbate's orientation. Default: one random rotation about a random axis. |

The adsorbates are placed in one of three ways:

- **On target atoms** (`-add_target`): `ase.build.add_adsorbate` puts the adsorbates on top of randomly chosen atoms of the given elements in the surface layers. At most one adsorbate goes on each atom.
- **At a fixed position** (`-add_ab`), or
- **At random positions** (the default), at least `-add_tol` apart. The c axis is assumed to be along z.

The result is sorted by element.

### Analysis and special outputs

| Option | Description |
|---|---|
| `-cr` | Coordination analysis of a trajectory (needs `-all`). For every frame it gives the fraction of atoms with 4 neighbours (sp3), 3 (sp2), 2 (sp) and any other number ("others"). The table goes to `<input root>.data`, the plot to `<input root>_coord.png`, and a window opens if a display and tkinter are available. |
| `-cut d` | Bond cutoff for `-cr`, in Å (default 1.85, which suits C–C bonds). |
| `-ns`, `--noSubs` | Leave the atoms of the first frame (the substrate, e.g. in a deposition run) out of `-cr`. |
| `-airss` | Write an AIRSS seed, `<input root>.airss`, with Cartesian positions and all atoms fixed (`NUM=1 POSAMP=0 ANGAMP=0`). |
| `-molecule` | Write a LAMMPS molecule file, `<formula>.data` (e.g. `C60.data`), with Types and Coords sections, for deposit/pour simulations. |

With `-airss` or `-molecule`, only that file is written and the file is not counted in the "converted" total.

## VASP runs

With `-it vasp`, the script:

- reads the structure. If ASE can restart the VASP run in the input file's directory, it takes the final structure and energy from that run instead of the input file;
- otherwise takes the energy from the last `free  energy   TOTEN` line of `OUTCAR`;
- takes the pressure from the last `external pressure` line of `OUTCAR` and converts it from kbar to GPa;
- stores the energy, pressure, run name (the directory's name), space group and `times_found=1` in `atoms.info`.

The `.res` writer uses these values. For example, to collect relaxed VASP runs as AIRSS `.res` files:

```bash
python ase_file_converter.py -i */CONTCAR -it vasp -ot res -od results
```

## Output formats with special handling

| Format | Handling |
|---|---|
| `vasp` | VASP 5 format, with the element names. |
| `lammps-data` | Written with `atom_style='charge'`. |
| `res` | AIRSS/SHELX format with the energy (`ase.io.res.Res`). |
| `cif` | Written with pymatgen's `CifWriter` (`symprec=-t`) if pymatgen is installed, otherwise with ASE. |
| `pdb` | ASE's `proteindatabank` writer. |

## Examples

```bash
# convert formats
python ase_file_converter.py -i POSCAR -ot cif
python ase_file_converter.py -i *.cif -ot vasp -od poscars/

# last frame, a given frame, every frame
python ase_file_converter.py -i md.traj -ot vasp
python ase_file_converter.py -i md.traj -ot vasp -ind 10
python ase_file_converter.py -i XDATCAR -ot extxyz -all -skip 10 -sep

# large LAMMPS dump to xyz, low memory, with element swap and unwrapped coordinates
python ase_file_converter.py -i dump.lammpstrj -ot xyz -f -all -sw H:C
python ase_file_converter.py -i dump.lammpstrj -ot extxyz -all -uw -o unwrapped

# supercell, primitive cell, k-path
python ase_file_converter.py -i LiCoO2.cif -ot vasp -r 2 2 1 -sw Li:Na
python ase_file_converter.py -i POSCAR -ot vasp -prim -o PRIM
python ase_file_converter.py -i POSCAR -ot vasp -kpath

# Pt(111) slab, 4 layers, two CO molecules at random positions
python ase_file_converter.py -i Pt.cif -ot vasp -surf 1 1 1 -lay 4 -vac 10 -add CO -add_count 2
# H on top of surface Pt atoms
python ase_file_converter.py -i slab.vasp -ot vasp -o slab_H -add H -add_target Pt -add_count 3
# H2O at the cell centre in its original orientation
python ase_file_converter.py -i slab.vasp -ot vasp -o slab_w -add H2O -add_ab 0.5 0.5 -add_ori 0 0 0

# add the empty interstitial sites as X atoms
python ase_file_converter.py -i Cu.cif -ot extxyz -int -o Cu_interstices

# sp/sp2/sp3 analysis of a carbon deposition trajectory, without the substrate
python ase_file_converter.py -i deposition.xyz -ot xyz -all -cr -ns
```

## Changes from the original script

All the original options are kept, with the same names and defaults. The refactoring:

- splits the code into documented functions with a `main()` entry point, groups the options in `--help`, and removes unused imports, dead code and Python 2 compatibility;
- imports the optional packages (matplotlib, spglib, seekpath, pymatgen, ovito, the ASE GUI) only when needed. The script now also runs on machines without a display: `-cr` then saves its plot as a PNG;
- reads the energy and pressure by parsing `OUTCAR` in Python instead of calling `grep`/`awk` in a shell;
- implements `-alist` and `-atfile`, which were defined but did nothing before;
- adds `-cut` to set the bond cutoff of `-cr` (it was fixed at 1.85 Å, which is still the default);
- applies the per-frame operations (`-alist`, `-sc`, `-scale`, `-wrap`, `-sw`, `-mint`, `-zlim`) in `-f` mode as well. Before, only `-sw` was applied;
- checks for incompatible options before reading any file, and refuses `-surf`, `-add` and `-kpath` with `-all` (these crashed before).

### Bugs fixed

| Area | Before | Now |
|---|---|---|
| Random adsorbate placement | Crashed: the array of positions was unpacked as one (a, b) pair. | Each adsorbate gets its own position. |
| `-add_ab`/random with several copies | The same molecule object was moved and rotated over and over, so rotations piled up. | Each copy starts from the original adsorbate. |
| `-add_ori` | Ignored with random placement. | Applied with random placement too. |
| `add_molecule_to_surface` | Read the global `args`. | Takes the height as an argument. |
| `-add_target` | `random.sample` crashed when more adsorbates than target atoms were requested with `-add_nlayers > 1`, and an out-of-range `-add_slayers` index crashed. | The count is capped and out-of-range layers are skipped. |
| `-ind 0` | Treated as "not given", so the last frame was used. | Selects frame 0. |
| `-ovito` without `-ind` | Requested frame `num_frames`, which is past the end. | Uses the last frame, `num_frames - 1`. |
| `-scale` with `-all` | Crashed (`get_cell` called on a list). | Each frame is scaled with its own cell. |
| `-r` | The output lost the output directory and the input's directory, and the overwrite check used the name without the `_axbxc` suffix. | The suffix is part of the output name from the start. |
| `-sep` | The per-frame files were written to the current directory. | They are written next to the main output. |
| `-od dir` (without a trailing `/`) | Was glued to the file name (`dirCu.vasp`). | Treated as a directory. |
| Inputs like `../x/a.cif` | The output name was cut at the first `.` of the whole path. | Only the extension of the file name is removed. |
| `-it vasp` | Crashed for inputs without a directory part, and the energy of one file leaked into the next file's `.res`. | Fixed. A missing OUTCAR gives a warning instead of a crash. |
| `-int` | Crashed on a blank line before the first space group in `wyckoff.dat`. Coordinates such as `2x` were parsed as 2. | Coordinate expressions are evaluated properly at x = y = z = 0. |
| `-kpath` | The end point of the first segment printed the z coordinate of the start point. The fallback raised an undefined `Error`. | Fixed. |
| `-cr` | Atoms with no neighbours at the end of the atom list were not counted. | They count as "others". |
| `-cr` | Blocked by an existing output file, although it writes no output file. | Not blocked. |
| Headless machines | The script failed at start-up (`matplotlib.use('TkAgg')`). | Starts normally. |
| `-molecule` | The file was always named `C<N>.data`, whatever the composition. | Named after the chemical formula, which is the same name for pure carbon. |
