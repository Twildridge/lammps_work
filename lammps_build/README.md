# The LAMMPS build (Expanse and Pod)

The runner takes its binary from `LMP_BIN` in `scripts/lib/site.sh`. On Expanse that is

```
~/software/lammps/22Jul2025_update3/mpi-omp/gcc/10.2.0/openmpi/4.1.3/lammps-22Jul2025/build/lmp
```

## What the decks need

Two packages: **MOLECULE** (`atom_style molecular`, `bond_style fene` and `harmonic`) and **OPENMP** (the runner starts LAMMPS with `-sf omp -pk omp N`, which fails without it). Every other style in the active decks is in the LAMMPS core:

- pair: `lj/cut`, `soft`
- fix: `nve`, `nve/limit`, `nvt`, `nph`, `npt`, `langevin`, `momentum`, `setforce`, `aveforce`, `deform`, `move`, `halt`, `balance`, `ave/time`, `ave/chunk`, `print`
- compute: `stress/atom`, `chunk/atom`, `reduce`, `reduce/chunk`, `com`, `group/group`, `displace/atom`, `pressure`, `temp`, `temp/partial`, `gyration`, `pair/local`, `bond/local`, `property/local`
- dump: `custom`, `local`

No deck uses an angle, dihedral or kspace style, and KOKKOS is never switched on (`-k on` is not passed). The Voronoi volume fractions are computed in Python (`scripts/lib/volfrac.py`), not in LAMMPS.

The Expanse and Pod builds install 29 packages, far more than this. Earlier versions of this file, and a comment in `scripts/cluster_check.sh`, listed EXTRA-FIX, EXTRA-PAIR, EXTRA-MOLECULE, RIGID and others as needed. That was wrong: a check of every style against the LAMMPS source on 2026-12-09 found none of them in use.

## The Expanse binary

Read from `lmp -h`, `build/CMakeCache.txt`, the compiler flag files and the build log on 2026-12-09.

| | |
|---|---|
| Version | LAMMPS 22 Jul 2025, Update 3 |
| Source | the release tarball `lammps-22Jul2025_update3.tar.gz`, unmodified (compared file by file; no patches, no user packages) |
| Built | 2026-03-04 on Expanse, Slurm job 46984163 (`build-lammps.o46984163.exp-1-06.log`) |
| Compiler | GCC 10.2.0, C++17 |
| MPI | Open MPI 4.1.3 |
| Compiler flags | `-fopenmp -march=znver2 -mtune=znver2`, and **no optimization flag** (see below) |
| Integer sizes | `LAMMPS_SMALLBIG` (the default) |
| FFT | FFTW 3.3.10 (not used: no deck has a kspace style) |
| Packages needed | MOLECULE, OPENMP |
| Packages installed | ASPHERE BODY CLASS2 COLLOID COLVARS COMPRESS CORESHELL DIPOLE EXTRA-FIX EXTRA-MOLECULE EXTRA-PAIR GRANULAR KOKKOS KSPACE MANYBODY MC MISC MOLECULE OPENMP PERI POEMS QEQ REAXFF REPLICA RIGID SHOCK SPIN SRD VORONOI |

### The binary is not optimized

`build_lammps.sh` passes `-DCMAKE_CXX_FLAGS="-std=c++11"` and no `CMAKE_BUILD_TYPE`. LAMMPS only applies its default build type (`RelWithDebInfo`, which brings `-O2`) when both of those are unset, so setting the flags by hand switched the default off and nothing replaced it. The compiler therefore ran at its own default, `-O0`. The flag files in the build directory contain no `-O` option and the machine code of the pair routine confirms it.

This does not make any result wrong. It makes every run slower than it needs to be; by how much has not been measured. Every production run so far used this binary, so:

- do not rebuild in place. A rebuilt, optimized binary is a different binary, and a paper should say which one produced which runs;
- to try an optimized build, install it under a new path and compare one short run for speed and for agreement with the existing output before changing `LMP_BIN`.

An optimized configure line with only what the decks need (not yet built or tested):

```bash
module reset; module load gcc/10.2.0 openmpi/4.1.3 cmake/3.21.4
cmake -D BUILD_MPI=ON -D BUILD_OMP=ON -D PKG_MOLECULE=ON -D PKG_OPENMP=ON \
      -D CMAKE_BUILD_TYPE=Release -D CMAKE_CXX_FLAGS="-march=znver2 -mtune=znver2" ../cmake
cmake --build . -j 32
```

The Pod build script has the same configure line, so the Pod binary is presumably unoptimized as well. That has not been checked.

### Other things the check found

- `build_lammps.sh` asks for the packages MPIIO and SNAP, which do not exist under those names in this version, and loads an `hdf5` module that nothing uses. All three are ignored.
- One old run folder (`slab_with_support_..._20260302_181631`, two days before this build) has a log headed `LAMMPS (10 Mar 2021)`. Every other log says 22 Jul 2025, Update 3.
- A log header gives only the version string. Which binary a run used is recorded in `run_info.txt`, which only the more recent run folders have.

## How the runs are launched

Assembled in `scripts/lib/run_common.sh` from the settings in `scripts/lib/site.sh`:

```
mpirun -n 768 --bind-to core --map-by ppr:128:node:pe=1 $LMP_BIN -sf omp -pk omp 1 -var ... -in <deck>.lmp
```

That is 6 nodes of 128 cores, one MPI task per core and one OpenMP thread per task, on the `compute` partition (AMD EPYC 7742, zen2). The equation-of-state and screening decks (`pure_polymer`, `pure_solvent`, `screen_isotropy`) use one node. The batch files set no `--constraint`, and the partition also holds a few zen3 nodes, so a job can occasionally land on those.

## Rebuilding on Expanse

To reproduce the binary in use (one-time, about 1 h on the `shared` partition):

```bash
# from a login node, in this folder or anywhere
sbatch build_lammps.sh          # edit --account first if you are not on csb197
```

What the job does (`build_lammps.sh`):

1. loads `gcc/10.2.0`, `openmpi/4.1.3`, `cmake/3.21.4`, `fftw/3.3.10`, `hdf5/1.10.7`. The compiler and MPI modules are the ones the run scripts load, so the binary and the job environment match;
2. downloads `lammps-22Jul2025_update3.tar.gz` from download.lammps.org into `~/software/lammps/...`;
3. configures with CMake: MPI, OpenMP, KOKKOS (OpenMP backend, Zen2), FFTW3 and the long `-DPKG_*` list in the script;
4. builds with `make -j 32`.

`build-lammps.o46984163.exp-1-06.log` is the Slurm output of the build that produced the binary in use, kept as a record of the module versions and the CMake summary.

## Pod (CNSI, UCSB)

`build_lammps_pod.sh` is the same build for Pod (binary `~/software/lammps/22Jul2025_update3/mpi-omp/gnu14/14.2.0/openmpi5/5.0.7/lammps-22Jul2025/build/lmp`, the `LMP_BIN` of the Pod block in `scripts/lib/site.sh`). The CMake options and the package list are identical; what differs is listed in its header: modules `gnu14/14.2.0 openmpi5/5.0.7 hdf5/1.14.6`, `Kokkos_ARCH_SKX` for Pod's Skylake Xeons, `FFT=KISS` because Pod has no FFTW (the decks use no kspace), and the source from the GitHub tag `stable_22Jul2025_update3` because download.lammps.org no longer serves that tarball.

It runs directly on the login node, not as a Slurm job: Pod's queues are often full for hours, and the login node has 80 threads, all of which the build uses (`-j $(nproc)` at nice 10), about 10 min. The script logs itself to `build-lammps.<date>.<host>.log` in this folder, the counterpart of the Expanse job log. `bash install.sh` runs it by itself when the binary is missing, so it is only run by hand to rebuild:

```bash
# on a Pod login node, from anywhere
bash ~/Documents/lammps_work/lammps_build/build_lammps_pod.sh
mpirun -n 1 ~/software/lammps/22Jul2025_update3/mpi-omp/gnu14/14.2.0/openmpi5/5.0.7/lammps-22Jul2025/build/lmp -h | head -3
```

A bare `lmp -h` fails on Pod's login node (Open MPI 5 asks for a PMIx transport key); run it through `mpirun -n 1` as above. The build of 2026-11-18 replaced the old `~/MD/lammps/lammps-22Jul2025/build/lmp` (22Jul2025 update 1 with only MOLECULE, RIGID, KSPACE, MC, OPENMP, EXTRA-FIX, EXTRA-DUMP).

## Other machines

Any LAMMPS of this version or later with MOLECULE and OPENMP runs every deck. On a Mac the LAMMPS GUI app's bundled `lmp` (LAMMPS_GUI.app/Contents/bin/lmp, with `-sf omp -pk omp N`) does for local smoke tests. Bridges-2 used its system LAMMPS module (see `docs/cluster_reference.md`).
