# Results

Speed and accuracy of OpenCafeMol on a GPU, before and after the changes to make it faster.
[README.md](README.md) describes the systems and how they are measured.

All results are from an NVIDIA GeForce RTX 5090 (driver 610.88) with an AMD Ryzen 9 9950X3D on
WSL2, with OpenMM 8.2.0, the CUDA platform and single precision, if not stated otherwise. Times
are medians, with the interquartile range in parentheses. On WSL2, it takes about 6 µs to launch a
kernel. This is shorter on native Linux, so changes that reduce the number of kernels can gain
less there.

## Summary

All changes together:

| system | particles | before [µs/step] | after [µs/step] | speed-up | kernels/step | start-up [s] |
|---|---:|---:|---:|---:|---:|---:|
| nucleosome-x1 | 1,860 | 375.5 (0.7) | 100.7 (1.6) | 3.7x | 20.3 → 11.3 | 11.9 → 2.5 |
| nucleosome-x4 | 7,440 | 425.2 (0.7) | 139.8 (0.8) | 3.0x | 20.3 → 12.3 | 41.0 → 5.6 |
| nucleosome-x18 | 33,480 | 1282 (0.4) | 859.6 (1.4) | 1.5x | 31.3 → 13.3 | 445.9 → 23.4 |
| dna47bp-x1 | 280 | 267.5 (0.7) | 65.0 (0.6) | 4.1x | 17.3 → 8.3 | 3.0 → 1.6 |
| dna47bp-x8 | 2,240 | 399.7 (2.5) | 178.3 (0.5) | 2.2x | 24.3 → 15.3 | 10.7 → 2.4 |
| dna47bp-x64 | 17,920 | 697.9 (0.2) | 194.4 (2.8) | 3.6x | 34.3 → 16.3 | 436.7 → 8.9 |
| fus-x100 | 16,300 | 156.2 (1.0) | 155.5 (1.2) | 1.0x | 14.2 → 14.2 | 24.7 → 3.8 |
| popc-128 | 640 | 86.4 (1.4) | 86.8 (0.8) | 1.0x | 9.9 → 9.9 | 2.3 → 1.4 |
| sh3 | 56 | 55.3 (0.4) | 43.7 (0.6) | 1.3x | 6.2 → 6.2 | 2.5 → 1.3 |

Energies and forces are the same as before. Rounding errors on the GPU are not larger, see
[Accuracy](#accuracy).

## After each change

Time per step in µs. Each row includes the changes of the rows above it.

| | nucleosome-x1 | -x4 | -x18 | dna47bp-x1 | -x8 | -x64 | fus-x100 | popc-128 | sh3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| before | 375.5 | 425.2 | 1282 | 267.5 | 399.7 | 697.9 | 156.2 | 86.4 | 55.3 |
| build with optimization by default | 376.3 | 424.9 | 1287 | 268.3 | 399.9 | 698.4 | 155.4 | 86.2 | 55.3 |
| merge flexible local dihedrals of all types | 353.9 | 401.0 | 1245 | 268.9 | 399.2 | 697.0 | 155.5 | 85.7 | 45.5 |
| merge flexible local angles of all types | 337.1 | 382.4 | 1230 | 268.5 | 399.0 | 697.4 | 154.3 | 86.8 | 43.5 |
| check complementary bases in the formula of 3SPN2 excluded volume | 336.6 | 383.3 | 1227 | 268.5 | 396.6 | 493.9 | 154.1 | 85.9 | 43.6 |
| look up ignored pairs of 3SPN2 base pairs in a set | 337.2 | 383.2 | 1245 | 268.5 | 399.5 | 492.6 | 156.0 | 86.0 | 43.3 |
| merge 3SPN2 base pair and cross stacking | 98.6 | 144.2 | 860.5 | 65.0 | 177.6 | 194.2 | 156.7 | 86.4 | 43.6 |
| calculate the angle of PDNS from distances | 100.7 | 139.8 | 859.6 | 65.0 | 178.3 | 194.4 | 155.5 | 86.8 | 43.7 |

Start-up time in seconds:

| | nucleosome-x1 | -x4 | -x18 | dna47bp-x1 | -x8 | -x64 | fus-x100 | popc-128 | sh3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| before | 11.9 | 41.0 | 445.9 | 3.0 | 10.7 | 436.7 | 24.7 | 2.3 | 2.5 |
| build with optimization by default | 4.2 | 10.4 | 295.8 | 2.1 | 3.7 | 378.8 | 3.8 | 1.4 | 2.2 |
| merge flexible local dihedrals of all types | 3.5 | 9.8 | 334.8 | 2.1 | 3.7 | 417.5 | 3.8 | 1.4 | 1.6 |
| merge flexible local angles of all types | 3.1 | 9.1 | 277.9 | 2.1 | 3.7 | 351.5 | 3.8 | 1.4 | 1.3 |
| check complementary bases in the formula of 3SPN2 excluded volume | 3.1 | 8.9 | 289.7 | 2.1 | 3.6 | 370.7 | 3.8 | 1.4 | 1.3 |
| look up ignored pairs of 3SPN2 base pairs in a set | 3.0 | 6.2 | 24.4 | 2.1 | 2.9 | 10.0 | 3.8 | 1.4 | 1.3 |
| merge 3SPN2 base pair and cross stacking | 2.5 | 5.6 | 23.7 | 1.6 | 2.4 | 8.9 | 3.8 | 1.4 | 1.3 |
| calculate the angle of PDNS from distances | 2.5 | 5.6 | 23.4 | 1.6 | 2.4 | 8.9 | 3.8 | 1.4 | 1.3 |

All versions were measured by turns, with the same input files. The raw data is in [1-bonded-and-exclusions.json](results/1-bonded-and-exclusions.json) and [2-merge-bp-cs.json](results/2-merge-bp-cs.json).
There, "baseline" is the version before all changes, and "candidate" is the one after the last change of
the file. The others are labeled by their commits.

- **Build with optimization by default.** Without a build type, CMake compiled toml11 and fmt without
  optimization, so it took long to read the input file.
- **Merge flexible local dihedrals and angles.** There was one force for each type of amino acid, up to
  23 and 20 forces. OpenMM calculates bonded forces one after another, but all terms of one force at
  once.
- **Check complementary bases in the formula.** All pairs of complementary bases were in the exclusion
  list. OpenMM calculates each tile (32 x 32 particles) that has an exclusion in every step, even if
  its particles are far from each other.
- **Look up ignored pairs in a set.** A linear search made the start-up time grow with the cube of the
  number of bases.
- **Merge 3SPN2 base pair and cross stacking.** They were ten `CustomHbondForce`s for the kinds of bases
  and the two directions of cross stacking, which OpenMM calculates one after another. The energy file
  still has the six terms. Inputs where base pair and cross stacking have different nucleotides or
  ignore different pairs still use the ten forces.
- **Calculate the angle of PDNS from distances.** This is the angle between two vectors. It needed two
  angles and a dihedral angle before. nucleosome-x4 becomes 3 % faster, but nonbonded forces
  still take most of the time in nucleosome-x18.

## Changes that were not adopted

These were tried with the version of that time, so the times differ a little from the tables above. All are
in µs per step.

- **Two forces for base pair and cross stacking**, one for A-T and one for G-C. Each needs fewer terms in
  its formula, but together they are slower than one force: 82 → 91 in nucleosome-x1, 273 → 293 in
  nucleosome-x18, 67 → 84 in dna47bp-x8, 177 → 210 in dna47bp-x64.
- **The same order of nucleotides as in the input file** for the donors and acceptors of that force. The
  order decides how many pairs OpenMM can skip. Without reversing every second strand, nucleosome-x1 takes
  112 instead of 100, and nucleosome-x4 158 instead of 145.
- **Merging localized base pairs and localized cross stacking** of `dna_3SPN2_localize.toml`. All ten
  forces take less than 2 µs per step, because they are bonded forces of few pairs.

## Accuracy

`run.py --check-accuracy` passes for all systems:

- On the Reference platform, which uses double precision, all forces agree with those before the changes
  within 7e-14 of the RMS force, and the energies of all terms within 8e-15.
- The rounding errors on the GPU are the same as before. They are in the
  [table below](#rounding-errors-on-the-gpu).

## Before the changes

These are for `develop` at 16e0353. The raw data is in
[results/0-baseline.json](results/0-baseline.json).

| system | particles | µs/step (IQR) | kernels/step | start-up [s] |
|---|---:|---:|---:|---:|
| nucleosome-x1 | 1,860 | 377.0 (1.1) | 20.3 | 11.9 |
| nucleosome-x4 | 7,440 | 425.6 (0.6) | 20.3 | 41.0 |
| nucleosome-x18 | 33,480 | 1280.8 (0.1) | 31.3 | 446.7 |
| dna47bp-x1 | 280 | 268.0 (0.6) | 17.3 | 3.0 |
| dna47bp-x8 | 2,240 | 400.5 (2.4) | 24.3 | 10.7 |
| dna47bp-x64 | 17,920 | 697.4 (0.3) | 34.3 | 439.0 |
| fus-x100 | 16,300 | 156.1 (1.1) | 14.2 | 24.9 |
| popc-128 | 640 | 86.9 (0.9) | 9.9 | 2.2 |
| sh3 | 56 | 55.4 (0.3) | 6.3 | 2.5 |

### Where the time goes

Time in µs that each kind of energy term adds to a step. Terms that share a kernel or a neighbor
list only show what is added to the others. In fus-x100, for example, the Lennard-Jones forces and
their neighbor list take about 100 µs together. popc-128 is without its barostat here.

| | nucleosome-x1 | -x4 | -x18 | dna47bp-x1 | -x8 | -x64 | fus-x100 | popc-128 | sh3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| integration without forces | 28 | 27 | 29 | 29 | 29 | 30 | 30 | 29 | 28 |
| base pairs and cross stacking | 259 | 273 | 391 | 233 | 258 | 353 |  |  |  |
| protein-DNA contacts (PDNS) | 24 | 23 | 46 |  |  |  |  |  |  |
| excluded volume of 3SPN2 | 8 | 18 | 148 | 7 | 116 | 316 |  |  |  |
| excluded volume | 9 | 30 | 447 |  |  |  |  |  | 6 |
| Debye-Hückel | 17 | 20 | 156 | 7 | 15 | 14 | 17 |  |  |
| flexible local angles and dihedrals | 39 | 41 | 57 |  |  |  |  |  | 22 |
| Lennard-Jones, WCA and iSoLF |  |  |  |  |  |  | 6 | 33 |  |
| all other terms | 5 | 0 | -15 | 9 | 3 | 7 | 8 | 1 | 3 |
| total | 380 | 426 | 1283 | 270 | 404 | 700 | 158 | 68 | 56 |

- Base pairs and cross stacking are ten `CustomHbondForce`s, which run one after another. They take
  most of the time in small systems, and depend only weakly on the number of particles.
- Nonbonded forces with interaction groups check all pairs of particles in each step. This takes
  most of the time in nucleosome-x18.
- The excluded volume of 3SPN2 excludes all complementary pairs of bases in the system. OpenMM
  calculates all tiles that have an exclusion, even if their particles are far from each other, so
  the neighbor list hardly helps in dna47bp-x8 and -x64.
- The flexible local angles and dihedrals are 43 forces, one for each type of amino acid.

### Rounding errors on the GPU

Differences in single precision from the Reference platform, which uses double precision. Forces
are relative to the RMS force, energies are relative to the energy of each term. The last column is
the RMS difference between the forces in a running simulation and those of a new context.

| system | force median | force RMS | force max | energy RMS | energy max | neighbor list after MD |
|---|---:|---:|---:|---:|---:|---:|
| nucleosome-x1 | 1.2e-06 | 1.8e-05 | 6.1e-04 | 4.6e-06 | 3.8e-05 | 0 |
| nucleosome-x4 | 1.6e-06 | 3.8e-05 | 2.1e-03 | 1.7e-05 | 1.5e-04 | 0 |
| nucleosome-x18 | 2.0e-06 | 6.2e-05 | 2.1e-03 | 7.4e-05 | 6.8e-04 | 0 |
| dna47bp-x1 | 9.2e-07 | 5.9e-06 | 6.1e-05 | 5.4e-06 | 3.6e-05 | 0 |
| dna47bp-x8 | 1.3e-06 | 2.6e-05 | 1.6e-03 | 4.2e-05 | 2.8e-04 | 0 |
| dna47bp-x64 | 1.5e-06 | 4.3e-05 | 2.5e-03 | 3.4e-04 | 2.3e-03 | 0 |
| fus-x100 | 3.9e-07 | 2.1e-05 | 1.6e-03 | 5.8e-06 | 2.2e-05 | 8.5e-06 |
| popc-128 | 5.3e-07 | 2.6e-06 | 5.0e-05 | 5.0e-05 | 2.8e-04 | 1.7e-06 |
| sh3 | 1.6e-06 | 4.9e-06 | 2.9e-05 | 3.6e-07 | 1.5e-06 | 0 |

The errors are the same in mixed precision, because forces are calculated in single precision there
too.
