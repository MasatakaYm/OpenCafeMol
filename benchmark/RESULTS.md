# Results

Speed and accuracy of OpenCafeMol on a GPU, before and after the changes to make it faster.
[README.md](README.md) describes the systems and how they are measured.

All results are from an NVIDIA GeForce RTX 5090 (driver 610.88) with an AMD Ryzen 9 9950X3D on
WSL2, with OpenMM 8.2.0, the CUDA platform and single precision, if not stated otherwise. Times
are medians, with the interquartile range in parentheses. On WSL2, it takes about 6 µs to launch a
kernel. This is shorter on native Linux, so changes that reduce the number of kernels can gain
less there.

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
