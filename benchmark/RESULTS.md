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
| nucleosome-x1 | 1,860 | 375.5 (0.7) | 79.4 (1.4) | 4.7x | 20.3 → 8.3 | 11.9 → 2.6 |
| nucleosome-x4 | 7,440 | 425.2 (0.7) | 136.8 (0.6) | 3.1x | 20.3 → 12.3 | 41.0 → 5.6 |
| nucleosome-x18 | 33,480 | 1282 (0.4) | 272.9 (0.1) | 4.7x | 31.3 → 15.3 | 445.9 → 19.9 |
| dna47bp-x1 | 280 | 267.5 (0.7) | 55.3 (2.1) | 4.8x | 17.3 → 7.3 | 3.0 → 1.6 |
| dna47bp-x8 | 2,240 | 399.7 (2.5) | 63.1 (1.2) | 6.3x | 24.3 → 8.3 | 10.7 → 2.1 |
| dna47bp-x64 | 17,920 | 697.9 (0.2) | 175.2 (1.0) | 4.0x | 34.3 → 13.3 | 436.7 → 8.8 |
| fus-x100 | 16,300 | 156.2 (1.0) | 154.8 (2.6) | 1.0x | 14.2 → 14.2 | 24.7 → 3.9 |
| popc-128 | 640 | 86.4 (1.4) | 63.6 (1.0) | 1.4x | 9.9 → 6.6 | 2.3 → 1.4 |
| sh3 | 56 | 55.3 (0.4) | 43.9 (0.8) | 1.3x | 6.2 → 6.2 | 2.5 → 1.3 |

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
| write constants in the formulas of excluded volume and Debye-Hückel | 92.9 | 138.5 | 843.4 | 63.0 | 178.2 | 192.4 | 154.8 | 86.1 | 43.8 |
| choose how to calculate nonbonded forces | 80.6 | 137.3 | 282.4 | 55.0 | 63.8 | 171.7 | 157.0 | 63.6 | 43.7 |
| shorten the cutoff of 3SPN2 excluded volume | 79.4 | 136.8 | 272.9 | 55.3 | 63.1 | 175.2 | 154.8 | 63.6 | 43.9 |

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
| write constants in the formulas of excluded volume and Debye-Hückel | 2.5 | 5.6 | 23.7 | 1.6 | 2.4 | 9.0 | 3.9 | 1.4 | 1.3 |
| choose how to calculate nonbonded forces | 2.6 | 5.6 | 19.9 | 1.6 | 2.1 | 8.9 | 3.9 | 1.4 | 1.3 |
| shorten the cutoff of 3SPN2 excluded volume | 2.6 | 5.6 | 19.9 | 1.6 | 2.1 | 8.8 | 3.9 | 1.4 | 1.3 |

All versions were measured by turns, with the same input files. The raw data is in [1-bonded-and-exclusions.json](results/1-bonded-and-exclusions.json), [2-merge-bp-cs.json](results/2-merge-bp-cs.json) and [3-neighbor-list.json](results/3-neighbor-list.json).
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
  angles and a dihedral angle before. With the faster nonbonded forces below,
  nucleosome-x18 takes 273 µs/step instead of 284.
- **Write constants in the formulas.** OpenMM reads global parameters from memory for each pair of
  particles. These never change.
- **Choose how to calculate nonbonded forces.** Forces with interaction groups checked all pairs of
  particles in each step, however large the system is. See
  [Direct calculation or neighbor list](#direct-calculation-or-neighbor-list).
- **Shorten the cutoff of 3SPN2 excluded volume.** Its energy and force are zero beyond sigma, but the
  cutoff was at four times the largest sigma.

## Where the time goes now

Time in µs that each kind of energy term adds to a step after all changes, as in
[the table for the old version](#where-the-time-goes).

| | nucleosome-x1 | -x4 | -x18 | dna47bp-x1 | -x8 | -x64 | fus-x100 | popc-128 | sh3 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| integration without forces | 29 | 28 | 32 | 28 | 28 | 30 | 30 | 29 | 28 |
| base pairs and cross stacking | 19 | 31 | 33 | 11 | 9 | 36 |  |  |  |
| protein-DNA contacts (PDNS) | 19 | 19 | 29 |  |  |  |  |  |  |
| excluded volume of 3SPN2 | 1 | 19 | 0 | -2 | 13 | -1 |  |  |  |
| excluded volume | 2 | 23 | 3 |  |  |  |  |  | 8 |
| Debye-Hückel | 5 | 23 | 50 | 1 | 11 | -6 | 10 |  |  |
| flexible local angles and dihedrals | 2 | -2 | -3 |  |  |  |  |  | 1 |
| Lennard-Jones, WCA and iSoLF |  |  |  |  |  |  | -4 | 4 |  |
| all other terms | 15 | 4 | -7 | 6 | 5 | 7 | 6 | 1 | 2 |
| total | 81 | 136 | 271 | 56 | 64 | 177 | 152 | 47 | 44 |

In large systems, the forces that share the neighbor list take most of the time, about 180 µs in
nucleosome-x18 and 110 µs in dna47bp-x64. The table shows only what each of them adds to the others.
Differences of a few µs are not significant, and that is why some are negative.

## Direct calculation or neighbor list

OpenMM calculates a `CustomNonbondedForce` with interaction groups by its own kernel, which checks
all pairs of particles in each step ("direct"). Forces without interaction groups share one kernel with
a neighbor list, but they must have the same exclusions. OpenCafeMol can rewrite its forces to use
either of them. This table has the time per step in µs for systems between those above. "Pairs" is
the number of pairs that the direct calculation checks, in all nonbonded forces together.

| copies | particles | million pairs | direct | neighbor list |
|---|---:|---:|---:|---:|
| sh3 x48 | 2,688 | 3.6 | **44.6** | 131.9 |
| sh3 x125 | 7,000 | 24.5 | **49.8** | 132.3 |
| sh3 x180 | 10,080 | 50.8 | **72.8** | 133.5 |
| sh3 x294 | 16,464 | 135.5 | 143.4 | **134.9** |
| dna47bp x8 | 2,240 | 2.8 | **64.1** | 160.8 |
| dna47bp x27 | 7,560 | 31.7 | **102.6** | 165.3 |
| dna47bp x36 | 10,080 | 56.3 | **130.2** | 168.3 |
| dna47bp x48 | 13,440 | 100.0 | 174.0 | **171.4** |
| nucleosome x2 | 3,720 | 7.8 | **100.7** | 169.2 |
| nucleosome x4 | 7,440 | 31.3 | **137.2** | 182.4 |
| nucleosome x6 | 11,160 | 70.4 | **180.9** | 198.5 |
| nucleosome x8 | 14,880 | 125.1 | 245.0 | **218.2** |
| nucleosome x9 | 16,740 | 158.3 | 284.3 | **220.9** |
| nucleosome x12 | 22,320 | 281.5 | 460.0 | **244.4** |

Bold numbers are for the method that `nonbonded = "auto"` chooses: the neighbor list from 80 million pairs
on. The time of the direct calculation depends on the speed of the GPU, so this limit is for an RTX 5090.
On a slower GPU, the neighbor list is probably faster from a smaller size on. Try both, and set
`nonbonded` in the input file.

There are four exceptions:

- In systems of 2000 particles or less, all forces share one kernel. OpenMM does not make a neighbor list
  for so few particles.
- If the forces with interaction groups have less than 10 million pairs in a larger system, they stay
  separate from the neighbor list of the others. This makes fus-x100 take 159 µs/step instead of 163.
- In a periodic system, forces of all particles always use the neighbor list, because OpenMM moves
  molecules back into the box only with such a force. Otherwise, coordinates would grow in a long run
  and lose precision.
- On the CPU platform, all forces always use the neighbor list. The speed is the same as before or up to
  10 % better, for example 6.7 instead of 7.2 ms/step in sh3. nucleosome-x1 and dna47bp-x1 could not run
  there before, because this platform does not accept forces with different exclusions. They take 128 and
  35 ms/step now.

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
- **One force for all nonbonded terms.** popc-128 takes 57 instead of 64, but nucleosome-x1 is not faster,
  and nucleosome-x4 takes 182 instead of 145. Writing the energy of each term would also need more
  calculations.
- **A neighbor list for excluded volume only**, with a shorter cutoff, and direct calculation of
  Debye-Hückel. nucleosome-x18 takes 278 instead of 283, but dna47bp-x64 200 instead of 176.
- **Direct calculation without cutoff.** dna47bp-x8 takes 59 instead of 66, but nucleosome-x4 245 instead
  of 146.
- **Direct calculation for forces of all particles in periodic systems.** Systems of a few thousand
  particles would be faster, as in the table above. But OpenMM would no longer move molecules back into the
  box. Their coordinates would grow in a long run and lose precision.

## Output

Time in ms to write the energies and one frame. The share of the simulation at `save_step = 1000` is in
parentheses.

| | nucleosome-x1 | nucleosome-x18 | dna47bp-x1 | fus-x100 |
|---|---:|---:|---:|---:|
| PDB, before | 5.3 (6.1 %) | 32.5 (10.8 %) | 3.3 (5.5 %) | 15.1 (8.8 %) |
| PDB, after | 4.2 (5.0 %) | 14.9 (5.3 %) | 3.1 (5.3 %) | 7.0 (4.3 %) |
| DCD | 3.8 (4.6 %) | 7.3 (2.7 %) | 3.1 (5.3 %) | 2.5 (1.6 %) |

"Before" is the version after all changes to the forces. It wrote each line of a PDB file separately.
Now, OpenCafeMol writes a frame at once, and the files are the same as before.

In small systems, most of the remaining time is for the energies. OpenMM calculates them one by one, and
each takes about 0.2 ms in nucleosome-x1, however cheap the term is.

## OpenMM 8.3.1

The same measurement with OpenMM 8.3.1, where `run.py --check-accuracy` passes, too:

| system | before [µs/step] | after [µs/step] | speed-up | start-up [s] |
|---|---:|---:|---:|---:|
| nucleosome-x1 | 375.2 (1.2) | 79.1 (1.0) | 4.7x | 11.8 → 2.7 |
| nucleosome-x4 | 420.9 (4.6) | 138.1 (0.8) | 3.0x | 39.9 → 5.5 |
| nucleosome-x18 | 1271 (0.8) | 271.6 (0.6) | 4.7x | 444.6 → 19.8 |
| dna47bp-x1 | 268.0 (0.4) | 55.3 (1.4) | 4.8x | 3.0 → 1.6 |
| dna47bp-x8 | 400.4 (0.9) | 63.4 (1.0) | 6.3x | 10.5 → 2.1 |
| dna47bp-x64 | 697.6 (0.3) | 174.8 (1.0) | 4.0x | 443.0 → 8.8 |
| fus-x100 | 156.7 (0.1) | 155.1 (1.2) | 1.0x | 24.2 → 3.8 |
| popc-128 | 88.4 (1.4) | 66.4 (1.5) | 1.3x | 2.3 → 1.4 |
| sh3 | 55.6 (0.4) | 44.2 (0.4) | 1.3x | 2.5 → 1.3 |

## Accuracy

### Energies and forces

`run.py --check-accuracy` passes for all systems. "Double precision" is the largest difference from the
version before the changes on the Reference platform, relative to the RMS force and to the energy of each
term. "Single precision" is the error on the GPU before and after the changes, as in the
[table below](#rounding-errors-on-the-gpu). "Neighbor list after MD" is the RMS difference between the
forces of a running simulation and those of a new one at the same coordinates. Pairs that are missing in
the neighbor list would appear there.

| system | double precision: force | energy | single precision: force RMS | energy RMS | neighbor list after MD |
|---|---:|---:|---:|---:|---:|
| nucleosome-x1 | 8.3e-15 | 2.7e-14 | 1.8e-05 → 1.8e-05 | 4.6e-06 → 4.6e-06 | 0 |
| nucleosome-x4 | 8.9e-15 | 4.6e-15 | 3.8e-05 → 3.8e-05 | 1.7e-05 → 1.7e-05 | 0 |
| nucleosome-x18 | 6.3e-14 | 2.0e-14 | 6.2e-05 → 6.2e-05 | 7.4e-05 → 7.4e-05 | 0 |
| dna47bp-x1 | 1.0e-15 | 3.7e-15 | 5.9e-06 → 5.9e-06 | 5.4e-06 → 5.4e-06 | 0 |
| dna47bp-x8 | 3.5e-15 | 1.8e-15 | 2.6e-05 → 2.6e-05 | 4.2e-05 → 4.2e-05 | 0 |
| dna47bp-x64 | 6.1e-15 | 6.5e-15 | 4.3e-05 → 4.3e-05 | 3.4e-04 → 3.4e-04 | 0 |
| fus-x100 | 1.4e-15 | 4.0e-16 | 2.1e-05 → 2.1e-05 | 5.8e-06 → 5.8e-06 | 8.5e-06 |
| popc-128 | 7.7e-16 | 9.1e-15 | 2.6e-06 → 2.6e-06 | 5.0e-05 → 5.0e-05 | 1.3e-06 |
| sh3 | 7.2e-16 | 1.1e-15 | 4.9e-06 → 4.9e-06 | 3.6e-07 → 3.6e-07 | 0 |

`open_cafemol` also writes the same files as before for all samples when it runs 100 steps (20 for
FUS_100_HPS) on the Reference platform with the same seeds. The exception is the last digit of a few
velocities in DCD files. The tests in `test/` pass with OpenMM 8.0.0, 8.2.0 and 8.3.1.

### MD on the GPU

`run.py --check-dynamics` passes for all systems. The drift of the total energy without thermostat is in
kJ/mol/ns per particle. It is the mean ± standard error of 10 (6 for nucleosome-x18 and dna47bp-x64)
runs of 50,000 steps. The last column is the smallest p-value of all mean energies with thermostat. The
check fails if a p-value is below 1e-4 (3e-4 for these two systems), which is 0.01 divided by the
number of tests.

| system | drift before | drift after | p | mean energies | smallest p |
|---|---:|---:|---:|---:|---:|
| nucleosome-x1 | 0.046 ± 0.005 | 0.038 ± 0.005 | 0.31 | 20 | 0.092 |
| nucleosome-x4 | 0.040 ± 0.002 | 0.042 ± 0.002 | 0.53 | 20 | 0.13 |
| nucleosome-x18 | 0.042 ± 0.001 | 0.043 ± 0.002 | 0.69 | 20 | 0.12 |
| dna47bp-x1 | 0.08 ± 0.02 | 0.11 ± 0.02 | 0.27 | 13 | 0.23 |
| dna47bp-x8 | 0.095 ± 0.006 | 0.092 ± 0.009 | 0.79 | 13 | 0.013 |
| dna47bp-x64 | 0.094 ± 0.002 | 0.096 ± 0.004 | 0.66 | 13 | 0.12 |
| fus-x100 | -0.0005 ± 0.0002 | -0.0005 ± 0.0002 | 0.92 | 4 | 0.41 |
| popc-128 | -0.3 ± 0.1 | -0.5 ± 0.3 | 0.55 | 4 | 0.72 |
| sh3 | 0.0003 ± 0.0002 | 0.0000 ± 0.0001 | 0.24 | 7 | 0.022 |

### Data

[results/before-after/](results/before-after/) has the numbers behind the two tables above. "Before" is
the version before the changes (`6f2ff0a`), and "after" is the final one (`8bdd31a`).

![Differences between the versions, next to the rounding error of the GPU](results/before-after/comparison.png)

| file | content |
|---|---|
| `energies.csv` | the energy of each term and the total at each structure, of both versions in double precision (Reference platform) and in single precision (CUDA), and the difference after − before |
| `forces.csv` | for each structure, the RMS force, and the RMS and the largest difference of the force on a particle in kJ/mol/nm: after − before in double and in single precision, and the error of single precision of each version, compared with double precision before the changes |
| `md_averages.csv` | the drift of the total energy and the mean energies of the [MD runs](#md-on-the-gpu), with their standard errors and p-values. Means have four significant digits |
| `comparison.png` | the figure above. Differences are relative to the RMS force and to the energy of each term, as in the [table of energies and forces](#energies-and-forces) |

Both versions got the same structures: the initial one, two with random displacements with a standard
deviation of 0.02 and 0.05 nm, one compressed toward its center to 0.9 times its size and displaced by
0.02 nm, one expanded to 2.5 times its size (not in periodic systems), and four from 20,000 steps of MD
with the version before the changes (`frame_0` to `frame_3`). The numbers agree with the table of
energies and forces above, except for the forces of popc-128, whose MD structures were made anew.

- The perturbed and the compressed structures have clashes, so some energies and forces are huge. The
  GPU cannot represent forces above 2^31 kJ/mol/nm. The differences in `forces.csv` leave out the
  particles with such a force, and `particles_left_out` gives their number.
- The MD structures of popc-128 were evaluated in the initial box, not in the box of the NPT run. So
  particles overlap at the boundary in `frame_0`, and its RMS force is 15,000 instead of about
  90 kJ/mol/nm.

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
