# Methods

How OpenCafeMol became faster on a GPU: what was slow, what was changed, and what each change
gained. [RESULTS.md](RESULTS.md) has all measurements, and [README.md](README.md) describes the
systems and how they are measured. Times are from an RTX 5090 on WSL2 with OpenMM 8.2.0.

A step is now 3.1 to 6.3 times as fast as before in systems with DNA, and 1.3 to 1.4 times in a small
protein and a lipid membrane. The largest systems start in 9 and 20 s instead of more than 7 minutes.
Input files work as before, the energy file has the same columns, and energies and forces are the same
except for rounding errors.

| change | gain, for example | commit |
|---|---|---|
| **time per step [µs]** | | |
| [One force for base pairs and cross stacking](#one-force-for-base-pairs-and-cross-stacking) | nucleosome-x1 337.2 → 98.6, dna47bp-x1 268.5 → 65.0 | `76682c3` |
| [Direct calculation or neighbor list](#direct-calculation-or-neighbor-list) | nucleosome-x18 843.4 → 282.4, dna47bp-x8 178.2 → 63.8 | `93455db`, `dc04933` |
| [Complementary bases in the formula of excluded volume](#complementary-bases-in-the-formula-of-excluded-volume) | dna47bp-x64 697.4 → 493.9 | `5a62626` |
| [One force for all types of flexible local angles and dihedrals](#one-force-for-all-types-of-flexible-local-angles-and-dihedrals) | nucleosome-x1 376.3 → 337.1, sh3 55.3 → 43.5 | `0efb6ea`, `693a1ad` |
| [Constants in the formulas](#smaller-changes-to-the-formulas) | nucleosome-x1 100.7 → 92.9 | `5254882` |
| [Angle of PDNS from distances](#smaller-changes-to-the-formulas) | nucleosome-x18 284 → 273 | `5686d59` |
| [Shorter cutoff of 3SPN2 excluded volume](#smaller-changes-to-the-formulas) | nucleosome-x18 282.4 → 272.9 | `1a29e9b` |
| **start-up [s]** | | |
| [Build with optimization by default](#start-up) | nucleosome-x1 11.9 → 4.2, fus-x100 24.7 → 3.8 | `9148ea3` |
| [Look up ignored pairs in a set](#start-up) | nucleosome-x18 289.7 → 24.4, dna47bp-x64 370.7 → 10.0 | `7d5b59a` |
| **writing energies and a PDB frame [ms]** | | |
| [Write PDB frames at once](#output) | nucleosome-x18 32.5 → 14.9 | `e46d417` |

The numbers compare the versions just before and just after each change. Those of PDNS compare the final
version with and without the change, because the gain was too small to see before the nonbonded forces
became faster.

## How OpenMM calculates forces

OpenCafeMol has no GPU code of its own. It describes a force field to OpenMM by formulas and lists of
particles, and OpenMM generates the programs for the GPU, which are called kernels. There are several
ways to describe the same force field, and some are much faster than others. All changes to the time
per step are of this kind. They follow from these properties of OpenMM, which were checked in its
source code (8.2.0):

- **Kernels run one after another, and each takes time to launch**, about 6 µs on WSL2. Many small
  kernels also leave most of the GPU idle.
- **Bonded forces** (bonds, angles and dihedrals) are in one kernel, but this kernel also calculates
  one force after another. Only the terms of the same force are calculated at the same time.
- **Each `CustomHbondForce` has its own kernel**, and a second one in larger systems. 3SPN2 base pairs,
  cross stacking and the protein-DNA contacts (PDNS) are forces of this type.
- **All `CustomNonbondedForce`s without interaction groups share one kernel.** With more than 2,000
  particles, it uses a neighbor list, which takes five more kernels in each step. These forces must
  have the same exclusions, which are the pairs of particles that do not interact. OpenMM calculates
  the pairs in tiles of 32 x 32 particles. A tile that has an exclusion is calculated in every step,
  even if its particles are far from each other.
- **Each `CustomNonbondedForce` with interaction groups has its own kernel.** The groups restrict a
  force to pairs between two sets of particles. OpenCafeMol uses them for `ignore.group`, and when some
  particles do not take part in a force. The kernel checks all pairs of the sets in each step. It can
  use a neighbor list only if the system also has a force without interaction groups.

## Where the time went

RESULTS.md has the time of each kind of energy term [before](RESULTS.md#where-the-time-goes) and
[after](RESULTS.md#where-the-time-goes-now) the changes. Before them, `run.py --per-term` showed four
large costs:

- Base pairs and cross stacking took 259 of 380 µs in nucleosome-x1, and 353 of 700 µs in dna47bp-x64.
- The nonbonded forces took 751 of 1283 µs in nucleosome-x18.
- The excluded volume of 3SPN2 took 316 of 700 µs in dna47bp-x64.
- Flexible local angles and dihedrals took 39 of 380 µs in nucleosome-x1, and 22 of 56 µs in sh3.

This is how the OpenMM forces and the kernels of nucleosome-x1 changed:

| | forces before | kernels per step before | forces now | kernels per step now |
|---|---:|---:|---:|---:|
| bonded forces | 53 | 1 | 13 | 1 |
| base pairs and cross stacking | 10 | 10 | 1 | 1 |
| PDNS | 1 | 1 | 1 | 1 |
| nonbonded forces | 4 | 4 | 4 | 1 |
| integration and others | | 4.3 | | 4.3 |
| total | 68 | 20.3 | 19 | 8.3 |

fus-x100 is as fast as before. Its two Lennard-Jones forces already shared a neighbor list, and its
Debye-Hückel force has few pairs. It has none of the other forces in this document.

## One force for base pairs and cross stacking

**Before.** Base pairs were two `CustomHbondForce`s, for A-T and G-C. Cross stacking was eight, for A-T,
T-A, G-C and C-G in two directions. On average, each of these ten forces took 23 µs even in a single
duplex of 47 bp, and 39 µs in nucleosome-x18.

**Now.** [ThreeSPN2BasePairCrossStackingForceFieldGenerator](../src/forcefield/ThreeSPN2BasePairCrossStackingForceFieldGenerator.cpp)
makes one force that calculates both, for all kinds of bases.

- Every nucleotide is in the list of donors (base, sugar and the base of the next nucleotide) and in
  the list of acceptors (base, sugar and the base of the previous nucleotide). So the force checks
  294 x 294 pairs in nucleosome-x1 instead of ten times 60 x 60 to 87 x 87, but in one kernel.
- The base pair and both directions of cross stacking depend on the same two angles and the same
  dihedral angle. The formula calculates them only once.
- The formula decides whether two nucleotides interact. It multiplies the energy by

  ```
  delta(dbase + abase) * step(abs(dindex - aindex) - ignore_within - 0.5)
  ```

  A, T, G and C have the numbers 1, -1, 2 and -2, so the first factor is zero unless the bases are
  complementary. The second one is zero for the neighbors that the input file ignores, because
  `dindex` and `aindex` are running numbers of the nucleotides. The only exclusions left are pairs of
  nucleotides that share a particle, for which the angles are not defined.
- `order_for_gpu()` reverses every second strand in the lists. OpenMM takes the i-th donor and the
  (i + n)-th acceptor for 32 values of i at once, and skips the formula only if all of these pairs are
  beyond the cutoff. The strands of a duplex are antiparallel. If one of them is reversed, the pairs
  that are close to each other have similar n, and OpenMM skips more of the others.
- The energy file still has the six terms. A global parameter of the force selects one of them, or all
  of them during the simulation. [EnergyTerm.hpp](../src/EnergyTerm.hpp) sets it when the energies are
  written (`b403271`).

`read_toml_3spn2_base_pair_cross_stacking_ff_generator()` decides whether this force can be used. The
ten forces remain for other input files, for example with only base pairs, or with different nucleotides
or ignored neighbors for base pairs and cross stacking.

**Gain.** Base pairs and cross stacking take 19 instead of 259 µs in nucleosome-x1, and 36 instead of
353 µs in dna47bp-x64. The order of the strands is a part of this: without it, nucleosome-x1 would have
taken 112 instead of 100 µs per step.

A limit is also gone. OpenMM allows only four exclusions per donor on a GPU, so nucleosome_1kx5.toml
stopped with an error if `ignore.particles_within.nucleotide` was 3 for these forces. It runs now.

## Direct calculation or neighbor list

**Before.** All four nonbonded forces of a nucleosome have interaction groups, so there was no neighbor
list. In nucleosome-x18, their kernels checked 633 million pairs in each step. In dna47bp-x8, on the
other hand, OpenMM used a neighbor list, although it is faster to check all pairs of 2,240 particles.

**Now.** `rewrite_nonbonded_forces()` in [NonbondedMethod.cpp](../src/NonbondedMethod.cpp) changes the
forces after the generators have made them, so that OpenMM uses one of two methods.

With the **neighbor list**, all forces share one kernel. For this, they must have the same exclusions
and no interaction groups.

- Interaction groups become a factor in the formula. Particles that are in the same sets form a class,
  and a table has the factor for each pair of classes, which is zero if they do not interact. An energy
  `E` becomes

  ```
  select(pair_weight, pair_weight*(E), 0); pair_weight = weight_table(particle_class1, particle_class2)
  ```

  The `select` is necessary because particles that do not take part have NaN as parameters.
- Every force gets the exclusions of all forces. The pairs that a force did not exclude before are
  calculated by a `CustomBondForce` with the same formula and cutoff. These are only 5,220 pairs in
  nucleosome-x18.

In the **direct calculation**, each force has its own kernel that checks all pairs. A force without
interaction groups gets one that consists of all particles.

`nonbonded = "auto"` is the default. It takes the first of these rules that applies:

| system | method | benchmark systems |
|---|---|---|
| on the CPU platform | neighbor list | |
| up to 2,000 particles | one kernel for all forces. OpenMM 8.1 and later make no list for so few particles | nucleosome-x1, dna47bp-x1, popc-128, sh3 |
| less than 80 million pairs in all forces | direct | nucleosome-x4, dna47bp-x8 |
| less than 10 million pairs in forces with interaction groups | the forces stay as they are | fus-x100 |
| all others | neighbor list | nucleosome-x18, dna47bp-x64 |

The limits come from [measurements of systems of 2,000 to 22,000 particles](RESULTS.md#direct-calculation-or-neighbor-list).
There are two restrictions. In a periodic system, forces of all particles never get an interaction
group, because OpenMM moves molecules back into the box only if there is a force without one. Forces of
the same energy term must have the same cutoff to share a kernel. Otherwise, OpenCafeMol prints a
warning and leaves all nonbonded forces as they are.

**Gain.** nucleosome-x18 takes 282.4 instead of 843.4 µs per step with the neighbor list, and dna47bp-x8
63.8 instead of 178.2 µs without it. Small systems gain from the shared kernel: nucleosome-x1 takes 80.6
instead of 92.9 µs, and popc-128 63.6 instead of 86.1 µs. Models with DNA now also run on the CPU
platform, which does not accept forces with different exclusions.

## Complementary bases in the formula of excluded volume

**Before.** Complementary bases have no excluded volume in 3SPN2, because the base pair potential has the
repulsion between them. All of these pairs in the system were exclusions, even those of different
molecules. dna47bp-x64 had 4.6 million exclusions, and each of its 157,080 tiles had at least one. So
OpenMM calculated all tiles in each step, and the neighbor list was of no use.

**Now.** The formula in [ThreeSPN2ExcludedVolumeForceFieldGenerator.cpp](../src/forcefield/ThreeSPN2ExcludedVolumeForceFieldGenerator.cpp)
checks the bases:

```
step(sigma - r) * select(is_complement, 0, epsilon*((sigma/r)^12 - 2*(sigma/r)^6) + epsilon);
is_complement = delta(base1 + base2)
```

The numbers of the bases are the same as above. Phosphates and sugars have 4, so no sum with them is
zero. Only neighbors in the same strand are exclusions now, and 1,104 tiles have one.

**Gain.** dna47bp-x64 takes 493.9 instead of 697.4 µs per step. nucleosome-x18 also needs this change for
its neighbor list, because all forces there get the exclusions of this one. 3,702 tiles have one now. It
would be more than 131,000 otherwise.

## One force for all types of flexible local angles and dihedrals

**Before.** AICG2+ has different potentials for 20 types of angles and 23 types of dihedrals. Each type
was a force of its own, so OpenMM calculated 43 forces one after another. Some of them had only a few
terms or none at all.

**Now.** There is one force for the angles and one for the dihedrals. What differs between the types
became parameters of each term.

- [FlexibleLocalDihedralForceFieldGenerator.cpp](../src/forcefield/FlexibleLocalDihedralForceFieldGenerator.cpp):
  the Fourier coefficients and the minimum of the energy are parameters of each dihedral.
- [FlexibleLocalAngleForceFieldGenerator.cpp](../src/forcefield/FlexibleLocalAngleForceFieldGenerator.cpp):
  the spline tables of the 20 types are the rows of one table, `spline(theta, type)`. It is a
  `Continuous2DFunction`, which gives the same cubic spline on each row as the separate tables did.

Some dihedrals have two of these potentials, for example GLY-PRO. They were calculated with both before,
and still are. OpenCafeMol now warns about types without parameters instead of ignoring them silently.

**Gain.** These terms take 2 instead of 39 µs in nucleosome-x1, and 1 instead of 22 µs in sh3. sh3 also
starts in 1.3 instead of 2.2 s, because OpenMM has less to compile.

## Smaller changes to the formulas

**Constants.** The strength of excluded volume and the Debye length, for example, were global parameters.
A kernel reads them from the memory of the GPU for each pair of particles. They never change, so
[ExcludedVolumeForceFieldGenerator.cpp](../src/forcefield/ExcludedVolumeForceFieldGenerator.cpp) and
[DebyeHuckelForceFieldGenerator.cpp](../src/forcefield/DebyeHuckelForceFieldGenerator.cpp) now write
their values in the formulas, with 17 digits to keep them exact.

**Angle of PDNS.** The potential depends on the angle between two vectors: from the previous to the next
residue (d1 → d3), and from the residue to the phosphate (d2 → a1). It was calculated from two angles and
a dihedral angle. [ProteinDNANonSpecificForceFieldGenerator.cpp](../src/forcefield/ProteinDNANonSpecificForceFieldGenerator.cpp)
now uses distances between the four particles, which give the same cosine with less work:

```
(distance(d1, a1)^2 + distance(d2, d3)^2 - distance(d1, d2)^2 - distance(d3, a1)^2)
    / (2 * distance(d1, d3) * distance(d2, a1))
```

**Shorter cutoff of 3SPN2 excluded volume.** The energy is zero beyond sigma, which is at most 0.71 nm,
but the cutoff was 2.84 nm. It is 0.71 nm now. nucleosome-x18 gained 3 %, and the other systems changed
by about 2 % or less.

## Start-up

This is the start-up time of nucleosome-x18 in seconds. Each version includes the changes before it.

| | before | build with optimization | look up in a set | final version |
|---|---:|---:|---:|---:|
| read the input file | 153.5 | 17.2 | 17.3 | 17.2 |
| make the forces | 282.6 | 268.9 | 1.1 | 0.8 |
| start OpenMM and compile the kernels | 9.8 | 9.7 | 6.1 | 1.9 |
| total | 445.9 | 295.8 | 24.4 | 19.9 |

- **Build with optimization by default.** Without `CMAKE_BUILD_TYPE`, toml11 and fmt were compiled
  without optimization. [CMakeLists.txt](../CMakeLists.txt) now sets it to `Release` if it is not given.
- **Look up ignored pairs in a set.** For each donor and acceptor of base pairs and cross stacking,
  the code searched the whole list of ignored pairs. The time grew with the cube of the number of
  bases. Now it looks them up in a `std::set`. This is only for the ten separate forces. The one force
  for all of them does not need such a list.

## Output

`PDBObserver` in [Observer.cpp](../src/Observer.cpp) wrote each line of a PDB file separately. Now it
formats a whole frame in memory and writes it once. The files are byte-identical. A frame of 33,480
particles takes 9 instead of 26 ms. With `save_step = 1000`, nucleosome-x18 spends 5.3 % of the time on
output instead of 10.8 %.

## How the changes were checked

- **Before the first change**, the old version wrote the energies and forces of ten models to
  [test/golden](../test/golden), each in four or five structures: the initial one, and perturbed,
  compressed or expanded ones. [test_numerics.cpp](../test/test_numerics.cpp) compares them with the
  current version in double precision, within 1e-8, and with each setting of `nonbonded`. CI runs this
  test, too.
- **Other tests** compare the new ways with the old ones directly: the one force for base pairs and
  cross stacking with the ten forces (within 1e-10), and both methods for nonbonded forces with the
  original forces (within 1e-12, [test_nonbonded_method.cpp](../test/test_nonbonded_method.cpp)).
  Another one checks that the forces are the gradient of the energy.
- **After each change**, all tests had to pass with OpenMM 8.0.0, 8.2.0 and 8.3.1, and `run.py` measured
  the speed by turns with the version before all changes. Ideas that gained nothing, or made other
  systems slower, were [dropped](RESULTS.md#changes-that-were-not-adopted).
- **On the GPU**, `run.py --check-accuracy` compared the rounding errors and looked for pairs missing in
  the neighbor list, and `run.py --check-dynamics` compared the energy drift and the mean energies of
  MD runs. Both use [opencm_perf.cpp](../tools/opencm_perf.cpp), which makes the forces in the same way
  as `open_cafemol`.

In double precision, the largest difference from the old version is 6.3e-14 of the RMS force, and 2.7e-14
of an energy term. Rounding errors on the GPU are the same as before, and the MD runs agree within their
statistical errors. See [Accuracy](RESULTS.md#accuracy).

## Limits

- The limit of 80 million pairs is for an RTX 5090. On a slower GPU, the neighbor list is probably
  faster for smaller systems, too. Try `nonbonded = "neighborlist"` and `"direct"`.
- It takes less time to launch a kernel on native Linux than on WSL2, so changes that save kernels can
  gain less there.
- All measurements start from the structure in the input file, and copies are placed 180 Å apart. Dense
  systems were not measured.
