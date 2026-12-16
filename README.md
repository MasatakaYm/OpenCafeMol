# OpenCafeMol

![Build Status](https://github.com/yutakasi634/OpenCafeMol/actions/workflows/main.yml/badge.svg)

## Requirement
- OpenMM
- C++17
- CMake 3.10

## Build
Since OpenCafeMol manages depending library via git submodule, clone this repo using git and do not download zip or release-tarball. It will cause compilation error.

```sh
$ git clone --recurse-submodules https://github.com/yutakasi634/OpenCafeMol.git
$ cd OpenCafeMol
$ mkdir build
$ cd build
$ cmake ..
$ make
```
After this, you will find an excutable binary in `bin` directory.  
If your OpenMM is not installed under `/usr` or `/usr/local`, you need to specify the install directory like `cmake .. -DOPENMM_ROOT=<your/openmm/installed/path>` in cmake step.

## Example
Example input files is in the sample directory. You can run this with the command below.
```sh
$ ./bin/open_cafemol sample/toml_input/sh3_AICG2+.toml # run simulation using toml interface
$ ./bin/open_cafemol sample/genesis_input/1SRL_cg.inp  # run simulation using genesis interface
```
The result files will be generated in output directory.

## Speed of nonbonded forces
OpenCafeMol finds the pairs of particles that interact through nonbonded forces in one of two ways. Both give the same energies and forces, but which one is faster depends on the number of particles and on your GPU. By default, OpenCafeMol chooses by the number of pairs on a GPU, and always uses `"neighborlist"` on the CPU platform. To try the other one, write `nonbonded` in the `[simulator]` table of the toml input file.
```toml
[simulator]
nonbonded = "auto" # "auto" (default), "direct" or "neighborlist"
```
- `"direct"` checks all pairs in each step. This is usually faster for fewer than about 10,000 particles.
- `"neighborlist"` keeps a list of the pairs that are close to each other. This is usually faster for larger systems.

In a periodic system, interactions among all particles use a neighbor list in both cases.
