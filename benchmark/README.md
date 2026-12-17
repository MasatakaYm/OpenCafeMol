# Benchmark

Scripts to compare two builds of OpenCafeMol: how fast they are, and whether they give the same
energies and forces. They use `opencm_perf`, which is built with OpenCafeMol in
`build/tools/`, and need Python 3.11 or later with NumPy and SciPy.

[METHODS.md](METHODS.md) explains earlier changes that made OpenCafeMol faster on a GPU, and
[RESULTS.md](RESULTS.md) has their results.

Build the version before your change in another directory, and give both programs to `run.py`.

```bash
# speed
python3 benchmark/run.py --baseline OLD/build/tools/opencm_perf --candidate build/tools/opencm_perf \
    --out benchmark/results/my-change.json
# energies and forces at fixed structures
python3 benchmark/run.py --baseline ... --candidate ... --check-accuracy
# drift of the total energy and mean energies in MD
python3 benchmark/run.py --baseline ... --candidate ... --check-dynamics
# table of one result, or the history of several results
python3 benchmark/compare.py benchmark/results/*.json
```

Use `--systems` to choose systems. The large ones take long, mostly to start.

| system | particles | content |
|---|---:|---|
| `nucleosome-x1`, `-x4`, `-x18` | 1,860 / 7,440 / 33,480 | protein and DNA (AICG2+, 3SPN2C, PDNS) |
| `dna47bp-x1`, `-x8`, `-x64` | 280 / 2,240 / 17,920 | 47 bp duplexes (3SPN2C) |
| `fus-x100` | 16,300 | disordered proteins (HPS), periodic |
| `popc-128` | 640 | lipid membrane (iSoLF), periodic |
| `sh3` | 56 | small protein (AICG2+) |

`make_system.py` makes the systems with several copies from the input file of one copy.

## Speed

A run minimizes the energy if the input file says so, skips the first 2,000 steps, then measures
1 second of MD 5 times without output. The two programs run by turns. A difference counts if it is
over 3 % and over twice the interquartile range. Do not use the GPU for anything else during the
measurement.

The start-up time is the time until the first energies and forces, including compilation of
kernels.

- `--per-term` also measures how much time each energy term adds to a step. Show it by
  `compare.py --per-term`.
- `--count-launches` also counts the kernels that a step launches on an NVIDIA GPU. This needs
  `nsys` of NVIDIA Nsight Systems. Launches take most of the time in small systems, above all on
  WSL2.

## Accuracy

`--check-accuracy` uses the initial structure, perturbed, compressed and expanded ones,
and four from MD.

| test | passes if |
|---|---|
| same as baseline | energies of all terms and all forces agree within 1e-8 on the Reference platform, which uses double precision |
| error of CUDA single / mixed | the difference from the Reference platform is at most 1.2 times that of the baseline (median and RMS of forces, RMS of energies) |
| neighbor list after MD | forces in a running simulation agree with those of a new context, within the error above |

`--check-dynamics` runs MD with several seeds. The means over the seeds are compared by Welch's
t-test. The limit of the p-value is corrected for the number of tested quantities, so that
equivalent programs fail in about 1 % of the checks or less. Trajectories are not compared, because
rounding errors make them diverge in any case.
