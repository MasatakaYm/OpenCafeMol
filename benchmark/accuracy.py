"""Accuracy tests that compare two builds of opencm_perf. Use them through run.py."""

import hashlib
import json
import tomllib

import numpy as np
from scipy import stats

from common import input_file, run

EQUIVALENCE = 1e-8  # tolerance in double precision, relative
ERROR_RATIO = 1.2  # tolerance of the rounding error relative to that of the baseline
FALSE_ALARM = 0.01  # chance that check_dynamics fails although the programs are equivalent
MAX_FORCE = 2.0**31  # kJ/mol/nm. OpenMM sums forces as fixed-point numbers, which end here


# ---------------------------------------------------------------------------
# energies and forces at fixed structures


def evaluate(program, path, frames, options, work_dir):
    """Energies and forces of all structures. Results are kept because some take minutes."""
    key = hashlib.sha256(program.read_bytes())
    for file in (path, frames):
        key.update(file.read_bytes())
    key.update(" ".join(options).encode())
    prefix = work_dir / "eval" / key.hexdigest()[:24]
    prefix.parent.mkdir(exist_ok=True)
    if not prefix.with_suffix(".toml").exists():  # written last
        run([program, "eval", path, "--coords", frames, "--out", prefix, *options])

    snapshots = tomllib.loads(prefix.with_suffix(".toml").read_text())["snapshots"]
    forces = np.fromfile(prefix.with_suffix(".f64")).reshape(len(snapshots), -1, 3)
    return snapshots, forces


def differences(result, reference):
    """Relative differences: median, RMS and max of forces, then RMS and max of energies

    Forces are relative to the RMS force, and energies to their own magnitude. Both are tiny in
    an ideal initial structure. So the scale is at least the RMS force in MD, or 1 kJ/mol.

    The RMS and the max of forces come from clashes in the perturbed structures, where forces
    are huge. The median shows the error of usual forces. Forces that the GPU cannot represent
    are left out.
    """
    (snapshots, forces), (ref_snapshots, ref_forces) = result, reference
    if not (np.isfinite(forces).all() and np.isfinite(ref_forces).all()):
        raise SystemExit("a force is not finite")
    if [s["terms"].keys() for s in snapshots] != [s["terms"].keys() for s in ref_snapshots]:
        raise SystemExit("the programs have different energy terms")

    rms = np.array([s["force_rms"] for s in ref_snapshots])
    in_md = np.array([s["name"].startswith("frame_") for s in ref_snapshots])
    scale = np.maximum(rms, np.median(rms[in_md]))[:, None]
    force = np.linalg.norm(forces - ref_forces, axis=2) / scale
    force = force[abs(ref_forces).max(axis=2) < MAX_FORCE]

    values, ref_values = (np.array([list(s["terms"].values()) for s in x]) for x in (snapshots, ref_snapshots))
    energy = abs(values - ref_values) / np.maximum(abs(ref_values), 1.0)
    return {
        "force median": np.median(force),
        "force RMS": np.sqrt((force**2).mean()),
        "force max": force.max(),
        "energy RMS": np.sqrt((energy**2).mean()),
        "energy max": energy.max(),
    }


def check_structures(programs, args):
    """Compare the programs in double precision, then their errors on the GPU."""
    print("Differences relative to the RMS force, and to the energy of each term\n\n"
          "| system | test | force median | force RMS | force max | energy RMS | energy max | result |\n"
          "|---|---|---:|---:|---:|---:|---:|---|")
    ok = True

    def report(name, test, cells, passed):
        nonlocal ok
        ok = ok and passed
        print(f"| {name} | {test} | {' | '.join(cells)} | {'ok' if passed else 'FAILED'} |", flush=True)

    for name in args.systems:
        path = input_file(name, args.work_dir)
        gpu = ["--platform", args.platform]
        frames = args.work_dir / f"{name}.frames"
        if not frames.exists():
            run([programs["baseline"], "frames", path, "--out", frames, "--count", "4", *gpu])

        def evaluate_both(options):
            return (evaluate(programs[x], path, frames, options, args.work_dir) for x in ("baseline", "candidate"))

        # The Reference platform uses double precision and does not share code with the others.
        # CUDA is not exact enough even in double mode, where it keeps most parameters in single.
        reference, result = evaluate_both(["--platform", "Reference"])
        diff = differences(result, reference)
        report(name, "same as baseline (Reference)", [f"{x:.1e}" for x in diff.values()],
               max(diff.values()) <= EQUIVALENCE)

        # Forces are the same in single and mixed mode. Only the sum of energies differs.
        for precision in ("single", "mixed"):
            base, cand = (differences(x, reference) for x in evaluate_both([*gpu, "--precision", precision]))
            report(name, f"error of {args.platform} {precision}", [f"{base[x]:.1e} → {cand[x]:.1e}" for x in base],
                   all(cand[x] <= ERROR_RATIO * base[x] for x in ("force median", "force RMS", "energy RMS")))

        # Missing pairs in an outdated neighbor list make a difference from a new context.
        out = args.work_dir / "check.json"
        run([programs["candidate"], "check", path, "--out", out, *gpu, "--precision", "single"])
        result = json.loads(out.read_text())
        rms, largest = max(result["rms_force_error"]), max(result["max_force_error"])
        report(name, "neighbor list after MD", ["", f"{rms:.1e}", f"{largest:.1e}", "", ""],
               rms <= ERROR_RATIO * base["force RMS"])
    return ok


# ---------------------------------------------------------------------------
# statistics of MD


def check_dynamics(programs, args):
    """Compare the drift of the total energy in NVE, and the mean energies in NVT.

    Each run gives one value of each quantity. The means over the runs are compared by Welch's
    t-test. Many quantities are tested, so the limit of the p-value is divided by their number.
    """
    values = {}  # (system, quantity) -> [values of baseline, values of candidate]
    for name in args.systems:
        path = input_file(name, args.work_dir)
        for label, program in programs.items():
            # The seeds differ, so that the two sets of runs are independent.
            common = [path, "--platform", args.platform, "--repeat", args.runs, "--steps", args.steps,
                      "--count", "100", "--seed", "1" if label == "baseline" else "1001"]
            out = args.work_dir / "dynamics.json"
            run([program, "nve", *common, "--precision", "mixed", "--out", out])
            drift = json.loads(out.read_text())["drift_kJ_per_mol_ns_particle"]
            run([program, "nvt", *common, "--precision", args.precision, "--out", out])
            energies = json.loads(out.read_text())["mean_energy_kJ_per_mol"]
            for quantity, x in {"NVE drift [kJ/mol/ns/particle]": drift, **energies}.items():
                values.setdefault((name, quantity), []).append(x)

    limit = FALSE_ALARM / len(values)
    print(f"Mean ± standard error of {args.runs} runs. Failed if p < {limit:.1e}.\n\n"
          "| system | quantity | baseline | candidate | p | result |\n|---|---|---:|---:|---:|---|")
    ok = True
    for (name, quantity), (base, cand) in values.items():
        p = 1.0 if np.ptp(base + cand) == 0 else stats.ttest_ind(base, cand, equal_var=False).pvalue
        ok = ok and p >= limit
        cells = (f"{np.mean(x):.4g} ± {stats.sem(x):.2g}" for x in (base, cand))
        print(f"| {name} | {quantity} | {' | '.join(cells)} | {p:.2g} | {'ok' if p >= limit else 'FAILED'} |")
    return ok
