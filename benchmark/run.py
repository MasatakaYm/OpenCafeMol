#!/usr/bin/env python3
"""Compare the speed or the accuracy of two builds of opencm_perf.

    run.py --baseline OLD/opencm_perf --candidate NEW/opencm_perf --out results/name.json
    run.py --baseline OLD/opencm_perf --candidate NEW/opencm_perf --check-accuracy
    run.py --baseline OLD/opencm_perf --candidate NEW/opencm_perf --check-dynamics

Without --baseline, only the candidate is measured.
"""

import argparse
import datetime
import json
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

import accuracy
from common import ROOT, SYSTEMS, input_file, run
from compare import speed_table


def environment():
    """Describe this machine, without names of the host or the user."""
    info = {"date": datetime.date.today().isoformat(), "os": platform.release()}
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                info["cpu"] = line.split(":", 1)[1].strip()
                break
        out = subprocess.run(
            ["nvidia-smi", "--query-gpu=name,driver_version", "--format=csv,noheader"],
            capture_output=True, text=True, check=True,
        ).stdout
        info["gpu"], info["driver"] = (x.strip() for x in out.splitlines()[0].split(","))
    except (OSError, subprocess.CalledProcessError, IndexError, ValueError):
        pass
    return info


def bench(program, path, args, options=(), prefix=()):
    """Run `opencm_perf bench` and return its results without the path of the input file."""
    out = args.work_dir / "bench.json"
    command = [*prefix, program, "bench", path, "--out", out, *args.platform_options, *options]
    # OpenMM and CUDA keep compiled kernels in these directories. Empty ones make them compile
    # every time, so that the start-up time does not depend on what was run before.
    with tempfile.TemporaryDirectory() as cache:
        run(command, OPENMM_CACHE_DIR=cache, CUDA_CACHE_PATH=cache)
    result = json.loads(out.read_text())
    del result["command"], result["input"]
    return result


def count_launches(program, path, args):
    """Number of kernels that a step launches on an NVIDIA GPU."""
    def profile(warmup):
        report = args.work_dir / "bench.nsys-rep"
        prefix = ["nsys", "profile", "--trace=cuda", "--force-overwrite=true", "-o", report]
        options = ["--repeat", "1", "--seconds", "0.5", "--warmup", warmup]
        result = bench(program, path, args, options, prefix)
        table = run(["nsys", "stats", "--report", "cuda_api_sum", "--format", "csv", "--force-export=true", report])
        # columns: time (%), total time [ns], number of calls, ...
        launches = sum(int(x.split(",")[2]) for x in table.splitlines() if "cuLaunchKernel" in x)
        steps = warmup + 500 + result["steps_per_measurement"]  # 500 to estimate the speed
        return launches, steps, result["minimized"]

    launches, steps, minimized = profile(2000)
    if minimized:  # this launched kernels, too. Count those of additional steps only.
        more_launches, more_steps, _ = profile(6000)
        launches, steps = more_launches - launches, more_steps - steps
    return round(launches / steps, 1)


def measure_speed(programs, args):
    results = {"environment": environment(), "runs": []}
    for name in args.systems:
        path = input_file(name, args.work_dir)
        for i in range(args.rounds or SYSTEMS[name].rounds):
            # Alternate the programs so that a slow change of the machine affects both.
            order = list(programs.items())
            for label, program in order if i % 2 == 0 else reversed(order):
                print(f"{name} round {i + 1}: {label}", file=sys.stderr, flush=True)
                options = ["--repeat", args.repeat] + ["--per-term"] * args.per_term
                result = bench(program, path, args, options)
                if args.count_launches and i == 0:
                    result["launches_per_step"] = count_launches(program, path, args)
                results["runs"].append({"system": name, "label": label, "round": i, **result})
                if args.out:
                    args.out.parent.mkdir(parents=True, exist_ok=True)
                    args.out.write_text(json.dumps(results, indent=1) + "\n")
    print(speed_table(results))
    return True


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--baseline", type=Path, help="opencm_perf before the change")
    parser.add_argument("--candidate", type=Path, help="opencm_perf after the change", required=True)
    parser.add_argument("--check-accuracy", action="store_true",
                        help="compare energies and forces at fixed structures")
    parser.add_argument("--check-dynamics", action="store_true",
                        help="compare energy drift (NVE) and mean energies (NVT)")
    parser.add_argument("--systems", nargs="+", choices=SYSTEMS, default=list(SYSTEMS), metavar="NAME",
                        help="default: all of " + ", ".join(SYSTEMS))
    parser.add_argument("--platform", default="CUDA")
    parser.add_argument("--precision", default="single", help="for the speed and the dynamics")
    parser.add_argument("--repeat", type=int, default=5, help="measurements in one run")
    parser.add_argument("--rounds", type=int, help="runs of each program. default depends on the system")
    parser.add_argument("--runs", type=int, default=10, help="MD runs for --check-dynamics")
    parser.add_argument("--steps", type=int, default=50000, help="steps of these runs")
    parser.add_argument("--per-term", action="store_true", help="also measure the cost of each energy term")
    parser.add_argument("--count-launches", action="store_true",
                        help="also count kernels launched in a step, by NVIDIA Nsight Systems (nsys)")
    parser.add_argument("--out", type=Path, help="JSON file for the results")
    parser.add_argument("--work-dir", type=Path, default=ROOT / "build" / "benchmark")
    args = parser.parse_args()

    programs = {"baseline": args.baseline, "candidate": args.candidate}
    programs = {label: path.resolve() for label, path in programs.items() if path}
    args.work_dir.mkdir(parents=True, exist_ok=True)
    args.platform_options = ["--platform", args.platform]
    if args.platform in ("CUDA", "OpenCL"):
        args.platform_options += ["--precision", args.precision]

    if args.check_accuracy or args.check_dynamics:
        if len(programs) != 2:
            parser.error("the checks need --baseline")
        ok = True
        if args.check_accuracy:
            ok = accuracy.check_structures(programs, args) and ok
        if args.check_dynamics:
            ok = accuracy.check_dynamics(programs, args) and ok
    else:
        ok = measure_speed(programs, args)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
