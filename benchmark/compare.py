#!/usr/bin/env python3
"""Print the results of run.py as Markdown tables.

    compare.py results/a.json               baseline and candidate of one run
    compare.py results/a.json b.json        history of the candidates
    compare.py --per-term results/a.json    time of each energy term of the candidate
"""

import argparse
import json
from pathlib import Path
from statistics import median, quantiles


def collect(results, system, label):
    """(time per step [us], its interquartile range, start-up time [s], particles, launches per step)"""
    runs = [r for r in results["runs"] if r["system"] == system and r["label"] == label]
    if not runs:
        return None
    times = [t for r in runs for t in r["us_per_step"]]
    q1, _, q3 = quantiles(times, n=4, method="inclusive") if len(times) > 1 else (times[0],) * 3
    startup = median(r["startup_sec"]["total"] for r in runs)
    return median(times), q3 - q1, startup, runs[0]["particles"], runs[0].get("launches_per_step", "-")


def verdict(base, cand):
    """A difference counts if it is over 3 % and over twice the interquartile range."""
    diff = cand[0] - base[0]
    if abs(diff) <= 0.03 * base[0]:
        return "same"
    clear = abs(diff) > 2 * max(base[1], cand[1])
    return ("slower" if diff > 0 else "faster") + ("" if clear else " (within noise)")


def systems_in(*results):
    return list(dict.fromkeys(r["system"] for result in results for r in result["runs"]))


def speed_table(results):
    lines = []
    if not any(r["label"] == "baseline" for r in results["runs"]):
        lines += ["| system | particles | µs/step (IQR) | kernels/step | start-up [s] |",
                  "|---|---:|---:|---:|---:|"]
        for system in systems_in(results):
            time, iqr, startup, particles, launches = collect(results, system, "candidate")
            lines.append(f"| {system} | {particles:,} | {time:.1f} ({iqr:.1f}) | {launches} | {startup:.1f} |")
        return "\n".join(lines)

    lines += [
        "| system | particles | baseline µs/step (IQR) | candidate µs/step (IQR) | speed-up |"
        " verdict | kernels/step | start-up [s] |",
        "|---|---:|---:|---:|---:|---|---:|---:|",
    ]
    for system in systems_in(results):
        base = collect(results, system, "baseline")
        cand = collect(results, system, "candidate")
        if base and cand:
            lines.append(
                f"| {system} | {cand[3]:,} | {base[0]:.1f} ({base[1]:.1f}) | {cand[0]:.1f} ({cand[1]:.1f})"
                f" | {base[0] / cand[0]:.2f}x | {verdict(base, cand)} | {base[4]} → {cand[4]}"
                f" | {base[2]:.1f} → {cand[2]:.1f} |"
            )
    return "\n".join(lines)


def history_table(files, results):
    """Candidates of several runs. The speed-up is against the baseline of the same run."""
    lines = [
        "| system | baseline | " + " | ".join(f.stem for f in files) + " |",
        "|---|---:|" + "---:|" * len(files),
    ]
    for system in systems_in(*results):
        bases = [b for b in (collect(r, system, "baseline") for r in results) if b]
        cells = [f"{median(b[0] for b in bases):.1f}" if bases else "-"]
        for result in results:
            base, cand = (collect(result, system, label) for label in ("baseline", "candidate"))
            ratio = f" ({base[0] / cand[0]:.2f}x)" if base and cand else ""
            cells.append(f"{cand[0]:.1f}{ratio}" if cand else "-")
        lines.append(f"| {system} | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def term_table(results):
    """Time that each energy term of the candidate adds to a step. Needs run.py --per-term.

    The sum of the terms is less than the total if terms share work, such as a neighbor list.
    """
    times = {}  # (term, system) -> [us]
    for r in results["runs"]:
        if r["label"] == "candidate":
            total = r["static_us_per_step"]
            terms = {"(total)": total["all"], "(without forces)": total["none"], **r["term_us_per_step"]}
            for term, time in terms.items():
                times.setdefault((term, r["system"]), []).append(time)
    systems = systems_in(results)
    lines = ["| term [µs/step] | " + " | ".join(systems) + " |", "|---|" + "---:|" * len(systems)]
    for term in dict.fromkeys(term for term, _ in times):
        cells = [f"{median(times[term, s]):.1f}" if (term, s) in times else "" for s in systems]
        lines.append(f"| {term} | " + " | ".join(cells) + " |")
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("files", type=Path, nargs="+")
    parser.add_argument("--per-term", action="store_true", help="show the time of each energy term")
    args = parser.parse_args()

    results = [json.loads(f.read_text()) for f in args.files]
    if args.per_term:
        print("\n\n".join(term_table(result) for result in results))
    elif len(results) == 1:
        print(speed_table(results[0]))
    else:
        print(history_table(args.files, results))


if __name__ == "__main__":
    main()
