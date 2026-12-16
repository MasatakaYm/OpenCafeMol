#!/usr/bin/env python3
"""Put copies of the molecules in an OpenCafeMol input file on a lattice.

    make_system.py nucleosome_1kx5.toml 2 2 1 --out nucleosome-x4.toml

The input file must have one element of `particles` and `parameters` per line,
as the files in sample/toml_input and benchmark/inputs do.
"""

import argparse
import re
from pathlib import Path

# keys in `parameters` whose value is the index of a particle
INDEX_KEYS = ("index", "P", "S", "B", "S3", "PN", "PC")

RE_POS = re.compile(r"\b(pos|position)(\s*=\s*)\[([^\]]*)\]")
RE_INDICES = re.compile(r"\bindices(\s*=\s*)\[([^\]]*)\]")
RE_INDEX = re.compile(r"(?<![\w\".])(" + "|".join(INDEX_KEYS) + r")(\s*=\s*)(\d+)")
RE_STRAND = re.compile(r"\bstrand(\s*=\s*)(\d+)")


def shift_particle(line, shift):
    def replace(m):
        pos = [float(x) + d for x, d in zip(m.group(3).split(","), shift)]
        return f"{m.group(1)}{m.group(2)}[{pos[0]:.3f}, {pos[1]:.3f}, {pos[2]:.3f}]"

    return RE_POS.sub(replace, line)


def shift_parameter(line, index_offset, strand_offset):
    line = RE_INDICES.sub(
        lambda m: f"indices{m.group(1)}["
        + ", ".join(str(int(x) + index_offset) for x in m.group(2).split(","))
        + "]",
        line,
    )
    line = RE_INDEX.sub(
        lambda m: f"{m.group(1)}{m.group(2)}{int(m.group(3)) + index_offset}", line
    )
    return RE_STRAND.sub(
        lambda m: f"strand{m.group(1)}{int(m.group(2)) + strand_offset}", line
    )


def with_comma(line):
    body, sep, comment = line.partition("#")
    body = body.rstrip()
    return (body if body.endswith(",") else body + ",") + (f" {sep}{comment}" if sep else "")


def replicate(text, shape, spacing):
    """Return the input file with shape[0] x shape[1] x shape[2] copies."""
    lines = text.splitlines()

    num_particles = 0
    num_strands = 0
    in_particles = False
    for line in lines:
        if re.match(r"\s*particles\s*=\s*\[", line):
            in_particles = True
        elif in_particles and line.strip().startswith("]"):
            in_particles = False
        elif in_particles and line.strip().startswith("{"):
            num_particles += 1
        for m in RE_STRAND.finditer(line):
            num_strands = max(num_strands, int(m.group(2)) + 1)
    if num_particles == 0:
        raise ValueError("no particles were found, one per line")

    shifts = [
        (x * spacing, y * spacing, z * spacing)
        for x in range(shape[0])
        for y in range(shape[1])
        for z in range(shape[2])
    ]

    out = []
    block = None  # kind of the array that we are in
    elements = []
    for line in lines:
        opening = re.match(r"\s*(particles|parameters)\s*=\s*\[\s*(#.*)?$", line)
        if block is None:
            out.append(line)
            if opening:
                block, elements = opening.group(1), []
        elif line.strip().startswith("]"):
            for i, shift in enumerate(shifts):
                for element in elements:
                    if block == "particles":
                        out.append(shift_particle(element, shift))
                    else:
                        out.append(shift_parameter(element, i * num_particles, i * num_strands))
            out.append(line)
            block = None
        elif line.strip().startswith("{"):
            elements.append(with_comma(line))
        elif line.strip() and not line.strip().startswith("#"):
            raise ValueError(f"unexpected line in an array: {line}")
    if block is not None:
        raise ValueError(f"array `{block}` is not closed")
    return "\n".join(out) + "\n"


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("input", type=Path)
    parser.add_argument("shape", type=int, nargs=3, metavar=("NX", "NY", "NZ"))
    parser.add_argument("--spacing", type=float, default=180.0, help="lattice constant [angstrom]")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    args.out.write_text(replicate(args.input.read_text(), args.shape, args.spacing))


if __name__ == "__main__":
    main()
