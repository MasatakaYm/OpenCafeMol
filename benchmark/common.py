"""Systems and helpers shared by the scripts."""

import os
import subprocess
from dataclasses import dataclass
from pathlib import Path

from make_system import replicate

ROOT = Path(__file__).resolve().parent.parent


@dataclass(frozen=True)
class System:
    source: str  # input file in this repository
    shape: tuple = (1, 1, 1)  # number of copies along x, y and z
    rounds: int = 3  # how many times the speed test starts each program


NUCLEOSOME = "sample/toml_input/nucleosome_1kx5.toml"
DNA = "benchmark/inputs/dna47bp.toml"

SYSTEMS = {
    "nucleosome-x1": System(NUCLEOSOME),
    "nucleosome-x4": System(NUCLEOSOME, (2, 2, 1), rounds=2),
    "nucleosome-x18": System(NUCLEOSOME, (3, 3, 2), rounds=1),
    "dna47bp-x1": System(DNA),
    "dna47bp-x8": System(DNA, (2, 2, 2), rounds=2),
    "dna47bp-x64": System(DNA, (4, 4, 4), rounds=1),
    "fus-x100": System("sample/toml_input/FUS_100_HPS.toml", rounds=1),
    "popc-128": System("sample/toml_input/POPC_flat_membrane_128.toml"),
    "sh3": System("sample/toml_input/sh3_AICG2+.toml"),
}


def input_file(name, work_dir):
    """Path to the input file of a system. It is made first if it has copies."""
    system = SYSTEMS[name]
    source = ROOT / system.source
    if system.shape == (1, 1, 1):
        return source
    path = Path(work_dir) / f"{name}.toml"
    if not path.exists() or path.stat().st_mtime < source.stat().st_mtime:
        path.write_text(replicate(source.read_text(), system.shape, spacing=180.0))
    return path


def run(command, **env):
    """Run a program and return its output. Show its messages only if it fails."""
    command = [str(x) for x in command]
    result = subprocess.run(command, cwd=ROOT, capture_output=True, text=True, env={**os.environ, **env})
    if result.returncode != 0:
        raise SystemExit(f"failed: {' '.join(command)}\n{result.stderr[-2000:]}")
    return result.stdout
