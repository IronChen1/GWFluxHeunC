"""Run the four published mode lists and compare both signed energy sums."""

import argparse
import csv
import io
import math
from pathlib import Path
import subprocess


ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    executable = parser.parse_args().executable.resolve()
    with (ROOT / "examples/cases.tsv").open(encoding="utf-8") as stream:
        cases = list(csv.DictReader(stream, delimiter="\t"))
    for case in cases:
        proc = subprocess.run(
            [str(executable), *case["arguments"].split()],
            cwd=ROOT, check=True, capture_output=True, text=True,
        )
        modes = list(csv.DictReader(io.StringIO(proc.stdout)))
        if len(modes) != int(case["modes"]):
            raise ValueError(f"{case['name']}: unexpected number of modes")
        for key in ("flux_inf", "flux_hor"):
            value = math.fsum(float(mode[key]) for mode in modes)
            ref = float(case["ref_" + key])
            relative = abs(value - ref) / abs(ref)
            print(f"{case['name']:24} {key:8} {value: .15e}  rel.diff={relative:.3e}")
            if not relative <= 1e-9:
                raise ValueError(f"{case['name']}: {key} differs from the saved pybhpt sum")


if __name__ == "__main__":
    main()
