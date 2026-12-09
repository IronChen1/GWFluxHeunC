"""Plot modal energy fluxes from a GWFluxHeunC example or a per-mode CSV."""

import argparse
import codecs
import csv
import io
import math
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator


ROOT = Path(__file__).resolve().parents[1]


def open_mode_csv(path):
    # Windows PowerShell 5.1 writes a UTF-16 BOM when redirecting stdout.
    binary = path.open("rb")
    bom = binary.peek(2)[:2]
    encoding = "utf-16" if bom in (codecs.BOM_UTF16_LE, codecs.BOM_UTF16_BE) else "utf-8-sig"
    return io.TextIOWrapper(binary, encoding=encoding, newline="")


def read_example(name, executable):
    with (ROOT / "examples" / "cases.tsv").open(encoding="utf-8-sig") as file:
        cases = {row["name"]: row["arguments"] for row in csv.DictReader(file, delimiter="\t")}
    if name not in cases:
        raise ValueError(f"Unknown example {name!r}. Choose from {', '.join(cases)} or supply a CSV.")
    if executable is None:
        raise ValueError("Supply --exe with the path to the compiled gwflux program.")
    run = subprocess.run(
        [str(executable.resolve()), *cases[name].split()],
        cwd=ROOT, stdout=subprocess.PIPE, text=True, check=True,
    )
    return io.StringIO(run.stdout)


def multipoles(stream):
    rows = csv.DictReader(stream)
    if not {"ell", "flux_inf", "flux_hor"}.issubset(rows.fieldnames or []):
        raise ValueError("The CSV needs ell, flux_inf and flux_hor columns.")
    groups = {}
    for row in rows:
        ell = int(row["ell"])
        pair = (float(row["flux_inf"]), float(row["flux_hor"]))
        if ell < 2 or not all(map(math.isfinite, pair)):
            raise ValueError(f"Invalid flux or multipole in CSV line {rows.line_num}.")
        groups.setdefault(ell, []).append(pair)
    if not groups:
        raise ValueError("The CSV has no mode rows.")
    degrees = sorted(groups)
    flux = [[abs(math.fsum(pair[end] for pair in groups[ell])) for ell in degrees] for end in (0, 1)]
    return degrees, flux


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", help="Example name or path to a per-mode CSV for one orbit")
    parser.add_argument("--exe", type=Path, help="Path to the gwflux executable for running an example")
    parser.add_argument("--output", type=Path, help="Save as PNG, PDF, or SVG. Otherwise open the figure.")
    args = parser.parse_args()
    source = Path(args.source)
    is_csv = source.suffix.lower() == ".csv"
    try:
        with (open_mode_csv(source) if is_csv else read_example(args.source, args.exe)) as data:
            degrees, flux = multipoles(data)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"{exc}\n")

    with plt.rc_context({"font.family": "serif",
                         "font.serif": ["Times New Roman", "DejaVu Serif"], "mathtext.fontset": "stix"}):
        fig, ax = plt.subplots(figsize=(7.2, 4.6), constrained_layout=True)
        use_log = any(any(value > 0 for value in series) for series in flux)
        for values, label, color, marker in zip(
            flux, ["Infinity", "Horizon"], [(0.2536, 0.4588, 0.7059), (0.8758, 0.3046, 0.2941)], ["o", "s"]
        ):
            displayed = [math.nan if use_log and value == 0 else value for value in values]
            ax.plot(degrees, displayed, marker=marker, markersize=4, color=color, label=label)
        if use_log:
            ax.set_yscale("log")
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.set_xlabel(r"Multipole degree $\ell$")
        ax.set_ylabel(r"$\left|\sum_{m,n,k}\dot{E}_{\ell mnk}\right|$")
        ax.set_title(f"{source.stem.replace('_', ' ')}: selected modes")
        ax.grid(axis="y", alpha=0.25)
        ax.legend(frameon=False)
        if args.output:
            fig.savefig(args.output, dpi=180)
        else:
            plt.show()
        plt.close(fig)


if __name__ == "__main__":
    main()
