"""Plot modal energy fluxes from a GWFluxHeunC example or a per-mode CSV."""

import argparse
import codecs
import csv
import io
import math
import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, MaxNLocator


ROOT = Path(__file__).resolve().parents[1]


def open_mode_csv(path):
    # Windows PowerShell 5.1 writes a UTF-16 BOM when redirecting stdout.
    binary = path.open("rb")
    bom = binary.peek(2)[:2]
    encoding = "utf-16" if bom in (codecs.BOM_UTF16_LE, codecs.BOM_UTF16_BE) else "utf-8-sig"
    return io.TextIOWrapper(binary, encoding=encoding, newline="")


def example_cases():
    with (ROOT / "examples" / "cases.tsv").open(encoding="utf-8-sig") as file:
        return {row["name"]: row for row in csv.DictReader(file, delimiter="\t")}


def read_example(case, executable):
    if executable is None:
        raise ValueError("Supply --exe with the path to the compiled gwflux program.")
    run = subprocess.run(
        [str(executable.resolve()), *case["arguments"].split()],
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


def plot_spectra(panels):
    overview = len(panels) == 4
    shape = (2, 2) if overview else (1, 1)
    fig, axes = plt.subplots(*shape, squeeze=False, constrained_layout=True,
                             figsize=(12, 8) if overview else (7.2, 4.9))
    if overview:
        fig.suptitle(r"Energy flux by multipole degree $\ell$ for the four example mode lists",
                     fontsize=18)
    for ax, (title, description, degrees, flux) in zip(axes.flat, panels):
        log_scale = any(v > 0 for series in flux for v in series)
        for values, label, color, marker in zip(
            flux, ["Infinity", "Horizon"], [(0.2536, 0.4588, 0.7059), (0.8758, 0.3046, 0.2941)], ["o", "s"]
        ):
            displayed = [math.nan if log_scale and v == 0 else v for v in values]
            ax.plot(degrees, displayed, marker=marker, markersize=4, color=color, label=label)
        if log_scale:
            ax.set_yscale("log")
            ax.yaxis.set_major_locator(LogLocator(numticks=6))
        if len(degrees) == 1:
            ax.set_xticks(degrees)
        else:
            ax.xaxis.set_major_locator(MaxNLocator(nbins=6, integer=True))
            ax.set_xlim(degrees[0] - 0.45, degrees[-1] + 0.45)
            ticks = [v for v in ax.get_xticks() if degrees[0] < v < degrees[-1] - 1]
            ax.set_xticks([degrees[0], *ticks, degrees[-1]])
        ax.set_xlabel(r"Multipole degree $\ell$")
        ax.set_ylabel(r"Energy-flux magnitude at fixed $\ell$")
        ax.set_title(title, fontsize=14, loc="left", pad=40 if description else 6)
        if description:
            ax.text(0, 1.02, description, transform=ax.transAxes, va="bottom",
                    fontsize=10.5, linespacing=1.35)
        ax.grid(axis="y", alpha=0.22)
        ax.legend(frameon=False, loc="upper right")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", help="An example name, 'all' for the four panels, or a per-mode CSV")
    parser.add_argument("--exe", type=Path, help="Compiled gwflux executable for running examples")
    parser.add_argument("--output", type=Path, help="Save as PNG, PDF, or SVG. Otherwise open the figure.")
    args = parser.parse_args()
    source = Path(args.source)
    panels = []
    try:
        if source.suffix.lower() == ".csv":
            with open_mode_csv(source) as data:
                panels.append((f"Energy flux by multipole degree · {source.stem}", "", *multipoles(data)))
        else:
            cases = example_cases()
            if args.source != "all" and args.source not in cases:
                parser.error(f"Unknown example. Choose from {', '.join(cases)}, 'all', or a CSV.")
            for name in (cases if args.source == "all" else [args.source]):
                case = cases[name]
                with read_example(case, args.exe) as data:
                    panels.append((case["plot_title"], case["orbit_label"] + "\n" + case["mode_label"],
                                   *multipoles(data)))
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        parser.exit(1, f"{exc}\n")

    with plt.rc_context({"font.family": "serif",
                         "font.serif": ["Times New Roman", "DejaVu Serif"], "mathtext.fontset": "stix"}):
        fig = plot_spectra(panels)
        if args.output:
            fig.savefig(args.output, dpi=175)
        else:
            plt.show()
        plt.close(fig)


if __name__ == "__main__":
    main()
