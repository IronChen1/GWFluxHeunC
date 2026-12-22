# Energy flux at each multipole degree

Run the following commands from the repository root.

![Four panels showing energy-flux magnitude at infinity and at the horizon versus multipole degree, with the orbit parameters and included modes in each panel](../examples/mode_spectra.png)

**Energy flux by multipole degree $\ell$ for the four example mode lists.** Each panel follows one orbit. Each point uses only the modes at the indicated $\ell$. The blue circles show energy radiated to infinity. The red squares show the magnitude of the signed horizon flux after summing those modes. The vertical axis is logarithmic. The underlying CSV retains the sign of the horizon flux.

For example, in the lower-right panel (generic Kerr), the point at $\ell=2$ sums $m=1,2$, $n=0,\ldots,4$ and $k=0,\ldots,3$. At $\ell=3$, the sum starts afresh with $m=1,2,3$ and the same sidebands. Each listed mode counts once. Within this sample the low multipoles dominate, and the horizon magnitude falls faster with $\ell$ than the flux at infinity. To assess the accuracy of a whole-orbit flux, use the quadrature and mode-tail checks in [Compute the orbit-averaged flux](../README.md#compute-the-orbit-averaged-flux).

The panel labels give rounded orbital parameters and the included mode ranges. [Example commands with full-precision parameters](../examples/cases.tsv) · [Schwarzschild eccentric modes](../examples/schwarzschild_eccentric.modes) · [Kerr circular modes](../examples/kerr_circular.modes) · [Kerr spherical modes](../examples/kerr_spherical.modes) · [Generic Kerr modes](../examples/kerr_generic.modes)

**Python** (with Matplotlib):

```sh
python -m pip install --upgrade matplotlib
python plot/plot_flux.py all --exe build/gwflux --output examples/mode_spectra.png
python plot/plot_flux.py kerr_generic --exe build/gwflux --output kerr_generic.png
# Windows (MinGW):
# python plot/plot_flux.py kerr_generic --exe build/gwflux.exe --output kerr_generic.png
```

If an existing Python installation reports a NumPy/Matplotlib binary incompatibility, create a virtual environment with `python -m venv .venv`. On Windows, use `.\venv\Scripts\python.exe` for both Python commands above; on Linux use `./.venv/bin/python`.

**MATLAB** (from the repository root, with the JVM enabled):

```matlab
addpath('plot')
plot_flux('kerr_generic', 'build/gwflux', 'kerr_generic.png')
% Windows with MinGW:
% plot_flux('kerr_generic', 'build/gwflux.exe', 'kerr_generic.png')
% Windows with Visual Studio:
% plot_flux('kerr_generic', 'build/Release/gwflux.exe', 'kerr_generic.png')
```

To plot your own mode selection from a saved CSV, redirect the `list` command's standard output. The CSV retains the physical sign of both fluxes. For the generic orbit the columns in the input list are `ell m n k`; $n$ is radial and $k$ is polar.

```sh
build/gwflux list 0.9 6 0.1 0.9396926207859084 examples/kerr_generic.modes --nr 129 --nt 129 > modes.csv
python plot/plot_flux.py modes.csv --output spectrum.png
```

Windows PowerShell 5.1 may write UTF-16 when redirecting a native executable. Both plotters accept a UTF-16 CSV with a byte-order mark as well as UTF-8.

The MATLAB equivalent for the last line is `plot_flux('modes.csv', '', 'spectrum.png')`.
