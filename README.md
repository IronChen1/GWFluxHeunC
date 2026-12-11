# GWFluxHeunC · C++ energy-flux solver

Compute gravitational-wave energy fluxes at infinity and at the horizon for bound orbits around a subextremal black hole. The solver uses double precision, radial Teukolsky solutions built from confluent Heun functions, and a spectral angular solution. Python and MATLAB can each call the same executable to produce a figure.

## Build

[Download the source ZIP](https://github.com/IronChen1/GWFluxHeunC/archive/refs/heads/main.zip) or clone the repository:

```sh
git clone --depth 1 https://github.com/IronChen1/GWFluxHeunC.git
cd GWFluxHeunC
```

Use a C++17 compiler. The CMake build requires CMake 3.15 or later. On Windows you can also compile directly with MinGW-w64. Run these commands from the directory containing this README. The C++ solver runs without Python, MATLAB or the MATLAB Runtime. OpenMP is optional.

**Linux (GCC)**

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/gwflux circular mode 0.5 12 2 2
```

**Windows (PowerShell, MinGW-w64 on PATH)**

```powershell
cmake -S . -B build -G "MinGW Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build build
.\build\gwflux.exe circular mode 0.5 12 2 2
```

### Windows with MinGW-w64 only

If PowerShell finds `g++` but cannot find `cmake`, use the following commands from the repository root. They build the executable and run a single circular-orbit mode as a quick check.

```powershell
New-Item -ItemType Directory -Force build | Out-Null
windres -I src/windows src/windows/gwflux.rc -O coff -o build/gwflux_res.o
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -fopenmp src/main.cpp build/gwflux_res.o -o build/gwflux.exe
.\build\gwflux.exe circular mode 0.5 12 2 2
```

Keep the MinGW `bin` directory on PATH when running this build, including from MATLAB or Python. The Windows build embeds a UTF-8 manifest for Unicode mode-list paths on Windows 10 version 1903 and later. With a Visual Studio generator the default Release executable is `.\build\Release\gwflux.exe`. The commands below use the Linux executable path; substitute the path to your Windows executable on Windows.

## Compute the orbit-averaged flux

The default uniform phase grid has **128 intervals per half-period** in each varying direction. Both endpoints are included, so a generic Kerr orbit uses **129 radial nodes and 129 polar nodes**. This is equivalent to passing `--nr 129 --nt 129`. An equatorial eccentric orbit uses only the radial grid, a spherical orbit uses only the polar grid, and a circular equatorial orbit needs neither phase integral. Use `--nr` and `--nt` to specify a different resolution.

Each line is a complete example. The output is JSON; `flux_inf` and `flux_hor` are the energy fluxes at infinity and into the horizon. A negative horizon flux denotes superradiant extraction. Use geometric units with $G=c=M=1$; the energy fluxes are normalized by the squared small-body mass in these units. The orbital inputs are the dimensionless spin $a/M$, semi-latus rectum $p/M$, eccentricity $e$, and inclination parameter $x_I=\cos I$. For a constant-radius orbit $p=r_0$. The circular equatorial entry uses positive axial angular momentum and signed black-hole spin.

```sh
# Eccentric Schwarzschild: ell_max=20, |n|<=35, k=0
build/gwflux eccentric orbit 0 9.9888347820624936 0.42857510266944454 20 35 --nr 257

# Circular equatorial Kerr: ell_max=18, n=k=0
build/gwflux circular orbit 0.34620082222366028 10.068290089807739 18

# Spherical Kerr: ell_max=18, n=0, |k|<=18
build/gwflux spherical orbit 0.7375 10.037189478843736 0.525 18 18 --nt 129

# Eccentric, inclined Kerr: ell_max=17, |n|<=15, |k|<=14, I=20 degrees
build/gwflux orbit 0.9 6 0.1 0.9396926207859084 17 15 14
```

| Example | Energy flux at infinity | Energy flux into the horizon |
|---|---:|---:|
| Eccentric Schwarzschild | 8.74045227743e-5 | 9.58061537074e-8 |
| Circular equatorial Kerr | 5.47453400953e-5 | −1.78492705099e-8 |
| Spherical Kerr | 5.43550730361e-5 | −3.92230138174e-8 |
| Eccentric, inclined Kerr | 5.87363799825e-4 | −4.25245612586e-6 |

These finite harmonic sums include both signs of the radiating modes. All four examples passed the solver's empirical tail and quadrature checks at its default tolerance of $10^{-6}$. Inspect `tail_pass` and `grid_pass` when changing an orbit. Exit status 2 from `orbit` means a finite sum was produced and at least one check still needs refinement. Increase the mode bounds for the affected tail or the number of nodes for a failed grid check. `--nr` and `--nt` count nodes on a half-period, including both endpoints. Add e.g. `--threads 4` to parallelize the sum in an OpenMP build.

## Energy flux at each multipole degree

![Four panels showing energy-flux magnitude at infinity and at the horizon versus multipole degree, with the orbit parameters and included modes in each panel](examples/mode_spectra.png)

**Energy flux by multipole degree $\ell$ for the four example mode lists.** Each panel follows one orbit. Each point uses only the modes at the indicated $\ell$. The blue circles show energy radiated to infinity. The red squares show the magnitude of the signed horizon flux after summing those modes. The vertical axis is logarithmic. The underlying CSV retains the sign of the horizon flux.

For example, in the lower-right panel (generic Kerr), the point at $\ell=2$ sums $m=1,2$, $n=0,\ldots,4$ and $k=0,\ldots,3$. At $\ell=3$, the sum starts afresh with $m=1,2,3$ and the same sidebands. Each listed mode counts once. Within this sample the low multipoles dominate, and the horizon magnitude falls faster with $\ell$ than the flux at infinity. To assess the accuracy of a whole-orbit flux, use the quadrature and mode-tail checks in [Compute the orbit-averaged flux](#compute-the-orbit-averaged-flux).

The panel labels give rounded orbital parameters and the included mode ranges. [Example commands with full-precision parameters](examples/cases.tsv) · [Schwarzschild eccentric modes](examples/schwarzschild_eccentric.modes) · [Kerr circular modes](examples/kerr_circular.modes) · [Kerr spherical modes](examples/kerr_spherical.modes) · [Generic Kerr modes](examples/kerr_generic.modes)

**Python** (with Matplotlib):

```sh
python -m pip install --upgrade matplotlib
python plot/plot_flux.py all --exe build/gwflux --output examples/mode_spectra.png
python plot/plot_flux.py kerr_generic --exe build/gwflux --output kerr_generic.png
# Windows (MinGW):
# python plot/plot_flux.py kerr_generic --exe build/gwflux.exe --output kerr_generic.png
```

If an existing Python installation reports a NumPy/Matplotlib binary incompatibility, create a virtual environment with `python -m venv .venv`. On Windows, use `.\.venv\Scripts\python.exe` for both Python commands above; on Linux use `./.venv/bin/python`.

**MATLAB** (from this directory, with the JVM enabled):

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

## Reproduce the numerical checks

```sh
cd build
ctest -C Release --output-on-failure
cd ..
python tests/check_examples.py build/gwflux
```

The Python check uses the standard library and compares the two signed energy sums for each bundled list against saved pybhpt 1.0.0 results (source commit `ac4f3ca`, `AUTO`, `nsamples=256`). The four lists contain 4,032, 299, 3,135 and 3,400 modes, respectively. The single circular orbit here has $p/M=10.068290089807739$; the timing comparison for circular orbits covered twelve radii. The reference values apply to these specific lists and grid settings.

The same source passed all eight CTest cases on Linux (GCC 11.4) and native Windows (MinGW-w64 GCC 8.1). Across the four bundled mode lists and both fluxes, the largest relative difference from the saved pybhpt sums was $2.34\times10^{-13}$ or less on each platform. These checks compare the explicit mode lists; the orbit-averaged examples above use their own truncation bounds.

## Citation

Changkai Chen, Zhoujian Cao, and Jiliang Jing, “Efficient and stable computation of gravitational-wave fluxes from generic Kerr orbits via a unified Heun-function framework,” *Physical Review D* **114**(6), 063002 (2026). [DOI](https://doi.org/10.1103/nngm-dhpl) · [arXiv:2605.09250](https://arxiv.org/abs/2605.09250)

```bibtex
@article{Chen:2026bym,
    author = "Chen, Changkai and Cao, Zhoujian and Jing, Jiliang",
    title = "{Efficient and stable computation of gravitational-wave fluxes from generic Kerr orbits via a unified Heun-function framework}",
    eprint = "2605.09250",
    archivePrefix = "arXiv",
    primaryClass = "gr-qc",
    doi = "10.1103/nngm-dhpl",
    journal = "Phys. Rev. D",
    volume = "114",
    number = "6",
    pages = "063002",
    year = "2026"
}
```

## Source attribution

The radial HeunC recurrences in `src/heun.hpp` follow the project's MATLAB adaptations of Oleg V. Motygin's GPL-3.0 code. The distribution includes the GPL version 3 text in [COPYING](COPYING). [Upstream confluent Heun functions](https://github.com/motygin/confluent_Heun_functions)
