# GWFluxHeunC · C++ energy-flux solver

Compute gravitational-wave energy fluxes at infinity and at the horizon for bound orbits around a subextremal black hole. The radial solver uses confluent Heun functions. The angular solver supports spectral and confluent Heun methods. A single-mode interface also supports a massless scalar point charge. Python and MATLAB can each call the same executable to produce a figure.

**[Getting started with Python, PowerShell and Bash](GETTING_STARTED.md)**

Build once, then call `gwflux(a, p, e, xI, ell, m, n, k)` for a gravitational mode. The function selects the orbit family automatically. The guide covers all four families, scalar modes and convergence checks.

## Build

Use a C++17 compiler and CMake 3.15 or later. Run these commands from the directory containing this README. The C++ solver runs without Python, MATLAB or the MATLAB Runtime. OpenMP is optional.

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

Alternatively, to build the solver directly with MinGW-w64 in PowerShell:

```powershell
New-Item -ItemType Directory -Force build | Out-Null
windres -I src/windows src/windows/gwflux.rc -O coff -o build/gwflux_res.o
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -fopenmp src/main.cpp build/gwflux_res.o -o build/gwflux.exe
```

Keep the MinGW `bin` directory on PATH when running this build, including from MATLAB or Python. The Windows build embeds a UTF-8 manifest for Unicode mode-list paths on Windows 10 version 1903 and later. With a Visual Studio generator the default Release executable is `.\build\Release\gwflux.exe`. The commands below use the Linux executable path; substitute the path to your Windows executable on Windows.

## Compute a single mode

After building, use Python 3.8+ in the project root. The function selects the orbit family from the eccentricity and inclination. The last two arguments default to gravity and the standard solver settings.

```python
from gwflux import gwflux

setting = {"angular": "spectral", "radial": "extended", "nr": 129, "nt": 129}
f = gwflux(0.9, 6, 0.1, 0.9396926207859084, 2, 2, 0, 0, -2, setting)
print(f.family, f.omega, f.flux_inf, f.flux_hor)
```

The argument order is `gwflux(a,p,e,xI,ell,m,n,k,s,setting)`. For PowerShell, load `. .\gwflux.ps1` first and use a hashtable for the settings. Both interfaces call the same C++ executable. Each invocation returns one signed mode without doubling. For the massless scalar field use `s=0` with spectral angular functions. The native executable accepts `--spin-weight 0` for `mode` and `list`, with fluxes per squared scalar charge. The orbit sums and automatic convergence checks below apply only to `s=-2`.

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

## Let the solver choose the phase grid for a generic Kerr orbit

For an eccentric, inclined orbit, supply the spin, semi-latus rectum, eccentricity, inclination parameter and target relative tolerance. For example:

```sh
./build/gwflux auto 0.7 14 0.25 0.5 --tol 1e-6 --threads 12
```

On Windows with MinGW, use `.\build\gwflux.exe`. The default starts with 129 endpoint-inclusive nodes per half-period on each axis. The solver estimates the radial quadrature error by coarsening only the radial axis, and the polar error by coarsening only the polar axis. It also checks simultaneous coarsening. It accumulates absolute changes in modal fluxes separately for infinity and the horizon, so a cancellation between signed modal changes cannot mask an under-resolved integral. Refinement changes $N$ to $2N-1$ on the affected axis or axes. A short pilot checks the carrier and sidebands, including higher radial harmonics when the coarser grid can resolve them. Acceptance always uses the full retained sum.

For radial sampling the solver first probes a few radiating modes on a uniform phase grid. If the radial indicator exceeds its budget, the solver also tries a time-weighted grid and the paper's bi-power map. It selects the smallest pilot indicator across the two energy channels. The time grid blends uniform radial phase (25%) and the normalized radial contribution to coordinate time (75%). The map uses $q_r/\pi=\xi^{p_l}/[\xi^{p_l}+(1-\xi)^{p_h}]$ for $0\le\xi\le1$, with the analytic Jacobian included in the quadrature. The default candidate $(p_l,p_h)=(3.8,5)$ clusters nodes near the turning points. The polar grid stays uniform in phase and its node count is chosen separately. For a controlled comparison, add `--uniform`, `--time-grid` or `--bi-power 3.8 5`.

On grids with at least 65 nodes per axis and $|a|/r_{\min}\leq 0.25$, the solver sums polar moments before the oscillatory radial integral. It expands the radial–polar coupling in powers of $-i a\cos\theta/r$ and bounds the geometric kernel tail below $10^{-20}$. Other grids use direct pointwise quadrature. Both use compensated complex sums. For a very weak mode, check both grid directions and compare maps separately.

The controller adapts the harmonic sum within its caps. The three harmonic tail checks and the grid check each use one quarter of the requested tolerance for each energy channel. After these checks pass, it refines both axes together and compares both signed total fluxes against the preceding accepted grid. These are empirical convergence tests of the totals. Weak individual modes can have substantially larger relative errors.

Inspect `converged`, `reason`, the final `Nr` and `Nt`, the chosen `map`, and the per-pass `history` in the JSON output. The final result is the confirmed, finer-grid sum. Exit code 2 indicates an unresolved calculation. `grid_cap` means a required refinement exceeded `--nr-max` or `--nt-max` (defaults: 4097 radial nodes and 513 polar nodes). `harmonic_tails` means one or more tail checks failed at the current limits; inspect `ell_pass`, `n_pass` and `k_pass` and raise the relevant cap. The default harmonic caps are 48, 160 and 64, respectively. A zero total flux has no relative-error denominator and is reported separately.

## Solver options

The default angular solver is the optimized spectral method. Eccentric orbits use longer, checked HeunC continuation steps by default. Constant-radius orbits need no radial march.

| Option | Default | Alternative |
|---|---|---|
| `--angular` | `spectral` solves for the requested eigenpair with an internal full spectral fallback | `heunc` solves the angular equation independently |
| `--radial` | `extended` checks each proposed longer step and retries rejected steps at the standard length | `standard` uses the original step lengths |

Compare the same mode with both angular methods while leaving the radial solver unchanged.

```sh
./build/gwflux mode .7 14 .25 .5 3 1 3 2
./build/gwflux mode .7 14 .25 .5 3 1 3 2 --angular heunc
```

The independent angular HeunC solver supports $2\le\ell\le24$ and $|a\omega|\le2.5$. For generic Kerr, `--phase extended` enables a wider radial phase calculation on supported platforms. See [method details and limits](tests/README.md#method-selection).

[Plot the example spectra](plot/README.md) · [Run the numerical checks](tests/README.md)

## Citation and source attribution

C. Chen, Z. Cao, and J. Jing, “Efficient and stable computation of gravitational-wave fluxes from generic Kerr orbits via a unified Heun-function framework,” *Physical Review D* **114**, 063002 (2026). [DOI](https://doi.org/10.1103/nngm-dhpl) · [arXiv](https://arxiv.org/abs/2605.09250)

The radial HeunC recurrences in `src/heun.hpp` follow the project's MATLAB adaptations of Oleg V. Motygin's GPL-3.0 code. The distribution includes the GPL version 3 text in [COPYING](COPYING). [Upstream confluent Heun functions](https://github.com/motygin/confluent_Heun_functions)
