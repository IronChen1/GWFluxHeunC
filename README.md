# GWFluxHeunC

GWFluxHeunC is a C++17 solver that computes gravitational-wave energy fluxes at infinity and at the horizon for bound black-hole orbits using radial solutions built from confluent Heun functions. The code is developed and maintained by Changkai Chen.

## C++ quick start

[Download the C++ source ZIP](https://github.com/IronChen1/GWFluxHeunC/archive/refs/heads/main.zip), or clone the current source with `git clone --depth 1 https://github.com/IronChen1/GWFluxHeunC.git`.

From the repository root on Linux, build the solver and compute the energy fluxes of a circular equatorial Kerr orbit with $a/M=0.34620082222366028$, $p/M=10.068290089807739$, and $\ell_{\max}=18$.

```sh
cmake -S cpp -B cpp/build -DCMAKE_BUILD_TYPE=Release
cmake --build cpp/build
./cpp/build/gwflux circular orbit 0.34620082222366028 10.068290089807739 18
```

The JSON output includes `flux_inf` (energy radiated to infinity) and `flux_hor` (energy flowing into the horizon). For Windows build commands, mode cutoffs, expected fluxes and plotting instructions for eccentric Schwarzschild, circular equatorial Kerr, spherical Kerr and generic Kerr orbits, see the [C++ guide](cpp/README.md).

The C++ solver uses a uniform grid of **128 intervals per varying half-period** by default. For a generic Kerr orbit this gives $129\times129$ nodes including the endpoints, equivalent to `--nr 129 --nt 129`.

**Try the four examples.** On Windows, follow the [direct MinGW-w64 build instructions](cpp/README.md#windows-with-mingw-w64-only). To check your build against the saved pybhpt fluxes for all four example mode lists, run the following from the repository root:

```powershell
cd cpp
py tests/check_examples.py build/gwflux.exe
```

On Linux, use `python3 tests/check_examples.py build/gwflux` from `cpp/`. This check uses only the Python standard library. The [orbit examples](cpp/README.md#compute-the-orbit-averaged-flux) give the parameters and mode bounds for computing each total flux.

## Energy flux by multipole degree

![Energy flux by multipole degree for four orbits: eccentric Schwarzschild, circular equatorial Kerr, spherical Kerr and generic Kerr](cpp/examples/mode_spectra.png)

Each panel follows a single orbit. Each blue circle gives the energy flux to infinity from the example modes at **that value of $\ell$**. Each red square gives the absolute value of their signed horizon flux. For the generic Kerr orbit (lower right), each $\ell$ includes $m=1,\ldots,\ell$, $n=0,\ldots,4$ and $k=0,\ldots,3$. The downward trend shows how the flux is distributed among multipoles in that sample. [Mode lists, orbit parameters and plotting commands](cpp/README.md#energy-flux-at-each-multipole-degree)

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
