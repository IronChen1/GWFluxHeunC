# GWFluxHeunC

GWFluxHeunC is a C++17 solver for gravitational-wave energy fluxes at infinity and at the horizon. It uses confluent Heun functions to compute fluxes for eccentric Schwarzschild orbits and circular equatorial, spherical, and generic Kerr orbits.

## Quick start

From the repository root on Linux, build with CMake 3.15 or later and compute a single circular Kerr mode:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build
./build/gwflux circular mode 0.5 12 2 2
```

This example uses spin $a/M=0.5$, radius $r/M=12$, and mode $\ell=m=2$. The output gives the signed energy fluxes `flux_inf` and `flux_hor`.

- [Build on Windows or Linux](BUILD.md)
- [Run the four orbit examples and choose grid and mode bounds](examples/README.md)
- [Plot the flux by multipole degree with Python or MATLAB](plot/README.md)
- [Run the numerical checks against pybhpt](tests/README.md)

## Citation

C. Chen, Z. Cao, and J. Jing, *Physical Review D* **114**, 063002 (2026). [DOI](https://doi.org/10.1103/nngm-dhpl) · [arXiv](https://arxiv.org/abs/2605.09250) · [BibTeX](citation.bib)

The radial HeunC recurrences in `src/heun.hpp` follow the project's MATLAB adaptations of Oleg V. Motygin's GPL-3.0 code. The distribution includes the GPL version 3 text in [COPYING](COPYING). [Upstream confluent Heun functions](https://github.com/motygin/confluent_Heun_functions)
