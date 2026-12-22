# Reproduce the numerical checks

For the massless scalar energy normalization at infinity and the horizon, see [Eqs. (3.19) and (3.20) of arXiv:2507.07303](https://arxiv.org/pdf/2507.07303#page=4) for spherical orbits. The eccentric and generic examples also retain a radial harmonic.

For the single-mode Python interface, run `python -B tests/check_fields.py build/gwflux` after compilation. On Windows use `build\gwflux.exe` or `build\Release\gwflux.exe`. This test checks orbit selection, gravitational defaults, invalid parameters, and four massless scalar modes against squared reference amplitudes from [pybhpt](https://github.com/znasipak/pybhpt/blob/main/tests/test_teuk.py). Both flux conversions use the solver frequency. This tests the amplitude normalization at those points and does not independently check orbital frequencies or mode truncation.

Run from the repository root after building with CMake.

```sh
cd build
ctest -C Release --output-on-failure
cd ..
python tests/check_examples.py build/gwflux
```

The Python check uses the standard library and compares the two signed energy sums for each bundled list against saved pybhpt 1.0.0 results (source commit `ac4f3ca`, `AUTO`, `nsamples=256`). The four lists contain 4,032, 299, 3,135 and 3,400 modes, respectively. The single circular orbit here has $p/M=10.068290089807739$; the timing comparison for circular orbits covered twelve radii. The reference values apply to these specific lists and grid settings.

## Method selection

The JSON summary records `angular`, `radial`, `phase` and `map`. For `mode` and `list` these fields go to standard error. The CSV columns stay unchanged.

- `--angular spectral` (default) seeks one eigenpair of the five-diagonal angular matrix. If the Gershgorin interval overlaps another row or the iteration or residual check fails, the solver uses the full eigensystem. At zero spheroidicity it evaluates the spherical harmonic directly.
- `--angular heunc` tracks the eigenvalue from the spherical limit, matches two regular polar solutions at the equator, checks the angular node count and normalizes with two quadrature orders. It requires $2\le\ell\le24$ and $|a\omega|\le2.5$. The solver reports an error outside this range.

### Radial continuation and source integration

`--radial extended` is the default for eccentric orbits. It tests the Taylor tail and the radial equation at the midpoint and endpoint of each longer step. A failed check triggers a retry at the original step length. Use `--radial standard` for comparison. The reported policy is `fixed` for circular and spherical orbits, which have constant radius.

For generic Kerr, `--phase extended` computes radial orbit samples and the oscillatory phase in `long double`, with a correction for the angle rounded to double before the sine and cosine calls. This keeps the radial wave functions, angular eigenproblem and stored fluxes in their usual precision. `--phase auto` uses `double`. This option requires more mantissa bits in `long double` than in `double`.

Choose at most one of `--uniform`, `--time-grid`, `--bi-power LOW HIGH` and `--half-angle G`. The first three are candidates for generic `auto`. The last is manual. For $0\le u\le1$ it uses

$$q_r=2\,\operatorname{atan2}\left(G\sin(\pi u/2),\cos(\pi u/2)\right),\qquad
\frac{d(q_r/\pi)}{du}=\frac{G}{G^2\sin^2(\pi u/2)+\cos^2(\pi u/2)}.$$

$G=1$ is uniform, $G>1$ puts more nodes near apastron, and $G<1$ puts more near periastron. The CLI accepts $1/32\le G\le32$. Compare successive grids and check both signed fluxes whenever you change a map. For a nearly zero reference flux, inspect the absolute changes as well.
