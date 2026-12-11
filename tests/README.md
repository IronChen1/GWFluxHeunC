# Reproduce the numerical checks

Start in the repository root after completing the [CMake build](../README.md#build).

```sh
cd build
ctest -C Release --output-on-failure
cd ..
python tests/check_examples.py build/gwflux
```

The Python check uses the standard library and compares the two signed energy sums for each bundled list against saved pybhpt 1.0.0 results (source commit `ac4f3ca`, `AUTO`, `nsamples=256`). The four lists contain 4,032, 299, 3,135 and 3,400 modes, respectively. The single circular orbit here has $p/M=10.068290089807739$; the timing comparison for circular orbits covered twelve radii. The reference values apply to these specific lists and grid settings.

The same source passed all eight CTest cases on Linux (GCC 11.4) and native Windows (MinGW-w64 GCC 8.1). Across the four bundled mode lists and both fluxes, the largest relative difference from the saved pybhpt sums was $2.34\times10^{-13}$ or less on each platform. These checks compare the explicit mode lists; the orbit-averaged examples above use their own truncation bounds.
