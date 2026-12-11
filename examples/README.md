# Compute the orbit-averaged flux

Run the examples from the repository root.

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
