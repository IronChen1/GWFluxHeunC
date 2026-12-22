# Compute a single mode with GWFluxHeunC

```text
gwflux(a, p, e, xI, ell, m, n, k, s, setting)
```

The first eight arguments specify a gravitational mode. The function chooses the orbit family from the eccentricity and inclination. Use the optional ninth argument `s` to select the field and the tenth argument `setting` to change the numerical method or grid.

## 1. Build and run your first mode

Open a terminal in the repository root, where you can see `CMakeLists.txt`, `src` and `gwflux.py`. Both wrappers use Python 3.8 or later and only the standard library. Follow the instructions for your platform.

### Windows PowerShell

Install MinGW-w64 and Python, then make sure both are on your PATH. Run the following commands in PowerShell.

```powershell
python --version
g++ --version
New-Item -ItemType Directory -Force build | Out-Null
windres -I src/windows src/windows/gwflux.rc -O coff -o build/gwflux_res.o
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -fopenmp src/main.cpp build/gwflux_res.o -o build/gwflux.exe
. .\gwflux.ps1
$f = gwflux(0.5,12,0,1,2,2,0,0)
$f
```

In each new PowerShell session, return to the project folder and run `. .\gwflux.ps1` again. Leave a space between the dots. Rebuild only when the C++ sources change. If your execution policy blocks scripts, use the Python interface below.

### Linux

With GCC, CMake and Python 3 installed, run these commands from the repository root.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 2
python3 -c 'from gwflux import gwflux; print(gwflux(0.5,12,0,1,2,2,0,0))'
```

You can also build directly with a C++17 compiler that supports OpenMP.

```bash
mkdir -p build
g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off -fopenmp src/main.cpp -o build/gwflux
./build/gwflux circular mode 0.5 12 2 2
```

### Check the result

Both examples compute the same mode of a circular equatorial Kerr orbit. Expect values close to those below.

| Field | Example value | Meaning |
|---|---:|---|
| `family` | `circular` | Circular equatorial orbit |
| `s` | −2 | Gravitational perturbation |
| `omega` | 0.0475406967231 | Signed mode frequency |
| `flux_inf` | 1.00124280370e-5 | Energy flux to infinity |
| `flux_hor` | −4.61097871969e-9 | Signed horizon flux. A negative value means the black hole loses energy. |

Each call returns one mode without a factor of two. See Section 5 for orbit-averaged sums.

## 2. Choose an orbit and mode

Use geometric units $G=c=M=1$. The dimensionless spin is `a`, the semilatus rectum is `p`, and the eccentricity is `e`. For circular and spherical orbits, `p` equals the orbital radius. Set `xI` to the cosine of the inclination, for example `0.5` for 60°. Choose a stable bound orbit with $|a|<1$, $p>0$, $0\le e<1$ and $0<|x_I|\le1$. Exactly polar orbits are unsupported.

| Orbit | Inputs | Mode restrictions | Returned family |
|---|---|---|---|
| Eccentric equatorial Schwarzschild | `a=0, e>0, xI=1` | `k=0` | eccentric |
| Circular equatorial Kerr | `e=0, abs(xI)=1` | `n=k=0` | circular |
| Spherical Kerr | `e=0, 0<abs(xI)<1` | `n=0` | spherical |
| Generic Kerr | `e>0, 0<abs(xI)<1` | Both `n` and `k` may vary | generic |

Equatorial eccentric Kerr orbits also use `eccentric`. Setting `a=0` preserves the chosen orbital plane. The wrapper compares inputs to 0 and ±1 exactly. For circular orbits with `xI=-1`, it reverses the signs of `a` and `m` for the positive-axial-angular-momentum convention of the circular solver and returns the original `m`.

Use integer angular indices `ell, m` with $\ell\ge |s|$ and $|m|\le\ell$. Enter the **radial index n before the polar index k**. Both are integers.

### PowerShell

```powershell
. .\gwflux.ps1
$setting = @{angular='spectral'; radial='extended'; nr=129; nt=129}
$f1 = gwflux(0, 10, 0.2, 1, 2, 2, 1, 0, -2, $setting)
$f2 = gwflux(0.5, 12, 0, 1, 2, 2, 0, 0, -2, $setting)
$f3 = gwflux(0.7375, 10.037189478843736, 0, 0.525, 2, 2, 0, 0, -2, $setting)
$f4 = gwflux(0.9, 6, 0.1, 0.9396926207859084, 2, 2, 0, 0, -2, $setting)
$f1, $f2, $f3, $f4 | Format-Table family,s,ell,m,n,k,flux_inf,flux_hor
$f1, $f2, $f3, $f4 | Export-Csv -Path four_modes.csv -NoTypeInformation
```

### Python on Linux or Windows

Save the following as `demo.py` in the repository root. Run `python3 demo.py` on Linux or `python demo.py` on Windows.

```python
from gwflux import gwflux

setting = {"angular": "spectral", "radial": "extended", "nr": 129, "nt": 129}

# Eccentric Schwarzschild, circular Kerr, spherical Kerr and generic Kerr
f1 = gwflux(0, 10, 0.2, 1, 2, 2, 1, 0, -2, setting)
f2 = gwflux(0.5, 12, 0, 1, 2, 2, 0, 0, -2, setting)
f3 = gwflux(0.7375, 10.037189478843736, 0, 0.525, 2, 2, 0, 0, -2, setting)
f4 = gwflux(0.9, 6, 0.1, 0.9396926207859084, 2, 2, 0, 0, -2, setting)

for f in (f1, f2, f3, f4):
    print(f.family, f.s, f.omega, f.flux_inf, f.flux_hor)
```

## 3. Select the field

Use `s=-2` for gravitational flux per squared particle mass or `s=0` for massless scalar flux per squared scalar charge. These fields have different sources and normalizations. The scalar solver uses spectral angular functions and HeunC radial functions for single modes and explicit mode lists. Other spin weights, including electromagnetic `s=-1`, raise an error.

```powershell
# Change only the field for the same orbit and mode.
$gravity = gwflux(0.9,5,0,1,6,2,0,0,-2)
$scalar  = gwflux(0.9,5,0,1,6,2,0,0,0)
$gravity, $scalar | Format-Table s,flux_inf,flux_hor
```

```python
from gwflux import gwflux
gravity = gwflux(0.9, 5, 0, 1, 6, 2, 0, 0, -2)
scalar  = gwflux(0.9, 5, 0, 1, 6, 2, 0, 0,  0)
print(scalar.flux_inf, scalar.flux_hor)
```

The scalar example gives approximately `1.79948263e-14` at infinity and `-1.24181124e-16` at the horizon. Without Python, run `./build/gwflux circular mode 0.9 5 6 2 --spin-weight 0`.

## 4. Change the method or refine the grid

Omit `setting` for the defaults, or specify only the options you want to change. For gravitational modes, you can also pass the settings as the ninth argument.

| Option | Default | When to change it |
|---|---|---|
| `angular` | `spectral` | Use `heunc` to cross-check gravitational modes with $2\le\ell\le24$ and $\lvert a\omega\rvert\le2.5$. |
| `radial` | `extended` | Use `standard` to compare the original step sizes with the optimized steps for eccentric orbits. Both use radial HeunC functions. |
| `nr`, `nt` | 129 each | Radial and polar nodes per half-period, including endpoints. A grid of 129 nodes has 128 intervals. A fixed coordinate uses one node. |
| `mapping` | `uniform` | Eccentric orbits support `time`. Generic orbits also support `bi_power` with `powers` or `half_angle` with `stretch`. |
| `phase` | `auto` | Generic orbits support `double` and `extended`. The latter requires a platform where long double has more precision than double. |

```powershell
# Cross-check a gravitational mode with angular HeunC and standard radial steps.
$setting = @{angular='heunc'; radial='standard'}
$f = gwflux(0.9,6,0.1,0.9396926207859084,2,2,0,0,-2,$setting)
$f.flux_inf
$f.flux_hor

# Use spectral angular functions and a two-power map. Refine only the radial grid.
$setting = @{nr=257; nt=129; mapping='bi_power'; powers=@(3.8,5)}
$f = gwflux(0.9,6,0.1,0.9396926207859084,2,2,0,0,-2,$setting)
$f
```

```python
from gwflux import gwflux
setting = {"nr": 257, "nt": 129, "mapping": "bi_power", "powers": [3.8, 5]}
f = gwflux(0.9, 6, 0.1, 0.9396926207859084, 2, 2, 0, 0, -2, setting)
print(f)
```

## 5. Run Bash examples and sum over modes

Edit the orbit, mode and method near the top of each script. The scripts use the repository's reference orbits, which differ slightly from some examples in Section 2. They require Bash 4.4 or later and the compiled solver. Each run prints the result and saves a copy in `results/`.

```bash
# Compute one mode and write CSV.
bash examples/linux/01_schwarzschild.sh mode
bash examples/linux/02_circular.sh mode
bash examples/linux/03_spherical.sh mode
bash examples/linux/04_generic.sh mode

# Change the field or method for the same generic orbit.
S=0 bash examples/linux/04_generic.sh mode
ANGULAR=heunc RADIAL=standard bash examples/linux/04_generic.sh mode

# Sum gravitational modes up to the specified limits and write JSON.
bash examples/linux/01_schwarzschild.sh orbit
bash examples/linux/02_circular.sh orbit
bash examples/linux/03_spherical.sh orbit
bash examples/linux/04_generic.sh orbit

# Adapt both the grid and the mode range. This can take longer.
bash examples/linux/04_generic.sh auto
```

On Windows, try `.\build\gwflux.exe circular orbit 0.5 12 18`. The [README](README.md) gives commands for the other families.

For `orbit`, check both `grid_pass` and `tail_pass`. For `auto`, inspect `converged` and `reason`. Exit code 2 means that the solver returned a result but some checks failed. A single-mode call does not check grid convergence or mode truncation.
