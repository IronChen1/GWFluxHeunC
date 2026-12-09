# GWFluxHeunC

GWFluxHeunC computes gravitational-wave energy fluxes at infinity and at the horizon for bound black-hole orbits using radial solutions built from confluent Heun functions. The code is developed and maintained by Changkai Chen.

| Version | How to run it | Start here |
|---|---|---|
| C++17 solver | Build on Linux or Windows. Choose an orbit and mode bounds on the command line. Python and MATLAB plotting scripts are included. | [C++ guide and four worked examples](cpp/README.md) |
| MATLAB application | Install the flux calculator and MATLAB Runtime R2025a. | [Installation and user guide](#matlab-application) · [Windows installer](https://github.com/IronChen1/GWFluxHeunC/releases/download/matlab-v1.0/GW_Flux_Calculator.exe) · [Linux installer](https://github.com/IronChen1/GWFluxHeunC/releases/download/matlab-v1.0/GW_Flux_Calculator.install) |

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

## MATLAB application

Download one installer for your platform: [Windows (.exe)](https://github.com/IronChen1/GWFluxHeunC/releases/download/matlab-v1.0/GW_Flux_Calculator.exe) or [Linux (.install)](https://github.com/IronChen1/GWFluxHeunC/releases/download/matlab-v1.0/GW_Flux_Calculator.install). Both use MATLAB Runtime R2025a. The [release page](https://github.com/IronChen1/GWFluxHeunC/releases/tag/matlab-v1.0) also provides SHA-256 checksums and the original BitTorrent files. For installation help, contact **ckchen@mail.bnu.edu.cn**.

### Windows

#### 1. Install MATLAB Runtime R2025a
1. Extract `MATLAB_Runtime_R2025a_win64.zip`.
2. Run `setup.exe`.
3. Accept the license agreement and follow the wizard.
4. Default path: `C:\Program Files\MATLAB\MATLAB Runtime\R2025a`.
5. Wait 5–10 minutes, then **restart your computer**.

#### 2. Install Application
1. Double-click `GW_Flux_Calculator.exe` (the installer).
2. Follow the installation wizard.
3. Default install folder: `C:\Program Files\GW_Flux_Calculator`.

#### 3. Run Application
1. Open the installation folder.
2. **Double-click `GW_Flux_Calculator.exe`**.
3. A **parameter input window** will pop up automatically.
4. Enter the black hole spin parameter `a` (must satisfy `|a| < 1`, e.g., `0.5`) and click **OK**.

#### 4. Output Files
- The program automatically generates a report: `GWFlux_Report_a=0.X.txt`
- **Location:** Usually saved in the application folder or `C:\Users\<YourName>\Documents\MATLAB\`.
- **Content:** Parameter config, total energy flux summary, and detailed mode components (16 significant digits).

---

### Linux

#### 1. Install MATLAB Runtime R2025a
1. Extract `MATLAB_Runtime_R2025a_glnxa64.zip`.
2. Open terminal in the extracted folder and run:
   ```bash
   sudo ./install
   ```
   Follow the installation wizard (accept license, choose default path).

3. **Configure Environment Variables** (Critical):
   ```bash
   echo 'export LD_LIBRARY_PATH=/usr/local/MATLAB/MATLAB_Runtime/R2025a/runtime/glnxa64:/usr/local/MATLAB/MATLAB_Runtime/R2025a/bin/glnxa64:/usr/local/MATLAB/MATLAB_Runtime/R2025a/sys/os/glnxa64:$LD_LIBRARY_PATH' >> ~/.bashrc
   source ~/.bashrc
   ```

4. **Install System Dependencies** (Ubuntu/Debian):
   ```bash
   sudo apt install -y libx11-6 libxrender1 libxtst6 libstdc++6 libgomp1
   ```

#### 2. Install Application
```bash
chmod +x GW_Flux_Calculator.install
./GW_Flux_Calculator.install
```
Default install path: `~/GW_Flux_Calculator`

#### 3. Run Application

**Method 1: Using the Run Script (Recommended)**

1. Navigate to your installation directory:
   ```bash
   cd ~/GW_Flux_Calculator/application/
   ```
   *(Note: This is an example path. Your actual path depends on where you installed the application.)*

2. Run the executable script:
   ```bash
   ./run_GW_Flux_Calculator.sh /usr/local/MATLAB/MATLAB_Runtime/R2025a
   ```
   *(Note: `/usr/local/MATLAB/MATLAB_Runtime/R2025a` is the example Runtime path. Replace it with your actual MATLAB Runtime installation path if different.)*

3. The terminal will prompt:
   ```text
   Please enter the spin parameter a (|a| < 1):
   ```
   Type your value (e.g., `0.5`) and press Enter.

**Method 2: Direct Execution (If Environment Variables are Set)**

If you've configured `LD_LIBRARY_PATH` correctly (Step 1.3), you can also run:
```bash
cd ~/GW_Flux_Calculator/application/
./GW_Flux_Calculator
```
Then enter parameter `a` when prompted.

#### 4. Output Files
- The program automatically generates: `GWFlux_Report_a=0.X.txt`
- **Location:** Typically `/root/MathWorks/MatlabRuntimeCache/R2025a/` or the current working directory (if writable).
- **Content:** Same as Windows version.

---
**Version:** 1.0 | **MATLAB Runtime:** R2025a | **Support:** ckchen@mail.bnu.edu.cn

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
