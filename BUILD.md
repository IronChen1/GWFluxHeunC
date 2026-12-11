# Build

[Download the source ZIP](https://github.com/IronChen1/GWFluxHeunC/archive/refs/heads/main.zip) or clone the repository:

```sh
git clone --depth 1 https://github.com/IronChen1/GWFluxHeunC.git
cd GWFluxHeunC
```

Use a C++17 compiler. The CMake build requires CMake 3.15 or later. On Windows you can also compile directly with MinGW-w64. Run these commands from the repository root. The C++ solver runs without Python, MATLAB or the MATLAB Runtime. OpenMP is optional.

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
