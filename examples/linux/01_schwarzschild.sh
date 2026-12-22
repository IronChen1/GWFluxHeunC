#!/usr/bin/env bash
# Eccentric Schwarzschild orbit. Edit the parameters below, then run bash examples/linux/01_schwarzschild.sh
set -euo pipefail
a=0
p=9.9888347820624936
e=0.42857510266944454
s=${S:--2}                 # Use -2 or 0 for mode. Orbit sums require -2.
angular=${ANGULAR:-spectral} # Choose spectral or heunc. Scalar modes require spectral.
radial=${RADIAL:-extended}   # extended or standard
nr=257  # Nodes per radial half-period

# Mode indices for the mode command
ell=2
m=2
n=1

# Mode limits and tolerance for the orbit command
ell_max=20
n_max=35
tol=1e-6
threads=1

# Run the solver
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
task=${1:-mode}
base=(eccentric)
orbit=("$a" "$p" "$e")
flags=(--spin-weight "$s" --angular "$angular" --radial "$radial" --nr "$nr")
case "$task" in
    mode) args=("$ell" "$m" "$n") ;;
    orbit) args=("$ell_max" "$n_max" --tol "$tol" --threads "$threads") ;;
    *) echo "Choose mode or orbit." >&2; exit 1 ;;
esac
source "$root/examples/linux/run.bash"
