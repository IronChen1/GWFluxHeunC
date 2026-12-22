#!/usr/bin/env bash
# Generic Kerr orbit. Edit the parameters below, then run bash examples/linux/04_generic.sh
set -euo pipefail
a=0.9
p=6
e=0.1
xI=0.9396926207859084
s=${S:--2}                 # Use -2 or 0 for mode. Orbit sums require -2.
angular=${ANGULAR:-spectral} # Choose spectral or heunc. Scalar modes require spectral.
radial=${RADIAL:-extended}   # extended or standard
nr=129  # Nodes per radial half-period
nt=129  # Nodes per polar half-period
mapping=()  # Try mapping=(--bi-power 3.8 5) or mapping=(--time-grid)

# Mode indices for the mode command
ell=2
m=2
n=0
k=0

# Mode limits and tolerance for the orbit command
ell_max=17
n_max=15
k_max=14
tol=1e-6
threads=1

# Run the solver
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
task=${1:-mode}
base=()
orbit=("$a" "$p" "$e" "$xI")
flags=(--spin-weight "$s" --angular "$angular" --radial "$radial" --nr "$nr" --nt "$nt" "${mapping[@]}")
case "$task" in
    mode) args=("$ell" "$m" "$n" "$k") ;;
    orbit) args=("$ell_max" "$n_max" "$k_max" --tol "$tol" --threads "$threads") ;;
    auto) args=(--tol "$tol" --threads "$threads") ;;
    *) echo "Choose mode, orbit or auto." >&2; exit 1 ;;
esac
source "$root/examples/linux/run.bash"
