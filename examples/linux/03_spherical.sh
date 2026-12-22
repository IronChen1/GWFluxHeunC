#!/usr/bin/env bash
# Spherical Kerr orbit. Edit the parameters below, then run bash examples/linux/03_spherical.sh
set -euo pipefail
a=0.7375
p=10.037189478843736
xI=0.525
s=${S:--2}                 # Use -2 or 0 for mode. Orbit sums require -2.
angular=${ANGULAR:-spectral} # Choose spectral or heunc. Scalar modes require spectral.
nt=129  # Nodes per polar half-period

# Mode indices for the mode command
ell=2
m=2
k=0

# Mode limits and tolerance for the orbit command
ell_max=18
k_max=18
tol=1e-6
threads=1

# Run the solver
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
task=${1:-mode}
base=(spherical)
orbit=("$a" "$p" "$xI")
flags=(--spin-weight "$s" --angular "$angular" --nt "$nt")
case "$task" in
    mode) args=("$ell" "$m" "$k") ;;
    orbit) args=("$ell_max" "$k_max" --tol "$tol" --threads "$threads") ;;
    *) echo "Choose mode or orbit." >&2; exit 1 ;;
esac
source "$root/examples/linux/run.bash"
