#!/usr/bin/env bash
# Circular equatorial Kerr orbit. Edit the parameters below, then run bash examples/linux/02_circular.sh
set -euo pipefail
a=0.34620082222366028
p=10.068290089807739
s=${S:--2}                 # Use -2 or 0 for mode. Orbit sums require -2.
angular=${ANGULAR:-spectral} # Choose spectral or heunc. Scalar modes require spectral.

# Mode indices for the mode command
ell=2
m=2

# Mode limits and tolerance for the orbit command
ell_max=18
tol=1e-6
threads=1

# Run the solver
root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)
task=${1:-mode}
base=(circular)
orbit=("$a" "$p")
flags=(--spin-weight "$s" --angular "$angular")
case "$task" in
    mode) args=("$ell" "$m") ;;
    orbit) args=("$ell_max" --tol "$tol" --threads "$threads") ;;
    *) echo "Choose mode or orbit." >&2; exit 1 ;;
esac
source "$root/examples/linux/run.bash"
