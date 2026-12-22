"""Check that resource limits and invalid map options cannot claim convergence."""
import json
import subprocess
import sys

binary = sys.argv[1]
base = [binary, "auto", ".5", "12", ".3", ".4", "--ell-cap", "5",
        "--n-cap", "3", "--k-cap", "3", "--uniform"]


def limited(*args):
    result = subprocess.run([*base, *args], text=True, capture_output=True)
    assert result.returncode == 2, (result.stdout, result.stderr)
    report = json.loads(result.stdout)
    assert not report["converged"]
    assert len(report["history"]) == 1
    return report


# The high Fourier tails cannot be resolved with these very small caps.
coarse = limited("--nr", "5", "--nt", "5", "--nr-max", "5", "--nt-max", "5")
assert coarse["reason"] == "grid_cap" and not coarse["grid_pass"]
fine = limited("--nr", "65", "--nt", "65", "--tol", "0.01")
assert fine["reason"] == "harmonic_tails" and fine["grid_pass"] and not fine["tail_pass"]

invalid = subprocess.run([binary, "auto", ".5", "12", ".3", ".4", "--bi-power", "1", "1e200"],
                         text=True, capture_output=True)
assert invalid.returncode == 1 and "exponents" in invalid.stderr
