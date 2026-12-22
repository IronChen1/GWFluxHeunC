"""Single-mode dispatch and flux normalization checks. No pybhpt install required."""

import math
import os
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from gwflux import gwflux, _make_command

# Squared moduli computed from the four s=0 reference amplitudes in
# https://github.com/znasipak/pybhpt/blob/main/tests/test_teuk.py
# Input index order here is ell, m, n, k. Last two columns are |Up|^2 and |In|^2.
reference = [
    ("circular",  (0.9, 5,   0,   1,   6, 2, 0,  0), 8.250035904678196e-12, 7.116152031763427e-15),
    ("eccentric", (0.9, 5,   0.5, 1,   3, 1, 5,  0), 1.7033904818700408e-9, 1.3973188135321865e-9),
    ("spherical", (0.9, 6.5, 0,   0.5, 13,2, 0, -5), 4.389252109416711e-31, 2.492439167537101e-35),
    ("generic",   (0.9, 6.5, 0.3, 0.5, 4, 2, 2, -4), 2.3222351812581303e-12, 1.3272140456368728e-13),
]


def main():
    exe = str(Path(sys.argv[1]).resolve())
    os.environ["GWFLUX_EXE"] = exe
    for family, params, up, inc in reference:
        a = params[0]
        size = 513 if family == "generic" else 257
        f = gwflux(*params, 0, {"nr": size, "nt": size})
        if f.s != 0 or f.family != family or f.omega == 0:
            raise AssertionError(f)
        # Use the solver frequency in both conversions, isolating amplitude normalization.
        rp = 1 + math.sqrt(1-a*a)
        inf = f.omega**2 * up/(4*math.pi)
        hor = (2*rp*f.omega-a*f.m)*f.omega*inc/(4*math.pi)
        err = max(abs(f.flux_inf/inf-1), abs(f.flux_hor/hor-1))
        print(f"{family:10s} scalar max relative difference = {err:.3e}")
        if not err < 1e-7:
            raise AssertionError(f)
    for args in [(0,10,.2,1,2,2,1,0), (.5,12,0,1,2,2,0,0),
                 (.7,10,0,.5,2,2,0,1), (.9,6,.1,.94,2,2,0,0)]:
        default = gwflux(*args)
        if default.s != -2 or default != gwflux(*args,-2,{"angular":"spectral"}):
            raise AssertionError(default)
    for params in [(0,10,.2,1,2,2,1,1,-2,{}), (.9,6,0,.5,2,2,1,0,-2,{}),
                   (.5,12,0,1,2,2,0,0,-1,{}), (.5,12,0,1,2,2,0,0,0,{"angular":"heunc"}),
                   (.5,12,0,0,2,2,0,0,-2,{}), (.5,12,0,1,2,2,0,0,-2,{"tol":1e-6})]:
        try:
            _make_command(*params)
        except ValueError:
            continue
        raise AssertionError("Invalid parameters accepted: " + str(params))
    for args in [["circular","mode",".5","12","2","2","--spin-weight","-1"],
                 ["circular","orbit",".5","12","4","--spin-weight","0"],
                 ["auto",".5","12",".1",".5","--spin-weight","0"]]:
        p = subprocess.run([exe] + args, capture_output=True)
        if p.returncode != 1 or p.stdout:
            raise AssertionError("Unexpected handling of unsupported field: " + str(args))


if __name__ == "__main__":
    main()
