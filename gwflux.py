"""Single-mode Python interface to the GWFluxHeunC executable (Python 3.8+)."""

import base64
import csv
from dataclasses import asdict, dataclass
import io
import json
import math
from numbers import Real
import os
from pathlib import Path
import subprocess
import sys
from typing import Mapping


@dataclass(frozen=True)
class Flux:
    family: str
    s: int
    ell: int
    m: int
    n: int
    k: int
    omega: float
    flux_inf: float
    flux_hor: float
    angular: str
    radial: str
    nr: int
    nt: int
    mapping: str


def _number(name, v):
    if isinstance(v, bool) or not isinstance(v, Real) or not math.isfinite(v):
        raise ValueError(f"{name} must be a finite real number.")
    return float(v)


def _integer(name, v):
    x = _number(name, v)
    if not x.is_integer() or abs(x) > 2147483647:
        raise ValueError(f"{name} must be an integer in the solver's range.")
    return int(x)


def _executable():
    if os.environ.get("GWFLUX_EXE"):
        candidates = [Path(os.environ["GWFLUX_EXE"]).expanduser().resolve()]
    else:
        root = Path(__file__).resolve().parent / "build"
        name = "gwflux.exe" if os.name == "nt" else "gwflux"
        candidates = [root / name, root / "Release" / name]
    for exe in candidates:
        if exe.is_file():
            return str(exe)
    raise FileNotFoundError(f"Build the supplied C++ project first. Expected {candidates[0]}")


def _make_command(a, p, e, xI, ell, m, n, k, s, setting):
    a, p, e, xI = [_number(key, v) for key, v in zip(("a", "p", "e", "xI"), (a, p, e, xI))]
    ell, m, n, k, s = [_integer(key, v) for key, v in
                       zip(("ell", "m", "n", "k", "s"), (ell, m, n, k, s))]
    if s not in (-2, 0):
        raise ValueError("Supported s values are -2 (gravity) and 0 (massless scalar).")
    if abs(a) >= 1 or p <= 0 or not 0 <= e < 1 or not 0 < abs(xI) <= 1:
        raise ValueError("Require |a|<1, p>0, 0<=e<1 and 0<|xI|<=1. Exactly polar xI=0 is unsupported.")
    if ell < abs(s) or abs(m) > ell:
        raise ValueError("Require ell >= |s| and |m| <= ell.")
    if setting is not None and not isinstance(setting, Mapping):
        raise TypeError("setting must be a dictionary.")
    cfg = dict(setting or {})
    angular = cfg.pop("angular", "spectral")
    radial = cfg.pop("radial", "extended")
    nr = _integer("nr", cfg.pop("nr", 129))
    nt = _integer("nt", cfg.pop("nt", 129))
    mapping = cfg.pop("mapping", "uniform")
    phase = cfg.pop("phase", "auto")
    if angular not in ("spectral", "heunc") or (s == 0 and angular != "spectral"):
        raise ValueError("Use angular='spectral' or 'heunc'. For s=0 only 'spectral' is supported.")
    if radial not in ("standard", "extended"):
        raise ValueError("radial must be 'standard' or 'extended'.")
    if phase not in ("auto", "double", "extended"):
        raise ValueError("phase must be 'auto', 'double' or 'extended'.")

    moving_r, moving_theta = e != 0, abs(xI) != 1
    if not moving_r and n != 0:
        raise ValueError("e=0 fixes the radius. Set n=0.")
    if not moving_theta and k != 0:
        raise ValueError("An equatorial orbit (|xI|=1) requires k=0.")
    if (moving_r and nr < 2) or (moving_theta and nt < 2):
        raise ValueError("Each varying coordinate needs at least two grid nodes.")
    if not moving_r:
        nr, radial = 1, "fixed"
    if not moving_theta:
        nt = 1

    # Circular CLI assumes Lz>0. Reflection in azimuth reverses a and m
    # together. Retain the caller's m in the result and the signed omega.
    if not moving_r and not moving_theta:
        family = "circular"
        sign = 1 if xI > 0 else -1
        args = ["circular", "mode", sign*a, p, ell, sign*m]
    elif not moving_theta:
        family = "eccentric"
        args = ["eccentric", "mode", a, p, e, ell, m, n, "--lz-sign", int(xI)]
    elif not moving_r:
        family = "spherical"
        args = ["spherical", "mode", a, p, xI, ell, m, k]
    else:
        family = "generic"
        args = ["mode", a, p, e, xI, ell, m, n, k]
    args.extend(["--spin-weight", s, "--angular", angular])
    if moving_r:
        args.extend(["--nr", nr, "--radial", radial])
    if moving_theta:
        args.extend(["--nt", nt])
    if family == "generic":
        args.extend(["--phase", phase])
    elif phase != "auto":
        raise ValueError("The phase precision option requires a generic orbit.")
    if mapping == "time" and moving_r:
        args.append("--time-grid")
    elif mapping == "bi_power" and family == "generic":
        powers = cfg.pop("powers", (3.8, 5.0))
        if not isinstance(powers, (tuple, list)) or len(powers) != 2:
            raise ValueError("powers must contain the two endpoint exponents.")
        args.extend(["--bi-power", _number("low", powers[0]), _number("high", powers[1])])
    elif mapping == "half_angle" and family == "generic":
        args.extend(["--half-angle", _number("stretch", cfg.pop("stretch", 2.0))])
    elif mapping != "uniform":
        raise ValueError("Use uniform, time (e>0), bi_power or half_angle (generic only).")
    if cfg:
        raise ValueError(f"Unknown or inapplicable single-mode settings: {list(cfg)}")
    info = dict(family=family, s=s, ell=ell, m=m, n=n, k=k, angular=angular,
                radial=radial, nr=nr, nt=nt, mapping=mapping if moving_r else "fixed")
    return [str(v) for v in args], info


def gwflux(a, p, e, xI, ell, m, n, k, s=-2, setting=None):
    """Return one signed mode, with no symmetry multiplier or mode sum.

    s=-2 uses gravitational perturbations, s=0 a unit massless scalar charge.
    The orbit family follows e and xI. See examples for method and grid options.
    """
    if isinstance(s, Mapping) and setting is None:  # Original nine-argument form.
        s, setting = -2, s
    args, info = _make_command(a, p, e, xI, ell, m, n, k, s, setting)
    proc = subprocess.run([_executable()] + args, capture_output=True,
                          encoding="utf-8", errors="replace")
    if proc.returncode:
        raise RuntimeError(proc.stderr.strip() or f"gwflux exited with status {proc.returncode}.")
    rows = list(csv.DictReader(io.StringIO(proc.stdout)))
    if len(rows) != 1:
        raise RuntimeError("Expected one CSV mode from gwflux.")
    row = rows[0]
    cli_m = -info["m"] if info["family"] == "circular" and xI < 0 else info["m"]
    if tuple(int(row[t]) for t in ("ell", "m", "n", "k")) != (info["ell"], cli_m, info["n"], info["k"]):
        raise RuntimeError("The solver returned a different mode.")
    values = {t: float(row[t]) for t in ("omega", "flux_inf", "flux_hor")}
    if not all(math.isfinite(v) for v in values.values()) or values["flux_inf"] < 0:
        raise RuntimeError("Invalid flux or frequency returned by gwflux.")
    return Flux(**info, **values)


if __name__ == "__main__":
    # The PowerShell wrapper encodes its argument array to avoid shell quoting.
    try:
        if len(sys.argv) != 3 or sys.argv[1] != "--json":
            raise ValueError("Use 'from gwflux import gwflux' or load gwflux.ps1.")
        params = json.loads(base64.b64decode(sys.argv[2], validate=True).decode("utf-8"))
        if not isinstance(params, list) or len(params) not in (8, 9, 10):
            raise ValueError("Expected [a,p,e,xI,ell,m,n,k,s,setting]. s and setting are optional.")
        print(json.dumps(asdict(gwflux(*params)), allow_nan=False))
    except (ValueError, TypeError, OSError, RuntimeError, KeyError, OverflowError) as exc:
        print(f"gwflux: {exc}", file=sys.stderr)
        sys.exit(1)
