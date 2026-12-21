"""Load the P_m coefficients of Psi_j^n from ../phase/psi/ and build a TaylorF2-like
frequency-domain waveform from them.

Convention (phase/phase_3PN.ipynb):
    Psi_j^n = 2 pi f t_c - phi_c - pi/4 - 3j/(256 eta x^(5/2)) * sum_m P_m x^(m/2)
with x = (2 pi M f / j)^(2/3) and chi = f / f0 (f0 = frequency where e0 is defined).
The dominant (circular-like) harmonic is j = 2, n = -2: with that choice the
circular limit of P_m is the usual TaylorF2 coefficient (e.g. P2 -> 3715/756 + 55/9 eta).

The P_m are read from P_cache/P<m>_e<k>.txt (j = 2, n = -2) and P_cache/j2_n-3/ (j = 2, n = -3),
written by prepare_P_cache.ipynb (Sage): already expanded, with flagHF = 0 fixed and split into e0^0, e0^2, e0^4.
Re-run that notebook whenever ../phase/psi/P*.txt change.

Spin-spin version (copy of spin_orbit/match_test/src/our_phase.py). P_m = P^NS + SO P^SO + SO^2 P^SS:
  SO   = terms linear in the spins (spin-orbit),
  SS   = terms quadratic in the spins (spin-spin, incl. spin-quadrupole kappaS, kappaA, and spin-orbit x spin-orbit).
`terms` selects which spin parts are kept; kappaS = ((kappa1-1) chi1^2 + (kappa2-1) chi2^2)/2 (Henry & Khalil),
kappaA likewise with a minus sign; both vanish for black holes (default).
"""
from pathlib import Path

import numpy as np
import sympy as sp

PSI_DIR = Path(__file__).resolve().parent.parent.parent / "phase" / "psi"
CACHE_DIR = Path(__file__).resolve().parent / "P_cache"
E0_POWERS = (0, 2, 4)
MTSUN_SI = 4.925490947641267e-06  # G Msun / c^3 [s], same value as LAL

SYMS = {name: sp.Symbol(name) for name in
        "x chi e0 j n eta SO chi_A chi_S delta flagTail flagHF kappaS kappaA".split()}
LOCALS = dict(SYMS, pi=sp.pi, euler_gamma=sp.EulerGamma, log=sp.log)
ORDERS = (0, 2, 3, 4, 5, 6)


CACHED_HARMONICS = {(2, -2): CACHE_DIR, (2, -3): CACHE_DIR / "j2_n-3"}


def load_P(m, j=2, n=-2):
    """P_m (flagHF = 0) of harmonic (j, n) from the Sage cache, as a dict {k: coefficient of e0^k}.

    Cached harmonics: CACHED_HARMONICS.  All n-dependence comes from the periastron advance
    (factor j + n), so (2, -2) is also the j = 2 phase without periastron-advance terms."""
    if (j, n) not in CACHED_HARMONICS:
        raise ValueError(f"harmonic (j={j}, n={n}) not cached; add it to prepare_P_cache.ipynb")
    out = {}
    for k in E0_POWERS:
        path = CACHED_HARMONICS[(j, n)] / f"P{m}_e{k}.txt"
        if not path.exists() or path.stat().st_mtime < (PSI_DIR / f"P{m}.txt").stat().st_mtime:
            raise RuntimeError(f"{path} missing or older than ../phase/psi/P{m}.txt: "
                               "run prepare_P_cache.ipynb (Sage kernel) first")
        out[k] = sp.parse_expr(path.read_text(), local_dict=LOCALS)
    return out


SPIN_POWER = {"NS": 0, "SO": 1, "SS": 2}


def split_spin(expr):
    """{'NS': P^NS, 'SO': P^SO, 'SS': P^SS} with P = P^NS + SO P^SO + SO^2 P^SS (SO set to 1 in the parts)."""
    e = sp.expand(expr)
    so = SYMS["SO"]
    parts = {k: e.coeff(so, p) for k, p in SPIN_POWER.items()}
    assert sp.expand(e - sum(parts[k] * so ** p for k, p in SPIN_POWER.items())) == 0, "P not quadratic in SO"
    return parts


def spin_subs(spins):
    """sympy substitution dict for a spins dict (chi_S, chi_A, delta, optional kappaS, kappaA; default 0 = BHs)."""
    s = SYMS
    return {s["chi_S"]: spins["chi_S"], s["chi_A"]: spins["chi_A"], s["delta"]: spins["delta"],
            s["kappaS"]: spins.get("kappaS", 0), s["kappaA"]: spins.get("kappaA", 0)}


def specialise(P, j=2, n=-2, spins=None, flagTail=1, flagHF=0, e0_max=4, terms=("SO", "SS")):
    """Fix flags and spins; keep powers of e0 up to e0_max.  P is the dict from load_P.

    Only the dominant harmonic (j=2, n=-2, flagHF=0) is cached.
    spins=None means non-spinning.  Otherwise a dict with chi_S, chi_A, delta (optional kappaS, kappaA),
    and terms = the spin parts kept: ("SO",), ("SS",) or ("SO", "SS")."""
    if (j, n, flagHF) != (2, -2, 0):
        raise ValueError("P_cache holds only j=2, n=-2, flagHF=0; extend prepare_P_cache.ipynb")
    s = SYMS
    out = 0
    for k in E0_POWERS:
        if k > e0_max:
            continue
        parts = split_spin(P[k].subs(s["flagTail"], flagTail))
        keep = ["NS"] + ([] if spins is None else list(terms))
        piece = sum(parts[t] for t in keep)
        if spins is not None:
            piece = piece.subs(spin_subs(spins))
        out += piece * s["e0"] ** k
    return out


class OurPhase:
    """Numerical Psi(f) for the dominant harmonic built from our P_m."""

    def __init__(self, e0_max=4, ecc_pn_max=6, spins=None, flagTail=1, terms=("SO", "SS")):
        """ecc_pn_max: keep the e0-dependent part of P_m only for m <= ecc_pn_max
        (the circular part is always kept to 3PN)."""
        s = SYMS
        self.coeffs = {}
        args = (s["x"], s["chi"], s["e0"], s["eta"])
        for m in ORDERS:
            P = specialise(load_P(m), spins=spins, flagTail=flagTail, e0_max=e0_max, terms=terms)
            if m > ecc_pn_max:
                P = P.subs(s["e0"], 0)
            self.coeffs[m] = P
        self._f = {m: sp.lambdify(args, P, "numpy") for m, P in self.coeffs.items()}

    def psi(self, f, m1, m2, e0, f0):
        """Psi without the 2 pi f t_c - phi_c - pi/4 part (match maximises over them)."""
        M = (m1 + m2) * MTSUN_SI
        eta = m1 * m2 / (m1 + m2) ** 2
        x = (np.pi * M * f) ** (2.0 / 3.0)  # j = 2
        chi = f / f0
        tot = sum(np.broadcast_to(self._f[m](x, chi, e0, eta), f.shape) * x ** (m / 2)
                  for m in ORDERS)
        return -3.0 / (128.0 * eta * x ** 2.5) * tot

    def htilde(self, f, m1, m2, e0, f0, sign=-1):
        """Newtonian-amplitude waveform A f^(-7/6) exp(sign * i Psi)."""
        return f ** (-7.0 / 6.0) * np.exp(sign * 1j * self.psi(f, m1, m2, e0, f0))
