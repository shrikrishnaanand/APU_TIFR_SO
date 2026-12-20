"""Load the P_m coefficients of Psi_j^n from ../phase/psi/ and build a TaylorF2-like
frequency-domain waveform from them.

Convention (phase/phase_3PN.ipynb):
    Psi_j^n = 2 pi f t_c - phi_c - pi/4 - 3j/(256 eta x^(5/2)) * sum_m P_m x^(m/2)
with x = (2 pi M f / j)^(2/3) and chi = f / f0 (f0 = frequency where e0 is defined).
The dominant (circular-like) harmonic is j = 2, n = -2: with that choice the
circular limit of P_m is the usual TaylorF2 coefficient (e.g. P2 -> 3715/756 + 55/9 eta).
"""
from pathlib import Path

import numpy as np
import sympy as sp

PSI_DIR = Path(__file__).resolve().parent.parent / "phase" / "psi"
MTSUN_SI = 4.925490947641267e-06  # G Msun / c^3 [s], same value as LAL

SYMS = {name: sp.Symbol(name) for name in
        "x chi e0 j n eta SO chi_A chi_S delta flagTail flagHF".split()}
LOCALS = dict(SYMS, pi=sp.pi, euler_gamma=sp.EulerGamma, log=sp.log)
ORDERS = (0, 2, 3, 4, 5, 6)


def load_P(m):
    """Raw sympy expression for P_m, read from ../phase/psi/P<m>.txt."""
    txt = (PSI_DIR / f"P{m}.txt").read_text()
    rhs = txt.split(f"P{m} =", 1)[1].strip()
    return sp.parse_expr(rhs.replace("^", "**"), local_dict=LOCALS)


def specialise(expr, j=2, n=-2, spins=None, flagTail=1, flagHF=0, e0_max=4):
    """Fix harmonic, flags and spins; keep powers of e0 up to e0_max.

    spins=None means non-spinning (SO = 0).  Otherwise a dict with
    chi_S, chi_A, delta (and SO=1 is used)."""
    s = SYMS
    sub = {s["j"]: j, s["n"]: n, s["flagTail"]: flagTail, s["flagHF"]: flagHF}
    if spins is None:
        sub[s["SO"]] = 0
    else:
        sub.update({s["SO"]: 1, s["chi_S"]: spins["chi_S"],
                    s["chi_A"]: spins["chi_A"], s["delta"]: spins["delta"]})
    e = sp.expand(expr.subs(sub))
    poly = sp.Poly(e, s["e0"])  # e0 only appears with integer powers
    return sp.expand(sum(c * s["e0"] ** k for (k,), c in poly.terms() if k <= e0_max))


class OurPhase:
    """Numerical Psi(f) for the dominant harmonic built from our P_m."""

    def __init__(self, e0_max=4, ecc_pn_max=6, spins=None, flagTail=1):
        """ecc_pn_max: keep the e0-dependent part of P_m only for m <= ecc_pn_max
        (the circular part is always kept to 3PN)."""
        s = SYMS
        self.coeffs = {}
        args = (s["x"], s["chi"], s["e0"], s["eta"])
        for m in ORDERS:
            P = specialise(load_P(m), spins=spins, flagTail=flagTail, e0_max=e0_max)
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
