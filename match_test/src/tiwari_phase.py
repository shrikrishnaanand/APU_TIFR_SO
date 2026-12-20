"""Fourier-phase coefficients P_m of Tiwari et al. 2019 (arXiv:1905.07956), Appendix C (LaTeX label appendixA),
Eq. (appendixpsi) and following, parsed from the arXiv LaTeX source
(tiwari2019/appendixC_psi.tex, copied verbatim from TGMH_v2.tex lines 1557-1620).

Same normalisation as ours: Psi_j^n = ... - 3j/(256 eta x^(5/2)) sum_m P_m x^(m/2).
P5 contains log(f/j) (circular 2.5PN part) where we use log(x); the two differ by a constant
times x^0 in Psi, which is absorbed in phi_c.  We rewrite log(f/j) = (3/2) log(x) - log(pi M) in
`load_tiwari` so the coefficients can be compared term by term (the constant is dropped).
"""
import re
from pathlib import Path

import sympy as sp
from sympy.parsing.sympy_parser import (parse_expr, standard_transformations,
                                        implicit_multiplication_application)

TEX = Path(__file__).resolve().parent / "tiwari2019" / "appendixC_psi.tex"
x, chi, e0, n, j, eta, f = sp.symbols("x chi e0 n j eta f")
LOC = dict(x=x, chi=chi, e0=e0, n=n, j=j, eta=eta, f=f, pi=sp.pi,
           EulerGamma=sp.EulerGamma, log=sp.log)
TRANS = standard_transformations + (implicit_multiplication_application,)


def _frac(s):
    """\\frac{a}{b} -> ((a)/(b)), innermost first."""
    pat = re.compile(r"\\frac\{([^{}]*)\}\{([^{}]*)\}")
    while True:
        s2 = pat.sub(r"((\1)/(\2))", s)
        if s2 == s:
            return s
        s = s2


def tex_to_sympy(t):
    for a, b in [(r"\nonumber", " "), (r"\qquad", " "), ("\\\\", " "), ("&", " "),
                 (r"\bigg\{", "("), (r"\bigg\}", ")"), (r"\bigg(", "("), (r"\bigg)", ")"),
                 (r"\left(", "("), (r"\right)", ")"), ("{", "{"), ("\n", " ")]:
        t = t.replace(a, b)
    t = _frac(t)
    t = re.sub(r"\^\{([^{}]*)\}", r"**(\1)", t)
    t = re.sub(r"\^(\d)", r"**\1", t)
    for a, b in [(r"\pi", " pi "), (r"\gamma", " EulerGamma "), (r"\eta", " eta "),
                 (r"\chi", " chi "), (r"\log", " log "), ("e_0", " e0 ")]:
        t = t.replace(a, b)
    t = t.strip().rstrip(",.").strip()
    assert "\\" not in t and "{" not in t, t[:200]
    return parse_expr(t, local_dict=LOC, transformations=TRANS)


def _defs():
    src = TEX.read_text()
    body = src[src.index(r"&\mathcal{P}_0="):]
    pieces = re.split(r"&\\mathcal\{P\}_(\d|6\^\{'+\})=", body)
    out = {}
    for name, txt in zip(pieces[1::2], pieces[2::2]):
        txt = txt.split(r"\end{align}")[0]
        txt = re.sub(r",\s*\\\\\s*\\nonumber\s*\\\\\s*$", "", txt.strip())
        txt = re.sub(r"\\\\\s*\\nonumber\s*$", "", txt.strip())
        out[name] = tex_to_sympy(txt)
    return out


def load_tiwari(j_val=2, n_val=-2, M=None):
    """{m: P_m} with j, n fixed (default dominant harmonic j=2, n=-2)."""
    d = _defs()
    P = {0: d["0"], 2: d["2"], 3: d["3"], 4: d["4"], 5: d["5"],
         6: d["6^{'}"] + d["6^{''}"] * e0**2 + d["6^{'''}"] * e0**4}
    out = {}
    for m, e in P.items():
        e = e.subs({n: n_val, j: j_val})
        # log(f/j) -> (3/2) log x + const, constant dropped (absorbed in phi_c)
        e = e.subs(sp.log(f / j_val), sp.Rational(3, 2) * sp.log(x))
        out[m] = sp.expand(e)
        assert out[m].free_symbols <= {x, chi, e0, eta}, (m, out[m].free_symbols)
    return out
