"""Independent local identities for the background, response and count."""

import sympy as s


def check():
    y, X, P, e = s.symbols("y X P epsilon")
    U = X - y
    m = (1 - 2 * e) * U - e * y
    Pprime = -(1 - e) * U * P - e * X * (1 - P)
    assert s.expand(Pprime + m * P + e * X) == 0
    assert s.expand(Pprime + m * (P - 1) + (1 - e) * U) == 0
    assert s.cancel((-e * X - Pprime) / P - m) == 0

    # Differentiate the value equation directly using a local jet in x-R.
    b, p, z, V, Yp = s.symbols("b p z V Yp", nonzero=True)
    R = b / e
    h = s.symbols("h")
    u2 = 1 / p - 1
    px = -b * u2
    u3 = -px / p**2
    u = p + u2 * h * h / 2 + u3 * h**3 / 6
    jet = u - e * (R + h) * s.diff(u, h)
    pxx = s.diff(jet, h, 2).subs(h, 0)
    assert s.cancel(pxx / u2 - (1 - 2 * e - b * b / p**2)) == 0
    v1 = Yp / p
    v2 = (z * V + b * v1 - p**2) / p**2
    v3 = s.symbols("v3")
    v = V + h * v1 + v2 * h**2 / 2 + v3 * h**3 / 6
    principal = -(jet**2) * s.diff(v, h, 2)
    residual = principal + e * (R + h) * s.diff(v, h) + z * v - jet**2
    assert s.cancel(residual.subs(h, 0)) == 0
    v3val = s.solve(s.diff(residual, h).subs(h, 0), v3)[0]
    frozen = s.diff(principal, h).subs({v3: v3val, h: 0}) / px
    goal = 2 * p + ((1 + z - e) * Yp / b + z * V / p - p) / (1 - p)
    assert s.cancel(frozen - pxx * v1 / (u2 * px) - goal) == 0
    assert s.cancel(frozen - goal) != 0
    print(
        "Background, density and moving-minimum jet identities; omitted displacement rejected."
    )

    # Balance the two half-line fluxes before any Gaussian approximation.
    v0, dv, dl, dr, il, ir = s.symbols("v0 dv dl dr il ir")
    sol = s.solve([dl * v0 - dv - il, dr * v0 + dv - ir], [v0, dv])
    assert s.cancel(sol[dv] - (-dr * il + dl * ir) / (dl + dr)) == 0
    assert s.cancel(sol[v0] - (il + ir) / (dl + dr)) == 0

    # Formal variable w = H^(-1/2), l = log(2H/pi).
    # Expand T explicitly to order 1/H including the iteration of log(T).
    w = s.symbols("w", positive=True)
    c, ell = s.symbols("c ell")
    pi = s.pi
    lead = 2 / (pi * w * w)
    shift = (ell + 4 * c) / pi
    T = lead + shift - 2 * s.sqrt(2) * w / pi + shift * w * w / 2
    logT = ell + shift / lead
    # The unknown O(w^2) in T changes the count only by a bounded term.
    phase = (T / w**2 - T * logT / 2 + T / 2) / (2 * pi)
    claimed = (
        1 / w**4
        + (s.Rational(1, 2) + 2 * c) / w**2
        - s.sqrt(2) / w
        + (-(ell**2) + (1 - 4 * c) * ell) / 4
    ) / pi**2
    remainder = s.expand(phase - claimed)
    assert remainder.is_polynomial(w)
    assert not remainder.subs(w, 0).has(ell)
    print("Green fluxes and endpoint expansion through all unbounded terms: OK")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    check()
