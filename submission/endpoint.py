"""High precision test of endpoint cancellations. Comparison kernel only."""

from mpmath import mp


def phase_and_error(H, prec, use_duplication):
    with mp.workdps(prec):
        pi = mp.pi
        root = mp.sqrt
        lg = mp.loggamma
        log = mp.log
        H = mp.mpf(H)

        def phase(t):
            z = mp.mpc("0.5", t)
            if use_duplication:
                # First Gaussian moment via duplication on log gamma.
                a = lg(z) - lg(z / 2) + (1 - z) * log(2) / 2 + log(pi) / 2
            else:
                a = lg((z + 1) / 2) + (z - 1) * log(2) / 2
            b = lg(z / 2) + (z / 2 - 1) * log(2) - log(pi / 2) / 2
            return (
                log(2 / (pi - 1))
                + a
                + mp.j * pi
                + mp.log1p(-z / (1 + z) * mp.exp(b - a))
            )

        t0 = 2 * H / pi
        T = mp.findroot(lambda t: phase(t).real + H / 2, (t0, t0 + log(H)))
        val = phase(T)
        n = 1 + int(mp.floor((T * H - val.imag) / (2 * pi)))
        c = log(2 * root(pi) / (pi - 1))
        L = log(t0)
        two = (H**2 + (mp.mpf("0.5") + 2 * c) * H) / pi**2
        third = -root(2 * H) / pi**2
        lower = (-L * L + (1 - 4 * c) * L) / (4 * pi**2)
        return n, T, (n - two) / root(H), n - two - third, n - two - third - lower


def main():
    mp.dps = 60
    print(
        "H, model count, residual/sqrt(H) after two terms, after three terms, after log terms"
    )
    for H in (32, 256, 4096, 10**5, 10**7, 10**9, 10**12):
        a = phase_and_error(H, 55, False)
        b = phase_and_error(H, 90, True)
        assert a[0] == b[0] and max(abs(x - y) for x, y in zip(a[1:], b[1:])) < mp.mpf(
            "1e-26"
        )
        print(H, b[0], *(mp.nstr(v, 10) for v in b[2:]))
        assert abs(b[-1]) < 2
    assert abs(b[2] + mp.sqrt(2) / mp.pi**2) < mp.mpf("0.00003")
    assert abs(b[-2]) > 10
    assert abs(b[2] - mp.sqrt(2) / mp.pi**2) > mp.mpf("0.25")
    print(
        "Sign reversal and omission of logarithmic terms detected at the final scale."
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    main()
