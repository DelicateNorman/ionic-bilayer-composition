"""Certified isolated-interface threshold, derivative margins."""

from flint import arb, ctx, fmpq

ctx.prec = 150


def q(n, d=1):
    return arb(fmpq(n, d))


def g(z):
    t = z.exp()
    return 4 * (t - 1) / (1 + 3 * t)


def G(z):
    return 16 * ((1 + 3 * z.exp()) / 4).log() / 3 - 4 * z


def H(z):
    return (27 * z.exp() + 6 - (-z).exp()) / 64


def Hp(z):
    return (27 * z.exp() + (-z).exp()) / 64


def estimates():
    assert Hp(q(108, 100)) / 2 < q(63, 100)
    slope = 4 * arb(108).sqrt() / 64
    assert slope > q(64, 100)
    x = q(172, 100)
    upper = (27 * ((x - 1) * x.exp() + 1) / x**2 + q(1, 2)) / 64
    lower = slope * (1 + 2 * g(q(108, 100)) / (-3 * g(q(-1984, 1000))))
    assert upper < q(73, 100) and lower > q(78, 100)
    assert 2 * G(q(171, 100)) > q(14, 10) ** 2
    assert G(q(226, 100)) - G(q(-8, 10)) > G(q(15, 10))
    assert Hp(q(15, 10)) > q(18, 10)
    assert 2 * Hp(q(0)) * q(4, 3).sqrt() < q(102, 100)
    integral = q(27, 64) * ((q(14, 10).exp() - 1) / q(14, 10) + q(2, 5))
    assert integral > q(108, 100)
    print("strict derivative margins: left < 0.63-0.64 or 0.73-0.78; right > 1.08-1.02")


def isolated(d, sign, n=131072):
    step = d / n
    s = arb(0)
    for k in range(n):
        z = sign * step * (2 * k + 1) / 2
        u = z.exp()
        numerator = (27 * u + 6 - 1 / u) / 64 * 4 * (u - 1) / (1 + 3 * u)
        s += sign * numerator / (32 * ((1 + 3 * u) / 4).log() / 3 - 8 * z).sqrt()
    return s * step + arb(0, q(160 * 8, 24 * n * n))


def certificate():
    for sign, velocity, left, right in [
        (-1, 14604370, 17182648011, 13449323338),
        (1, 14604372, 17182650841, 13449325097),
    ]:
        v = q(velocity, 10**7)
        a, b = [arb(q(i, 10**10), q(1, 10**10)) for i in (left, right)]
        for z, k in [(a, 1), (b, -1)]:
            assert 2 * G(k * z.lower()) < v * v < 2 * G(k * z.upper())
        assert a > q(171, 100) and a < q(172, 100) and b < q(135, 100)
        assert q(3063197, 10**6) < a + b < q(3063198, 10**6)
        gap = isolated(a, 1) - 4 * isolated(b, -1)
        print(
            "speed",
            velocity,
            "/ 1e7, total gap",
            a + b,
            "interface excess",
            gap.lower(),
            gap.upper(),
            flush=True,
        )
        assert sign * gap > q(1, 10**7)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("use assertions")
    estimates()
    certificate()
