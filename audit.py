"""Floating-point diagnostics independent of the rational certificate."""

from cmath import exp
from math import sqrt
from random import Random

from scipy.integrate import quad
from scipy.optimize import minimize_scalar


def h(x):
    if x > 1:
        return 0.6 / sqrt(x) + 1.08 / x
    return 4.865 + x * (-5.355 + x * (1.655 + 0.515 * x))


def dh(x):
    if x > 1:
        return -0.3 / x**1.5 - 1.08 / x**2
    return -5.355 + x * (3.31 + 1.545 * x)


def weight(t):
    return 10.73 - 1.25 * t - 0.47 * t * t if t <= 1 else 0


def cost(x):
    g = sqrt(x)
    if x > 1:
        return x * dh(x) ** 2 / (1 - (g - 1) * h(x))
    amp = h(x)

    def internal(s):
        return (1 + 2 * amp - (1 - x) * weight(s * s)) / s**2

    def external(s):
        radial = -0.25 * (amp - 1.68) * s ** (-1.25)
        tangent = (1.68 + (amp - 1.68) * s ** (-0.25)) / s
        return sqrt(s) * (1 + (1 + g) * radial + (1 - g) * tangent)

    bottom = min(internal(1), external(1))
    for fun, limits in [(internal, (1e-7, 1)), (external, (1, 100))]:
        v = minimize_scalar(
            fun, method="bounded", bounds=limits, options={"xatol": 1e-12}
        )
        assert v.success
        bottom = min(v.fun, bottom)
    assert bottom > 0
    return x * dh(x) ** 2 / bottom


def field(z, p, q, w):
    source = z - (p * z + 0.5 * q * z**2).conjugate() + w
    x = abs(p + q * z) ** 2
    s = abs(source)
    if s <= 1:
        return h(x) * source
    if x > 1:
        return h(x) * source / s
    return (1.68 + (h(x) - 1.68) * s ** (-0.25)) * source / s


def check_fields():
    rng = Random(9322)

    def phase():
        return exp(6.283185307179586j * rng.random())

    for negative in (False, True):
        for outside in (False, True):
            margin = float("inf")
            for _ in range(400):
                g = rng.uniform(1.01, 9) if negative else rng.uniform(0.04, 0.99)
                p = g * phase()
                s = rng.uniform(1.01, 6) if outside else rng.uniform(0.01, 0.99)
                w = phase() * s
                x = g * g
                m = cost(x)
                magnitude = (
                    g
                    * abs(dh(x))
                    * (s if not outside else 1 if negative else s ** (-0.25))
                    / m
                )
                q = magnitude * phase() * rng.uniform(0.1, 2)

                def diff(d, p=p, q=q, w=w):
                    return (field(d, p, q, w) - field(-d, p, q, w)) / (2 * abs(d))

                step = 1e-5 / (1 + abs(q) + g)
                div = diff(step).real + diff(1j * step).imag
                delta = 1 + div + m * abs(q) ** 2 - max(0, 1 - x) * weight(s * s)
                assert delta > 0
                margin = min(delta, margin)
            print(
                "negative",
                negative,
                "outside",
                outside,
                "minimum sampled margin",
                round(margin, 7),
            )


if __name__ == "__main__":
    L = quad(weight, 0, 1)[0]
    positive = quad(cost, 0, 1, epsabs=1e-9, epsrel=1e-9, limit=150)[0]
    negative = quad(cost, 1, float("inf"), epsabs=1e-11, epsrel=1e-11)[0]
    print("source mean and costs", *[round(v, 8) for v in (L, positive, negative)])
    assert abs(L - 5969 / 600) < 1e-12
    assert 2.65 < positive < 47948220807605883 / 18014398509481984
    assert 1.70 < negative < 3744183712347 / 2199023255552
    print("continuous estimate", round(1 / sqrt(2 * (L - positive - negative)), 8))
    check_fields()
