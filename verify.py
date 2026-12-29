"""Rational upper bounds for both parts of the derivative multiplier mass."""

from fractions import Fraction as Q
from math import isqrt

R = Q(42, 25)
C = Q(1, 2)
D = Q(16, 5)
E = Q(103, 200)
B = Q(5, 4)
K = Q(47, 100)
T = Q(3, 5)
S = R - T
L = 1 + 2 * (R + C + D - E) - B / 2 - K / 3
scale = 2**30


def require(test):
    if not test:
        raise ArithmeticError("failed certificate inequality")


def up(x):
    return (x.numerator * scale + x.denominator - 1) // x.denominator


def inside(a, b):
    if a >= b:
        return a + b
    x = 4 * a * b
    return Q(isqrt(x.numerator * scale**2 // x.denominator), scale)


def outside(b, c):
    # Minimum of r^2+b/r^2+c/r^3 on r>=1.
    def slope(r):
        return 2 * r**5 - 2 * b * r - 3 * c

    require(0 <= b < 5 and slope(2) > 0)
    if slope(1) >= 0:
        return 1 + b + c
    lo, hi = Q(1), Q(2)
    for _ in range(15):
        mid = (lo + hi) / 2
        if slope(mid) > 0:
            hi = mid
        else:
            lo = mid
    return lo**2 + b / hi**2 + c / (hi if c >= 0 else lo) ** 3


def certify(n):
    inner = outer = 0
    require(C > 0 and D > 3 * E > 0 and 1 + 2 * R > 2 * (D - 2 * E))
    require(0 < T < R and B > 0 and K > 0 and 1 + 2 * (R + C + D - E) > B + K)
    for i in range(n):
        l, h = Q(i, n), Q(i + 1, n)
        U, u = 1 - l * l, 1 - h * h

        def excess(v):
            return v * (C + v * (D - E * v))

        a = l * l * (1 + 2 * R - 2 * U * (D - E * (1 + U)))
        den1 = B * u + inside(a, K * u)
        z = (3 - 5 * h) / 4
        den2 = outside(R * (1 - h), z * excess(u if z >= 0 else U))
        den = min(den1, den2)
        require(den > 0)
        grad = C + 2 * D * U - 3 * E * U * U
        inner += (2 * i + 1) * up(h * h * grad**2 / den)
        tail = 1 - (1 - l) * (T + S * h)
        require(tail > 0)
        outer += up(h * (T + 2 * S * h) ** 2 / (2 * tail))
    inner = Q(inner, n**2 * scale)
    outer = Q(outer, n * scale)
    return inner, outer


def goal(m1, m2):
    require(L - m1 - m2 > Q(50, 9))
    require(2 * (L - m1 - m2) * Q(29924, 100000) ** 2 > 1)


if __name__ == "__main__":
    n = 4096
    m1, m2 = certify(n)
    require(L == Q(5969, 600))
    require(m1 == Q(47948220807605883, 18014398509481984))
    require(m2 == Q(3744183712347, 2199023255552))
    print("panels per part", n)
    print("source mean", L)
    print("inside bound", m1)
    print("outside bound", m2)
    print("surplus", L - m1 - m2 - Q(50, 9))
    goal(m1, m2)
    for pair in [
        (2 * m1, m2),
        (m1, 2 * m2),
        (m1 + Q(1, 1000), m2),
        (m1, m2 + Q(1, 1000)),
        certify(512),
    ]:
        try:
            goal(*pair)
        except ArithmeticError:
            continue
        raise AssertionError("negative control passed")
    print(
        "Verified constant below 0.29924. Rejected four inflated costs and a coarse grid."
    )
