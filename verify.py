"""Interval proof at cap four, including the zero affinity and zero slot endpoints."""

from flint import arb, ctx
from math import factorial

ctx.prec = 150


def quotient(t, L):
    # t = F^2. Bound sinh(F)/F, (sinh(F)/F-1)/t and
    # ((cosh(F)+1)/2-sinh(F)/F)/t. Positive terms, no divisions by t.
    S, U, V = arb(1), arb(0), arb(0)
    for k in range(1, 18):
        term = t ** (k - 1) / factorial(2 * k + 1)
        S += t * term
        U += term
        V += term * (2 * k - 1) / 2
    error = arb(0, "1e-18")
    j, r = (V + error) / (S + error), -(U + error) / (S + error)
    c2 = -2 * j * r * t - 3 * j - 2 * r
    c3 = 8 * j - arb(2) / 3
    c4 = (
        2
        - 14 * j
        + 5 * r
        + t * (2 * j * j + 4 * j * r)
        - t * t * (2 * j**3 + j * j * r)
    ) / 3
    return c2 + c3 * L + c4 * L**2 + j**3 * t * t * L**4


def margin(pieces):
    low = arb(1)
    for i in range(pieces):
        F = arb(4 * i + 2, 2) / pieces
        x = quotient(F * F, 1 - F / 4)
        if not x.is_finite():
            return arb(0)
        if x.lower() < low:
            low = x.lower()
    return low


def smooth():
    F = arb(15) / 4
    d = arb(1) / 64
    q = (2 * arb.pi() / F) ** 2
    assert (1 - (1 + q) * d) / F > arb(1) / 4
    T = 1 + (1 + q) * d**2 / 2
    N = 1 + (3 + q) * d**2 + (3 + 2 * q - q * q) * d**4 / 8
    return N / T**3


def check(pieces, epsilon, enhancement):
    if not (
        epsilon > 0
        and enhancement > 1
        and margin(pieces) > epsilon
        and smooth() > enhancement
    ):
        raise ValueError("unproved comparison")


if __name__ == "__main__":
    check(1024, arb(1) / 100, arb("1.00002"))
    print("1024 intervals certify reduced gap > 1/100")
    print("smooth D", smooth().str(16))
    for m, e, h in [
        (1, "0.01", "1.00002"),
        (1024, "0.08", "1.00002"),
        (1024, "0.01", "1.00003"),
        (1024, "0", "1.0"),
    ]:
        try:
            check(m, arb(e), arb(h))
        except ValueError:
            continue
        raise AssertionError("unsupported claim")
    print("rejected four invalid or uncertified comparisons")
