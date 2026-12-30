"""Second cap-four test. Integrate on each constant-drift interval, then use exact Bernstein coefficients."""

from math import factorial, comb
from fractions import Fraction as Q
import sympy as s

x = s.symbols("x")
F = 4 * x
L = 1 - x
# F^2=t. Positive Taylor sums through degree 17 in t
S = sum(F ** (2 * k) / factorial(2 * k + 1) for k in range(18))
P = (1 + sum(F ** (2 * k) / factorial(2 * k) for k in range(18))) / 2
B = x * S + P * L
tau = x * S + L * B
slot = L * B**3 - F**2 * L**3 * B * S**2 / 12
fast = (
    x**4 * S**3
    + 3 * x**3 * L * S**3
    + x**2 * P * L**2 * S**2
    + 2 * x**2 * P * L**2 * S
    + x * P * L**3 * S
)
g = s.Poly(tau**3 - slot - fast, x).exquo(s.Poly(F**2 * L**2, x))
n = g.degree()
a = [Q(v) for v in g.all_coeffs()[::-1]]
bc = [sum(a[j] * Q(comb(i, j), comb(n, j)) for j in range(i + 1)) for i in range(n + 1)]
print("Bernstein degree", n, "minimum coefficient", float(min(bc)))
assert min(bc) > Q(1, 100)
# Error in the coefficient l1 norm at x=1. Division by x^2 and by (1-x)^2
# is avoided by the algebra below.
J, R, y, t = s.symbols("J R y t")
A = 1 - y
b = A + J * y
N = (
    y * b**3
    - t * y**3 * b / 12
    + A**4
    + 3 * A**3 * y
    + A**2 * J * y**2
    + 2 * A**2 * J * R * y**2
    + A * J * R * y**3
)
a3 = (A + y * b) ** 3 - N
U, V = s.symbols("U V")
poly = s.Poly(s.expand(a3.subs({J: 1 + t * U, R: 1 + t * V})), t, y, U, V)
assert all(e[0] >= 1 and e[1] >= 2 for e, c in poly.terms())
# Bounds on the partial derivatives of S^3 * a3/(t*y^2), with
# U=(P-S)/(t*S), V=(1-S)/(t*S). Variables S, dP=(P-1)/t,dS=(S-1)/t.
z, dP, dS = s.symbols("z dP dS")
red = s.cancel(
    z**3 * a3.subs({J: 1 + t * (dP - dS) / z, R: 1 - t * dS / z}) / (t * y * y)
)
err = 0
for v in [z, dP, dS]:
    err += sum(
        abs(c) * 16 ** e[0] * 8 ** sum(e[2:])
        for e, c in s.Poly(s.diff(red, v), t, y, z, dP, dS).terms()
    )
assert err < 10**9
print("sum of derivative bounds below 10^9")
# All three positive series have values below 8 and neglected tails below 10^-18.
for p in [S, (S - 1) / F**2, (P - 1) / F**2]:
    assert p.subs(x, 1) < s.Rational(79, 10)
assert Q(4 * 16**18, factorial(36)) < Q(1, 10**18)
print("direct physical-coordinate formula certifies a strictly positive reduced gap")
