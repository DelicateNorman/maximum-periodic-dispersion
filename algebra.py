"""Symbolic checks of the comparison, first correction, and independent slot integration."""

import sympy as s

v, w, z, H, m = s.symbols("v w z H m", positive=True)
k = (4 * H**2 + 2 * m**2) / 3
gap = (
    v**4
    + 2 * v**2 * w**2
    - w**4 / 3
    - m**2 * (v**2 + w**2)
    - (k - m**2) * (v**2 + w**2 - m**2)
)
res = (
    8 * (v**2 - H**2) * z * w / 3
    + (w - z) ** 2 * (4 * (v**2 - H**2) - (w + z) ** 2) / 3
)
assert s.rem(gap - res, z**2 - v**2 + m**2, z) == 0
F, L, E = s.symbols("F L E", positive=True)
Z = s.sqrt(H**2 - m**2)
d = F - 2 * s.acosh(H / m)
e0 = 2 * H * Z + m**2 * d
c = H * (E - e0) + 4 * Z**3 / 3 + m**2 * L
q = k * (E - e0) + 4 * H * Z**3 / 3 + m**2 * e0
for f, g, a in [
    (c, E - e0, 2 * m * (L - 2 * Z - H * d)),
    (q, k.diff(H) * (E - e0), 2 * m * (2 * m**2 - k) * d),
]:
    assert s.simplify(f.diff(H) - g) == 0
    assert s.simplify(f.diff(m).subs(E, e0) - a) == 0
print("quartic remainder and constrained derivatives exact")
J, R, t = s.symbols("J R t")
A = 1 - L
N = (
    A**4
    + 4 * A**3 * L
    + (4 + 2 * R) * A**2 * J * L**2
    + 4 * A * L**3 * (t / 6 + J * R)
    + J**2 * (2 * J + R) * L**4 / 3
)
b = A + J * L
N2 = (
    L * b**3
    - t * L**3 * b / 12
    + A**4
    + 3 * A**3 * L
    + A**2 * J * L**2
    + 2 * A**2 * J * R * L**2
    + A * J * R * L**3
)
assert (N - N2).subs(t, 4 * J * (J - R)).expand() == 0
print("independent slot formulas agree")
y, u = s.symbols("y u")
f = (y**4 / 12 + s.Rational(2, 3) * u * y**3) / (1 + y**2 / 2 + u * y) ** 3
for g, a in [(f, 4), (f.diff(u), 8), (f.diff(y), 0)]:
    assert g.subs({u: 0, y: 2}) == s.Rational(a, 81)
assert f.diff(y, 2).subs({u: 0, y: 2}) < 0
print("scaled maximum 4/81 and square-root coefficient 8/81")
