"""Algebraic checks using the angular time change directly."""

import sympy as sp


def equal(x, y):
    if sp.simplify(x - y) != 0:
        raise ArithmeticError(x - y)


t = sp.symbols("t", positive=True)
s, c = sp.sin(t), sp.cos(t)
F, w = sp.Function("F")(t), sp.Function("w")(t)
dt = lambda f: F * sp.diff(f, t)
# Take amplitude one. V'=-d²z/d(time)² on z=sin(t).
V2 = -sp.diff(dt(dt(s)), t) / c
q = w / sp.sqrt(F)
D = sp.diff(F, t) / F
equal(
    (dt(dt(q)) - V2 * q / 2) / F ** sp.Rational(3, 2),
    sp.diff(w, t, 2) + (3 * D**2 / 4 - 3 * D * s / (2 * c) - sp.Rational(1, 2)) * w,
)
print("angular equation from second derivatives checked")

r, A = sp.symbols("r A", positive=True)
U = sp.sqrt(r * r + (A * s) ** 2)
T = sp.sqrt(r * r + A * A)
B = 2 / U / T / (U + T)
J = A**2 / 2 * (1 / U**2 + 1 / U / (U + T))
equal(sp.diff(B, t) / B, -2 * s * c * J)
equal(1 / U**3, (1 + c * c * J) * B)
equal(2 * (1 / U - 1 / T), A**2 * c**2 * B)
print("force factor and energy checked")

a, b, e, f = sp.symbols("a b e f")
W = sp.Matrix([[a, b], [e, f]])
R = sp.diag(1, -1)
M = R * W.adjugate() * R * W
equal(M.trace(), 2 * W.det() + 4 * b * e)
equal(M.trace(), 4 * a * f - 2 * W.det())
equal(M[0, 1], 2 * b * f)
print("reflection trace checked")

l, h, p = sp.symbols("l h p")
equal(
    p * l**2 + (1 - p) * h**2 - p * (1 - p) * (l + h) ** 2, (p * l - (1 - p) * h) ** 2
)
x, y, z = sp.symbols("x y z", positive=True)
equal(
    (z * z / (x * x + z * z) - z * z / (y * y + z * z))
    / (z * x / (x * x + z * z) + z * y / (y * y + z * z)),
    z * (y - x) / (z * z + x * y),
)
equal(sp.integrate(z**2 / (1 + z * z) ** 3, (z, 0, sp.oo)), sp.pi / 16)
print("variance identity, radius ratio and concentration integral checked")
