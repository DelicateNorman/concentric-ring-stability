"""Independent diagnostics from the physical-time equations."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from verify import calc, ONE, TWO


def direct(A, r, m, tol):
    R = np.asarray(r, dtype=float)
    M = np.asarray(m, dtype=float)

    def field(z):
        H = M / (R * R + z * z) ** 1.5
        return H.sum(), (H * (1 - 3 * z * z / (R * R + z * z))).sum()

    # Units of distance A and time A / initial crossing speed.
    k2 = 2 * (M * (1 / R - 1 / np.hypot(R, A))).sum() / A**2

    def rhs(t, y):
        x, s, u, p, v, q = y
        h, V2 = field(A * x)
        return s, -x * h / k2, p, u * V2 / (2 * k2), q, v * V2 / (2 * k2)

    def at_turn(t, y):
        return y[1]

    at_turn.terminal = True
    at_turn.direction = -1
    result = solve_ivp(
        rhs,
        [0, 1e5],
        [0.0, 1.0, 1.0, 0.0, 0.0, 1.0],
        rtol=tol,
        atol=tol * 0.005,
        method="DOP853",
        events=at_turn,
        first_step=min(0.002, min(R) / A / 4),
    )
    if result.status != 1:
        raise ArithmeticError("turn not found")
    x, s, u, p, v, q = result.y[:, -1]
    scale = (field(A)[0] / k2) ** 0.25
    return (
        np.array([u * scale, p / scale]),
        2 + 4 * p * v,
        abs(x - 1),
        abs(u * q - p * v - 1),
    )


def audit():
    largest = np.zeros(3)
    for grid, r, m, n in [(ONE, [1], [1], 32768), (TWO, [1, 1000], [1, 10**6], 4096)]:
        for A, tag in grid:
            x, tr, t1, w1 = direct(float(A), r, m, 2e-11)
            y, trace, t2, w2 = direct(float(A), r, m, 2e-13)
            error = max(abs(x - y))
            largest = np.maximum(largest, [error, max(t1, t2), max(w1, w2)])
            if not all(ball.contains(float(z)) for z, ball in zip(y, calc(A, r, m, n))):
                raise ArithmeticError("direct endpoint outside interval")
            regime = "++" if trace > 2 else ("--" if trace < -2 else "+-")
            if regime != tag:
                raise ArithmeticError("trace regime")
            print("A", A, "a %.7f e %.7f trace %.7f" % (y[0], y[1], trace))
    if not np.all(largest < 1.0e-7):
        raise ArithmeticError(largest)
    print("endpoint disagreement, turning error, determinant error < 1e-7")
    for r, m, intervals in [
        ([1], [1], [(1.32, 1.325), (4.95, 4.98)]),
        (
            [1, 1000],
            [1, 10**6],
            [(1, 2), (2, 10), (10, 40), (40, 100), (100, 2000), (2000, 6000)],
        ),
    ]:
        print("radii", r)
        for a, b in intervals:
            target = 2 if a in [1, 1.32, 40, 100] else -2
            edge = brentq(lambda A: direct(A, r, m, 1e-13)[1] - target, a, b)
            print("trace", target, "root %.7f" % edge)


if __name__ == "__main__":
    audit()
