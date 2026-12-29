"""Independent log-tangent shooting for four widely separated rings."""

import numpy as np
import math
from scipy.integrate import solve_ivp

D = math.sqrt(0.5)
L = math.pi / 2
xi = 0.6
C, S = math.cosh(D * L), math.sinh(D * L)
lam = 3 * math.pi / 64 / xi**3
ref = np.array([lam, 0, C - lam * S / D, D * S - lam * C])
dref = np.array([-3 * lam, 0, 3 * lam * S / D, 3 * lam * C])


def shoot(R, x):
    rs = np.array([R**-2, R**-1, 1.0, R])
    ms = rs**2
    A = x * R ** (-1 / 3)

    def fun(t, v):
        T = math.exp(t)
        c = 1 / math.hypot(1, T)
        s = T * c
        U = np.hypot(rs, A * s)
        V = np.hypot(rs, A)
        b = 2 * ms / U / V / (U + V)
        j = 0.5 * A * A * np.dot(b, 1 / U**2 + 1 / U / (U + V)) / b.sum()
        K = 0.75 * s * s * j * (2 + c * c * j)
        return s * c * np.array([K, K * math.atan(T), v[3], (0.5 - K) * v[2]])

    sol = solve_ivp(
        fun,
        [-120, 40],
        [0, 0, 1, 0],
        rtol=2e-12,
        atol=1e-13,
        method="DOP853",
        max_step=0.5,
    )
    if not sol.success:
        raise ValueError(sol.message)
    return sol.y[:, -1]


print(
    "R, signed errors in integral K, first moment, a, e; log-amplitude derivative errors"
)
for R in [1e3, 1e6, 1e9, 1e12]:
    h = 1e-4
    y = shoot(R, xi)
    deriv = (shoot(R, xi * math.exp(h)) - shoot(R, xi * math.exp(-h))) / (2 * h)
    print(R, y - ref, deriv - dref)
