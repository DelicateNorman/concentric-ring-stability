"""Ball arithmetic enclosure for the endpoint signs in the note."""

from flint import arb, ctx

ctx.prec = 100


def potential(A, r, m):
    T = [(A * A + x * x).sqrt() for x in r]

    def func(t):
        s, c = t.sin_cos()
        B = arb(0)
        H = arb(0)
        for x, y, h in zip(r, T, m):
            U = (x * x + A * A * s * s).sqrt()
            w = 2 * h / (U * y * (U + y))
            B += w
            H += w * (1 / U**2 + 1 / U / (U + y))
        J = A * A * H / (2 * B)
        return arb(1) / 2 - 3 * s * s * J * (2 + c * c * J) / 4

    return func


def calc(A, r, m, N):
    A = arb(A)
    G = potential(A, r, m)
    x, y = arb(1), arb(0)
    for i in range(N):
        a = arb.pi() / 2 * (arb(i) / N) ** 2
        b = arb.pi() / 2 * (arb(i + 1) / N) ** 2
        h = b - a
        F = G(a.union(b))
        q = abs(F) * h * h
        if not q < 1:
            raise ArithmeticError("wide interval")
        E = arb(0, (q * q / (1 - q)).abs_upper())
        C = 1 + F * h * h / 2 + E / 24
        S = h + F * h**3 / 6 + h * E / 120
        D = F * h + E / (6 * h)
        x, y = C * x + S * y, D * x + C * y
    return x, y


def check(r, m, A, N, tag, margin):
    u, v = calc(A, r, m, N)
    bounds = [(u if tag[0] == "+" else -u), (v if tag[1] == "+" else -v)]
    if not all(z > arb(margin) for z in bounds):
        raise ValueError("sign or margin")
    print("radii", r, "amplitude", A, "signs", tag, "margin", margin, flush=True)
    for z in (u, v):
        t = 10**6 * z
        print(
            "   bounds in millionths",
            int(t.lower().floor().unique_fmpz()),
            int(t.upper().ceil().unique_fmpz()),
        )
    return u, v


ONE = [("1.32", "++"), ("1.325", "+-"), ("4.95", "+-"), ("4.98", "--")]
TWO = [
    (1, "++"),
    (2, "+-"),
    (10, "--"),
    (40, "+-"),
    (100, "++"),
    (2000, "+-"),
    (6000, "--"),
]

if __name__ == "__main__":
    for A, tag in ONE:
        check([1], [1], A, 32768, tag, "0.001")
    for A, tag in TWO:
        check([1, 1000], [1, 10**6], A, 4096, tag, "0.2")
    for A, weight, tag, margin in [
        (40, 10**6, "--", "0.01"),
        (40, 10**6, "+-", "0.5"),
        (40, 1, "+-", "0.01"),
        (100, 10**6, "+-", "0.01"),
    ]:
        try:
            check([1, 1000], [1, weight], A, 4096, tag, margin)
        except ValueError as exc:
            if str(exc) != "sign or margin":
                raise
            print("rejected", A, weight, tag, margin)
        else:
            raise ArithmeticError("false acceptance")
    try:
        calc(100, [1], [1], 1)
    except ArithmeticError as exc:
        if str(exc) != "wide interval":
            raise
        print("rejected coarse mesh")
    else:
        raise ArithmeticError("coarse mesh accepted")
