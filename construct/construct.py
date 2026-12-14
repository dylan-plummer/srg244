"""A strongly regular graph with parameters (244,108,42,52). Python 3 only."""
from itertools import product
from pathlib import Path
from sys import argv

V = tuple(product(range(3), repeat=4))
DEFAULT = (1, 1, -1, 1, 1)  # row-major T, then the sign of K


def psi(t):
    return 2 if t % 3 == 0 else -1


def sums(x):
    """Unsigned and signed sums on the ten projective directions."""
    a, b, c, d = x
    plus = psi(c) + psi(d) + psi(c-a+d-b) + psi(c-a-d+b)
    minus = psi(a) + psi(b) + psi(c+d) + psi(c-d) + psi(c+a) + psi(d+b)
    return plus + minus, plus - minus


def image(x, params=DEFAULT):
    a, b, c, d = x
    e, f, g, h, sign = params
    r, s = c + sign*b, d - sign*a
    return ((e*a + f*b) % 3, (g*a + h*b) % 3,
            (e*r + f*s) % 3, (g*r + h*s) % 3)


def diff(x, y):
    return tuple((a-b) % 3 for a, b in zip(x, y))


def binary(n):
    if n not in (0, 9):
        raise ValueError(f"Unexpected numerator {n}")
    return n // 9


def blocks(params=DEFAULT):
    """Intralayer differences, outgoing differences, and switching bits."""
    m = {x: image(x, params) for x in V}
    u = {x: sums(x)[0] for x in V}
    b = {x: binary(4 - u[x] - u[m[x]] + 36*(x == V[0])) for x in V}
    c = {x: binary(4 + sums(x)[1]) for x in V}
    within = [[b[diff(x, y)] for y in V] for x in V]
    across = [[c[diff(m[x], y)] for y in V] for x in V]
    marked = [int((x[0] == 0 or m[x][0] == 0) and x[:2] != (0, 0)) for x in V]
    return within, across, marked


def assemble(layers):
    a = [bytearray(244) for _ in range(244)]
    switch = bytearray(244)
    for i, (within, across, marked) in enumerate(layers):
        for x in range(81):
            v = 81*i + x
            switch[v] = marked[x]
            for y in range(81):
                a[v][81*i+y] = within[x][y]
                w = 81*((i+1) % 3) + y
                a[v][w] = a[w][v] = across[x][y]
    for v in range(244):
        for w in range(244):
            a[v][w] ^= switch[v] ^ switch[w]
    return a


def graph6(a):
    """One graph6 line, without a header, for 63 <= n <= 258047."""
    n = len(a)
    data = bytearray([126, 63+(n >> 12), 63+((n >> 6) & 63), 63+(n & 63)])
    bits = value = 0
    for j in range(n):
        for i in range(j):
            value = (value << 1) | a[i][j]
            bits += 1
            if bits == 6:
                data.append(63+value)
                bits = value = 0
    if bits:
        data.append(63+(value << (6-bits)))
    return bytes(data) + b"\n"


if __name__ == "__main__":
    graph = assemble([blocks()] * 3)
    out = Path(argv[1]) if len(argv) > 1 else Path(__file__).resolve().parent.parent / "graphs" / "srg244_108_42_52.g6"
    out.write_bytes(graph6(graph))
    print(f"Wrote {out.name}")
