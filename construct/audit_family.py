"""Rebuild all 4096 choices and group them with nauty. Independent of family.py."""
import csv
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import networkx as nx
import numpy as np
import pynauty

V = np.array(list(product(range(3), repeat=4)))
AX = np.array([[1, 0], [0, 1]])
DG = np.array([[1, 1], [1, -1]])
O = np.zeros_like(AX)
X = np.block([[O, AX], [-DG, DG], [AX, O], [O, DG], [AX, AX]])
L = V @ X.T % 3


def block(key):
    a, b, c, d, k = [1 if char == "+" else -1 for char in key]
    t = np.array([[a, b], [c, d]])
    j = np.array([[0, k], [-k, 0]])
    m = np.block([[t, O], [t @ j, t]])
    r = V @ m.T @ X.T % 3
    n = (L[:, None] == L).sum(2) + (r[:, None] == r).sum(2)
    assert set(np.unique(n)) == {5, 8, 20}
    h = (r[:, None] == L).astype(int) @ np.array([1]*4 + [-1]*6)
    assert set(np.unique(h)) == {-2, 1}
    f = (L[:, 4] == 0) ^ (r[:, 4] == 0)
    return n == 5, h == 1, f


def rebuild(layers):
    (x, a, f), (y, b, g), (z, c, h) = layers
    u = np.block([[x, a, c.T], [a.T, y, b], [c, b.T, z]])
    w = np.r_[f, g, h, False]
    return np.pad(u, (0, 1)) ^ w[:, None] ^ w


def certify(a):
    # Precolor by the number of K4s containing each vertex. Every product
    # and sum here is a nonnegative integer < 2^24, exact even in float32.
    counts = defaultdict(set)
    for v, row in enumerate(a):
        b = a[row][:, row].astype(np.float32)
        counts[int(((b @ b) * b).sum()) // 6].add(v)
    g = pynauty.Graph(244, adjacency_dict={i: np.flatnonzero(r).tolist()
                                         for i, r in enumerate(a)},
                      vertex_coloring=[counts[t] for t in sorted(counts)])
    return pynauty.certificate(g), g


def main():
    path = Path(__file__).resolve().parent.parent / "graphs"
    choices = ["".join(t) for t in product("+-", repeat=5)
               if (t[0] == t[1]) != (t[2] == t[3])]
    assert len(choices) == 16
    block_map = {k: block(k) for k in choices}
    hist = Counter()
    for tr in product(choices, repeat=3):
        if min(tr[1:]+tr[:1], tr[2:]+tr[:2]) < tr:
            continue
        a = rebuild([block_map[k] for k in tr])
        key, _ = certify(a)
        hist[key] += 1 if len(set(tr)) == 1 else 3
    assert sum(hist.values()) == 4096
    print("Independent nauty classes", len(hist), flush=True)
    primary = (path/"srg244_108_42_52.g6").read_bytes()
    lines = (path/"family.g6").read_bytes().splitlines()
    assert lines[0] == primary.strip()
    with (path/"family.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(lines) == len(rows) == len(hist)
    orders = Counter()
    for i, (line, meta) in enumerate(zip(lines, rows), 1):
        assert int(meta["line"]) == i
        a = nx.to_numpy_array(nx.from_graph6_bytes(line), dtype=bool)
        expected = rebuild([block_map[meta["layer"+str(j)]] for j in range(3)])
        assert np.array_equal(a, expected)
        cert, g = certify(a)
        assert hist.pop(cert) == int(meta["triples"])
        _, n, e, _, _ = pynauty.autgrp(g)
        order = int(n * 10**e)
        assert order == int(meta["aut_order"])
        orders[order] += 1
    assert not hist
    print("PASS   classes by automorphism group order", dict(orders))


if __name__ == "__main__":
    main()
