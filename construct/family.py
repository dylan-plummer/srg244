"""Vary the three linear maps. Requires numpy and python-igraph."""
from collections import Counter
from itertools import product
from pathlib import Path
import csv
import igraph as ig
import numpy as np

from construct import DEFAULT, blocks, graph6


def choices():
    for a, b, c, d, s in product((1, -1), repeat=5):
        if a*b + c*d == 0:  # the columns of T are perpendicular
            yield a, b, c, d, s


def matrix(layers):
    a = np.zeros((244, 244), dtype=np.int16)
    switch = np.zeros(244, dtype=np.int16)
    for i, (within, across, marked) in enumerate(layers):
        si = slice(81*i, 81*(i+1))
        j = (i+1) % 3
        sj = slice(81*j, 81*(j+1))
        a[si, si] = within
        a[si, sj] = across
        a[sj, si] = across.T
        switch[si] = marked
    a ^= switch[:, None] ^ switch[None, :]
    return a


def graph(a):
    return ig.Graph(n=244, edges=np.argwhere(np.triu(a, 1)).tolist())


def canonical(a, g):
    # Give Bliss an invariant initial partition. Each diagonal entry of
    # the cube of a local adjacency matrix counts rooted closed 3-walks.
    # All sums of nonnegative integers are below 2^53.
    colors = []
    for row in a:
        vertices = np.flatnonzero(row)
        h = a[vertices][:, vertices].astype(np.float64)
        colors.append(int((h * (h @ h)).sum()))
    p = np.array(g.canonical_permutation(color=colors))
    # python-igraph 1.x gives the old index of each new vertex.
    return np.packbits(a[p][:, p]).tobytes()


def main():
    if int(ig.__version__.split(".")[0]) < 1:
        raise RuntimeError("Requires python-igraph 1.x")
    params = [DEFAULT] + [p for p in choices() if p != DEFAULT]
    assert len(params) == 16
    layers = [tuple(map(np.array, blocks(p))) for p in params]
    reps, counts, rows = {}, Counter(), []
    for t in product(range(16), repeat=3):
        if min(t[1:]+t[:1], t[2:]+t[:2]) < t:
            continue
        a = matrix([layers[j] for j in t])
        g = graph(a)
        key = canonical(a, g)
        i = reps.setdefault(key, len(reps))
        counts[i] += 1 if t[0] == t[1] == t[2] else 3
        if i == len(rows):
            assert (a.sum(0) == 108).all()
            assert np.array_equal(a @ a + 10*a, 52 + 56*np.eye(244))
            rows.append((t, g.count_automorphisms(), graph6(a.tolist())))
            print(i+1, t, rows[-1][1], flush=True)
    assert sum(counts.values()) == 4096
    folder = Path(__file__).resolve().parent.parent / "graphs"
    with (folder/"family.csv").open("w", newline="") as meta, \
         (folder/"family.g6").open("wb") as data:
        out = csv.writer(meta, lineterminator="\n")
        out.writerow(["line", "layer0", "layer1", "layer2", "aut_order", "triples"])
        for i, (t, aut, line) in enumerate(rows):
            data.write(line)
            out.writerow([i+1, *["".join("+" if z == 1 else "-" for z in params[k])
                                for k in t], aut, counts[i]])
    print(len(rows), "classes", Counter(row[1] for row in rows))


if __name__ == "__main__":
    main()
