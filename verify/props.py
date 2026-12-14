"""Further properties of the 24 classes in graphs/family.g6 (README): clique number and maximum cliques (Delsarte bound
8), 2-rank of A, 3-rank of A - I (the primes dividing r - s = 18), and 4-clique counts."""
import os, sys, collections, numpy as np, igraph as ig
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from g6io import g6
def rank_mod(M, p):
    M = M.copy() % p; r = 0; rows, cols = M.shape
    for c in range(cols):
        piv = np.nonzero(M[r:, c])[0]
        if len(piv) == 0: continue
        i = r + piv[0]; M[[r, i]] = M[[i, r]]; M[r] = (M[r] * pow(int(M[r, c]), -1, p)) % p
        nz = np.nonzero(M[:, c])[0]; nz = nz[nz != r]; M[nz] = (M[nz] - np.outer(M[nz, c], M[r])) % p
        r += 1
        if r == rows: break
    return r
fam = [l for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'graphs', 'family.g6')) if l.strip()]
stats = collections.Counter(); I = np.eye(244, dtype=np.int64)
for k, line in enumerate(fam):
    open('tmp_line.g6', 'w').write(line); A = g6('tmp_line.g6').astype(np.int64)
    g = ig.Graph.Adjacency(A.tolist(), mode='undirected'); w = g.clique_number(); nmax = len(g.maximal_cliques(min=w, max=w))
    k4 = sum(1 for _ in g.cliques(min=4, max=4))
    row = (w, nmax, rank_mod(A, 2), rank_mod(A - I, 3)); stats[row] += 1
    print(f'class {k+1}: clique number {w}, maximum cliques {nmax}, 2-rank(A) {row[2]}, 3-rank(A-I) {row[3]}, 4-cliques {k4}', flush=True)
print('summary (clique number, #max cliques, 2-rank, 3-rank): count', dict(stats))
os.remove('tmp_line.g6')
