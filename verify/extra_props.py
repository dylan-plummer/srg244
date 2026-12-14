"""Further properties of the main example (README): |Aut(R)|; the automorphism group of the regular two-graph
(computed as Aut of its double cover modulo the sheet swap) and its point orbits; clique number of R and the number
of maximum cliques (Delsarte bound 1 + 112/14 = 9; a pg(8,13,4) would need 378 such cliques)."""
import os, sys, collections, numpy as np, igraph as ig
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rebuild as RB
R, A, mark = RB.build([(RB.T0, 1)] * 3)
gR = ig.Graph.Adjacency(R.tolist(), mode='undirected')
print('|Aut(R)| =', gR.count_automorphisms(sh='fl'))
w = gR.clique_number(); mc = gR.maximal_cliques(min=w, max=w)
print('clique number of R =', w, '| maximum cliques:', len(mc))
S = 1 - 2 * A; np.fill_diagonal(S, 0)                 # Seidel matrix J - I - 2A
n = 244; E = []
for u in range(n):
    for v in range(u + 1, n):
        if S[u, v] == -1: E += [(u, v), (u + n, v + n)]      # adjacent: same sheet
        else: E += [(u, v + n), (u + n, v)]                  # nonadjacent: across sheets
cov = ig.Graph(n=2 * n, edges=E)
print('double cover connected:', cov.is_connected(), '| |Aut(two-graph)| =', cov.count_automorphisms(sh='fl') // 2)
gens = cov.automorphism_group(sh='fl')
orb = list(range(n))
def find(x):
    while orb[x] != x: orb[x] = orb[orb[x]]; x = orb[x]
    return x
for g in gens:
    for x in range(n):
        y = g[x] % n; a, b = find(x), find(y)
        if a != b: orb[a] = b
sizes = collections.Counter(collections.Counter(find(x) for x in range(n)).values())
print('two-graph point orbit sizes (size: count):', dict(sorted(sizes.items())), '| orbit of infinity:', sum(1 for x in range(n) if find(x) == find(243)))
