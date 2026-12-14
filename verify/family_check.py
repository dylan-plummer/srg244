"""All 16^3 = 4096 choices (T_i, K_i): srg check, bliss canonical forms and automorphism orders; compare the 24 lines
of family.g6 with the classes. Blocks are precomputed per (T, K-sign) from rebuild.build."""
import sys, os, itertools, collections, hashlib, numpy as np, igraph as ig
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rebuild as RB
from g6io import g6
CH = [(T, ks) for T in RB.TS for ks in (1, -1)]          # 16 choices per layer
# blocks for one layer depend only on that layer's choice: extract from a uniform build
BLK = {}
for c in CH:
    R, A, mark = RB.build([c] * 3)
    BLK[c] = (R[0:81, 0:81].copy(), R[0:81, 81:162].copy(), mark[0:81].copy())
def assemble(choice):
    R = np.zeros((243, 243), np.int8); mark = np.zeros(244, bool)
    for i, c in enumerate(choice):
        B, C, mk = BLK[c]; j = (i + 1) % 3
        R[81*i:81*i+81, 81*i:81*i+81] = B; R[81*i:81*i+81, 81*j:81*j+81] = C; R[81*j:81*j+81, 81*i:81*i+81] = C.T
        mark[81*i:81*i+81] = mk
    A = np.zeros((244, 244), np.int8); A[:243, :243] = R
    flip = np.logical_xor.outer(mark, mark); np.fill_diagonal(flip, False)
    return np.where(flip, 1 - A, A).astype(np.int8)
I = np.eye(244, dtype=np.int64); Jm = np.ones((244, 244), np.int64)
def job(idx):
    choice = [CH[k] for k in idx]; A = assemble(choice).astype(np.int64)
    ok = (A.sum(1) == 108).all() and (A @ A == 108 * I + 42 * A + 52 * (Jm - I - A)).all()
    g = ig.Graph.Adjacency(A.tolist(), mode='undirected')
    cf = hashlib.sha1(np.array(g.permute_vertices(g.canonical_permutation(sh='fl')).get_adjacency().data, np.int8).tobytes()).hexdigest()
    return idx, bool(ok), cf, int(g.count_automorphisms(sh='fl'))
if __name__ == '__main__':
    allidx = list(itertools.product(range(16), repeat=3))
    with Pool(8) as P: res = P.map(job, allidx, chunksize=16)
    print('all srg(244,108,42,52):', all(r[1] for r in res))
    cls = collections.defaultdict(list)
    for idx, ok, cf, au in res: cls[cf].append(au)
    print('classes:', len(cls), '| (|Aut|, choices per class):', sorted(collections.Counter((a[0], len(a)) for a in cls.values()).items()))
    print('aut constant within classes:', all(len(set(a)) == 1 for a in cls.values()))
    fam = [l.strip() for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'graphs', 'family.g6')) if l.strip()]
    tmp = 'fam_line.g6'; seen = []
    for line in fam:
        open(tmp, 'w').write(line + '\n'); A = g6(tmp)
        g = ig.Graph.Adjacency(A.tolist(), mode='undirected')
        seen.append(hashlib.sha1(np.array(g.permute_vertices(g.canonical_permutation(sh='fl')).get_adjacency().data, np.int8).tobytes()).hexdigest())
    print('family.g6 lines', len(fam), '| distinct', len(set(seen)), '| all are classes of the family:', set(seen) <= set(cls), '| cover all classes:', set(seen) == set(cls))
    ok = all(r[1] for r in res) and len(cls) == 24 and sorted(collections.Counter((a[0], len(a)) for a in cls.values()).items()) == [((2, 192), 20), ((6, 64), 4)] and len(fam) == 24 and set(seen) == set(cls)
    sys.exit(0 if ok else 1)
