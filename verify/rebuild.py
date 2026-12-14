"""Independent rebuild of srg(244,108,42,52) from note/srg244.tex only. Family: T_i with T^T T = -I (8 choices), K_i = +-K."""
import sys, os, itertools, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
F = 3
V = [((a, b), (c, d)) for a in range(3) for b in range(3) for c in range(3) for d in range(3)]   # index 27a+9b+3c+d
IDX = {v: i for i, v in enumerate(V)}
def forms():
    A = lambda f: [lambda x, f=f: f(x)[0] % 3, lambda x, f=f: f(x)[1] % 3]
    Dg = lambda f: [lambda x, f=f: (f(x)[0] + f(x)[1]) % 3, lambda x, f=f: (f(x)[0] - f(x)[1]) % 3]
    z = lambda x: x[0]; w = lambda x: x[1]
    wmz = lambda x: ((x[1][0] - x[0][0]) % 3, (x[1][1] - x[0][1]) % 3)
    wpz = lambda x: ((x[1][0] + x[0][0]) % 3, (x[1][1] + x[0][1]) % 3)
    Xp = A(w) + Dg(wmz); Xm = A(z) + Dg(w) + A(wpz)
    return [(f, 1) for f in Xp] + [(f, -1) for f in Xm]
X = forms(); assert len(X) == 10
psi = lambda t: 3 * (t == 0) - 1
U = lambda x: sum(psi(f(x)) for f, e in X)
Hf = lambda x: sum(e * psi(f(x)) for f, e in X)
mv = lambda M, u: tuple(sum(M[r][c] * u[c] for c in range(2)) % 3 for r in range(2))
K0 = ((0, 1), (-1, 0))
def Mmap(T, Ksign, x):
    z, w = x; Kz = mv(K0, z); Kz = tuple(Ksign * t % 3 for t in Kz)
    return (mv(T, z), mv(T, ((w[0] + Kz[0]) % 3, (w[1] + Kz[1]) % 3)))
sub = lambda x, y: (((x[0][0] - y[0][0]) % 3, (x[0][1] - y[0][1]) % 3), ((x[1][0] - y[1][0]) % 3, (x[1][1] - y[1][1]) % 3))
TS = [T for T in itertools.product(itertools.product(range(3), repeat=2), repeat=2)
      if all(sum(T[k][r] * T[k][c] for k in range(2)) % 3 == (-(r == c)) % 3 for r in range(2) for c in range(2))]
assert len(TS) == 8, len(TS)
T0 = ((1, 1), (-1 % 3, 1)); assert T0 in TS
def build(choice):                     # choice = [(T_i, Ksign_i)] for i = 0,1,2
    n = 243; R = np.zeros((n, n), int)
    for i in range(3):
        T, ks = choice[i]
        for x in V:
            for y in V:
                d = sub(x, y); frac = 4 - U(d) - U(Mmap(T, ks, d)); assert frac % 9 == 0
                R[81 * i + IDX[x], 81 * i + IDX[y]] = 4 * (d == ((0, 0), (0, 0))) + frac // 9
                c = 4 + Hf(sub(Mmap(T, ks, x), y)); assert c % 9 == 0
                R[81 * i + IDX[x], 81 * ((i + 1) % 3) + IDX[y]] = c // 9
    R = np.maximum(R, R.T)
    assert set(np.unique(R)) <= {0, 1} and (np.diag(R) == 0).all()
    A = np.zeros((244, 244), int); A[:243, :243] = R
    mark = np.zeros(244, bool)
    for i in range(3):
        T, ks = choice[i]
        for x in V:
            z = x[0]; t1 = mv(T, z)[0]
            mark[81 * i + IDX[x]] = (z[0] == 0) != (t1 == 0)
    flip = np.logical_xor.outer(mark, mark); np.fill_diagonal(flip, False)
    A = np.where(flip, 1 - A, A)
    return R, A, mark
def srgcheck(A, k, l, m):
    n = len(A); I = np.eye(n, dtype=int); J = np.ones((n, n), int)
    return (A.sum(1) == k).all() and (A @ A == k * I + l * A + m * (J - I - A)).all()
if __name__ == '__main__':
    from g6io import g6
    R, A, mark = build([(T0, 1)] * 3)
    print('intermediate srg(243,112,46,56):', srgcheck(R, 112, 46, 56), '| marks per layer', [int(mark[81*i:81*i+81].sum()) for i in range(3)])
    print('final srg(244,108,42,52):', srgcheck(A, 108, 42, 52), '| infinity adjacent to', int(A[243].sum()), 'all marked:', bool((A[243, :243] == mark[:243]).all()))
    Fg = g6(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'graphs', 'srg244_108_42_52.g6'))
    same = bool((Fg == A).all()); print('file == rebuild:', same)
    ok = srgcheck(R, 112, 46, 56) and srgcheck(A, 108, 42, 52) and same and bool((A[243, :243] == mark[:243]).all())
    sys.exit(0 if ok else 1)
