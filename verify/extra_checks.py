"""For all 4096 choices (T_i, K_i): R is srg(243,112,46,56); the marked indicator F satisfies R(9F-4) = -14(9F-4);
simultaneous negation x -> -x in every layer (infinity fixed) is an automorphism of the final graph."""
import os, sys, itertools, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rebuild as RB
from family_check import BLK, CH
V = RB.V; IDX = RB.IDX
neg = [IDX[(((-z[0]) % 3, (-z[1]) % 3), ((-w[0]) % 3, (-w[1]) % 3))] for z, w in V]
perm = np.array([81 * i + neg[x] for i in range(3) for x in range(81)] + [243])
I3 = np.eye(243, dtype=np.int64); J3 = np.ones((243, 243), np.int64)
ok_R = ok_F = ok_N = True
for idx in itertools.product(range(16), repeat=3):
    R = np.zeros((243, 243), np.int64); F = np.zeros(243, np.int64)
    for i, k in enumerate(idx):
        B, C, mk = BLK[CH[k]]; j = (i + 1) % 3
        R[81*i:81*i+81, 81*i:81*i+81] = B; R[81*i:81*i+81, 81*j:81*j+81] = C; R[81*j:81*j+81, 81*i:81*i+81] = C.T
        F[81*i:81*i+81] = mk
    ok_R &= bool((R.sum(1) == 112).all() and (R @ R == 112 * I3 + 46 * R + 56 * (J3 - I3 - R)).all())
    v = 9 * F - 4; ok_F &= bool((R @ v == -14 * v).all())
    A = np.zeros((244, 244), np.int64); A[:243, :243] = R; m = np.r_[F, 0].astype(bool)
    fl = np.logical_xor.outer(m, m); np.fill_diagonal(fl, False); A = np.where(fl, 1 - A, A)
    ok_N &= bool((A[np.ix_(perm, perm)] == A).all())
print('all R srg(243,112,46,56):', ok_R, '| R(9F-4) = -14(9F-4):', ok_F, '| negation is an automorphism:', ok_N)
sys.exit(0 if ok_R and ok_F and ok_N else 1)
