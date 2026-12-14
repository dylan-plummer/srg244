"""Lemma 3.1: the ten forms of X are distinct up to sign, and X and M*X share no form up to sign, for all 16 choices
of M = M(T, K-sign)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rebuild as RB
basis = [((1, 0), (0, 0)), ((0, 1), (0, 0)), ((0, 0), (1, 0)), ((0, 0), (0, 1))]
vec = lambda f: tuple(f(b) for b in basis)
proj = lambda v: min(v, tuple((-x) % 3 for x in v))
Xp = {proj(vec(f)) for f, e in RB.X}
ok = len(Xp) == 10
for T in RB.TS:
    for ks in (1, -1):
        pull = {proj(vec(lambda x, f=f, T=T, ks=ks: f(RB.Mmap(T, ks, x)))) for f, e in RB.X}
        ok &= len(pull) == 10 and not (pull & Xp)
print('Lemma 3.1 holds for all 16 choices of M:', ok)
sys.exit(0 if ok else 1)
