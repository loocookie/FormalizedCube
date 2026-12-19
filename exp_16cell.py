"""
16-cell cell-turning 퍼즐 exact 확인.
normal s ∈ {±1}^4 (unit이 아님, |s| = 2), 퍼즐 = {s·x <= 2} (inradius 1),
cut = {s·x = 2·depth}. n = (1,1,1,1) cell을 90° 돌렸을 때 열린 grip을 본다.
사용: python exp_16cell.py [depth 분자] [depth 분모]   (기본 9/10)
"""
import sys
import time
from fractions import Fraction
from itertools import product
from cube import Puzzle, cut_polytope, matvec, matmul, transpose, identity, vec_eq

depth = Fraction(int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else Fraction(9, 10)
S = [list(s) for s in product((1, -1), repeat=4)]
outer = [(s, 2) for s in S]
planes = [(s, 2 * depth) for s in S]

t0 = time.time()
P = cut_polytope(4, outer, planes, planes)
print("depth %s: 조각 %d개 (%.1fs)" % (depth, len(P.pieces), time.time() - t0))


def name(m):
    return "".join("+" if a > 0 else "-" for a in m)


def cosn(m):
    return Fraction(sum(a * b for a, b in zip(m, n)), 4)


n = [1, 1, 1, 1]
# n을 고정하고, a = (1,1,-1,-1) 축으로 90° 회전: b -> c, c -> -b
b, c = [1, -1, 1, -1], [1, -1, -1, 1]
R = [[Fraction(int(i == j)) - Fraction(b[i] * b[j] + c[i] * c[j], 4)
      + Fraction(c[i] * b[j] - b[i] * c[j], 4) for j in range(4)] for i in range(4)]
assert vec_eq(matvec(R, n), n)
assert all(vec_eq(r, s) for r, s in zip(matmul(R, transpose(R)), identity(4)))

g = [k for k, (m, cc) in enumerate(P.grips) if m == n][0]
print("회전 전 열린 grip:", len(P.open_grips()), "개")
P.turn(n, 2 * depth, R)
op = P.open_grips()
print("n을 90° 회전 후 열린 grip %d개:" % len(op))
for m, cc in sorted(op, key=lambda g: -cosn(g[0])):
    print("   %s  cos(n,m) = %s" % (name(m), cosn(m)))
print("(%.1fs)" % (time.time() - t0))
