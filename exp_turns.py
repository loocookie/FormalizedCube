"""
available_turns 검증.
1) Helicopter Cube: (1,1,0) grip에서 solved 상태의 rigid stop을 찾는다.
   알려진 값: 180° (symmetry), cos θ = ±1/3 (±70.53°, ±109.47°) jumbling.
2) 16-cell (depth 인자, 기본 1/3): (1,1,1,1) cell의 solved 상태 rigid stop,
   그리고 90° jumbling 한 번 뒤 열린 grip마다 가능한 움직임 개수.
사용: python exp_turns.py [depth 분자] [depth 분모]
"""
import math
import sys
import time
from fractions import Fraction
from itertools import product
from cube import (helicopter_cube, cut_polytope, rank, sign, dot, identity, axis)


def nullspace(A):
    """A x = 0의 basis (exact RREF)."""
    n = len(A[0])
    M = [[Fraction(x) for x in r] for r in A]
    piv_cols, r = [], 0
    for col in range(n):
        p = next((i for i in range(r, len(M)) if M[i][col] != 0), None)
        if p is None:
            continue
        M[r], M[p] = M[p], M[r]
        M[r] = [x / M[r][col] for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][col] != 0:
                f = M[i][col]
                M[i] = [x - f * y for x, y in zip(M[i], M[r])]
        piv_cols.append(col)
        r += 1
    basis = []
    for free in (c for c in range(n) if c not in piv_cols):
        x = [Fraction(0)] * n
        x[free] = Fraction(1)
        for i, pc in enumerate(piv_cols):
            x[pc] = -M[i][free]
        basis.append(x)
    return basis


def describe(R, m):
    """m^⊥ 안에서의 회전: (cos θ, 축). 3D면 축은 m, 4D면 m^⊥ 안의 고정 방향."""
    D = len(R)
    tr = sum(R[i][i] for i in range(D))
    cos = (tr - (D - 2)) / 2          # m^⊥(3D 또는 2D)에서의 회전각
    fixed = nullspace([[R[i][j] - (i == j) for j in range(D)] for i in range(D)])
    ax = None
    if D == 4:
        # fixed 공간에서 m에 수직인 방향
        for f in fixed:
            a = [x - dot(f, m) / dot(m, m) * y for x, y in zip(f, m)]
            if any(a):
                g = math.gcd(*[int(x * 1000000) for x in a])  # 보기용 정수화
                ax = [int(x * 1000000) // g for x in a]
                break
    deg = math.degrees(math.acos(max(-1.0, min(1.0, float(cos)))))
    return cos, deg, ax


def sname(m):
    return "".join("+" if a > 0 else ("-" if a < 0 else "0") for a in m)


# ---------------------------------------------------------------------------
print("=== Helicopter Cube, grip (1,1,0) ===")
t0 = time.time()
H = helicopter_cube()
m = [1, 1, 0]
turns = H.available_turns(m, 1)
for T in sorted(turns, key=lambda T: describe(T.R, m)[0]):
    cos, deg, _ = describe(T.R, m)
    print("  cos θ = %-5s (±%.2f°)  aligned %d개: %s"
          % (cos, deg, len(T.aligned), " ".join(sname(u) for u, _ in T.aligned)))
print("  rigid stop %d개 (%.1fs)" % (len(turns), time.time() - t0))

# ---------------------------------------------------------------------------
depth = Fraction(int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else Fraction(1, 3)
print("\n=== 16-cell depth %s, grip ++++ ===" % depth)
t0 = time.time()
S = [list(s) for s in product((1, -1), repeat=4)]
outer = [(s, 2) for s in S]
planes = [(s, 2 * depth) for s in S]
P = cut_polytope(4, outer, planes, planes)
print("  조각 %d개" % len(P.pieces))
n = [1, 1, 1, 1]
c = 2 * depth
turns = P.available_turns(n, c)


def show(turns, m):
    for T in sorted(turns, key=lambda T: (describe(T.R, m)[0], str(describe(T.R, m)[2]))):
        cos, deg, ax = describe(T.R, m)
        print("    cos θ = %-5s (%6.2f°) 축 %-16s 열린 grip %2d, aligned %d개"
              % (cos, deg, ax, len(T.open_grips), len(T.aligned)))


show(turns, n)
print("  rigid stop %d개 (%.1fs)" % (len(turns), time.time() - t0))

# 90° jumbling 하나 골라서 적용
jum = [T for T in turns if describe(T.R, n)[0] == 0]
if jum:
    T = jum[0]
    print("\n=== 위의 90° jumbling 하나 (축 %s) 적용 후 ===" % describe(T.R, n)[2])
    Q = P.turned(n, c, T.R)
    for g, cg in Q.open_grips():
        t1 = time.time()
        ts = Q.available_turns(g, cg)
        print("  grip %s (cos(n,g) = %s): 움직임 %d개 (%.1fs)"
              % (sname(g), Fraction(dot(n, g), 4), len(ts), time.time() - t1))
        show(ts, g)
