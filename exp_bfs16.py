"""
16-cell cell-turning BFS (shape state 기준).
움직임 집합은 조각의 기하(모양 + 위치)에만 의존하고 스티커와는 무관하므로,
state를 "조각 기하의 집합"으로 묶어서 BFS한다 (조각 label/orient는 무시).
각 shape state마다 열린 grip 수와 grip별 rigid stop 수를 기록하고,
"열린 grip마다 23개 (= 정육면체 rotation group O에서 identity를 뺀 것)"가 유지되는지 본다.

사용: python exp_bfs16.py [max_depth] [depth 분자] [depth 분모]   (기본 3, 1/3)
"""
import sys
import time
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd
from cube import cut_polytope, _int_scaled

max_depth = int(sys.argv[1]) if len(sys.argv) > 1 else 3
depth = Fraction(int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else Fraction(1, 3)

S = [list(s) for s in product((1, -1), repeat=4)]
P0 = cut_polytope(4, [(s, 2) for s in S], [(s, 2 * depth) for s in S], [(s, 2 * depth) for s in S])


def reduce_key(den, verts):
    """정수 꼭짓점 / den 을 gcd로 줄인 canonical key."""
    g = den
    for v in verts:
        for x in v:
            g = gcd(g, x)
    return (den // g, tuple(sorted(tuple(x // g for x in v) for v in verts)))


def piece_key(p):
    L, V = p._int_verts()
    return reduce_key(L, V)


def rotated_key(p, r, Rn):
    """R = Rn / r 로 돌린 조각의 key (정수 연산)."""
    L, V = p._int_verts()
    W = [tuple(sum(a * b for a, b in zip(row, x)) for row in Rn) for x in V]
    return reduce_key(r * L, W)


def shape_key(P):
    return frozenset(piece_key(p) for p in P.pieces)


def name(m):
    return "".join("+" if a > 0 else "-" for a in m)


t0 = time.time()
seen = {shape_key(P0): 0}
frontier = [P0]
stats = Counter()          # (열린 grip 수, grip별 움직임 수 multiset) -> state 개수
anomalies = []
for d in range(max_depth + 1):
    nxt = []
    for P in frontier:
        opened = P.open_grips()
        per_grip = []
        keys_all = [piece_key(p) for p in P.pieces]
        for m, c in opened:
            ts = P.available_turns(m, c)
            per_grip.append(len(ts))
            if len(ts) != 23:
                anomalies.append((d, name(m), len(ts)))
            if d == max_depth:
                continue
            side = [p.side(m, c) == 1 for p in P.pieces]
            fixed = frozenset(k for k, s in zip(keys_all, side) if not s)
            mov = [p for p, s in zip(P.pieces, side) if s]
            for T in ts:
                r, flat = _int_scaled([x for row in T.R for x in row])
                Rn = [flat[i:i + 4] for i in range(0, 16, 4)]
                k = fixed | frozenset(rotated_key(p, r, Rn) for p in mov)
                if k not in seen:
                    seen[k] = d + 1
                    nxt.append(P.turned(m, c, T.R))
        stats[(d, len(opened), tuple(sorted(Counter(per_grip).items())))] += 1
    print("depth %d: state %d개 처리, 새 state %d개 (누적 %d, %.0fs)"
          % (d, len(frontier), len(nxt), len(seen), time.time() - t0), flush=True)
    frontier = nxt

print("\n[깊이, 열린 grip 수, {grip별 움직임 수: grip 개수}] -> state 개수")
for (d, no, pg), cnt in sorted(stats.items()):
    print("  depth %d  열린 grip %2d  %s  : %d" % (d, no, dict(pg), cnt))
print("\n23개가 아닌 grip:", anomalies[:20] if anomalies else "없음")
