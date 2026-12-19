"""
3^4 실험: +x4 cell을 x2x3 plane에서 symbolic 각도 θ로 돌린 뒤, grid 움직임을 이어 붙이고
어떤 θ에서 (grid 각도 말고) 새 grip이 열리는지 찾는다.
사용: python exp_3x4.py [depth] [start] [end]
  depth = θ 뒤에 붙일 grid 움직임 수 (기본 1)
  start, end = 첫 grid 움직임을 gens[start:end]로 제한 (오래 걸리면 나눠서 실행).
               지정하면 기본 실험(1번)은 건너뛴다.
"""
import sys
import time
from fractions import Fraction
from itertools import combinations

from cube import hypercube_puzzle, axis, plane_rotation
from param import rot_t, rot_const, run, open_grip_table, jumbling_points

dim = 4
P = hypercube_puzzle(3, dim)
e = [axis(dim, i) for i in range(dim)]
names = []
for m, c in P.grips:
    i = next(k for k, x in enumerate(m) if x != 0)
    names.append(("+" if m[i] > 0 else "-") + "x%d" % (i + 1))
gidx = {n: k for k, n in enumerate(names)}


def fmt(op):
    return "{" + ", ".join(sorted(names[g] for g in op)) + "}"


# grid generator: 각 grip, 그 normal에 수직인 좌표평면, ±90°
gens = []
for gi, (m, c) in enumerate(P.grips):
    i = next(k for k, x in enumerate(m) if x != 0)
    others = [k for k in range(dim) if k != i]
    for a, b in combinations(others, 2):
        for s in (1, -1):
            gens.append(("%s:x%dx%d%s" % (names[gi], a + 1, b + 1, "+" if s > 0 else "-"),
                         gi, rot_const(plane_rotation(dim, e[a], e[b], 0, s))))

theta_move = (gidx["+x4"], rot_t(dim, e[1], e[2]))

depth = int(sys.argv[1]) if len(sys.argv) > 1 else 1
lo = int(sys.argv[2]) if len(sys.argv) > 2 else 0
hi = int(sys.argv[3]) if len(sys.argv) > 3 else len(gens)

# --- 1. 기본 실험 ---
if len(sys.argv) <= 2:
    t0 = time.time()
    R90 = rot_const(plane_rotation(dim, e[2], e[3], 0, 1))
    rows = open_grip_table(run(P, [theta_move, (gidx["+x1"], R90)]))
    print("[+x4(θ, x2x3), +x1(90°, x3x4)]")
    for cell, op in rows:
        print("  ", cell, fmt(op))
    print("  -> jumbling:", jumbling_points(rows), "(%.1fs)" % (time.time() - t0))

# --- 2. θ 뒤에 grid 움직임 depth개 ---
t0 = time.time()
found = []


def search(word, k):
    for gen in (gens[lo:hi] if not word else gens):
        if word and gen[1] == word[-1][1]:
            continue  # 같은 grip 연속은 하나로 합쳐지므로 생략
        w2 = word + [gen]
        if not word:
            print("  ...", gen[0], "(%.0fs)" % (time.time() - t0), flush=True)
        br = run(P, [theta_move] + [(g, R) for _, g, R in w2])
        if not br:
            continue  # 합법인 cell이 없음
        if k == 1:
            rows = open_grip_table(br)
            for cell, op, kind in jumbling_points(rows):
                found.append(([n for n, _, _ in w2], cell, op, kind))
                print("   found:", [n for n, _, _ in w2], cell, fmt(op), kind, flush=True)
        else:
            search(w2, k - 1)


search([], depth)
print("\n[θ + grid %d개, gens[%d:%d]] 검사 완료 (%.1fs), 후보 %d개"
      % (depth, lo, hi, time.time() - t0, len(found)))
for w, cell, op, kind in found:
    print("  ", w, cell, fmt(op), kind)
