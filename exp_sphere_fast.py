"""넓이 판정(sphere_fast.FastSphere)을 exact 판정(sphere.SpherePiece.side)과 대조한다.
무작위로 돌리면서 매 상태에서 열린 grip 집합, 그리고 열린 grip 몇 개의 stop 전체 (R과 돌린 뒤 열린 grip)를 비교.
인자: [steps] [grips per state] [d ...]"""
import random
import sys
import time
from fractions import Fraction

from sphere import sixteen_cell_sphere
from sphere_fast import FastSphere

steps = int(sys.argv[1]) if len(sys.argv) > 1 else 8
per = int(sys.argv[2]) if len(sys.argv) > 2 else 2
ds = [Fraction(a) for a in sys.argv[3:]] or [Fraction(3, 5), Fraction(1, 3)]


def key(R):
    return tuple(Fraction(t) for r in R for t in r)


for d in ds:
    rng = random.Random(7)
    P = sixteen_cell_sphere(d)
    FS = FastSphere.from_puzzle(P)
    G = P.grips
    bad = checks = 0
    tf = te = 0.0
    for step in range(steps + 1):
        ex_open = [g for g, (m, c) in enumerate(G) if P.is_open(m, c)]
        fs_open = FS.open_grips()
        checks += 1
        if ex_open != fs_open:
            bad += 1
            print("  open mismatch", step, ex_open, fs_open)
        chosen = rng.sample(ex_open, min(per, len(ex_open)))
        moves = []
        for g in chosen:
            m, c = G[g]
            t0 = time.time(); ft = FS.available_turns(g); tf += time.time() - t0
            t0 = time.time(); et = P.available_turns(m, c); te += time.time() - t0
            a = {key(T.R): sorted(T.open_grips) for T in ft}
            b = {key(T.R): sorted(G.index(x) for x in T.open_grips) for T in et}
            checks += 1
            if a != b:
                bad += 1
                print("  turns mismatch", step, g, len(a), len(b))
            moves += [(g, T.R) for T in et]
        if step == steps or not moves:
            break
        g, R = rng.choice(moves)
        P.turn(*G[g], R)
        FS.turn(g, R)
    print(f"d={d}: states {step + 1}, checks {checks}, mismatches {bad}, "
          f"time fast {tf:.1f}s exact {te:.1f}s", flush=True)
