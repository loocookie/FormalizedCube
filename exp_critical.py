"""구 16-cell: critical d 에서의 퍼즐 (exact) 과 그 양옆 비교.

critical d 에서는 flat이 S^3에 접해서, 그 근처에서 작아지던 조각이 사라진다 (양옆 구간에서는 크기 → 0).
d가 무리수여도 d²는 rational이므로 sixteen_cell_sphere_sq(d²) 로 exact하게 만든다.
각 d에 대해: 조각 수, grip 0의 stop (cos, 뒤에 열린 grip 수), jumbling 한 번 뒤 열린 grip 수,
최소 조각 크기 (inradius, float 표본, exp_sweet.Sampler).
인자: [표본 수 (백만 단위, 기본 1)]
"""
import math
import sys
import time
from fractions import Fraction

from exp_sweet import Sampler, critical_values, min_size, show_sqrt
from sphere import sixteen_cell_sphere_sq


def stop_summary(P, g=0):
    m, c = P.grips[g]
    turns = P.available_turns(m, c)
    summary = {}
    for T in turns:
        cos = (sum(T.R[i][i] for i in range(4)) - 2) / 2
        key = (str(cos), len(T.open_grips))
        summary[key] = summary.get(key, 0) + 1
    return turns, sorted(summary.items())


if __name__ == "__main__":
    nsamp = int(float(sys.argv[1]) * 1e6) if len(sys.argv) > 1 else 1_000_000
    crit = critical_values()
    d2s = sorted((Fraction(1) / q for q in crit), reverse=True)
    samp = Sampler(nsamp)
    for d2 in d2s:
        d = math.sqrt(d2)
        t0 = time.time()
        P = sixteen_cell_sphere_sq(d2)
        turns, summ = stop_summary(P)
        # jumbling 한 번 뒤 (열린 grip 수가 바뀌는 stop 하나)
        after = None
        jumbles = [T for T in turns if len(T.open_grips) != len(P.open_grips())]
        if jumbles:
            Q = P.turned(P.grips[0][0], P.grips[0][1], jumbles[0].R) if hasattr(P, "turned") else None
            if Q is not None:
                after = len(Q.open_grips())
        sizes = []
        for dd in (d * 0.99, d, d * 1.01):
            if 0 < dd < 1:
                n, r = min_size(samp, dd, nref=12)
                sizes.append(f"{dd:.4f}:{n}개/{math.degrees(r):.2f}°")
        _, rst = min_size(samp, d, sticker=True, nref=12)
        print(f"d = {show_sqrt(d2):>7} = {d:.4f}: 조각 {len(P.pieces)}, 열림 {len(P.open_grips())}/16, "
              f"stop {len(turns)} {summ}, jumbling 뒤 열림 {after}\n"
              f"    최소 inradius (d×0.99, d, d×1.01) {sizes}, 스티커 {math.degrees(rst):.2f}°  [{time.time() - t0:.1f}s]",
              flush=True)
