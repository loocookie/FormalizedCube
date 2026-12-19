"""구 모델 16-cell: d (cap 각반지름의 cos) 별로 조각 수, grip (1,1,1,1)의 rigid stop 수를 센다.
예상 (논증): d > √3/2 -> 0,  √2/2 < d < √3/2 -> 11 (A4, jumbling 없음),  d < √2/2 -> 23 (그중 jumbling 12).
인자: d 값들 (예: 9/10 4/5 3/5 1/3). 없으면 기본 목록."""
import sys
import time
from fractions import Fraction

from cube import dot
from sphere import sixteen_cell_sphere

ds = [Fraction(a) for a in sys.argv[1:]] or [Fraction(9, 10), Fraction(4, 5), Fraction(3, 5), Fraction(2, 5), Fraction(1, 3)]
for d in ds:
    t0 = time.time()
    P = sixteen_cell_sphere(d)
    t1 = time.time()
    m, c = P.grips[0]
    opened = P.open_grips()
    turns = P.available_turns(m, c)
    t2 = time.time()
    summary = {}
    for T in turns:
        cos = (sum(T.R[i][i] for i in range(4)) - 2) / 2
        key = (str(cos), len(T.open_grips))
        summary[key] = summary.get(key, 0) + 1
    print(f"d={d} ({float(d):.4f}): pieces {len(P.pieces)}, open {len(opened)}/16, "
          f"stops {len(turns)} {sorted(summary.items())}  [build {t1 - t0:.1f}s, turns {t2 - t1:.1f}s]",
          flush=True)
