"""구 16-cell의 d sweet spot 찾기.

1) critical d (exact): grip 초평면 m·x = 2d 들의 교집합 flat F가 S^3에 접할 때 배열의 조합 구조가 바뀐다.
   c가 모두 2d라서 flat은 d에 비례해 커진다: dist(F(d), 0) = d · δ_F (δ_F = d = 1일 때 거리).
   그러니 critical d = 1/δ_F, δ_F² 는 rational.
   (flat이 S^3 밖이면 그 교차가 S^3 위에 없고, 안이면 있다. 조각의 생성/소멸은 이때만 일어난다.)
2) 구간마다 exact 조각 수 (sixteen_cell_sphere, 구간 안의 rational d).
3) 크기 척도 = 조각의 inradius: 조각 안에 들어가는 가장 큰 구면 cap의 각반지름.
   점 u의 깊이 = min_i |∠(u, m̂_i) − α| (α = arccos d, 가장 가까운 자르는 구면까지의 각거리).
   inradius = 조각 안 max 깊이. float 표본 + 국소 최적화 (후보 탐색이라 float).
   스티커(조각 ∩ orthant)는 x_a = 0 (대원)까지의 거리 arcsin|x_a| 도 같이 본다.
인자: [표본 수 (백만 단위, 기본 2)]
"""
import itertools
import math
import sys
import time
from fractions import Fraction

import numpy as np

from cube import rank, solve

GRIPS = [[1 if (k >> (3 - i)) & 1 == 0 else -1 for i in range(4)] for k in range(16)]


# ---------------------------------------------------------------------------
# 1) critical d
# ---------------------------------------------------------------------------
def flat_dist2(rows):
    """rows·x = 2 (각 행) 의 해 집합이 비어 있지 않으면 원점에서의 거리² (Fraction), 비면 None."""
    # 독립인 행만 골라 least-norm 해 x = Bᵀ y, (B Bᵀ) y = 2
    basis = []
    for r in rows:
        if rank(basis + [r]) > len(basis):
            basis.append(r)
    G = [[Fraction(sum(a * b for a, b in zip(u, v))) for v in basis] for u in basis]
    y = solve(G, [Fraction(2)] * len(basis))
    x = [sum(y[i] * basis[i][a] for i in range(len(basis))) for a in range(4)]
    if any(sum(r[a] * x[a] for a in range(4)) != 2 for r in rows):
        return None          # 평행한데 다른 평면 (교집합 없음)
    return sum(t * t for t in x), len(basis)


def critical_values():
    """{δ² : [(flat 차원, 예시 grip 묶음)]}  — critical d = 1/δ, 0 < d < 1 인 것만."""
    seen = {}
    for k in range(1, 5):
        for S in itertools.combinations(range(16), k):
            res = flat_dist2([GRIPS[i] for i in S])
            if res is None:
                continue
            d2, r = res
            if d2 <= 1:
                continue         # critical d = 1/δ >= 1: cap이 비어 있는 범위라 의미 없음
            if r != k:
                continue         # 같은 flat은 독립인 묶음에서 이미 나온다
            seen.setdefault(d2, set()).add(4 - r)
    return seen


def show_sqrt(q):
    """sqrt(q) 를 a√b/c 꼴 문자열로 (q rational)."""
    num, den = q.numerator, q.denominator
    # sqrt(num/den) = sqrt(num*den)/den
    n = num * den
    a, b = 1, n
    for p in range(2, int(math.isqrt(n)) + 1):
        while b % (p * p) == 0:
            b //= p * p
            a *= p
    g = math.gcd(a, den)
    a, c = a // g, den // g
    s = ("" if a == 1 else str(a)) + ("" if b == 1 else f"√{b}") or "1"
    return s if c == 1 else f"{s}/{c}"


# ---------------------------------------------------------------------------
# 3) 조각 크기 (float)
# ---------------------------------------------------------------------------
class Sampler:
    """S^3 위의 고정된 표본. d가 바뀌어도 각도 θ_i = ∠(x, m̂_i) 는 그대로라 한 번만 계산한다."""

    def __init__(self, n, seed=1):
        rng = np.random.default_rng(seed)
        X = rng.standard_normal((n, 4))
        X /= np.linalg.norm(X, axis=1, keepdims=True)
        self.X = X
        M = np.array(GRIPS, float) / 2
        self.th = np.arccos(np.clip(X @ M.T, -1, 1)).astype(np.float32)          # (n, 16)
        self.orth = np.arcsin(np.abs(X)).min(axis=1).astype(np.float32)         # 가장 가까운 x_a = 0 까지
        self.obits = ((X > 0) * np.array([8, 4, 2, 1])).sum(axis=1)

    def cells(self, d, sticker=False):
        """d에서 조각(또는 스티커)별 (표본 수, 최대 깊이, 그 점). 깊이 = 가장 가까운 자르는 구면까지의 각거리."""
        a = math.acos(d)
        inside = self.th < a
        key = (inside * (1 << np.arange(16))).sum(axis=1).astype(np.int64)
        depth = np.abs(self.th - a).min(axis=1)
        if sticker:
            key = key * 16 + self.obits
            depth = np.minimum(depth, self.orth)
        # 스티커가 없는 cell은 표본도 없으므로 자연히 빠진다
        order = np.lexsort((-depth, key))
        k_sorted = key[order]
        first = np.r_[True, k_sorted[1:] != k_sorted[:-1]]
        idx = order[first]
        counts = np.diff(np.r_[np.flatnonzero(first), len(key)])
        return key[idx], counts, depth[idx], self.X[idx]


def refine(d, key, x0, sticker=False):
    """한 조각의 inradius를 국소 최적화로 다듬는다: max_u min_i s_i (α − θ_i(u)) (조각 안이면 모두 양수)."""
    from scipy.optimize import minimize
    a = math.acos(d)
    M = np.array(GRIPS, float) / 2
    s = np.array([1 if (key >> (i + (4 if sticker else 0))) & 1 else -1 for i in range(16)], float) if not sticker else None
    if sticker:
        cell, ob = key // 16, key % 16
        s = np.array([1 if (cell >> i) & 1 else -1 for i in range(16)], float)
        osg = np.array([1 if (ob >> (3 - i)) & 1 else -1 for i in range(4)], float)

    def slack(u):
        u = u / np.linalg.norm(u)
        th = np.arccos(np.clip(M @ u, -1, 1))
        v = s * (a - th)
        if sticker:
            v = np.r_[v, np.arcsin(np.clip(osg * u, -1, 1))]
        return v

    # min of slacks 를 최대화: 변수 (u, t), t <= slack_i
    cons = [{"type": "ineq", "fun": (lambda z, i=i: slack(z[:4])[i] - z[4])} for i in range(16 + (4 if sticker else 0))]
    z0 = np.r_[x0, slack(x0).min()]
    res = minimize(lambda z: -z[4], z0, constraints=cons, method="SLSQP", options={"maxiter": 200, "ftol": 1e-12})
    t = slack(res.x[:4]).min()
    return max(t, slack(x0).min())


def min_size(samp, d, sticker=False, nref=12):
    """(표본에 잡힌 개수, 가장 작은 조각들의 다듬은 inradius 최솟값)."""
    keys, counts, depth, pts = samp.cells(d, sticker)
    order = np.argsort(depth)[:nref]
    best = min(refine(d, int(keys[i]), pts[i], sticker) for i in order)
    return len(keys), best


if __name__ == "__main__":
    t0 = time.time()
    crit = critical_values()
    rows = sorted(((1 / math.sqrt(d2), Fraction(1) / d2, dims) for d2, dims in crit.items()), reverse=True)
    print(f"critical d ({time.time() - t0:.1f}s):")
    for dv, dsq, dims in rows:
        print(f"  d = {show_sqrt(dsq):>10} = {dv:.6f}   flat 차원 {sorted(dims)}")

    # 2) 구간과 exact 조각 수
    from sphere import sixteen_cell_sphere
    cuts = [1.0] + [r[0] for r in rows] + [0.0]
    nsamp = int(float(sys.argv[1]) * 1e6) if len(sys.argv) > 1 else 2_000_000
    t0 = time.time()
    samp = Sampler(nsamp)
    print(f"\nsamples {nsamp} ({time.time() - t0:.1f}s)")
    print("구간 | 대표 d | exact 조각 | 표본 조각 | sweet d | 최소 inradius (조각, 스티커) [도]")
    for hi, lo in zip(cuts, cuts[1:]):
        if lo == 0.0:
            lo = 0.02
        mid = Fraction((hi + lo) / 2).limit_denominator(60)
        n_exact = len(sixteen_cell_sphere(mid).pieces)
        # 구간 안을 훑어 최소 조각 크기가 최대인 d
        grid = np.linspace(lo, hi, 42)[1:-1]
        vals = [(min_size(samp, g, nref=6)[1], g) for g in grid]
        v, g = max(vals)
        # 금색 분할로 다듬기
        step = (hi - lo) / 41
        a_, b_ = max(lo, g - step), min(hi, g + step)
        for _ in range(18):
            m1, m2 = a_ + (b_ - a_) * 0.382, a_ + (b_ - a_) * 0.618
            if min_size(samp, m1, nref=6)[1] > min_size(samp, m2, nref=6)[1]:
                b_ = m2
            else:
                a_ = m1
        g = (a_ + b_) / 2
        n_s, r_piece = min_size(samp, g, nref=16)
        _, r_st = min_size(samp, g, sticker=True, nref=16)
        print(f"({lo:.4f}, {hi:.4f}) | {mid} | {n_exact} | {n_s} | {g:.4f} | "
              f"{math.degrees(r_piece):.2f}, {math.degrees(r_st):.2f}", flush=True)
