"""16-cell 퍼즐의 16색 고르기와 cell 배치.

색 거리: OKLab. 조명 (Lambert) 은 linear RGB 에 k 를 곱하는 것이라 OKLab 벡터 (L, a, b) 전체가 k^(1/3) 배가 된다
(OKLab 은 LMS 의 세제곱근에 대해 linear). 그래서 음영이 바꾸는 것은 원점 방향의 길이뿐이고,
음영을 감안한 거리 = 두 선분 {s v_i}, {s v_j} (s ∈ [S_MIN, 1]) 사이의 최소 거리로 잰다.
"그림자 진 밝은 색 vs 빛 받은 어두운 색" 이 같아 보이는 경우를 잡기 위해서다.

배치: 조각의 색 조합은 cell 1개 (160), 부호 하나 다른 2개 (32, 2D face), 한 edge 를 공유하는 4개 (24) 뿐이다.
  - 같은 조각에 나오는 색 (부호 1~2개 다름) 끼리는 멀어야 한다.
  - 2색/4색 조각끼리 헷갈림: 두 조각의 색을 짝지었을 때 가장 먼 짝의 거리의 최솟값 (모든 짝짓기 중) 이 작으면 헷갈린다.
한 색 조각은 배치와 상관없이 팔레트의 최소 거리로 정해진다.

python exp_colors.py  → 후보 팔레트와 배치, 지표를 출력 (web/palettes.json 에 저장).
"""
import json
import itertools
import random
import numpy as np

S_MIN = 0.45 ** (1 / 3)      # 음영 k ∈ [0.45, 1] (Lambert, 반구광 + 방향광에서 어두운 쪽) → OKLab 배율
SG = np.linspace(S_MIN, 1.0, 7)


def srgb_to_lin(c):
    c = np.asarray(c, float)
    return np.where(c <= 0.04045, c / 12.92, ((c + 0.055) / 1.055) ** 2.4)


def lin_to_oklab(rgb):
    M1 = np.array([[0.4122214708, 0.5363325363, 0.0514459929],
                   [0.2119034982, 0.6806995451, 0.1073969566],
                   [0.0883024619, 0.2817188376, 0.6299787005]])
    M2 = np.array([[0.2104542553, 0.7936177850, -0.0040720468],
                   [1.9779984951, -2.4285922050, 0.4505937099],
                   [0.0259040371, 0.7827717662, -0.8086757660]])
    lms = np.cbrt(rgb @ M1.T)
    return lms @ M2.T


def oklab(hexes_or_rgb):
    return lin_to_oklab(srgb_to_lin(hexes_or_rgb))


def hex2rgb(h):
    h = h.lstrip('#')
    return [int(h[i:i + 2], 16) / 255 for i in (0, 2, 4)]


def shade_dist(A, B):
    """A: (n,3), B: (m,3) OKLab → (n,m) 음영 감안 거리."""
    a = A[:, None, None, :] * SG[None, :, None, None]          # (n, s, 1, 3)
    b = B[:, None, None, :] * SG[None, None, :, None]          # (m, 1, t, 3)
    out = np.empty((len(A), len(B)))
    for j in range(len(B)):
        d = np.linalg.norm(a - b[j][None], axis=-1)             # (n, s, t)
        out[:, j] = d.reshape(len(A), -1).min(axis=1)
    return out


# ---------------------------------------------------------------------------
# 팔레트: 후보 격자에서 max-min (greedy + 교체 개선)
# ---------------------------------------------------------------------------

WHITE = hex2rgb("#f2f2ee")     # 흰색 하나는 고정 (사용자 요청)


def candidates(step=12, Lmin=0.62, Lmax=0.93, Cmax=None):
    """후보 격자. 맨 앞은 고정한 흰색. Cmax = OKLab chroma 상한 (차분한 톤)."""
    g = np.linspace(0, 1, step + 1)
    rgb = np.array(list(itertools.product(g, g, g)))
    lab = oklab(rgb)
    ok = (lab[:, 0] >= Lmin) & (lab[:, 0] <= Lmax)
    if Cmax is not None:
        ok &= np.hypot(lab[:, 1], lab[:, 2]) <= Cmax
    rgb = np.vstack([[WHITE], rgb[ok]])
    return rgb, oklab(rgb)


def pick_palette(rgb, lab, n=16, seed=0, iters=4):
    rng = random.Random(seed)
    D = shade_dist(lab, lab)
    sel = [0, rng.randrange(1, len(lab))]                    # 0 = 고정한 흰색 (바꾸지 않음)
    while len(sel) < n:                                       # greedy farthest point
        sel.append(int(np.argmax(D[:, sel].min(axis=1))))

    def score(S):
        sub = D[np.ix_(S, S)] + np.eye(len(S)) * 9
        v = np.sort(sub[np.triu_indices(len(S), 1)])
        return tuple(v[:6])

    best = score(sel)
    for _ in range(iters):                                    # 한 색씩 바꿔 보며 개선
        improved = False
        for i in range(1, n):
            rest = sel[:i] + sel[i + 1:]
            mind = D[:, rest].min(axis=1)
            for c in np.argsort(-mind)[:60]:
                T = rest[:i] + [int(c)] + rest[i:]
                s = score(T)
                if s > best:
                    best, sel, improved = s, T, True
                    break
        if not improved:
            break
    return sel, best


# ---------------------------------------------------------------------------
# 배치
# ---------------------------------------------------------------------------

def piece_sets():
    D = json.load(open("web/puzzles/16-cell.json"))
    names = [g["name"] for g in D["render"]["grips"]]
    sets = {}
    for s in D["render"]["stickers"]:
        sets.setdefault(s["piece"], set()).add(s["color"])
    return names, [sorted(v) for v in sets.values() if len(v) > 1]


def assign(Dp, names, multi, seed=0, steps=30000, fixed=None):
    """cell → 색 index 순열. 같은 조각 색끼리의 거리와 조각끼리 헷갈림 거리의 작은 값들을 키운다."""
    n = len(names)
    ham = np.array([[sum(x != y for x, y in zip(a, b)) for b in names] for a in names])
    co = [(i, j) for i in range(n) for j in range(i + 1, n) if ham[i, j] <= 2]
    pairs = [(P, Q) for P, Q in itertools.combinations(multi, 2) if len(P) == len(Q)]
    perms = {k: list(itertools.permutations(range(k))) for k in (2, 4)}
    rng = random.Random(seed)

    co_i, co_j = np.array(co).T
    groups = []                                               # 조각 크기별: P (k,), Q 를 모든 순열로 (k, perms, size)
    for k in (2, 4):
        PQ = [(P, Q) for P, Q in pairs if len(P) == k]
        if not PQ:
            continue
        Pa = np.array([P for P, Q in PQ])
        Qa = np.array([Q for P, Q in PQ])
        Qp = Qa[:, np.array(perms[k])]                          # (m, k!, k)
        groups.append((Pa[:, None, :].repeat(Qp.shape[1], 1), Qp))

    def values(pi):
        d = Dp[np.ix_(pi, pi)]
        v1 = d[co_i, co_j]
        v2 = np.concatenate([d[Pa, Qp].max(axis=2).min(axis=1) for Pa, Qp in groups])
        return v1, v2

    def cost(pi):
        v1, v2 = values(pi)
        # 같은 조각에 나오는 색 (부호 1~2개 다른 cell) 끼리의 거리만 본다. 조각끼리 헷갈림 (twin) 은
        # 한 칸 구분 (팔레트 최소 거리) 보다 나빠지지 않으므로 (exp 메모: 메가밍크스, FTO 비교) 기준에서 뺐다.
        return np.exp(-v1 / 0.01).sum()

    def key(pi):                                               # 작은 값부터 사전식으로 비교 (클수록 좋음)
        v1, _ = values(pi)
        return tuple(np.round(np.sort(v1)[:12], 6))

    best_pi, best_k = fixed, (key(fixed) if fixed else None)
    for r in range(300 if fixed is None else 0):               # 무작위 시작 + 두 cell 맞바꾸기 hill climbing
        pi = list(range(n))
        rng.shuffle(pi)
        k = key(pi)
        improved = True
        while improved:
            improved = False
            for i, j in itertools.combinations(range(n), 2):
                pi[i], pi[j] = pi[j], pi[i]
                k2 = key(pi)
                if k2 > k:
                    k, improved = k2, True
                else:
                    pi[i], pi[j] = pi[j], pi[i]
        if best_k is None or k > best_k:
            best_pi, best_k = pi[:], k
    v1, v2 = values(best_pi)
    return best_pi, v1, v2, ham


def report(name, hexes, pi, Dp, v1, v2, ham):
    n = len(Dp)
    allv = Dp[np.triu_indices(n, 1)]
    # 가장 비슷한 색 짝들이 어느 cell 거리 (부호 다른 수) 에 놓였나
    order = np.argsort(allv)[:6]
    iu = np.triu_indices(n, 1)
    inv = {c: k for k, c in enumerate(pi)}                    # 색 → cell
    close = [(round(float(allv[k]), 3), int(ham[inv[iu[0][k]], inv[iu[1][k]]])) for k in order]
    print(f"{name}: 팔레트 최소 {allv.min():.3f}, 같은 조각 색 최소 {v1.min():.3f}, 조각끼리 헷갈림 최소 {v2.min():.3f}")
    print(f"   가장 비슷한 색 짝 (거리, 부호 다른 수): {close}")


def main():
    names, multi = piece_sets()
    cur = []
    for i in range(16):                                       # 지금 팔레트 (app.js: golden ratio hue + 명도 교대)
        import colorsys
        h, s, l = (i * 0.618034 + 0.08) % 1, 0.62, (0.5 if i % 2 else 0.64)
        cur.append(colorsys.hls_to_rgb(h, l, s))
    out = {}
    Dc = shade_dist(oklab(cur), oklab(cur))
    pi, v1, v2, ham = assign(Dc, names, multi, steps=0, fixed=list(range(16)))   # 지금 배치 그대로 평가
    report("지금", None, pi, Dc, v1, v2, ham)
    for k, (Lmin, Lmax, Cmax, seed) in enumerate([(0.62, 0.93, None, 0), (0.62, 0.9, 0.17, 1), (0.62, 0.9, 0.13, 2)]):
        rgb, lab = candidates(Lmin=Lmin, Lmax=Lmax, Cmax=Cmax)
        sel, sc = pick_palette(rgb, lab, seed=seed)
        cols = rgb[sel]
        Dp = shade_dist(lab[sel], lab[sel])
        pi, v1, v2, ham = assign(Dp, names, multi, seed=seed)
        hexes = ['#%02x%02x%02x' % tuple(int(round(t * 255)) for t in c) for c in cols]
        report(f"후보 {k + 1} (L {Lmin}~{Lmax}, chroma <= {Cmax})", hexes, pi, Dp, v1, v2, ham)
        out[str(k + 1)] = [hexes[pi[c]] for c in range(16)]   # cell (grip 순서) → 색
    json.dump(out, open("web/palettes.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
