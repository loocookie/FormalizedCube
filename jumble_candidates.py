"""
shallow cut 정다포체 퍼즐의 rigid jumbling 후보 찾기 (수치 계산, 후보 탐색용).

절차
1. cut normal 전부 (= facet normal). 기준 n 하나를 고정.
2. 다른 normal m을 cos(n, m) 값으로 level set으로 나눈다 (cos = ±1 제외).
3. 각 level set을 n^⊥로 projection, normalize -> S^{D-2} 위의 label 붙은 점 집합 C.
   (cut offset이 모두 같은 shallow cut이면, R이 m'을 m으로 보낼 때 cut 초평면이 통째로 일치하는
    조건이 정확히 "같은 label끼리 대응"이다.)
4. R ∈ SO(D-1) (n을 고정하는 rotation) 중 label 보존하며 C의 점을 C의 점으로 보내는 것:
   - D = 3: 점 1개 대응이면 R이 결정됨 (SO(2)).
   - D = 4: 독립인 점 2개 대응이면 R이 결정됨 (SO(3)). 내적이 같아야 한다.
   C 전체의 symmetry가 아닌 R = rigid jumbling 후보.
주의: 실제로 그 cut이 돌아가는 slab과 만나는지(d에 따라 달라짐)는 여기서 따지지 않는다.
"""
import numpy as np
from itertools import permutations, product

TOL = 1e-8
phi = (1 + 5 ** 0.5) / 2


def unit_rows(A):
    A = np.array(A, dtype=float)
    return A / np.linalg.norm(A, axis=1, keepdims=True)


def even_perms(n):
    out = []
    for p in permutations(range(n)):
        inv = sum(1 for i in range(n) for j in range(i + 1, n) if p[i] > p[j])
        if inv % 2 == 0:
            out.append(p)
    return out


def signed(v):
    """v의 0이 아닌 성분에 모든 부호 조합."""
    nz = [i for i, x in enumerate(v) if x != 0]
    out = []
    for s in product((1, -1), repeat=len(nz)):
        w = list(v)
        for i, si in zip(nz, s):
            w[i] *= si
        out.append(w)
    return out


def dedupe(A):
    out = []
    for a in A:
        if not any(np.allclose(a, b, atol=1e-9) for b in out):
            out.append(a)
    return np.array(out)


# --- normal 집합들 ---------------------------------------------------------
def cuboctahedron():  # 3D: 정육면체의 모서리 방향 (Helicopter Cube)
    return unit_rows(dedupe([w for p in set(permutations([1, 1, 0])) for w in signed(p)]))


def tesseract():  # 3^4 등: cell normal = ±e_i
    return unit_rows(np.vstack([np.eye(4), -np.eye(4)]))


def cell16():
    return unit_rows(list(product((1, -1), repeat=4)))


def cell24():  # 24-cell의 cell normal = (±1,±1,0,0) 순열
    return unit_rows(dedupe([w for p in set(permutations([1, 1, 0, 0])) for w in signed(p)]))


def cell120():  # 120-cell의 cell normal = 600-cell의 꼭짓점 120개
    V = [w for i in range(4) for w in signed([1 if k == i else 0 for k in range(4)])]
    V += list(product((0.5, -0.5), repeat=4))
    base = [phi / 2, 0.5, 1 / (2 * phi), 0]
    for p in even_perms(4):
        V += signed([base[p[k]] for k in range(4)])
    return unit_rows(dedupe(V))


def cyclic(v):
    return [v, v[1:] + v[:1], v[2:] + v[:2]]


def cell600():  # 600-cell의 cell normal = 120-cell의 꼭짓점 600개
    s5, p = 5 ** 0.5, phi
    V = []
    for base, perms in [
        ([0, 0, 2, 2], set(permutations(range(4)))),
        ([1, 1, 1, s5], set(permutations(range(4)))),
        ([p ** -2, p, p, p], set(permutations(range(4)))),
        ([1 / p, 1 / p, 1 / p, p ** 2], set(permutations(range(4)))),
        ([0, p ** -2, 1, p ** 2], even_perms(4)),
        ([0, 1 / p, p, s5], even_perms(4)),
        ([1 / p, 1, p, 2], even_perms(4)),
    ]:
        for q in perms:
            V += signed([base[q[k]] for k in range(4)])
    N = unit_rows(dedupe(V))
    assert len(N) == 600, len(N)
    return N


# 3D 정다면체의 face normal
def tetra3():
    return unit_rows([[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]])


def cube3():
    return unit_rows(np.vstack([np.eye(3), -np.eye(3)]))


def octa3():
    return unit_rows(list(product((1, -1), repeat=3)))


def dodeca3():  # face normal = 정이십면체 꼭짓점
    return unit_rows([w for v in cyclic([0, 1, phi]) for w in signed(v)])


def icosa3():  # face normal = 정십이면체 꼭짓점
    V = list(product((1, -1), repeat=3))
    V += [w for v in cyclic([0, 1 / phi, phi]) for w in signed(v)]
    return unit_rows(V)


def cell5():
    # 4-simplex: R^5의 (1,0,0,0,0) 등을 합이 0인 hyperplane에 projection 후 4D 좌표로
    E = np.eye(5) - 0.2
    B = np.linalg.svd(E)[2][:4]
    return unit_rows(E @ B.T)


# --- 분석 -----------------------------------------------------------------
def crosses_slab(N, depth):
    """
    퍼즐 = {x : N_i·x <= 1} (inradius 1), 모든 cut은 N_i·x = depth.
    돌아가는 영역 S = {N_0·x >= depth} ∩ 퍼즐.
    각 cut 초평면 N_i·x = depth가 S의 interior를 지나가는지 (min_S < depth < max_S) LP로 판정.
    """
    from scipy.optimize import linprog
    D = N.shape[1]
    A = np.vstack([N, -N[0:1]])
    b = np.concatenate([np.ones(len(N)), [-depth]])
    out = np.zeros(len(N), dtype=bool)
    for i, m in enumerate(N):
        lo = linprog(m, A_ub=A, b_ub=b, bounds=[(None, None)] * D).fun
        hi = -linprog(-m, A_ub=A, b_ub=b, bounds=[(None, None)] * D).fun
        out[i] = lo < depth - 1e-9 and hi > depth + 1e-9
    return out


def configuration(N, depth=None):
    """반환: (P, lab, rel)
    P, lab: cos = ±1을 뺀 모든 normal의 projection (symmetry 판정용 — 이게 n-cell의 진짜 symmetry를 정한다)
    rel: 그중 depth에서 실제로 slab을 지나가는 cut의 mask (후보 탐색과 맞물림 개수에 사용)"""
    n = N[0]
    c = N @ n
    keep = np.abs(np.abs(c) - 1) > TOL
    rel = crosses_slab(N, depth) if depth is not None else np.ones(len(N), dtype=bool)
    B = np.linalg.svd(n[None, :])[2][1:]          # n^⊥의 orthonormal basis (rows)
    P = N[keep] @ B.T
    P = P / np.linalg.norm(P, axis=1, keepdims=True)
    lab = np.round(c[keep], 9)
    return P, lab, rel[keep]


def aligned(R, P, lab):
    """R로 보낸 점들 중 같은 label의 점과 겹치는 개수, 그리고 C 전체가 보존되는지."""
    Q = P @ R.T
    D = np.linalg.norm(Q[:, None, :] - P[None, :, :], axis=2)
    same = lab[:, None] == lab[None, :]
    hit = ((D < 1e-7) & same).any(axis=1)
    return int(hit.sum()), bool(hit.all())


def frame(a, b):
    e1 = a
    e2 = b - (b @ a) * a
    e2 /= np.linalg.norm(e2)
    return np.array([e1, e2, np.cross(e1, e2)])


def rot_angle(R):
    if R.shape == (2, 2):
        return np.degrees(np.arctan2(R[1, 0], R[0, 0]))
    return np.degrees(np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1)))


def candidates(N, depth=None):
    """jumbling 후보: slab을 지나가는 cut들 중 (4D면 독립인 2개, 3D면 1개)를
    같은 label의 slab을 지나가는 cut으로 보내는 R 중에서, n-cell의 symmetry(전체 configuration을
    보존하는 R)가 아닌 것."""
    Pall, laball, rel = configuration(N, depth)
    P, lab = Pall[rel], laball[rel]
    M, k = Pall.shape[0], Pall.shape[1]
    M = P.shape[0]
    if M == 0:
        return P, lab, [], 0
    found = {}
    if k == 2:  # 3D 퍼즐: SO(2), 점 하나로 결정
        for i in range(M):
            for j in range(M):
                if i == j or lab[i] != lab[j]:
                    continue
                a = np.arctan2(P[j, 1], P[j, 0]) - np.arctan2(P[i, 1], P[i, 0])
                R = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
                key = tuple(np.round(R, 6).ravel())
                if key not in found:
                    found[key] = R
    else:  # 4D 퍼즐: SO(3), 독립인 점 둘로 결정
        G = P @ P.T
        groups = {}
        for i in range(M):
            for j in range(M):
                if i != j and abs(abs(G[i, j]) - 1) > TOL:
                    groups.setdefault((lab[i], lab[j], round(G[i, j], 7)), []).append((i, j))
        for pairs in groups.values():
            F = np.array([frame(P[i], P[j]) for i, j in pairs])      # (g,3,3)
            Rs = np.einsum("bki,akj->abij", F, F)                   # F_b^T F_a : a -> b
            for R in Rs.reshape(-1, 3, 3):
                key = tuple(np.round(R, 6).ravel())
                if key not in found:
                    found[key] = R
    out = []
    nsym = 0
    for R in found.values():
        if aligned(R, Pall, laball)[1]:
            nsym += 1          # n-cell의 진짜 symmetry
            continue
        cnt, _ = aligned(R, P, lab)
        out.append((rot_angle(R), cnt, R))
    return P, lab, out, nsym


def report(name, N, depth=None):
    P, lab, out, nsym = candidates(N, depth)
    levels = {}
    for l in lab:
        levels[l] = levels.get(l, 0) + 1
    print("== %s, depth %s: slab을 지나는 cut의 level set (cos: 개수) %s" %
          (name, depth, {round(float(k), 4): v for k, v in sorted(levels.items())}))
    print("   찾은 symmetry %d개, jumbling 후보 R %d개" % (nsym, len(out)))
    summ = {}
    for ang, cnt, R in out:
        key = (round(abs(ang), 4), cnt)
        summ[key] = summ.get(key, 0) + 1
    for (ang, cnt), num in sorted(summ.items()):
        print("   회전각 %9.4f°  (cos %+.6f)  맞물리는 cut %2d개  : R %d개" %
              (ang, np.cos(np.radians(ang)), cnt, num))


def summary(name, N, depths):
    """depth별로 후보 개수와 회전각 종류만 한 줄씩."""
    for d in depths:
        P, lab, out, nsym = candidates(N, d)
        angs = sorted({round(abs(a), 2) for a, _, _ in out})
        print("%-22s depth %5.2f | slab 지나는 cut %3d | 후보 R %5d | 각도 %s"
              % (name, d, len(P), len(out),
                 (str(angs[:8]) + (" ...(%d종)" % len(angs) if len(angs) > 8 else "")) if angs else "-"))


if __name__ == "__main__":
    import sys
    report("Helicopter Cube (3D 검증, d filter 없음)", cuboctahedron())
    depths = [0.9, 0.7, 0.5, 0.3, 0.0]
    print("\n--- 3D 정다면체 (face-turning) ---")
    for name, N in [("tetrahedron", tetra3()), ("cube", cube3()), ("octahedron", octa3()),
                    ("dodecahedron", dodeca3()), ("icosahedron", icosa3())]:
        summary(name, N, depths)
    print("\n--- 4D 정다포체 (cell-turning) ---")
    for name, N in [("5-cell", cell5()), ("tesseract", tesseract()), ("16-cell", cell16()),
                    ("24-cell", cell24()), ("120-cell", cell120())]:
        summary(name, N, depths)
    if "600" in sys.argv:
        summary("600-cell", cell600(), depths)
