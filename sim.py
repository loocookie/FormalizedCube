"""
시뮬레이터용 Python API (브라우저에서는 Pyodide로 돌린다). 구 모델 (sphere.py, sphere_fast.py).

- 퍼즐 데이터는 미리 만든다: `python sim.py build [num den]` -> web/sphere_<num>_<den>.json
  {"depth", "fast": FastSphere 데이터 (grip, 스티커 anchor, facet pole/side/넓이),
   "render": 스티커(조각 ∩ orthant)별 경계 면 (chart loop + chart -> 4D 복원 정보)}
  exact 조각 생성과 넓이/경계 계산이 몇 초 걸려서 브라우저에서는 하지 않는다.
- 브라우저: Sim.from_json(text). 판정은 넓이(float, exact 판정과 대조 검증됨), 회전 R과 orient는 exact.
- select(g): 가능한 rigid stop (float R), 움직이는 조각, pole view 데이터. apply(k), undo(), reset().
- 색: 스티커 = 조각 ∩ orthant. orthant σ 는 normal이 σ 인 grip (16-cell cell) 의 색 = 다면체 cell의 radial projection.
"""
import json
import math
import random
from itertools import permutations
from fractions import Fraction

from cube import Piece, dot, rank, transpose, matmul

try:
    from sphere_fast import FastSphere
except ImportError:      # numpy 없는 환경
    FastSphere = None


def _f(x):
    return float(x)


def _basis_perp(m):
    """m^⊥의 orthonormal basis 3개 (float, 마우스 회전용), det[b1, b2, b3, m] > 0."""
    D = len(m)
    mf = [_f(t) for t in m]
    vecs, out = [mf], []
    for i in range(D):
        w = [1.0 if k == i else 0.0 for k in range(D)]
        for b in vecs:
            nb = sum(t * t for t in b)
            pr = sum(x * y for x, y in zip(w, b)) / nb
            w = [x - pr * y for x, y in zip(w, b)]
        l = math.sqrt(sum(t * t for t in w))
        if l > 1e-9:
            w = [t / l for t in w]
            vecs.append(w)
            out.append(w)
        if len(out) == D - 1:
            break
    if _det_f(out + [mf]) < 0:
        out[0] = [-t for t in out[0]]
    return out


def _det_f(M):
    n = len(M)
    A = [list(r) for r in M]
    d = 1.0
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(A[r][c]))
        if abs(A[p][c]) < 1e-12:
            return 0.0
        if p != c:
            A[c], A[p] = A[p], A[c]
            d = -d
        d *= A[c][c]
        for r in range(c + 1, n):
            f = A[r][c] / A[c][c]
            A[r] = [x - f * y for x, y in zip(A[r], A[c])]
    return d


# ---------------------------------------------------------------------------
# 데이터 만들기 (CPython에서 한 번)
# ---------------------------------------------------------------------------

def _offset(cons, eps_piece, eps_color):
    """S^3 위에서 안쪽으로 측지 거리 ε 만큼 offset 한 조건들.
    v·x <= e 는 v̂ 에서 각도 β (cos β = e/|v|) 밖이라는 조건이고, offset 하면 cos(β + ε) 로 바뀐다 (여전히 초평면).
    교집합의 offset = 각 offset 의 교집합 (바깥까지 거리 = 각 조건 바깥까지 거리의 최솟값)이라 조건마다 따로 하면 된다.
    색 경계 (원점을 지나는 orthant 벽, e = 0)는 eps_color, 나머지 (grip cut, 시작 상자)는 eps_piece."""
    out = []
    for w, e in cons:
        nw = math.sqrt(sum(_f(t) ** 2 for t in w))
        beta = math.acos(max(-1.0, min(1.0, _f(e) / nw)))
        eps = eps_color if e == 0 else eps_piece
        out.append(([_f(t) for t in w], nw * math.cos(min(math.pi, beta + eps))))
    return out


def _projkey(v, e):
    """초평면 v·x <= e 의 양의 배수 불변 key (exact)."""
    sc = max(abs(t) for t in list(v) + [e])
    return tuple(Fraction(t) / sc for t in list(v) + [e])


def _touching(q, w, c):
    """초평면 w·x = c 가 스티커 영역 q ∩ S^3 에 닿으면 q 쪽 조건 (v, e) (v·x <= e), 아니면 None. exact.
    q 가 한쪽에 있으므로 q ∩ H 는 q 의 face (등호인 꼭짓점들의 convex hull). 그 face 가 구에 닿는다
    <=> min |x|² <= 1 <= max |x|² (face 는 연결된 convex 집합이고 |x|² 는 연속)."""
    from sphere_fast import _min_norm_point
    vals = [sum(Fraction(a) * b for a, b in zip(w, x)) - c for x in q.vertices]
    if any(t > 0 for t in vals) and any(t < 0 for t in vals):
        return None                       # 가로지름 (일어나지 않아야 함)
    face = [x for x, t in zip(q.vertices, vals) if t == 0]
    if not face:
        return None
    if max(dot(x, x) for x in face) < 1:
        return None
    mn = _min_norm_point(face)
    if dot(mn, mn) > 1:
        return None
    if any(t > 0 for t in vals):          # q ⊂ {w·x >= c} → (-w)·x <= -c
        return tuple(-Fraction(t) for t in w), -Fraction(c)
    return tuple(Fraction(t) for t in w), Fraction(c)


def _sticker_cons(q, grips):
    """스티커 q 의 offset 용 조건: 실제 facet (상자 면 제외) + 영역에 닿는 grip cut 과 orthant 벽 전부."""
    from sphere_fast import true_facets
    out, seen = [], set()

    def add(v, e, extra):
        k = _projkey(v, e)
        if k in seen:
            return
        seen.add(k)
        out.append([_f(t) for t in v] + [_f(e), 1 if e == 0 else 0, extra])

    for k, (v, dd) in true_facets(q):
        if sum(1 for t in v if t != 0) == 1 and dd != 0:
            continue                      # 시작 상자 면
        add(v, dd, 0)
    for a in range(4):
        r = _touching(q, [1 if k == a else 0 for k in range(4)], 0)
        if r:
            add(*r, 1)
    for m, c in grips:
        r = _touching(q, m, c)
        if r:
            add(*r, 1)
    return out


def build_data(d, gap=None):
    """gap = (조각 틈, 색 틈) [도], 경계 한쪽당 offset 각도. None 이면 offset 없음 (화면에서 비율로 줄임)."""
    from sphere import sixteen_cell_sphere, has_sticker
    from sphere_fast import facet_region, true_facets
    P = sixteen_cell_sphere(d)
    FS = FastSphere.from_puzzle(P)
    color_of = {tuple(1 if t > 0 else -1 for t in m): g for g, (m, c) in enumerate(P.grips)}
    stickers = []
    for i, p in enumerate(P.pieces):
        parts = [Piece(p.dim, p.cut, vertices=p.vertices, inc=p.inc)]
        for a in range(4):          # orthant 경계 x_a = 0 으로 나눈다 (색 경계, 판정과 무관)
            e = [1 if k == a else 0 for k in range(4)]
            nxt = []
            for q in parts:
                if Piece.side(q, e, 0) != 0:
                    nxt.append(q)
                    continue
                nxt += [h for h in q.split(e, 0) if has_sticker(h)]
            parts = nxt
        for q in parts:
            cx = [sum(_f(x[k]) for x in q.vertices) for k in range(4)]
            sigma = tuple(1 if t > 0 else -1 for t in cx)
            # 꼭짓점 평균의 부호가 orthant를 정한다 (q가 한 orthant 안에 있으므로 interior 점이면 충분)
            faces = []
            if gap is None:
                cands = [(k, v, dd, [cd for j, cd in enumerate(q.cut) if j != k]) for k, (v, dd) in true_facets(q)]
            else:
                # offset 하면 접촉이 generic 해지므로 모든 조건을 후보로 (영역이 없으면 facet_region 이 None)
                oc = _offset(q.cut, math.radians(gap[0]), math.radians(gap[1]))
                cands = [(k, v, dd, oc[:k] + oc[k + 1:]) for k, (v, dd) in enumerate(oc)]
            for k, v, dd, others in cands:
                reg = facet_region(v, dd, others, loops=True)
                if reg is None or reg["area"] < 1e-10:
                    continue
                faces.append({"o": reg["o"], "U1": reg["U1"], "U2": reg["U2"], "N0": reg["N0"], "area": reg["area"],
                              "full": reg.get("full", False),
                              "loops": [[[round(x, 6), round(y, 6)] for x, y in L] for L in reg["loops"]]})
            # 경계 조건 (화면에서 틈 offset 을 다시 계산할 때 쓴다): [w0..w3, e, 색경계?, facet 아님?].
            # 실제 facet 에 더해, 스티커 영역에 모서리/꼭짓점으로만 닿는 grip cut 과 orthant 벽도 넣는다 (`_touching`).
            # 틈이 하나뿐이면 이런 조건은 군더더기지만, 조각 틈과 색 틈이 다르면 아니다: 색 벽에 모서리로만 닿는 스티커는
            # 조각 틈만큼만 물러나서 옆 스티커들 (색 틈만큼 물러남) 보다 벽 쪽으로 삐죽 나와 보였다 (사용자 발견).
            # 시작 상자 [-1, 1]^4 의 면은 구에 한 점으로만 닿고 이웃이 없으므로 넣지 않는다.
            cons = _sticker_cons(q, P.grips)
            stickers.append({"piece": i, "color": color_of[sigma], "faces": faces, "cons": cons})
    grips = [{"m": [_f(t) for t in m], "c": _f(c),
              "name": "".join("+" if t > 0 else "-" for t in m)} for m, c in P.grips]
    return {"depth": str(d), "gap": list(gap) if gap else None, "fast": FS.to_data(),
            "render": {"stickers": stickers, "grips": grips, "pieces": len(P.pieces)}}


def _perm_sign(P):
    s, seen = 1, set()
    for i in range(len(P)):
        if i in seen:
            continue
        j, n = i, 0
        while j not in seen:
            seen.add(j)
            j = P[j]
            n += 1
        s *= -1 if n % 2 == 0 else 1
    return s


# ---------------------------------------------------------------------------
# 시뮬레이터
# ---------------------------------------------------------------------------

class Sim:
    def __init__(self, data):
        self.depth = data["depth"]
        self.fast_data = data["fast"]
        self.F = FastSphere.from_data(self.fast_data)
        self.sel = None          # (g, turns)
        self.history = []        # [[(g, R), ...]]: undo 한 번에 되돌리는 묶음 (보통 한 수, scramble 은 통째로)
        self.scr = False         # history[0] 이 scramble 묶음인가
        self._shape0 = self._shape_key()
        self._init_looks(data["render"]["stickers"])
        self._even = [P for P in permutations(range(4)) if _perm_sign(P) > 0 and P != (0, 1, 2, 3)]

    @classmethod
    def from_json(cls, text):
        return cls(json.loads(text))

    def _shape_key(self):
        """조각들이 차지한 자리의 multiset. 조각 = facet (pole, side) 집합 (pole 은 orient 로 돌린 것, float 반올림)."""
        P = self.F.poles()
        per = {}
        for f in range(len(P)):
            per.setdefault(int(self.F.f_piece[f]), []).append((tuple(round(float(t), 7) + 0.0 for t in P[f]), int(self.F.f_side[f])))
        return sorted(tuple(sorted(v)) for v in per.values())

    def shape_solved(self):
        return self._shape_key() == self._shape0

    # --- solved 판정 ---------------------------------------------------------------
    # 모든 조각이 어떤 grip 에든 들어가서 고정된 조각이 없다. 그래서 맞춘 상태 = 어떤 회전 G 하나가 있어서 지금 겉모습이
    # G · (처음 겉모습) 인 상태 (전체가 돌아간 채 맞춰져도 solved). 겉모습이 같은 조각끼리 바뀐 것도 solved 로 친다.
    # 조각의 겉모습 = 스티커별 (색, 경계 조건 집합). 경계 조건은 Fraction 이라 비교가 exact 이다.
    # 4색 조각은 색 조합이 하나뿐이고 자기 겉모습을 보존하는 회전이 identity 뿐이라, 그 조각의 orient 가 곧 G 이다.
    def _init_looks(self, stickers):
        def plane(c):                     # v·x <= e 를 scale 없이: e != 0 이면 |e| = 1 로, e = 0 이면 축 방향 unit 벡터
            v, e = [Fraction(t) for t in c[:4]], Fraction(c[4])
            k = abs(e) if e != 0 else max(abs(t) for t in v)
            return tuple(t / k for t in v), (e > 0) - (e < 0)
        self._looks = [[] for _ in range(self.F.N)]
        for st in stickers:
            self._looks[st["piece"]].append((st["color"], [plane(c) for c in st["cons"] if not c[6]]))
        self._look_at = {self._look(i): i for i in range(self.F.N)}
        self._ref = next(i for i, L in enumerate(self._looks) if len(L) == 4)

    def _look(self, i, R=None):
        """조각 i 의 처음 겉모습을 R 로 돌린 것."""
        def rot(v):
            return v if R is None else tuple(sum(a * b for a, b in zip(row, v)) for row in R)
        return frozenset((col, frozenset((rot(v), e) for v, e in planes)) for col, planes in self._looks[i])

    def solved(self):
        O = self.F.orient
        Ginv = transpose(O[self._ref])
        seen = set()
        for i in range(self.F.N):
            j = i if O[i] == O[self._ref] else self._look_at.get(self._look(i, matmul(Ginv, O[i])))
            if j is None or j in seen:
                return False
            seen.add(j)
        return True

    def state_json(self):
        F = self.F
        return json.dumps({"orients": [[_f(t) for row in o for t in row] for o in F.orient],
                           "open": F.open_grips(), "solved": self.solved(),
                           "shape": self.shape_solved(),
                           "moves": self._turn_count(), "scrambled": self.scr,
                           "can_undo": len(self.history) > (1 if self.scr else 0)})

    def select(self, g):
        F = self.F
        now_open = F.open_grips()
        if g not in now_open:
            self.sel = None
            return json.dumps({"grip": g, "open": False})
        turns = F.available_turns(g)
        self.sel = (g, turns)
        M, src, tgt = F.turn_sources(g)
        m, c = F.grips[g]

        def pole(p):
            return {"p": [_f(t) for t in p], "level": str(dot(m, p))}

        out_turns = []
        for T in turns:
            tr = sum(T.R[i][i] for i in range(4))
            out_turns.append({"R": [[_f(t) for t in row] for row in T.R],
                              "cos": str((tr - 2) / 2),
                              "open": T.open_grips, "aligned": len(T.aligned),
                              "jumble": T.open_grips != now_open})
        moving = [int(i) for i in range(F.N) if M[i]]
        return json.dumps({"grip": g, "open": True,
                           "m": [_f(t) for t in m], "c": _f(c), "basis": _basis_perp(m),
                           "moving": moving, "moving_count": len(moving),
                           "src": [pole(p) for p in src],
                           "tgt": [pole(F.gpole[u]) for u in tgt],
                           "turns": out_turns})

    def apply(self, k):
        g, turns = self.sel
        R = turns[k].R
        self.F.turn(g, R)
        self.history.append([(g, R)])
        self.sel = None
        return self.state_json()

    def undo(self):
        if len(self.history) > (1 if self.scr else 0):          # scramble 묶음은 되돌리지 않는다
            for g, R in reversed(self.history.pop()):
                self.F.turn(g, transpose(R))
        self.sel = None
        return self.state_json()

    # --- scramble ----------------------------------------------------------------
    # 맞춘 상태에서 시작한다 (reset). 모양 보존 회전 n 수 다음 아무 stop m 수. 묶음 하나로 history[0] 에 넣고 (self.scr),
    # 그 묶음은 Undo 로 되돌리지 않는다. 화면은 마지막 상태만 그린다 (JS 가 묶음 사이에 진행 막대만 갱신).
    # 모양 보존 회전 = grip m 을 고정하는 16-cell symmetry (부호 붙은 짝수 순열 D P D, A₄ 의 11개). 맞춘 모양에서는
    #   배열 전체의 symmetry 라 늘 가능한 rigid stop 이고 모양을 보존하므로 stop 계산이 필요 없다.
    # 그다음: 열린 grip (직전 grip 제외) 하나의 available_turns 중 무작위 (jumbling 인지 가리지 않음, 사용자 결정).
    def scramble_start(self):
        self.reset()
        self.history = [[]]
        self.scr = True

    def _push(self, g, R):
        self.F.turn(g, R)
        self.history[-1].append((g, R))

    def scramble_plain(self, k, prev=-1):
        """모양 보존 회전 k 수. 마지막 grip 을 돌려준다."""
        for _ in range(k):
            g = random.choice([u for u in range(len(self.F.grips)) if u != prev])
            m = self.F.grips[g][0]
            P = random.choice(self._even)
            # R = D Pm D, D = diag(sign m): R m = m, det R = +1
            R = [[(1 if P[i] == j else 0) * (1 if m[i] > 0 else -1) * (1 if m[j] > 0 else -1) for j in range(4)]
                 for i in range(4)]
            self._push(g, R)
            prev = g
        return prev

    def scramble_any(self, prev=-1):
        """열린 grip 의 아무 stop 한 수. 돌린 grip (없으면 -1)."""
        F = self.F
        opened = F.open_grips()
        G = [g for g in opened if g != prev] or opened
        random.shuffle(G)
        for g in G:
            turns = F.available_turns(g)
            if turns:
                self._push(g, random.choice(turns).R)
                return g
        return -1

    def scramble_end(self):
        if self.scr and not self.history[0]:
            self.history, self.scr = [], False
        return self.state_json()

    def _turn_count(self):
        """풀이 회전 수: scramble 묶음은 빼고, 같은 grip 을 연달아 돌린 것은 한 회전 (합성이 identity 면 0).
        grip 을 돌리는 R 은 m 을 고정하므로 도는 동안 그 cut 은 계속 열려 있고, 연달아 돌린 것은 처음 위치에서 합성 회전으로
        바로 돌린 것과 같은 움직임이다 (3×3×3 에서 R R = R2 한 수와 같음)."""
        turns = [t for grp in (self.history[1:] if self.scr else self.history) for t in grp]
        n, g0, C = 0, None, None
        I = [[int(i == j) for j in range(4)] for i in range(4)]
        for g, R in turns + [(-1, None)]:                     # -1 = 끝 표시
            if g != g0:
                if g0 is not None and C != I:
                    n += 1
                g0, C = g, R
            else:
                C = matmul(R, C)
        return n

    # --- 저장 / 불러오기 (브라우저 localStorage) -----------------------------------------
    # history 가 맞춘 상태부터의 모든 수라서 그것만 저장하고, 불러올 때 처음부터 다시 돌린다 (orient 는 거기서 나온다).
    # R 은 Fraction 문자열이라 exact 그대로 돌아온다.
    def save_json(self):
        return json.dumps({"depth": self.depth, "scr": self.scr,
                           "history": [[[g, [[str(t) for t in r] for r in R]] for g, R in grp] for grp in self.history]})

    def load_json(self, text):
        d = json.loads(text)
        if d.get("depth") != self.depth:
            raise ValueError("saved state is for another depth")
        hist = [[(int(g), [[Fraction(t) for t in r] for r in R]) for g, R in grp] for grp in d["history"]]
        for grp in hist:                      # 회전 행렬인지 확인 (exact): RᵀR = I, det = 1
            for g, R in grp:
                D = len(R)
                if not (0 <= g < len(self.F.grips)) or matmul(transpose(R), R) != [[int(i == j) for j in range(D)] for i in range(D)]:
                    raise ValueError("bad saved turn")
        self.reset()
        for grp in hist:
            for g, R in grp:
                self.F.turn(g, R)
        scr = bool(d.get("scr")) and bool(hist) and bool(hist[0])
        self.history = hist[:1] + [grp for grp in hist[1:] if grp] if scr else [grp for grp in hist if grp]
        self.scr = scr
        return self.state_json()

    def reset(self):
        self.F = FastSphere.from_data(self.fast_data)
        self.history = []
        self.scr = False
        self.sel = None
        return self.state_json()


if __name__ == "__main__":
    import sys
    import time
    if len(sys.argv) > 1 and sys.argv[1] == "build":
        num, den = (int(sys.argv[2]), int(sys.argv[3])) if len(sys.argv) > 3 else (1, 3)
        gap = (float(sys.argv[4]), float(sys.argv[5])) if len(sys.argv) > 5 else None
        t = time.time()
        data = build_data(Fraction(num, den), gap)
        path = f"web/sphere_{num}_{den}" + (f"_gap_{sys.argv[4]}_{sys.argv[5]}" if gap else "") + ".json"
        text = json.dumps(data, separators=(",", ":"))
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(text)
        R = data["render"]
        print(f"{path}: {len(text) // 1024} KB, pieces {R['pieces']}, stickers {len(R['stickers'])}, "
              f"faces {sum(len(s['faces']) for s in R['stickers'])}, "
              f"loop points {sum(len(L) for s in R['stickers'] for f in s['faces'] for L in f['loops'])}, "
              f"{time.time() - t:.1f}s")
    else:
        path = sys.argv[1] if len(sys.argv) > 1 else "web/sphere_1_3.json"
        t = time.time()
        s = Sim.from_json(open(path, encoding="utf-8").read())
        print("load %.2fs" % (time.time() - t))
        t = time.time()
        sel = json.loads(s.select(0))
        print("select %.2fs: turns %d, moving %d, src %d, tgt %d" % (
            time.time() - t, len(sel["turns"]), len(sel["moving"]), len(sel["src"]), len(sel["tgt"])))
        k = next(i for i, T in enumerate(sel["turns"]) if T["jumble"])
        t = time.time()
        st = json.loads(s.apply(k))
        print("apply %.2fs: open %d, solved %s" % (time.time() - t, len(st["open"]), st["solved"]))
        t = time.time()
        sel = json.loads(s.select(st["open"][1]))
        print("select after jumble %.2fs: turns %d" % (time.time() - t, len(sel["turns"])))
        st = json.loads(s.undo())
        print("undo -> solved", st["solved"], "open", len(st["open"]))
