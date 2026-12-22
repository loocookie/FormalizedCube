"""
시뮬레이터용 Python API (브라우저에서는 Pyodide로 돌린다). 구 모델 (sphere_fast.py). 특정 퍼즐에 대한 것은 여기 없다.

- 퍼즐 파일은 미리 만든다: `python build_puzzle.py 16-cell` -> web/puzzles/16-cell.json (형식은 build_puzzle.py 참고).
- 브라우저: Sim.from_json(text). 판정은 넓이(float, exact 판정과 대조 검증됨), 회전 R과 orient는 exact.
- select(g): 가능한 rigid stop (float R), 움직이는 조각, pole view 데이터. apply(k), undo(), reset().
"""
import json
import math
import random
from field import reader
from cube import det, dot, inverse, matmul, rank, transpose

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
# 시뮬레이터
# ---------------------------------------------------------------------------

class Sim:
    def __init__(self, data):
        self.depth = data["depth"]
        self.fast_data = data["fast"]
        self.num = reader(self.fast_data.get("field"))          # 파일의 수를 읽는 함수 (rational 이면 Fraction)
        self.F = FastSphere.from_data(self.fast_data)
        self.sel = None          # (g, turns)
        self.history = []        # [[(g, R), ...]]: undo 한 번에 되돌리는 묶음 (보통 한 수, scramble 은 통째로)
        self.scr = False         # history[0] 이 scramble 묶음인가
        self._shape0 = self._shape_key()
        self._init_looks(data["render"])
        mats = [[[self.num(t) for t in r] for r in R] for R in data["symmetry"]["mats"]]
        self._plain = [[mats[i] for i in row] for row in data["symmetry"]["plain"]]     # grip 별 모양 보존 stop
        L = data.get("loops")                                                           # 쪼갠 짝을 떼어 놓는 수순 (build_puzzle.find_loops)
        mats = [[[self.num(t) for t in r] for r in R] for R in L["mats"]] if L else []
        self._loops = [[(g, mats[i]) for g, i in seq] for seq in L["seqs"]] if L else []
        self._rots = [[[self.num(t) for t in r] for r in R] for R in L["rotations"]] if L else []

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
    # 고정된 조각이 없을 수 있다. 그래서 맞춘 상태 = 어떤 회전 G 하나가 있어서 지금 겉모습이 G · (처음 겉모습) 인 상태
    # (전체가 돌아간 채 맞춰져도 solved). 겉모습이 같은 조각끼리 바뀐 것도 solved 로 친다.
    # 조각의 겉모습 = 스티커별 (색, 경계 초평면 집합). 초평면은 Fraction (또는 field.Num) 이라 비교가 exact 이다.
    # G 의 후보: 조각 하나 (ref) 의 처음 자리에 지금 와 있는 조각 j 는 처음 겉모습이 ref 와 회전 H 로 겹친다 (look_j = H look_ref).
    #   그러면 O_j H look_ref = G look_ref 이므로 G = O_j H (ref 의 겉모습을 보존하는 회전은 H 여러 개로 다 들어 있다).
    #   (j, H) 의 목록은 처음 한 번만 만든다. ref 는 목록이 짧도록 겉모습이 드문 조각 중 경계 normal 이 공간을 span 하는 것 (16-cell 은 2색 조각, 후보 3개).
    def _init_looks(self, render):
        planes = [(tuple(self.num(t) for t in v), e) for v, e in render["planes"]]
        self._looks = [[] for _ in range(self.F.N)]
        for st in render["stickers"]:
            self._looks[st["piece"]].append((st["color"], [planes[k] for k in st["look"]]))
        self._look_at = {self._look(i): i for i in range(self.F.N)}
        flat = [[(col, e, v) for col, L in P for v, e in L] for P in self._looks]
        kinds = {}
        for i, P in enumerate(flat):
            kinds.setdefault(tuple(sorted((col, e, dot(v, v)) for col, e, v in P)), []).append(i)
        for same in sorted(kinds.values(), key=lambda t: (len(t), -len(self._looks[t[0]]))):
            ref = same[0]
            base = []                                     # ref 의 독립인 경계 normal 들
            for t in flat[ref]:
                if rank([list(b[2]) for b in base + [t]]) == len(base) + 1:
                    base.append(t)
            if len(base) == self.F.D:
                self._iso = [(j, H) for j in same for H in self._isometries(ref, base, j, flat[j])]
                return
        raise ValueError("no piece fixes the orientation of the whole puzzle")

    def _isometries(self, ref, base, j, targets):
        """look_j = H look_ref 인 rotation H 전체 (exact)."""
        A = [list(b[2]) for b in base]
        Ainv, look, out, stack = inverse(transpose(A)), self._look(j), [], [()]
        while stack:
            im = stack.pop()
            if len(im) == len(base):
                H = matmul(transpose([list(v) for v in im]), Ainv)
                if det(H) > 0 and self._look(ref, H) == look and H not in out:
                    out.append(H)
                continue
            col, e, b = base[len(im)]
            stack += [im + (v,) for c2, e2, v in targets if (c2, e2) == (col, e) and dot(v, v) == dot(b, b)
                      and all(dot(v, w) == dot(b, a) for w, a in zip(im, A))]
        return out

    def _look(self, i, R=None):
        """조각 i 의 처음 겉모습을 R 로 돌린 것."""
        def rot(v):
            return v if R is None else tuple(sum(a * b for a, b in zip(row, v)) for row in R)
        return frozenset((col, frozenset((rot(v), e) for v, e in planes)) for col, planes in self._looks[i])

    def solved(self):
        O, tried = self.F.orient, []
        for j, H in self._iso:
            G = matmul(O[j], H)
            if G not in tried:
                tried.append(G)
                if self._matches(G):
                    return True
        return False

    def _matches(self, G):
        """지금 겉모습 = G · (처음 겉모습) 인가."""
        O, Ginv, seen = self.F.orient, transpose(G), set()
        for i in range(self.F.N):
            j = i if O[i] == G else self._look_at.get(self._look(i, matmul(Ginv, O[i])))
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
    # 모양 보존 회전 = grip 배치 전체의 symmetry 이면서 grip m 을 고정하는 stop (퍼즐 파일의 symmetry). 맞춘 모양에서는
    #   늘 가능하고 모양을 보존하므로 stop 계산이 필요 없다.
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
        able, seq = [u for u, Rs in enumerate(self._plain) if Rs], []
        for _ in range(k if able else 0):
            g = random.choice([u for u in able if u != prev] or able)
            seq.append((g, random.choice(self._plain[g])))
            prev = g
        self.F.turn_all(seq)
        self.history[-1] += seq
        return prev

    def scramble_loops(self, k):
        """맞춘 모양으로 돌아오는 수순 (퍼즐 파일의 loops) k 번. 매번 무작위 전체 회전으로 옮기고, 반은 거꾸로 돌린다.
        수순이 끝날 때마다 모양이 맞춘 모양이라 (가능한 stop 은 모양에만 달려 있음) stop 계산 없이 이어 붙일 수 있다.
        아무 stop 만으로는 원래 모양으로 거의 안 돌아와서 쪼갠 조각들이 붙어 다닌다."""
        at = {tuple(q): u for u, q in enumerate(self.F.gpole)}
        for _ in range(k if self._loops else 0):
            seq, G = random.choice(self._loops), random.choice(self._rots)
            if random.random() < 0.5:
                seq = [(g, transpose(R)) for g, R in reversed(seq)]
            Gt = transpose(G)
            seq = [(at[tuple(sum(a * b for a, b in zip(row, self.F.gpole[g])) for row in G)], matmul(matmul(G, R), Gt)) for g, R in seq]
            self.F.turn_all(seq)
            self.history[-1] += seq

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
    # R 은 Fraction (또는 field.Num) 문자열이라 exact 그대로 돌아온다.
    def save_json(self):
        return json.dumps({"depth": self.depth, "scr": self.scr,
                           "history": [[[g, [[str(t) for t in r] for r in R]] for g, R in grp] for grp in self.history]})

    def load_json(self, text):
        d = json.loads(text)
        if d.get("depth") != self.depth:
            raise ValueError("saved state is for another depth")
        hist = [[(int(g), [[self.num(t) for t in r] for r in R]) for g, R in grp] for grp in d["history"]]
        for grp in hist:                      # 회전 행렬인지 확인 (exact): RᵀR = I, det = 1
            for g, R in grp:
                D = len(R)
                if not (0 <= g < len(self.F.grips)) or matmul(transpose(R), R) != [[int(i == j) for j in range(D)] for i in range(D)]:
                    raise ValueError("bad saved turn")
        self.reset()
        self.F.turn_all([t for grp in hist for t in grp])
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
