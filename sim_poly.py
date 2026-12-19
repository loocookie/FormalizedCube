"""
(이전 polytope 버전, 참고용) 시뮬레이터용 Python API (브라우저에서는 Pyodide로 돌린다). 판정은 전부 cube.py의 exact 연산이고,
JS로 넘기는 값만 float(그리기용)다. 모든 메서드는 JSON 문자열을 돌려준다.

- 처음 한 번: init_json() — 조각의 처음 꼭짓점, facet별 삼각형 분할, 색, grip 목록.
  회전은 꼭짓점 순서와 incidence를 바꾸지 않으므로 topology는 다시 보낼 필요가 없다.
- 상태가 바뀔 때: state_json() — 조각별 orient (현재 꼭짓점 = orient · 처음 꼭짓점)와
  jumbling으로 드러난 내부 면(patch, exact 계산 후 float).
- 내부 조각(바깥면이 없는 조각)은 core로 표시한다: 열림/stop 판정에 참여하지 않고, 겉면 계산에서 공간만 채운다.
- grip 선택: select(g) — 가능한 rigid stop (float R), 움직이는 조각, pole view 데이터.
- 회전 적용: apply(k) — select한 grip에서 k번째 stop의 exact R을 적용. undo() 가능.
"""
import json
import math
from fractions import Fraction
from itertools import product
from cube import cut_polytope, rank, dot, transpose, facet_list, surface_patches


def _f(x):
    return float(x)


def _affine_rank(pts):
    if len(pts) < 2:
        return 0
    return rank([[a - b for a, b in zip(p, pts[0])] for p in pts[1:]])


def _order_polygon(pts):
    """평면 다각형 꼭짓점(4D float)을 둘레 순서로 정렬한 index (그리기용 float)."""
    n = len(pts)
    D = len(pts[0])
    c = [sum(p[i] for p in pts) / n for i in range(D)]
    d = [[p[i] - c[i] for i in range(D)] for p in pts]
    e1 = max(d, key=lambda v: sum(t * t for t in v))
    l1 = math.sqrt(sum(t * t for t in e1))
    e1 = [t / l1 for t in e1]
    best, e2 = -1, None
    for v in d:
        w = [a - sum(x * y for x, y in zip(v, e1)) * b for a, b in zip(v, e1)]
        l2 = sum(t * t for t in w)
        if l2 > best:
            best, e2 = l2, w
    l2 = math.sqrt(best)
    e2 = [t / l2 for t in e2]
    ang = [math.atan2(sum(x * y for x, y in zip(v, e2)), sum(x * y for x, y in zip(v, e1))) for v in d]
    return sorted(range(n), key=lambda i: ang[i])


def _piece_topology(p, n_outer):
    """조각의 facet (3차원 면)마다 경계 삼각형. 각 facet의 경계는 2-face 다각형들의 fan 분할."""
    V = p.vertices
    facets = []
    for i, (v, d) in enumerate(p.cut):
        fi = [k for k, I in enumerate(p.inc) if i in I]
        if len(fi) < 4 or _affine_rank([V[k] for k in fi]) < 3:
            continue
        tris = []
        for j in range(len(p.cut)):
            if j == i:
                continue
            fj = [k for k in fi if j in p.inc[k]]
            if len(fj) < 3 or _affine_rank([V[k] for k in fj]) < 2:
                continue
            order = _order_polygon([[_f(t) for t in V[k]] for k in fj])
            poly = [fj[o] for o in order]
            tris += [[poly[0], poly[a], poly[a + 1]] for a in range(1, len(poly) - 1)]
        facets.append({"cut": i, "color": i if i < n_outer else -1,
                       "normal": [_f(t) for t in v], "d": _f(d), "tris": tris})
    return facets


def _basis_perp(m):
    """m^⊥의 orthonormal basis 3개 (float, 그리기와 마우스 회전용)."""
    D = len(m)
    mf = [_f(t) for t in m]
    vecs = [mf]
    out = []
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
    # 오른손 방향: det[b1, b2, b3, m] > 0 이 되게 (마우스 회전과 det R = +1을 맞춘다)
    M = out + [mf]
    if _det_f(M) < 0:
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


class Sim:
    def __init__(self, num=1, den=3):
        self.depth = Fraction(num, den)
        S = [list(s) for s in product((1, -1), repeat=4)]
        self.outer = [(s, 2) for s in S]
        planes = [(s, 2 * self.depth) for s in S]
        self.P = cut_polytope(4, self.outer, planes, planes)
        n_outer = len(self.outer)
        for p in self.P.pieces:
            p.core = not any(i < n_outer for i, _ in facet_list(p))
        self.start = self.P.copy()
        self._patches = None
        self.sel = None          # (g, turns)
        self.history = []        # [(g, R)]

    # --- 처음 한 번 ----------------------------------------------------------
    def init_json(self):
        pieces = []
        for p in self.start.pieces:
            pieces.append({"verts": [[_f(t) for t in x] for x in p.vertices], "core": p.core,
                           "facets": _piece_topology(p, len(self.outer))})
        grips = [{"m": [_f(t) for t in m], "c": _f(c),
                  "name": "".join("+" if t > 0 else "-" for t in m)} for m, c in self.P.grips]
        return json.dumps({"depth": str(self.depth), "pieces": pieces, "grips": grips,
                           "cells": [[_f(t) for t in s] for s, _ in self.outer]})

    # --- 상태 ----------------------------------------------------------------
    def patches(self):
        """jumbling으로 드러난 내부 면 (상태마다 한 번 계산해서 캐시)."""
        if self._patches is None:
            n_outer = len(self.outer)
            out = []
            for pi, ci, verts, faces in surface_patches(self.P, lambda p, i: i >= n_outer):
                vf = [[_f(t) for t in x] for x in verts]
                tris = []
                for fv in faces:
                    order = _order_polygon([vf[t] for t in fv])
                    poly = [fv[o] for o in order]
                    tris += [[poly[0], poly[a], poly[a + 1]] for a in range(1, len(poly) - 1)]
                v, d = self.P.pieces[pi].cut[ci]
                out.append({"piece": pi, "normal": [_f(t) for t in v], "d": _f(d), "verts": vf, "tris": tris})
            self._patches = out
        return self._patches

    def state_json(self):
        opened = [g for g, (m, c) in enumerate(self.P.grips) if self.P.is_open(m, c)]
        return json.dumps({"orients": [[_f(t) for row in p.orient for t in row] for p in self.P.pieces],
                           "patches": self.patches(),
                           "open": opened, "solved": self.P.is_solved(),
                           "moves": len(self.history)})

    def _open_set(self, grips):
        return sorted(self.P.grips.index(g) for g in grips)

    def select(self, g):
        m, c = self.P.grips[g]
        if not self.P.is_open(m, c):
            self.sel = None
            return json.dumps({"grip": g, "open": False})
        turns = self.P.available_turns(m, c)
        self.sel = (g, turns)
        moving, fixed, src, tgt = self.P.turn_sources(m, c)
        ids = {id(p): i for i, p in enumerate(self.P.pieces)}
        now_open = [k for k, (u, cu) in enumerate(self.P.grips) if self.P.is_open(u, cu)]

        def pole(v, d):
            return {"p": [_f(t / d) for t in v], "level": str(dot(m, v) / d)}

        out_turns = []
        for T in turns:
            tr = sum(T.R[i][i] for i in range(4))
            opened = self._open_set(T.open_grips)
            out_turns.append({"R": [[_f(t) for t in row] for row in T.R],
                              "cos": str((tr - 2) / 2),
                              "open": opened, "aligned": len(T.aligned),
                              "jumble": opened != now_open})
        return json.dumps({"grip": g, "open": True,
                           "m": [_f(t) for t in m], "c": _f(c), "basis": _basis_perp(m),
                           "moving": [ids[id(p)] for p in self.P.grip_pieces(m, c)],   # core 포함 (같이 돈다)
                           "moving_count": len(moving),                                   # 판정에 참여하는 조각 수
                           "src": [pole(v, d) for v, d in src],
                           "tgt": [pole(u, cu) for u, cu in tgt],
                           "turns": out_turns})

    def apply(self, k):
        g, turns = self.sel
        m, c = self.P.grips[g]
        R = turns[k].R
        self.P.turn(m, c, R)
        self.history.append((g, R))
        self.sel = None
        self._patches = None
        return self.state_json()

    def undo(self):
        if self.history:
            g, R = self.history.pop()
            m, c = self.P.grips[g]
            self.P.turn(m, c, transpose(R))
        self.sel = None
        self._patches = None
        return self.state_json()

    def reset(self):
        self.P = self.start.copy()
        self.history = []
        self.sel = None
        self._patches = None
        return self.state_json()


if __name__ == "__main__":
    import time
    t = time.time()
    s = Sim()
    a = s.init_json()
    print("init %.1fs, %d KB" % (time.time() - t, len(a) // 1024))
    d = json.loads(a)
    print("pieces", len(d["pieces"]), "facets", sum(len(p["facets"]) for p in d["pieces"]),
          "tris", sum(len(f["tris"]) for p in d["pieces"] for f in p["facets"]),
          "stickers", sum(f["color"] >= 0 for p in d["pieces"] for f in p["facets"]))
    t = time.time()
    sel = json.loads(s.select(15))
    print("select %.2fs: turns %d, moving %d, src %d, tgt %d" % (
        time.time() - t, len(sel["turns"]), len(sel["moving"]), len(sel["src"]), len(sel["tgt"])))
    print("levels src", sorted(set(x["level"] for x in sel["src"])), "tgt", sorted(set(x["level"] for x in sel["tgt"])))
    k = next(i for i, T in enumerate(sel["turns"]) if T["jumble"])
    st = json.loads(s.apply(k))
    print("after jumble open", len(st["open"]), "solved", st["solved"])
    st = json.loads(s.undo())
    print("undo -> solved", st["solved"], "open", len(st["open"]))
