"""
number field 의 수 (exact). 퍼즐 좌표에 √5 같은 무리수가 있을 때만 쓴다. rational 이면 그냥 Fraction 이다.

- 연산은 sympy 의 ANP (Q[x] / minimal polynomial 의 원소). 여기서 더하는 것은 두 가지다.
  1. 부호: sympy 의 비교 연산은 실수의 순서가 아니다 (3 - √5 > 0 이 False). field 를 실수에 넣는 근 (root) 의 근삿값으로 정한다.
  2. rational 인 결과는 늘 Fraction 으로 돌려준다. 그래서 Num 은 항상 무리수 (0 이 아님) 이고, 부호가 정해질 때까지
     정밀도를 올리면 반드시 끝난다. 같은 수는 늘 같은 꼴이라 ==, hash 도 그대로 맞다.
- 파일에는 str(x) = "계수들" (높은 차수부터, 공백으로) 로 쓴다. Field.read 가 되읽는다. rational 은 "1/2" 그대로.
"""
import re
from fractions import Fraction


class Num:
    """rational 이 아닌 field 원소."""
    __slots__ = ("K", "a", "_v")

    def __init__(self, K, a):
        self.K, self.a, self._v = K, a, None

    def _op(self, o, f, swap=False):
        if isinstance(o, Num):
            b = o.a
        elif isinstance(o, (int, Fraction)):
            b = self.K._const(o)
        else:
            return NotImplemented
        return self.K._wrap(f(b, self.a) if swap else f(self.a, b))

    def __add__(self, o): return self._op(o, _add)
    __radd__ = __add__
    def __mul__(self, o): return self._op(o, _mul)
    __rmul__ = __mul__
    def __sub__(self, o): return self._op(o, _sub)
    def __rsub__(self, o): return self._op(o, _sub, True)
    def __truediv__(self, o): return self._op(o, _div)
    def __rtruediv__(self, o): return self._op(o, _div, True)
    def __neg__(self): return Num(self.K, -self.a)
    def __pos__(self): return self
    def __abs__(self): return self if self.sgn() > 0 else -self

    def __eq__(self, o): return isinstance(o, Num) and self.a == o.a
    def __hash__(self): return hash(self.a)
    def __lt__(self, o): return _sgn(self - o) < 0
    def __gt__(self, o): return _sgn(self - o) > 0
    def __le__(self, o): return _sgn(self - o) <= 0
    def __ge__(self, o): return _sgn(self - o) >= 0

    def coeffs(self): return _coeffs(self.a)
    def __float__(self):
        if self._v is None:
            self._v = self.K._value(self.coeffs())
        return self._v
    def sgn(self): return 1 if float(self) > 0 else -1
    def __str__(self): return " ".join(map(str, self.coeffs()))
    def __repr__(self): return f"Num({self})"


def _add(a, b): return a + b
def _sub(a, b): return a - b
def _mul(a, b): return a * b
def _div(a, b): return a / b


def _sgn(x):
    return x.sgn() if isinstance(x, Num) else (x > 0) - (x < 0)


def _coeffs(a):
    rep = a.to_list() if hasattr(a, "to_list") else a.rep          # sympy 1.13 부터 / 그 전 (Pyodide 는 1.12)
    return [Fraction(int(c.numerator), int(c.denominator)) for c in rep]


class Field:
    """Q(root), root = 정수 계수 minimal polynomial mod (높은 차수부터) 의 실근 중 near 에 가장 가까운 것."""
    _made = {}

    def __new__(cls, mod, near):
        key = (tuple(mod), round(float(near), 9))
        if key not in cls._made:
            K = cls._made[key] = object.__new__(cls)
            K._init([int(c) for c in mod], float(near))
        return cls._made[key]

    def _init(self, mod, near):
        from sympy import QQ
        from sympy.polys.polyclasses import ANP
        self.mod, self.QQ, self._cache = mod, QQ, {}
        self._anp = lambda rep: ANP([QQ(c.numerator, c.denominator) for c in rep], [QQ(c) for c in mod], QQ)
        self._roots = {}
        self.near = near
        self.near = float(self._root(30))

    def data(self):
        return {"mod": self.mod, "near": repr(self.near)}

    def _root(self, dps):
        """root 의 근삿값 (dps 자리, Newton)."""
        if dps not in self._roots:
            import mpmath
            with mpmath.workdps(dps + 10):
                x = mpmath.mpf(self.near)
                D = len(self.mod) - 1
                der = [c * (D - i) for i, c in enumerate(self.mod[:-1])]
                for _ in range(200):
                    h = mpmath.polyval(self.mod, x) / mpmath.polyval(der, x)
                    x -= h
                    if abs(h) < mpmath.mpf(10) ** (-dps - 5) * (1 + abs(x)):
                        break
                else:
                    raise ValueError("no real root near the given value")
                self._roots[dps] = x
        return self._roots[dps]

    def _value(self, cs):
        """원소의 float 값. 항끼리 상쇄되면 정밀도를 올린다 (0 이 아니므로 끝난다). 부호는 늘 맞다."""
        r, x, size = self.near, 0.0, 0.0
        for c in cs:
            x, size = x * r + float(c), size * abs(r) + abs(float(c))
        if abs(x) > 1e-4 * size:
            return x
        import mpmath
        dps = 40
        while True:
            root = self._root(dps)
            with mpmath.workdps(dps + 10):
                y, size = mpmath.mpf(0), mpmath.mpf(0)
                for c in cs:
                    c = mpmath.mpf(c.numerator) / c.denominator
                    y, size = y * root + c, size * abs(root) + abs(c)
                if abs(y) > size * mpmath.mpf(10) ** (20 - dps):
                    return float(y)
            dps *= 2

    def _const(self, c):
        a = self._cache.get(c)
        if a is None:
            if len(self._cache) > 5000:
                self._cache.clear()
            a = self._cache[c] = self._anp([Fraction(c)] if c else [])
        return a

    def _wrap(self, a):
        if a.is_ground:
            cs = _coeffs(a)
            return cs[0] if cs else Fraction(0)
        return Num(self, a)

    def read(self, s):
        """str(x) 의 반대."""
        cs = [Fraction(t) for t in str(s).split()]
        return cs[0] if len(cs) == 1 else self._wrap(self._anp(cs))


def reader(data):
    """파일에 적힌 field ({"mod", "near"} 또는 None) -> 문자열을 수로 읽는 함수."""
    return Field(data["mod"], data["near"]).read if data else Fraction


def exact(x):
    """int -> Fraction, 나머지는 그대로."""
    return x if isinstance(x, Num) else Fraction(x)


# ---------------------------------------------------------------------------
# 정의 파일의 식 (만드는 쪽)
# ---------------------------------------------------------------------------

_TOKEN = re.compile(r"\s*(\d+\.\d+|\d+|√|[-+*/()]|[A-Za-z_]\w*)")


def _tokens(s):
    s = str(s).replace("sqrt", "√").replace("−", "-").strip()
    out, i = [], 0
    while i < len(s):
        m = _TOKEN.match(s, i)
        if not m:
            raise ValueError(f"can't read the number {s!r}")
        out.append(m.group(1))
        i = m.end()
    return out


def make_field(texts, given=None):
    """식들에 나오는 √k 와, 정의의 field 목록 [{"name": "a", "poly": [1, 0, -5], "near": 2.236}] (poly = 정수 계수, 높은 차수부터)
    을 모두 담는 field. -> (Field 또는 None, {이름: 값}). 여러 개여도 primitive element 하나로 합친다 (sympy)."""
    names = {}
    for s in texts:
        T = _tokens(s)
        for i, t in enumerate(T):
            if t == "√":
                if i + 1 == len(T) or not T[i + 1].isdigit():
                    raise ValueError(f"write a whole number after √ in {s!r}")
                names.setdefault("√" + T[i + 1], int(T[i + 1]))
    if not names and not given:
        return None, {}
    import sympy
    x = sympy.Symbol("x")
    gens = {n: sympy.sqrt(k) for n, k in names.items()}
    for g in given or []:
        roots = sympy.Poly(g["poly"], x).real_roots()
        if not roots:
            raise ValueError(f"{g['name']}: the polynomial has no real root")
        gens[g["name"]] = min(roots, key=lambda r: abs(float(r) - float(g["near"])))
    rat = {n: Fraction(int(v.p), int(v.q)) for n, v in gens.items() if v.is_Rational}
    irr = {n: v for n, v in gens.items() if not v.is_Rational}
    if not irr:
        return None, rat
    A = sympy.QQ.algebraic_field(*irr.values())
    mod = [Fraction(int(c.numerator), int(c.denominator)) for c in (A.mod.to_list() if hasattr(A.mod, "to_list") else A.mod.rep)]
    if any(c.denominator != 1 for c in mod):
        raise ValueError("the generator of the field must be an algebraic integer")
    K = Field([int(c) for c in mod], float(A.ext.as_expr().evalf(30)))
    out = dict(rat)
    for n, v in irr.items():
        out[n] = K._wrap(K._anp(_coeffs(A.from_sympy(v))))
        if abs(float(out[n]) - float(v)) > 1e-9:
            raise ValueError(f"{n} came out as another root")
    return K, out


def evaluate(s, names):
    """"(1+√5)/2", "2√5", "a/3" 같은 식의 값 (web/depth.js 의 evaluate 와 같은 문법)."""
    T, i = _tokens(s), 0

    def peek():
        return T[i] if i < len(T) else None

    def atom():
        nonlocal i
        t = peek()
        i += 1
        if t == "-":
            return -atom()
        if t == "+":
            return atom()
        if t == "(":
            v = total()
            if peek() != ")":
                raise ValueError(f"missing ) in {s!r}")
            i += 1
            return v
        if t == "√":
            i += 1
            return names["√" + T[i - 1]]
        if t in names:
            return names[t]
        if t is None or not t[0].isdigit():
            raise ValueError(f"can't read the number {s!r}")
        return Fraction(t)

    def product():
        nonlocal i
        v = atom()
        while True:
            t = peek()
            if t in ("*", "/"):
                i += 1
                w = atom()
                v = v * w if t == "*" else v / w
            elif t is not None and (t in ("√", "(") or t in names):
                v = v * atom()
            else:
                return v

    def total():
        nonlocal i
        v = product()
        while peek() in ("+", "-"):
            i += 1
            v = v + product() if T[i - 1] == "+" else v - product()
        return v

    v = total()
    if i != len(T):
        raise ValueError(f"can't read the number {s!r}")
    return v
