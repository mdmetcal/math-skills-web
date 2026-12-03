"""Shared helpers for building lesson + problem content.

Every problem is a dict:
  tier  1 = same level as the lesson's first example, 2 = harder
  type  family name; "3 more of the same type" draws from the same skill, tier and type
  q     problem statement (Markdown-ish text with $...$ / $$...$$ LaTeX)
  ans   how the site checks the answer (see the ANS helpers below)
  sol   step-by-step explanation shown after the student is done
"""
import math, random, re
import sympy as sp
from sympy.printing.str import StrPrinter

x = sp.Symbol('x', real=True)
DEFAULT_PTS = [0.23, 0.41, 0.58, 0.72, 0.86]


class _MathJS(StrPrinter):
    def _print_Pow(self, e):
        b, ex = e.args
        if ex == sp.Rational(1, 2):
            return 'sqrt(%s)' % self._print(b)
        if ex == -sp.Rational(1, 2):
            return '(1/sqrt(%s))' % self._print(b)
        return '((%s)^(%s))' % (self._print(b), self._print(ex))

    def _print_Exp1(self, e): return 'e'
    def _print_Pi(self, e): return 'pi'
    def _print_Abs(self, e): return 'abs(%s)' % self._print(e.args[0])
    def _print_log(self, e): return 'log(%s)' % self._print(e.args[0])
    def _print_exp(self, e): return 'exp(%s)' % self._print(e.args[0])

    def _print_Rational(self, e): return '(%s/%s)' % (e.p, e.q)


def mj(e):
    """SymPy expression -> math.js syntax string."""
    return _MathJS().doprint(e)


def L(e, **kw):
    return sp.latex(e, ln_notation=True, inv_trig_style='full', **kw)


def asc(e):
    """LaTeX of a polynomial-ish expression in ascending powers."""
    return L(e, order='rev-lex')


def tpoly(coeffs, a=0):
    """LaTeX for sum coeffs[k] (x-a)^k in ascending order."""
    X = 'x' if a == 0 else '(x - %s)' % L(a) if (a > 0 if a.is_number and a.is_real else True) else '(x + %s)' % L(-a)
    out = ''
    for k, c in enumerate(coeffs):
        c = sp.nsimplify(c)
        if c == 0:
            continue
        mon = '' if k == 0 else X if k == 1 else X + '^{%d}' % k
        neg = c.could_extract_minus_sign()
        ac = -c if neg else c
        cs = L(ac)
        if isinstance(ac, sp.Add):
            cs = '\\left(%s\\right)' % cs
        body = cs if k == 0 else (mon if ac == 1 else cs + ' ' + mon)
        out += (' - ' if neg else ' + ') + body if out else ('-' if neg else '') + body
    return out or '0'


def frac(a, b):
    return r'\frac{%s}{%s}' % (a, b)


def par(f):
    """LaTeX for f, wrapped in parentheses if it is a sum (so '\\int (x^2 + x)\\,dx' reads right)."""
    if isinstance(f, str):
        return f
    return r'\left(%s\right)' % L(f) if isinstance(f, sp.Add) else L(f)


def integral(f, a=None, b=None, var='x'):
    lim = '' if a is None else '_{%s}^{%s}' % (a, b)
    return r'\int%s %s\,d%s' % (lim, par(f), var)


def num_str(v, digits=6):
    s = ('%.' + str(digits) + 'f') % v
    return s.rstrip('0').rstrip('.') if '.' in s else s


# ---------- answers ----------
def _check_anti(F, f, pts):
    d = sp.diff(F, x) - f
    for p in pts:
        val = complex(sp.N(d.subs(x, p), 30))
        ref = abs(complex(sp.N(f.subs(x, p), 30))) + 1
        if abs(val) > 1e-8 * ref:
            raise AssertionError('antiderivative check failed at %s for %s vs %s' % (p, F, f))


def ANTI(F, f, pts=None, show=None):
    pts = pts or DEFAULT_PTS
    _check_anti(F, f, pts)
    return {'kind': 'antideriv', 'expr': mj(F), 'pts': pts, 'show': '$' + (show or L(F)) + ' + C$'}


def EXPR(E, pts=None, show=None):
    return {'kind': 'expr', 'expr': mj(E), 'pts': pts or DEFAULT_PTS, 'show': '$' + (show or L(E)) + '$'}


def NUM(v, tol=None, show=None, digits=4):
    val = float(v) if isinstance(v, (int, float)) else float(sp.N(v))
    if show is None:
        approx = num_str(val, digits) if val == 0 or abs(val) >= 0.01 else ('%.4g' % val).replace('e-0', 'e-').replace('e-', '\\times 10^{-') + ('}' if 'e' in '%.4g' % val else '')
        if isinstance(v, float):
            show = '$' + approx + '$'
        elif isinstance(v, int) or (hasattr(v, 'is_Integer') and v.is_Integer):
            show = '$' + str(int(v)) + '$'
        else:
            show = '$' + L(v) + r' \approx ' + approx + '$'
    return {'kind': 'num', 'value': val, 'tol': tol if tol is not None else (5e-4 if val == 0 else abs(val) * 2e-3 if abs(val) < 0.25 else max(5e-4, abs(val) * 1e-4)), 'show': show}


def NUMDIV(v=None, tol=None, show=None):
    """A number, or None if the integral/series diverges."""
    if v is None:
        return {'kind': 'numdiv', 'value': None, 'show': show or 'Diverges'}
    a = NUM(v, tol, show)
    a['kind'] = 'numdiv'
    return a


def CHOICE(options, correct):
    return {'kind': 'choice', 'options': options, 'correct': correct, 'show': options[correct]}


def SELF(show):
    return {'kind': 'self', 'show': show}


TIDY = [(r'(?<=[a-zA-Z)])\^\{1\}(?![0-9])', ''), (r'\\(sin|cos|tan|sec)\^\{0\}(x|\([^)]*\))', ''), (r'u\^\{0\}', ''),
        (r'\(1\+\\tan\^2x\)\^\{0\}\\,', ''), (r'\(1\+u\^2\)\^\{0\}', ''), (r'\(u\^2-1\)\^\{0\}', ''),
        (r'\(\\sec\^2x-1\)\^\{0\}', ''), (r'= 1\\,dx', '= dx'), (r'\\frac\{1\}\{1\}', '')]


def tidy(t):
    for a, b in TIDY:
        t = re.sub(a, b, t)
    return t


def P(tier, typ, q, ans, sol):
    return {'tier': tier, 'type': typ, 'q': tidy(q), 'ans': ans, 'sol': tidy(sol)}


def bank(gen, seed, per_tier=12, tries=400):
    """Run a generator until it gives per_tier unique problems in each tier."""
    out = []
    for tier in (1, 2):
        r = random.Random('%s-%s' % (seed, tier))
        seen = set()
        n = 0; miss = 0
        while len([p for p in out if p['tier'] == tier]) < per_tier and n < tries and miss < 40:
            n += 1
            p = gen(r, tier)
            if p is None or p['q'] in seen:
                miss += 1
                continue
            miss = 0
            seen.add(p['q'])
            out.append(p)
    for i, p in enumerate(out):
        p['id'] = '%s-%d' % (seed, i)
    return out


# ---------- shared question helpers ----------
def lim(v):
    return v if isinstance(v, str) else L(v)


def ask(f):
    return 'Find $$' + integral(f) + '$$'


def ask_def(f, a, b):
    return 'Evaluate $$' + integral(f, lim(a), lim(b)) + '$$'


def INTERVAL(lo, hi, lc, rc, show=None):
    """Interval answer; lo/hi None means -inf/+inf. lc/rc: endpoint included."""
    def s(v, neg):
        return ('-\\infty' if neg else '\\infty') if v is None else L(v)
    sh = show or '$%s%s, %s%s$' % ('[' if lc and lo is not None else '(', s(lo, True), s(hi, False), ']' if rc and hi is not None else ')')
    return {'kind': 'interval', 'lo': None if lo is None else float(lo), 'hi': None if hi is None else float(hi),
            'lc': bool(lc and lo is not None), 'rc': bool(rc and hi is not None), 'show': sh}


def NUMINF(v=None, show=None):
    """A number, or None meaning infinity (e.g. radius of convergence)."""
    if v is None:
        return {'kind': 'num', 'value': None, 'inf': True, 'show': show or '$\\infty$'}
    a = NUM(v, show=show)
    a['inf'] = False
    return a


def rnd(r, lo, hi, exclude=()):
    while True:
        v = r.randint(lo, hi)
        if v not in exclude:
            return v


# ---------- graphs ----------
def GRAPH(xr, yr, curves=(), dots=(), vlines=(), hlines=(), labels=(), grid=1, ticks=None, alt='Graph', samples=160):
    """A line of markdown that the site renders as an SVG plot.
    curves: list of (sympy expr in x, a, b) or explicit [[x, y], ...] point lists.
    dots: (x, y, open?) where open=True draws a hollow circle.
    Curves are split wherever they jump or leave a padded y-range, so asymptotes draw cleanly."""
    import json
    out = []
    lo, hi = yr[0] - (yr[1] - yr[0]), yr[1] + (yr[1] - yr[0])
    for c in curves:
        if isinstance(c, (list, tuple)) and len(c) == 3 and isinstance(c[0], sp.Basic):
            f, a, b = c
            fn = sp.lambdify(x, f, 'math')
            seg = []
            for i in range(samples + 1):
                xv = float(a) + (float(b) - float(a)) * i / samples
                try:
                    yv = float(fn(xv))
                except (ValueError, ZeroDivisionError, OverflowError, TypeError):
                    yv = None
                if yv is None or not (lo <= yv <= hi) or yv != yv:
                    if len(seg) > 1:
                        out.append(seg)
                    seg = []
                    continue
                if seg and abs(yv - seg[-1][1]) > (yr[1] - yr[0]) * 0.8:
                    if len(seg) > 1:
                        out.append(seg)
                    seg = []
                seg.append([round(xv, 4), round(yv, 4)])
            if len(seg) > 1:
                out.append(seg)
        else:
            out.append([[round(float(p[0]), 4), round(float(p[1]), 4)] for p in c])
    g = {'x': [float(xr[0]), float(xr[1])], 'y': [float(yr[0]), float(yr[1])], 'curves': out, 'grid': grid, 'alt': alt}
    if ticks:
        g['ticks'] = ticks
    if dots:
        g['dots'] = [[float(d[0]), float(d[1]), bool(d[2]) if len(d) > 2 else False] for d in dots]
    if vlines:
        g['vlines'] = [float(v) for v in vlines]
    if hlines:
        g['hlines'] = [float(v) for v in hlines]
    if labels:
        g['labels'] = [[float(a), float(b), str(t)] for a, b, t in labels]
    return '\n[[graph ' + json.dumps(g, separators=(',', ':')) + ']]\n'


def lesson(intro, sections, mistakes, summary):
    """Lesson dict. sections = [(heading, body), ...]; summary = newline-separated short lines."""
    return {'intro': intro, 'sections': [{'h': h, 'body': b} for h, b in sections], 'mistakes': mistakes, 'summary': summary}
