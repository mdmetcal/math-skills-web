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


def L(e):
    return sp.latex(e, ln_notation=True, inv_trig_style='full')


def frac(a, b):
    return r'\frac{%s}{%s}' % (a, b)


def integral(f, a=None, b=None, var='x'):
    lim = '' if a is None else '_{%s}^{%s}' % (a, b)
    return r'\int%s %s\,d%s' % (lim, f if isinstance(f, str) else L(f), var)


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
        approx = num_str(val, digits)
        if isinstance(v, float):
            show = '$' + approx + '$'
        elif isinstance(v, int) or (hasattr(v, 'is_Integer') and v.is_Integer):
            show = '$' + str(int(v)) + '$'
        else:
            show = '$' + L(v) + r' \approx ' + approx + '$'
    return {'kind': 'num', 'value': val, 'tol': tol if tol is not None else max(5e-4, abs(val) * 1e-4), 'show': show}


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


TIDY = [(r'\^\{1\}', ''), (r'\\(sin|cos|tan|sec)\^\{0\}(x|\([^)]*\))', ''), (r'u\^\{0\}', ''),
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
        n = 0
        while len([p for p in out if p['tier'] == tier]) < per_tier and n < tries:
            n += 1
            p = gen(r, tier)
            if p is None or p['q'] in seen:
                continue
            seen.add(p['q'])
            out.append(p)
    for i, p in enumerate(out):
        p['id'] = '%s-%d' % (seed, i)
    return out
