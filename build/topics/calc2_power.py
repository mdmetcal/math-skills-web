"""Calculus 2 · Power series and Taylor series."""
import sympy as sp
from framework import *

TOPIC = 'power-series'
n = sp.Symbol('n', integer=True, nonnegative=True)
t = sp.Symbol('t')


def lesson(intro, sections, mistakes, summary):
    return {'intro': intro, 'sections': [{'h': h, 'body': b} for h, b in sections], 'mistakes': mistakes, 'summary': summary}


def ex(v, d=5):
    v = sp.sympify(v)
    return L(v) + ('' if v.is_Rational else r' \approx ' + num_str(float(v), d))


def S(tex, start=0):
    return '$\\displaystyle\\sum_{n=%d}^{\\infty} %s$' % (start, tex)


def xa(a):
    return 'x' if a == 0 else '(x - %s)' % L(a) if a > 0 else '(x + %s)' % L(-a)


def coeff(f, k, a=0):
    g = f.subs(x, t + a)
    return sp.nsimplify(sp.series(g, t, 0, k + 1).removeO().coeff(t, k))


def taylor(f, deg, a=0):
    g = f.subs(x, t + a)
    return sp.series(g, t, 0, deg + 1).removeO().subs(t, x - a)


def ttex(f, deg, a=0):
    g = f.subs(x, t + a)
    s = sp.series(g, t, 0, deg + 1).removeO()
    return tpoly([s.coeff(t, i) for i in range(deg + 1)], sp.sympify(a))


# ---------------------------------------------------------------- 1 radius
def g_radius(r, tier):
    k = rnd(r, 2, 7); a = rnd(r, -4, 5); p = rnd(r, 1, 3)
    X = xa(a); ax = '|%s|' % (X.strip('()') if a else 'x')
    if tier == 1:
        fams = [('\\frac{%s^n}{%d^n}' % (X, k), 0, k, 'The ratio is $\\frac{%s}{%d}$. It is less than 1 when $%s < %d$.' % (ax, k, ax, k)),
                ('\\frac{n^{%d}%s^n}{%d^n}' % (p, X, k), 1, k, 'The ratio is $\\left(\\frac{n+1}{n}\\right)^{%d}\\frac{%s}{%d} \\to \\frac{%s}{%d}$. It is less than 1 when $%s < %d$.' % (p, ax, k, ax, k, ax, k)),
                ('\\frac{%s^n}{n!}' % X, 0, None, 'The ratio is $\\frac{%s}{n+1} \\to 0 < 1$ for **every** $x$.' % ax),
                ('n!\\,%s^n' % X, 0, 0, 'The ratio is $(n+1)%s \\to \\infty$ unless $x = %d$.' % (ax, a)),
                ('\\frac{%d^n %s^n}{n}' % (k, X), 1, sp.Rational(1, k), 'The ratio is $\\frac{n}{n+1}\\cdot %d%s \\to %d%s$. It is less than 1 when $%s < \\frac{1}{%d}$.' % (k, ax, k, ax, ax, k))]
        tx, st, R, why = r.choice(fams)
        q = 'Find the radius of convergence of %s. (Type "infinity" if it converges for all $x$.)' % S(tx, st)
        sol = 'Use the ratio test on $\\left|\\frac{a_{n+1}}{a_n}\\right|$. %s\nRadius: $R = %s$.' % (why, '\\infty' if R is None else L(R))
        return P(1, 'radius', q, NUMINF(R), sol)
    fams = [('\\frac{(2n)!}{(n!)^2}x^n', 0, sp.Rational(1, 4), 'Ratio: $\\frac{(2n+2)(2n+1)}{(n+1)^2}|x| \\to 4|x|$. Need $4|x| < 1$.'),
            ('\\frac{(n!)^2}{(2n)!}x^n', 0, 4, 'Ratio: $\\frac{(n+1)^2}{(2n+2)(2n+1)}|x| \\to \\frac{|x|}{4}$. Need $\\frac{|x|}{4} < 1$.'),
            ('\\frac{n!}{n^n}x^n', 1, sp.E, 'Ratio: $\\left(\\frac{n}{n+1}\\right)^n|x| \\to \\frac{|x|}{e}$. Need $|x| < e$.'),
            ('\\frac{%s^{2n}}{%d^n}' % (X, k * k), 0, k, 'Ratio: $\\frac{%s^2}{%d}$. Need $%s^2 < %d$, so $%s < %d$.' % (ax, k * k, ax, k * k, ax, k)),
            ('\\frac{%d^n}{n^{%d}}x^{n}' % (k, p), 1, sp.Rational(1, k), 'Ratio: $%d\\left(\\frac{n}{n+1}\\right)^{%d}|x| \\to %d|x|$. Need $%d|x| < 1$.' % (k, p, k, k)),
            ('\\frac{x^n}{\\ln(n+1)}', 1, 1, 'Ratio: $\\frac{\\ln(n+1)}{\\ln(n+2)}|x| \\to |x|$. Need $|x| < 1$.')]
    tx, st, R, why = r.choice(fams)
    q = 'Find the radius of convergence of %s.' % S(tx, st)
    sol = '%s So $R = %s$.' % (why, L(R))
    return P(2, 'radius', q, NUMINF(R), sol)


L_RADIUS = lesson('A power series $\\sum c_n(x - a)^n$ is like an infinite polynomial. It converges for $x$ near the center $a$, and the radius of convergence says how far you can go.',
                  [('Three possibilities', 'Every power series does exactly one of these:\n- converges only at $x = a$ ($R = 0$),\n- converges for all $x$ ($R = \\infty$),\n- converges for $|x - a| < R$ and diverges for $|x - a| > R$.'),
                   ('Finding R with the ratio test', 'Compute $\\lim\\left|\\frac{a_{n+1}}{a_n}\\right|$ where $a_n = c_n(x-a)^n$. It will look like $L\\cdot|x - a|$. Set it $< 1$: $$|x - a| < \\frac{1}{L} = R$$ If the limit is 0 for every $x$, $R = \\infty$. If it\'s $\\infty$ for every $x \\ne a$, $R = 0$.'),
                   ('Even powers', 'With $(x - a)^{2n}$, the ratio gives $L|x-a|^2 < 1$, so $R = \\frac{1}{\\sqrt L}$.')],
                  ['Forgetting the $|x - a|$ factor in the ratio.', 'Giving the interval when the question asks for the radius.', 'Thinking $R = 0$ means it never converges (it always converges at the center).'],
                  'Ratio test: $L|x - a| < 1 \\Rightarrow R = 1/L$.\nLimit 0: $R = \\infty$. Limit $\\infty$: $R = 0$.')


# ---------------------------------------------------------------- 2 interval
def g_interval(r, tier):
    k = rnd(r, 1, 5); a = rnd(r, -4, 5)
    X = xa(a); sh = ('- %d' % a) if a > 0 else ('+ %d' % -a) if a < 0 else ''
    lo, hi = a - k, a + k
    den = '' if k == 1 else '%d^n' % k
    if tier == 1:
        p = r.choice([0, 1, 2, sp.Rational(1, 2)])
        nn = '' if p == 0 else 'n' if p == 1 else 'n^{%s}' % L(p) if p != sp.Rational(1, 2) else '\\sqrt n'
        d = (nn + ('\\,' if nn and den else '') + den) or '1'
        tx = '\\frac{%s^n}{%s}' % (X, d) if d != '1' else '%s^n' % X
        lc = p > 0; rc = p > 1
        ends = ('At $x = %d$: $\\sum %s$, which %s. At $x = %d$: $\\sum %s$, which %s.' % (
            hi, '\\frac{1}{%s}' % (nn or '1') if nn else '1', 'converges ($p > 1$)' if rc else 'diverges (%s)' % ('$p \\le 1$' if p > 0 else 'terms don\'t go to 0'),
            lo, '\\frac{(-1)^n}{%s}' % nn if nn else '(-1)^n', 'converges (alternating series test)' if lc else 'diverges (terms don\'t go to 0)'))
        q = 'Find the interval of convergence of %s.' % S(tx, 1 if p else 0)
        sol = 'Ratio test: the limit is $\\frac{|x %s|}{%d}$, so $R = %d$ and the series converges for $%d < x < %d$.\nNow check each endpoint separately. %s\nInterval: $%s%d, %d%s$.' % (sh, k, k, lo, hi, ends, '[' if lc else '(', lo, hi, ']' if rc else ')')
        return P(1, 'interval', q, INTERVAL(lo, hi, lc, rc), sol)
    fam = r.choice(['alt', 'n', 'fact', 'nfact'])
    if fam == 'alt':
        tx = '\\frac{(-1)^n%s^n}{n\\,%s}' % (X, den) if den else '\\frac{(-1)^n%s^n}{n}' % X
        q = 'Find the interval of convergence of %s.' % S(tx, 1)
        sol = '$R = %d$ by the ratio test, so check $x = %d$ and $x = %d$.\nAt $x = %d$: $\\sum\\frac{(-1)^n}{n}$ converges (AST). At $x = %d$: $\\sum\\frac{(-1)^n(-1)^n}{n} = \\sum\\frac1n$ diverges.\nInterval: $(%d, %d]$.' % (k, lo, hi, hi, lo, lo, hi)
        return P(2, 'interval', q, INTERVAL(lo, hi, False, True), sol)
    if fam == 'n':
        tx = '\\frac{n%s^n}{%s}' % (X, den) if den else 'n%s^n' % X
        q = 'Find the interval of convergence of %s.' % S(tx, 1)
        sol = '$R = %d$ by the ratio test. At both endpoints the terms become $n$ or $(-1)^n n$, which don\'t go to 0, so both diverge.\nInterval: $(%d, %d)$.' % (k, lo, hi)
        return P(2, 'interval', q, INTERVAL(lo, hi, False, False), sol)
    if fam == 'fact':
        tx = '\\frac{%s^n}{n!}' % X
        q = 'Find the interval of convergence of %s. (Type "all reals" if it converges everywhere.)' % S(tx)
        sol = 'The ratio is $\\frac{|x %s|}{n+1} \\to 0$ for every $x$, so it converges everywhere: $(-\\infty, \\infty)$.' % sh
        return P(2, 'interval', q, INTERVAL(None, None, False, False), sol)
    tx = 'n!\\,%s^n' % X
    q = 'Find the interval of convergence of %s. (If it converges at only one point, type that number.)' % S(tx)
    sol = 'The ratio is $(n+1)|x %s| \\to \\infty$ unless $x = %d$. It converges only at the center: $x = %d$.' % (sh, a, a)
    return P(2, 'interval', q, INTERVAL(a, a, True, True, show='$\\{%d\\}$' % a), sol)


L_INTERVAL = lesson('The radius tells you where a power series definitely converges. The endpoints are the tricky part: each one has to be checked by hand.',
                    [('The method', '1. Ratio test to get $|x - a| < R$, i.e. $a - R < x < a + R$.\n2. Plug in $x = a + R$. You get a regular series (no $x$). Test it.\n3. Plug in $x = a - R$. Test that one too.\n4. Include each endpoint where the series converges.'),
                     ('What the endpoints usually look like', 'Plugging in $x - a = \\pm R$ cancels the $R^n$, leaving things like $\\sum\\frac{1}{n^p}$ or $\\sum\\frac{(-1)^n}{n^p}$. Use the $p$-series test, alternating series test, and nth-term test.'),
                     ('Writing the answer', 'Use square brackets for included endpoints and parentheses for excluded ones: $[-1, 3)$ includes $-1$ but not $3$.')],
                    ['Skipping the endpoint checks.', 'Assuming both endpoints behave the same.', 'Forgetting the ratio test never decides the endpoints (it gives $L = 1$ there).'],
                    'Ratio test for the open interval.\nTest each endpoint as its own series.\nBrackets = included.')


# ---------------------------------------------------------------- 3 represent as power series
def g_rep(r, tier):
    c = rnd(r, 1, 6); b = r.choice([2, 3, 4, sp.Rational(1, 2), sp.Rational(1, 3)]); m = rnd(r, 0, 2); k = rnd(r, 2, 5)
    fam = r.choice(['geo', 'plus', 'sq']) if tier == 1 else r.choice(['shift', 'xm', 'interval'])
    if fam == 'geo':
        f = c / (1 - b * x); co = c * b ** k
        q = 'Write $f(x) = %s$ as a power series centered at 0. What is the coefficient of $x^{%d}$?' % (L(f), k)
        sol = 'Use $\\frac{1}{1 - u} = \\sum u^n$ with $u = %s$: $$%s = \\sum_{n=0}^\\infty %d\\left(%s\\right)^n x^n$$ The coefficient of $x^{%d}$ is $%d\\cdot\\left(%s\\right)^{%d} = %s$.' % (L(b * x), L(f), c, L(b), k, c, L(b), k, L(co))
    elif fam == 'plus':
        A = rnd(r, 2, 5); f = sp.Integer(c) / (A + x); co = sp.Rational(c, A) * sp.Rational(-1, A) ** k
        q = 'Write $f(x) = %s$ as a power series centered at 0. What is the coefficient of $x^{%d}$?' % (L(f), k)
        sol = 'Factor out $%d$ to get the $\\frac{1}{1 - u}$ form: $$\\frac{%d}{%d + x} = \\frac{%d}{%d}\\cdot\\frac{1}{1 - \\left(-\\frac{x}{%d}\\right)} = \\frac{%d}{%d}\\sum_{n=0}^\\infty\\left(-\\frac{x}{%d}\\right)^n$$ Coefficient of $x^{%d}$: $\\frac{%d}{%d}\\cdot\\frac{(-1)^{%d}}{%d^{%d}} = %s$.' % (A, c, A, c, A, A, c, A, A, k, c, A, k, A, k, L(co))
    elif fam == 'sq':
        f = sp.Integer(c) / (1 + x ** 2); kk = 2 * (k // 2 + 1) if k % 2 else k; co = c * (-1) ** (kk // 2)
        q = 'Write $f(x) = %s$ as a power series centered at 0. What is the coefficient of $x^{%d}$?' % (L(f), kk)
        sol = 'Substitute $u = -x^2$ into $\\frac{1}{1-u}$: $$\\frac{%d}{1 + x^2} = %d\\sum_{n=0}^\\infty(-1)^n x^{2n}$$ $x^{%d}$ is the $n = %d$ term, with coefficient $%d(-1)^{%d} = %d$.' % (c, c, kk, kk // 2, c, kk // 2, co)
        k = kk
    elif fam == 'shift':
        A = rnd(r, 2, 4); f = sp.Integer(1) / (A - x); co = sp.Rational(1, A ** (k + 1))
        q = 'Find the coefficient of $x^{%d}$ in the power series for $f(x) = %s$ centered at 0.' % (k, L(f))
        sol = '$$\\frac{1}{%d - x} = \\frac{1}{%d}\\cdot\\frac{1}{1 - x/%d} = \\sum_{n=0}^\\infty\\frac{x^n}{%d^{n+1}}$$ Coefficient of $x^{%d}$: $\\frac{1}{%d^{%d}} = %s$.' % (A, A, A, A, k, A, k + 1, L(co))
    elif fam == 'xm':
        mm = rnd(r, 1, 3); f = x ** mm / (1 - b * x); kk = k + mm; co = b ** k
        q = 'Find the coefficient of $x^{%d}$ in the power series for $f(x) = %s$ centered at 0.' % (kk, L(f))
        sol = '$$%s = x^{%d}\\sum_{n=0}^\\infty \\left(%s\\right)^n x^n = \\sum_{n=0}^\\infty \\left(%s\\right)^n x^{n + %d}$$ $x^{%d}$ comes from $n = %d$: coefficient $\\left(%s\\right)^{%d} = %s$.' % (L(f), mm, L(b), L(b), mm, kk, k, L(b), k, L(co))
        k = kk
    else:
        A = rnd(r, 2, 6); f = sp.Integer(c) / (A - x)
        q = 'The function $f(x) = %s$ has a power series centered at 0. On what interval does that series converge?' % L(f)
        sol = '$f(x) = \\frac{%d}{%d}\\cdot\\frac{1}{1 - x/%d}$, a geometric series in $\\frac{x}{%d}$. It converges when $\\left|\\frac{x}{%d}\\right| < 1$, so on $(-%d, %d)$. (Geometric series diverge at both endpoints.)' % (c, A, A, A, A, A, A)
        return P(2, 'rep-int', q, INTERVAL(-A, A, False, False), sol)
    assert sp.simplify(coeff(f, k) - co) == 0
    return P(tier, 'rep-coef', q, NUM(co), sol)


L_REP = lesson('The geometric series formula, read backwards, turns many fractions into power series: $\\frac{1}{1 - u} = 1 + u + u^2 + \\cdots$ whenever $|u| < 1$.',
               [('The master formula', '$$\\frac{1}{1 - u} = \\sum_{n=0}^\\infty u^n, \\quad |u| < 1$$ Get your function into the form $\\frac{\\text{something}}{1 - (\\text{something})}$ and substitute.'),
                ('Common moves', '- $\\frac{1}{1 + x} = \\frac{1}{1 - (-x)} = \\sum (-1)^n x^n$\n- $\\frac{1}{1 + x^2} = \\sum(-1)^n x^{2n}$\n- $\\frac{1}{5 - x} = \\frac15\\cdot\\frac{1}{1 - x/5} = \\sum\\frac{x^n}{5^{n+1}}$ (factor out the constant)\n- $\\frac{x^3}{1 - x} = \\sum x^{n+3}$ (multiply through)'),
                ('Interval of convergence', 'It\'s wherever $|u| < 1$. For $u = \\frac x5$ that\'s $(-5, 5)$. Geometric series never converge at the endpoints.')],
               ['Forgetting to factor out the constant so the denominator starts with 1.', 'Losing the $(-1)^n$ when $u$ is negative.', 'Miscounting which $n$ gives $x^k$ after multiplying by $x^m$.'],
               '$\\frac{1}{1-u} = \\sum u^n$, $|u| < 1$.\nFactor so the denominator is $1 - u$.\nInterval: $|u| < 1$.')


# ---------------------------------------------------------------- 4 differentiate / integrate
def g_diffint(r, tier):
    k = rnd(r, 2, 6)
    if tier == 1:
        fam = r.choice(['inv2', 'ln', 'atan', 'lnminus'])
        if fam == 'inv2':
            f = 1 / (1 - x) ** 2; co = k + 1
            sol = 'Differentiate $\\frac{1}{1-x} = \\sum x^n$: $$\\frac{1}{(1-x)^2} = \\sum_{n=1}^\\infty nx^{n-1} = \\sum_{n=0}^\\infty (n+1)x^n$$ Coefficient of $x^{%d}$: $%d$.' % (k, k + 1)
        elif fam == 'ln':
            f = sp.log(1 + x); co = sp.Rational((-1) ** (k + 1), k)
            sol = 'Integrate $\\frac{1}{1+x} = \\sum(-1)^n x^n$ term by term (the constant is 0 since $\\ln 1 = 0$): $$\\ln(1+x) = \\sum_{n=1}^\\infty \\frac{(-1)^{n+1}x^n}{n}$$ Coefficient of $x^{%d}$: $%s$.' % (k, L(co))
        elif fam == 'atan':
            kk = 2 * (k // 2) + 1; f = sp.atan(x); co = sp.Rational((-1) ** ((kk - 1) // 2), kk); k = kk
            sol = 'Integrate $\\frac{1}{1 + x^2} = \\sum(-1)^n x^{2n}$: $$\\arctan x = \\sum_{n=0}^\\infty\\frac{(-1)^n x^{2n+1}}{2n+1}$$ $x^{%d}$ is the $n = %d$ term: coefficient $%s$.' % (k, (k - 1) // 2, L(co))
        else:
            f = -sp.log(1 - x); co = sp.Rational(1, k)
            sol = 'Integrate $\\frac{1}{1 - x} = \\sum x^n$: $$-\\ln(1 - x) = \\sum_{n=1}^\\infty\\frac{x^n}{n}$$ Coefficient of $x^{%d}$: $\\frac{1}{%d}$.' % (k, k)
        assert sp.simplify(coeff(f, k) - co) == 0
        q = 'Using a power series you already know, find the coefficient of $x^{%d}$ in the Maclaurin series of $%s$.' % (k, L(f))
        return P(1, 'di-coef', q, NUM(co), sol)
    fam = r.choice(['nx', 'n/k', '1/nk', 'n2'])
    if fam == 'nx':
        v = sp.Rational(k, (k - 1) ** 2); tx = '\\frac{n}{%d^n}' % k
        sol = 'Start from $\\sum x^n = \\frac{1}{1-x}$, differentiate, and multiply by $x$: $$\\sum_{n=1}^\\infty nx^n = \\frac{x}{(1-x)^2}$$ Plug in $x = \\frac{1}{%d}$: $$\\frac{1/%d}{(1 - 1/%d)^2} = %s$$' % (k, k, k, L(v))
    elif fam == '1/nk':
        v = sp.log(sp.Rational(k, k - 1)); tx = '\\frac{1}{n\\,%d^n}' % k
        sol = 'From $-\\ln(1 - x) = \\sum_{n=1}^\\infty\\frac{x^n}{n}$, plug in $x = \\frac{1}{%d}$: $$-\\ln\\left(1 - \\frac{1}{%d}\\right) = \\ln\\frac{%d}{%d} \\approx %s$$' % (k, k, k, k - 1, num_str(float(v), 5))
    elif fam == 'n/k':
        v = sp.Rational(k * k, (k - 1) ** 2); tx = '\\frac{n}{%d^{n-1}}' % k
        sol = 'Differentiate $\\sum x^n = \\frac{1}{1-x}$: $\\sum_{n=1}^\\infty nx^{n-1} = \\frac{1}{(1-x)^2}$. With $x = \\frac{1}{%d}$: $$\\frac{1}{(1 - 1/%d)^2} = %s$$' % (k, k, L(v))
    else:
        v = sp.Rational(k * (k + 1), (k - 1) ** 3); tx = '\\frac{n^2}{%d^n}' % k
        sol = 'Differentiate $\\sum nx^n = \\frac{x}{(1-x)^2}$ and multiply by $x$: $\\sum n^2x^n = \\frac{x(1+x)}{(1-x)^3}$. With $x = \\frac{1}{%d}$, that\'s $%s$.' % (k, L(v))
    q = 'Find the exact sum of %s.' % S(tx, 1)
    return P(2, 'di-sum', q, NUM(v), sol)


L_DIFFINT = lesson('Inside its interval of convergence, a power series can be differentiated and integrated term by term, just like a polynomial. That gives you a whole family of new series from the geometric one.',
                   [('The theorem', 'If $f(x) = \\sum c_n x^n$ with radius $R > 0$, then on $(-R, R)$: $$f\'(x) = \\sum n c_n x^{n-1}, \\qquad \\int f(x)\\,dx = C + \\sum \\frac{c_n x^{n+1}}{n+1}$$ The radius stays the same (the endpoints might change).'),
                    ('Series you get this way', '- $\\frac{1}{(1-x)^2} = \\sum_{n=0}^\\infty (n+1)x^n$\n- $\\ln(1 + x) = \\sum_{n=1}^\\infty \\frac{(-1)^{n+1}x^n}{n}$\n- $-\\ln(1 - x) = \\sum_{n=1}^\\infty \\frac{x^n}{n}$\n- $\\arctan x = \\sum_{n=0}^\\infty \\frac{(-1)^n x^{2n+1}}{2n+1}$'),
                    ('Summing numerical series', 'To find $\\sum\\frac{n}{3^n}$: start from $\\sum x^n = \\frac{1}{1-x}$, differentiate, multiply by $x$ to get $\\sum nx^n = \\frac{x}{(1-x)^2}$, then plug in $x = \\frac13$.')],
                   ['Forgetting the constant of integration (find it by plugging in $x = 0$).', 'Shifting the index wrong after differentiating.'],
                   'Differentiate or integrate term by term.\nSame radius.\nPlug in a value of $x$ to sum a numerical series.')


# ---------------------------------------------------------------- 5 Taylor polynomials
def g_taylor(r, tier):
    k = rnd(r, 2, 4)
    if tier == 1:
        f = r.choice([sp.exp(k * x), sp.sin(k * x), sp.cos(k * x), sp.log(1 + k * x), sp.sqrt(1 + x), 1 / (1 - k * x), sp.exp(-x) * k, x * sp.exp(x)])
        deg = r.choice([2, 3])
        T = sp.expand(taylor(f, deg))
        q = 'Find the degree-%d Taylor polynomial of $f(x) = %s$ centered at $0$.' % (deg, L(f))
        derivs = ', '.join('f%s(0) = %s' % ("'" * i if i < 4 else '^{(%d)}' % i, L(sp.diff(f, x, i).subs(x, 0))) for i in range(deg + 1))
        derivs = derivs.replace('f(0)', 'f(0)')
        sol = 'Use $T_%d(x) = \\sum_{i=0}^{%d}\\frac{f^{(i)}(0)}{i!}x^i$. The derivatives at 0: $%s$.\n$$T_%d(x) = %s$$' % (deg, deg, derivs, deg, ttex(f, deg))
        return P(1, 'taylor-poly', q, EXPR(T, show=ttex(f, deg)), sol)
    fam = r.choice(['ln', 'sqrt', 'inv', 'approx'])
    if fam == 'ln':
        f, a = sp.log(x), 1
    elif fam == 'sqrt':
        a = r.choice([4, 9]); f = sp.sqrt(x)
    elif fam == 'inv':
        a = rnd(r, 2, 4); f = 1 / x
    else:
        g, a, xv, gt = r.choice([(sp.sqrt(x), 4, sp.Rational(41, 10), '\\sqrt{4.1}'), (sp.sqrt(x), 9, sp.Rational(91, 10), '\\sqrt{9.1}'), (sp.log(x), 1, sp.Rational(11, 10), '\\ln(1.1)'), (sp.exp(x), 0, sp.Rational(1, 5), 'e^{0.2}'), (sp.cbrt(x), 8, sp.Rational(81, 10), '\\sqrt[3]{8.1}')])
        T = taylor(g, 2, a); val = sp.nsimplify(T.subs(x, xv))
        q = 'Use the degree-2 Taylor polynomial of $f(x) = %s$ centered at $%d$ to approximate $%s$.' % (L(g), a, gt)
        sol = '$$T_2(x) = %s$$ Plug in $x = %s$: $T_2 = %s$. (The true value is about $%s$.)' % (ttex(g, 2, a), L(xv), ex(val, 6), num_str(float(g.subs(x, xv)), 6))
        return P(2, 'taylor-approx', q, NUM(val, tol=1e-5), sol)
    deg = 2
    T = taylor(f, deg, a)
    q = 'Find the degree-2 Taylor polynomial of $f(x) = %s$ centered at $%d$.' % (L(f), a)
    d = [sp.diff(f, x, i).subs(x, a) for i in range(3)]
    sol = '$f(%d) = %s$, $f\'(%d) = %s$, $f\'\'(%d) = %s$. Divide the second derivative by $2!$: $$T_2(x) = %s$$' % (a, L(d[0]), a, L(d[1]), a, L(d[2]), ttex(f, 2, a))
    return P(2, 'taylor-center', q, EXPR(T, pts=[a + 0.13, a + 0.37, a - 0.21, a + 0.52, a - 0.33], show=ttex(f, 2, a)), sol)


L_TAYLOR = lesson('A Taylor polynomial is the best polynomial approximation to a function near a point. It matches the function\'s value and its first $n$ derivatives there.',
                  [('The formula', 'The degree-$n$ Taylor polynomial of $f$ centered at $a$: $$T_n(x) = f(a) + f\'(a)(x-a) + \\frac{f\'\'(a)}{2!}(x-a)^2 + \\cdots + \\frac{f^{(n)}(a)}{n!}(x-a)^n$$ Centered at $a = 0$, it\'s also called a Maclaurin polynomial.'),
                   ('How to build one', '1. Make a table: $f, f\', f\'\', \\dots$ up to $f^{(n)}$.\n2. Evaluate each at $a$.\n3. Divide the $k$th one by $k!$ and attach $(x - a)^k$.'),
                   ('Why it works', '$T_1$ is the tangent line. $T_2$ also matches the curvature. Each extra term matches one more derivative, so the approximation gets better near $a$.')],
                  ['Forgetting to divide by $k!$.', 'Writing $x^k$ instead of $(x - a)^k$ when $a \\ne 0$.', 'Evaluating derivatives at $x$ instead of at $a$.'],
                  '$T_n = \\sum \\frac{f^{(k)}(a)}{k!}(x - a)^k$.\nTable of derivatives, plug in $a$, divide by $k!$.')


# ---------------------------------------------------------------- 6 standard Maclaurin series
STD = [('e^x', '\\sum_{n=0}^\\infty \\frac{x^n}{n!}'), ('\\sin x', '\\sum_{n=0}^\\infty \\frac{(-1)^n x^{2n+1}}{(2n+1)!}'), ('\\cos x', '\\sum_{n=0}^\\infty \\frac{(-1)^n x^{2n}}{(2n)!}'),
       ('\\frac{1}{1-x}', '\\sum_{n=0}^\\infty x^n'), ('\\ln(1+x)', '\\sum_{n=1}^\\infty \\frac{(-1)^{n+1}x^n}{n}'), ('\\arctan x', '\\sum_{n=0}^\\infty \\frac{(-1)^n x^{2n+1}}{2n+1}')]
STDF = {'e^x': sp.exp(x), '\\sin x': sp.sin(x), '\\cos x': sp.cos(x), '\\frac{1}{1-x}': 1 / (1 - x), '\\ln(1+x)': sp.log(1 + x), '\\arctan x': sp.atan(x)}


def g_maclaurin(r, tier):
    if tier == 1:
        i = r.randrange(len(STD)); name, ser = STD[i]
        if r.random() < 0.5:
            opts = [s for _, s in STD]; q = 'Which is the Maclaurin series of $%s$?' % name
            sol = '$$%s = %s$$ Worth memorizing, along with its interval of convergence.' % (name, ser)
            others = [o for o in opts if o != ser]; r.shuffle(others); ch = [ser] + others[:3]; r.shuffle(ch)
            return P(1, 'mac-which', q, CHOICE(['$' + c + '$' for c in ch], ch.index(ser)), sol)
        opts = [nm for nm, _ in STD]; q = 'The series $\\displaystyle %s$ is the Maclaurin series of which function?' % ser
        others = [o for o in opts if o != name]; r.shuffle(others); ch = [name] + others[:3]; r.shuffle(ch)
        return P(1, 'mac-which', q, CHOICE(['$' + c + '$' for c in ch], ch.index(name)), 'That\'s the standard series for $%s$.' % name)
    name = r.choice(list(STDF)); f = STDF[name]
    k = rnd(r, 3, 8)
    co = coeff(f, k)
    q = 'What is the coefficient of $x^{%d}$ in the Maclaurin series of $%s$?' % (k, name)
    sol = 'From $%s = %s$: the $x^{%d}$ coefficient is $%s$.%s' % (name, dict(STD)[name], k, L(co), ' (Only odd powers appear.)' if name in ('\\sin x', '\\arctan x') and k % 2 == 0 else ' (Only even powers appear.)' if name == '\\cos x' and k % 2 else '')
    return P(2, 'mac-coef', q, NUM(co), sol)


L_MAC = lesson('A handful of Maclaurin series come up constantly. Knowing them by heart saves you from computing derivatives every time, and they\'re the building blocks for everything else.',
               [('The core six', '| Function | Series | Converges for |\n|---|---|---|\n| $e^x$ | $\\sum\\frac{x^n}{n!} = 1 + x + \\frac{x^2}{2!} + \\cdots$ | all $x$ |\n| $\\sin x$ | $\\sum\\frac{(-1)^n x^{2n+1}}{(2n+1)!} = x - \\frac{x^3}{3!} + \\cdots$ | all $x$ |\n| $\\cos x$ | $\\sum\\frac{(-1)^n x^{2n}}{(2n)!} = 1 - \\frac{x^2}{2!} + \\cdots$ | all $x$ |\n| $\\frac{1}{1-x}$ | $\\sum x^n$ | $(-1, 1)$ |\n| $\\ln(1+x)$ | $\\sum_{n\\ge1}\\frac{(-1)^{n+1}x^n}{n}$ | $(-1, 1]$ |\n| $\\arctan x$ | $\\sum\\frac{(-1)^n x^{2n+1}}{2n+1}$ | $[-1, 1]$ |'),
                ('Patterns that help', 'Sine is odd, so only odd powers. Cosine is even, so only even powers. Sine and cosine are $e^x$\'s terms split into odd and even with alternating signs. $\\arctan x$ looks like $\\sin x$ without the factorials.')],
               ['Mixing up $(2n)!$ and $(2n+1)!$ between cosine and sine.', 'Forgetting the factorials in $e^x$, $\\sin$, $\\cos$ (and adding them to $\\ln$ and $\\arctan$, which don\'t have them).'],
               'Memorize: $e^x$, $\\sin$, $\\cos$, $\\frac{1}{1-x}$, $\\ln(1+x)$, $\\arctan$.\nSin odd powers, cos even.\nFactorials only for $e^x$, $\\sin$, $\\cos$.')


# ---------------------------------------------------------------- 7 build new series
def g_build(r, tier):
    k = rnd(r, 2, 4); m = rnd(r, 1, 3)
    if tier == 1:
        f, how = r.choice([(sp.exp(-x ** 2), 'replace $x$ with $-x^2$ in $e^x$'), (sp.cos(x ** 2), 'replace $x$ with $x^2$ in $\\cos x$'), (sp.exp(k * x), 'replace $x$ with $%dx$ in $e^x$' % k),
                           (sp.sin(k * x), 'replace $x$ with $%dx$ in $\\sin x$' % k), (x ** m * sp.exp(x), 'multiply the series for $e^x$ by $x^{%d}$' % m), (x * sp.sin(x), 'multiply the series for $\\sin x$ by $x$'),
                           (sp.atan(x ** 2), 'replace $x$ with $x^2$ in $\\arctan x$'), (sp.log(1 + k * x), 'replace $x$ with $%dx$ in $\\ln(1+x)$' % k)])
    else:
        f, how = r.choice([(x ** 2 * sp.cos(k * x), 'replace $x$ with $%dx$ in $\\cos x$, then multiply by $x^2$' % k), (x * sp.exp(-k * x ** 2), 'replace $x$ with $-%dx^2$ in $e^x$, then multiply by $x$' % k),
                           (sp.exp(x) / (1 - x), 'multiply $\\left(1 + x + \\frac{x^2}{2} + \\cdots\\right)$ by $(1 + x + x^2 + \\cdots)$ and collect terms'), (sp.exp(x) * sp.sin(x), 'multiply the first few terms of $e^x$ and $\\sin x$'),
                           (sp.sin(x) / x, 'divide the series for $\\sin x$ by $x$'), ((1 - sp.cos(x)) / x ** 2, 'subtract from 1 and divide by $x^2$'), (sp.sin(x) ** 2, 'use $\\sin^2 x = \\frac{1 - \\cos 2x}{2}$'),
                           (x ** 3 / (1 + x ** 2), 'multiply $\\sum(-1)^n x^{2n}$ by $x^3$')])
    ser = sp.series(f, x, 0, 12).removeO()
    powers = [p for p in range(1, 10) if ser.coeff(x, p) != 0]
    if len(powers) < 2:
        return None
    kp = r.choice(powers[1:5])
    co = sp.nsimplify(ser.coeff(x, kp))
    first = sp.series(f, x, 0, kp + 1).removeO()
    q = 'Find the coefficient of $x^{%d}$ in the Maclaurin series of $%s$.' % (kp, L(f))
    sol = 'Don\'t differentiate. Instead, %s. The series starts $$%s = %s + \\cdots$$ The coefficient of $x^{%d}$ is $%s$.' % (how, L(f), asc(first), kp, L(co))
    return P(tier, 'build-coef', q, NUM(co), sol)


L_BUILD = lesson('Once you know the core series, you can build series for many more functions by substituting, multiplying, and dividing, with no derivatives needed.',
                 [('Substitution', 'Replace $x$ with anything: $$e^{-x^2} = \\sum\\frac{(-x^2)^n}{n!} = \\sum\\frac{(-1)^n x^{2n}}{n!}$$ The interval changes accordingly (e.g. $\\frac{1}{1 - 2x}$ converges for $|2x| < 1$).'),
                  ('Multiplying by a power of $x$', '$x^2\\cos x = \\sum\\frac{(-1)^n x^{2n+2}}{(2n)!}$: just shift every exponent.'),
                  ('Multiplying two series', 'Treat them like long polynomials and collect terms of each degree. For $e^x\\sin x$: $$(1 + x + \\tfrac{x^2}{2} + \\cdots)(x - \\tfrac{x^3}{6} + \\cdots) = x + x^2 + \\tfrac{x^3}{3} + \\cdots$$'),
                  ('Dividing by $x$', '$\\frac{\\sin x}{x} = 1 - \\frac{x^2}{3!} + \\frac{x^4}{5!} - \\cdots$.')],
                 ['Substituting $kx$ but forgetting to raise $k$ to the power too: $(3x)^n = 3^n x^n$.', 'Missing cross terms when multiplying series.'],
                 'Substitute, multiply, divide the known series.\nRaise constants to the power.\nCollect like powers when multiplying.')


# ---------------------------------------------------------------- 8 Taylor at a != 0
def g_taylor_a(r, tier):
    a = rnd(r, 1, 4); k = rnd(r, 2, 5)
    fams = [(sp.exp(x), 'e^x', 'every derivative is $e^x$, so $f^{(k)}(%d) = e^{%d}$' % (a, a)),
            (sp.log(x), '\\ln x', '$f^{(k)}(x) = \\frac{(-1)^{k+1}(k-1)!}{x^k}$'),
            (1 / x, '\\frac1x', '$f^{(k)}(x) = \\frac{(-1)^k k!}{x^{k+1}}$'),
            (sp.exp(2 * x), 'e^{2x}', '$f^{(k)}(x) = 2^k e^{2x}$')]
    if tier == 1:
        f, nm, why = r.choice(fams)
        co = coeff(f, k, a)
        q = 'Find the coefficient of $(x - %d)^{%d}$ in the Taylor series of $f(x) = %s$ centered at $%d$.' % (a, k, nm, a)
        sol = 'The coefficient is $\\frac{f^{(%d)}(%d)}{%d!}$. Here %s, so it is $$%s%s$$' % (k, a, k, why, L(co), (' \\approx ' + num_str(float(co), 5)) if not co.is_Rational else '')
        return P(1, 'ta-coef', q, NUM(co, tol=abs(float(co)) * 1e-4 + 1e-9), sol)
    fam = r.choice(['sin', 'cos', 'poly'])
    if fam == 'sin':
        a = r.choice([sp.pi / 2, sp.pi]); f = sp.sin(x); nm = '\\sin x'
    elif fam == 'cos':
        a = r.choice([sp.pi / 2, sp.pi]); f = sp.cos(x); nm = '\\cos x'
    else:
        a = rnd(r, 1, 3); c3 = rnd(r, 1, 4); f = c3 * x ** 3 - 2 * x + 1; nm = L(f)
    T = taylor(f, 3, a)
    q = 'Find the degree-3 Taylor polynomial of $f(x) = %s$ centered at $%s$.' % (nm, L(a))
    sol = 'Compute $f, f\', f\'\', f\'\'\'$ at $%s$: $%s$.\n$$T_3(x) = %s$$' % (L(a), ', '.join(L(sp.diff(f, x, i).subs(x, a)) for i in range(4)), ttex(f, 3, a))
    av = float(a)
    return P(2, 'ta-poly', q, EXPR(T, pts=[av + 0.13, av + 0.37, av - 0.21, av + 0.52, av - 0.33], show=ttex(f, 3, a)), sol)


L_TAYLOR_A = lesson('Centering a Taylor series somewhere other than 0 is useful when you care about the function near a specific point, or when the function isn\'t defined at 0 (like $\\ln x$).',
                    [('The series', '$$f(x) = \\sum_{n=0}^\\infty \\frac{f^{(n)}(a)}{n!}(x - a)^n$$ Same recipe as Maclaurin, just evaluate derivatives at $a$ and use powers of $(x - a)$.'),
                     ('Shortcut by substitution', 'Sometimes you can rewrite in terms of $u = x - a$: $$e^x = e^a e^{x-a} = e^a\\sum\\frac{(x-a)^n}{n!}$$ or $\\frac1x = \\frac{1}{a + (x - a)} = \\frac1a\\cdot\\frac{1}{1 + \\frac{x-a}{a}}$.'),
                     ('Polynomials', 'A polynomial\'s Taylor series is itself, just rewritten in powers of $(x - a)$, and it stops after its degree.')],
                    ['Writing $x^n$ instead of $(x-a)^n$.', 'Evaluating derivatives at 0 instead of at $a$.'],
                    'Coefficient of $(x-a)^n$: $\\frac{f^{(n)}(a)}{n!}$.\nTry rewriting in terms of $x - a$.')


# ---------------------------------------------------------------- 9 Lagrange error bound
def g_lagrange(r, tier):
    if tier == 1:
        fam = r.choice(['sin', 'cos', 'exp'])
        nn = rnd(r, 2, 5); xv = r.choice([sp.Rational(1, 2), sp.Rational(1, 10), sp.Rational(1, 5), 1])
        if fam == 'exp':
            M = 3 if xv <= 1 else None; nm = 'e^x'; Mw = 'On $[0, %s]$, $f^{(%d)}(x) = e^x \\le e^{%s} < 3$, so use $M = 3$.' % (L(xv), nn + 1, L(xv))
        else:
            M = 1; nm = '\\%s x' % fam; Mw = 'Every derivative of $\\%s x$ is $\\pm\\sin x$ or $\\pm\\cos x$, so $M = 1$.' % fam
        val = M * xv ** (nn + 1) / sp.factorial(nn + 1)
        q = 'Use the Lagrange error bound to bound the error when $T_%d(x)$ (centered at 0) is used to approximate $f(%s)$ for $f(x) = %s$.' % (nn, L(xv), nm)
        sol = '$$|R_n(x)| \\le \\frac{M}{(n+1)!}|x - a|^{n+1}$$ where $M$ bounds $|f^{(n+1)}|$ between $a$ and $x$. %s\n$$|R_%d| \\le \\frac{%d}{%d!}\\left(%s\\right)^{%d} = %s$$' % (Mw, nn, M, nn + 1, L(xv), nn + 1, ex(val, 8))
        return P(1, 'lag-bound', q, NUM(val, tol=float(val) * 1e-3), sol)
    fam = r.choice(['sin', 'exp'])
    m = r.choice([3, 4, 5]); xv = r.choice([sp.Rational(1, 2), 1, sp.Rational(1, 10)])
    M = 1 if fam == 'sin' else 3
    nn = 0
    while not M * xv ** (nn + 1) / sp.factorial(nn + 1) < sp.Rational(1, 10 ** m):
        nn += 1
    bound = M * xv ** (nn + 1) / sp.factorial(nn + 1)
    prev = M * xv ** nn / sp.factorial(nn)
    nm = '\\sin x' if fam == 'sin' else 'e^x'
    q = 'What is the smallest degree $n$ for which the Lagrange error bound guarantees $T_n(x)$ (centered at 0) approximates $%s$ at $x = %s$ with error less than $10^{-%d}$? (Use $M = %d$.)' % (nm, L(xv), m, M)
    sol = 'Need $\\frac{%d\\cdot(%s)^{n+1}}{(n+1)!} < 10^{-%d}$. Try values:\n$n = %d$: bound $= %s$, too big.\n$n = %d$: bound $= %s < 10^{-%d}$.\nSo $n = %d$.' % (M, L(xv), m, nn - 1, num_str(float(prev), 8), nn, num_str(float(bound), 8), m, nn)
    return P(2, 'lag-n', q, NUM(nn, tol=0.01), sol)


L_LAGRANGE = lesson('A Taylor polynomial is only an approximation. The Lagrange error bound tells you how far off it can be, so you can guarantee accuracy.',
                    [('The remainder', 'The error is $R_n(x) = f(x) - T_n(x)$. Taylor\'s theorem says $R_n(x) = \\frac{f^{(n+1)}(c)}{(n+1)!}(x-a)^{n+1}$ for some $c$ between $a$ and $x$.'),
                     ('The bound', 'If $|f^{(n+1)}(t)| \\le M$ for all $t$ between $a$ and $x$, then $$|R_n(x)| \\le \\frac{M}{(n+1)!}|x - a|^{n+1}$$'),
                     ('Choosing M', '- $\\sin$, $\\cos$: every derivative is bounded by $1$.\n- $e^x$ on $[0, b]$: $e^t \\le e^b$; round up to something simple ($e^1 < 3$).\n- Otherwise, find the max of $|f^{(n+1)}|$ on the interval.'),
                     ('How many terms?', 'Increase $n$ until $\\frac{M|x-a|^{n+1}}{(n+1)!}$ is below your target.')],
                    ['Using $f^{(n)}$ instead of $f^{(n+1)}$.', 'Using $n!$ instead of $(n+1)!$.', 'Picking $M$ at the center only instead of over the whole interval.'],
                    '$|R_n| \\le \\frac{M|x-a|^{n+1}}{(n+1)!}$.\n$M$ bounds the $(n+1)$th derivative on the interval.')


# ---------------------------------------------------------------- 10 Taylor's inequality and convergence
def g_tineq(r, tier):
    if tier == 1:
        k = rnd(r, 1, 3); d = r.choice([sp.Rational(1, 2), 1, 2]); nn = rnd(r, 2, 5)
        fam = r.choice(['sin', 'cos'])
        M = k ** (nn + 1); val = M * d ** (nn + 1) / sp.factorial(nn + 1)
        q = 'For $f(x) = \\%s(%sx)$ on $|x| \\le %s$, Taylor\'s inequality gives $|R_%d(x)| \\le \\frac{M}{%d!}|x|^{%d}$. Using the best simple $M$, what is the largest this bound can be on the interval?' % (fam, '' if k == 1 else k, L(d), nn, nn + 1, nn + 1)
        sol = 'Each derivative of $\\%s(%sx)$ brings out a factor of $%d$, so $|f^{(%d)}| \\le %d^{%d} = %d = M$. The bound is largest at $|x| = %s$: $$\\frac{%d}{%d!}\\left(%s\\right)^{%d} = %s$$' % (fam, '' if k == 1 else k, k, nn + 1, k, nn + 1, M, L(d), M, nn + 1, L(d), nn + 1, ex(val, 6))
        return P(1, 'tineq-bound', q, NUM(val, tol=float(val) * 1e-3), sol)
    opts = [('$e^x$', 0, 'For any fixed $x$, $|f^{(n+1)}| \\le e^{|x|}$ and $\\frac{e^{|x|}|x|^{n+1}}{(n+1)!} \\to 0$ because factorials beat powers. So $R_n \\to 0$ and the series equals $e^x$ for **every** $x$.'),
            ('$\\sin x$', 0, 'All derivatives are bounded by $M = 1$, and $\\frac{|x|^{n+1}}{(n+1)!} \\to 0$ for every $x$. So the series equals $\\sin x$ everywhere.'),
            ('$\\cos x$', 0, 'All derivatives are bounded by $M = 1$, and $\\frac{|x|^{n+1}}{(n+1)!} \\to 0$, so the series equals $\\cos x$ everywhere.'),
            ('$\\frac{1}{1-x}$', 1, 'It\'s geometric: the series equals the function only for $|x| < 1$.'),
            ('$\\ln(1+x)$', 2, 'The series converges to $\\ln(1+x)$ on $(-1, 1]$, not everywhere.'),
            ('$e^{-x^2}$', 0, 'Substitute into the series for $e^x$, which represents $e^x$ for all inputs. So this one does too.'),
            ('$\\arctan x$', 3, 'The series converges to $\\arctan x$ only on $[-1, 1]$.')]
    nm, lab, why = r.choice(opts)
    choices = ['All real $x$', 'Only $-1 < x < 1$', 'Only $-1 < x \\le 1$', 'Only $-1 \\le x \\le 1$']
    q = 'For which $x$ does the Maclaurin series of %s actually equal the function?' % nm
    return P(2, 'tineq-where', q, CHOICE(choices, lab), why + '\nThe key fact: a Taylor series equals $f(x)$ exactly where the remainder $R_n(x) \\to 0$.')


L_TINEQ = lesson('A Taylor series can converge without equaling the function it came from. Taylor\'s inequality is how you prove it really does converge to $f$.',
                 [('The question', '$f(x) = \\sum\\frac{f^{(n)}(a)}{n!}(x-a)^n$ exactly when $R_n(x) = f(x) - T_n(x) \\to 0$ as $n \\to \\infty$.'),
                  ('Taylor\'s inequality', 'If $|f^{(n+1)}(t)| \\le M$ for $|t - a| \\le d$, then $$|R_n(x)| \\le \\frac{M}{(n+1)!}|x - a|^{n+1} \\quad\\text{for } |x - a| \\le d$$'),
                  ('The key limit', 'For any fixed number $c$, $$\\lim_{n\\to\\infty}\\frac{c^n}{n!} = 0$$ So if $M$ doesn\'t depend on $n$ (like for $\\sin$, $\\cos$), the remainder goes to 0 for every $x$. That\'s why $e^x$, $\\sin x$, $\\cos x$ equal their Maclaurin series everywhere.')],
                 ['Assuming a convergent Taylor series must equal $f$.', 'Letting $M$ depend on $n$ in a way that grows faster than $(n+1)!$.'],
                 'Series = $f$ where $R_n \\to 0$.\n$|R_n| \\le \\frac{M|x-a|^{n+1}}{(n+1)!}$.\n$\\frac{c^n}{n!} \\to 0$.')


# ---------------------------------------------------------------- 11 binomial series
def g_binom(r, tier):
    kk = r.choice([sp.Rational(1, 2), sp.Rational(-1, 2), sp.Rational(1, 3), sp.Rational(-1, 3), -2, -3, sp.Rational(3, 2)])
    if tier == 1:
        b = r.choice([1, -1, 2, 3, -2]); m = rnd(r, 2, 4)
        f = (1 + b * x) ** kk
        co = sp.binomial(kk, m) * b ** m
        assert sp.simplify(coeff(f, m) - co) == 0
        q = 'Using the binomial series, find the coefficient of $x^{%d}$ in the expansion of $%s$.' % (m, L(f))
        prod = '\\cdot'.join('(%s)' % L(kk - i) for i in range(m))
        sol = '$$(1 + u)^k = \\sum\\binom{k}{n}u^n, \\qquad \\binom{k}{n} = \\frac{k(k-1)\\cdots(k-n+1)}{n!}$$ With $k = %s$, $u = %s$: $$\\binom{%s}{%d}(%s)^{%d} = \\frac{%s}{%d!}\\cdot %s = %s$$' % (L(kk), L(b * x), L(kk), m, L(b), m, prod, m, L(sp.Integer(b) ** m), L(co))
        return P(1, 'binom-coef', q, NUM(co), sol)
    A = r.choice([4, 9, 8, 27]) if True else 4
    if A in (8, 27):
        kk = sp.Rational(1, 3)
    else:
        kk = sp.Rational(1, 2)
    h = r.choice([sp.Rational(1, 10), sp.Rational(2, 10), sp.Rational(-1, 10)])
    root = sp.Integer(A) ** kk
    T = root * (1 + kk * (h / A) + sp.binomial(kk, 2) * (h / A) ** 2)
    q = 'Use the first three terms of the binomial series to approximate $%s$.' % (('\\sqrt{%s}' if kk == sp.Rational(1, 2) else '\\sqrt[3]{%s}') % num_str(float(A + h), 1))
    sol = 'Write $%s + %s = %d\\left(1 + %s\\right)$, so the root is $%s\\left(1 + %s\\right)^{%s}$.\n$(1 + u)^{%s} \\approx %s$. With $u = %s$: $$%s\\left(%s\\right) \\approx %s$$' % (
        A, L(h), A, L(h / A), L(root), L(h / A), L(kk), L(kk), tpoly([1, kk, sp.binomial(kk, 2)]).replace('x', 'u'), L(h / A), L(root), '1' + ''.join((' - ' if v < 0 else ' + ') + L(abs(v)) for v in [kk * h / A, sp.binomial(kk, 2) * (h / A) ** 2]), num_str(float(T), 7))
    return P(2, 'binom-approx', q, NUM(T, tol=1e-6), sol)


L_BINOM = lesson('The binomial theorem extends to any exponent, not just whole numbers. The catch: for non-integer exponents the expansion never stops, so it becomes a series.',
                 [('The series', 'For any real $k$ and $|x| < 1$: $$(1 + x)^k = \\sum_{n=0}^\\infty\\binom{k}{n}x^n = 1 + kx + \\frac{k(k-1)}{2!}x^2 + \\frac{k(k-1)(k-2)}{3!}x^3 + \\cdots$$ where $\\binom{k}{n} = \\frac{k(k-1)\\cdots(k - n + 1)}{n!}$.'),
                  ('Examples', '$\\sqrt{1 + x} = 1 + \\frac12x - \\frac18x^2 + \\frac{1}{16}x^3 - \\cdots$\n$\\frac{1}{(1 + x)^2} = 1 - 2x + 3x^2 - 4x^3 + \\cdots$'),
                  ('Other bases', 'Factor to get a 1 in front: $\\sqrt{4 + x} = 2\\left(1 + \\frac x4\\right)^{1/2}$, valid for $|x| < 4$. This is how you approximate roots like $\\sqrt{4.1}$ by hand.')],
                 ['Using $\\binom{k}{n}$ from Pascal\'s triangle when $k$ is a fraction or negative.', 'Forgetting to raise the inside constant: $(1 + 2x)^k$ needs $(2x)^n = 2^nx^n$.'],
                 '$(1 + x)^k = \\sum\\binom kn x^n$, $|x| < 1$.\n$\\binom kn = \\frac{k(k-1)\\cdots(k-n+1)}{n!}$.\nFactor out to get $1 + u$.')


# ---------------------------------------------------------------- 12 limits and integrals with series
def g_uselim(r, tier):
    k = rnd(r, 1, 4)
    if tier == 1:
        opts = [((sp.sin(k * x) - k * x) / x ** 3, '$\\sin(%dx) = %dx - \\frac{(%dx)^3}{6} + \\cdots$' % (k, k, k)),
                ((sp.exp(k * x) - 1 - k * x) / x ** 2, '$e^{%dx} = 1 + %dx + \\frac{(%dx)^2}{2} + \\cdots$' % (k, k, k)),
                ((1 - sp.cos(k * x)) / x ** 2, '$\\cos(%dx) = 1 - \\frac{(%dx)^2}{2} + \\cdots$' % (k, k)),
                ((sp.log(1 + k * x) - k * x) / x ** 2, '$\\ln(1 + %dx) = %dx - \\frac{(%dx)^2}{2} + \\cdots$' % (k, k, k)),
                ((sp.atan(x) - x) / x ** 3, '$\\arctan x = x - \\frac{x^3}{3} + \\cdots$'),
                ((x - sp.sin(x)) / (x * (1 - sp.cos(x))), '$x - \\sin x = \\frac{x^3}{6} - \\cdots$ and $x(1 - \\cos x) = \\frac{x^3}{2} - \\cdots$')]
        f, why = r.choice(opts)
        lim = sp.limit(f, x, 0)
        q = 'Use series to evaluate $\\displaystyle\\lim_{x\\to 0} %s$.' % L(f)
        sol = 'Expand: %s. The lower-order terms cancel, and dividing through leaves a constant plus terms with $x$ in them, which vanish as $x \\to 0$. $$\\lim = %s$$' % (why, L(lim))
        return P(1, 'series-lim', q, NUM(lim), sol)
    b = r.choice([sp.Rational(1, 2), 1, sp.Rational(1, 3)])
    fam = r.choice(['gauss', 'sinx2', 'cosx2', 'sinx/x'])
    nterms = r.choice([2, 3])
    if fam == 'gauss':
        f = sp.exp(-x ** 2); nm = 'e^{-x^2}'
    elif fam == 'sinx2':
        f = sp.sin(x ** 2); nm = '\\sin(x^2)'
    elif fam == 'cosx2':
        f = sp.cos(x ** 2); nm = '\\cos(x^2)'
    else:
        f = sp.sin(x) / x; nm = '\\frac{\\sin x}{x}'
    ser = sp.series(f, x, 0, 20).removeO()
    terms = sorted([tm for tm in sp.Add.make_args(ser)], key=lambda e: sp.degree(e, x))[:nterms]
    poly = sp.Add(*terms)
    val = sp.integrate(poly, (x, 0, b))
    q = 'Approximate $\\displaystyle\\int_0^{%s} %s\\,dx$ using the first %d nonzero terms of its Maclaurin series.' % (L(b), nm, nterms)
    sol = 'The first %d terms: $%s \\approx %s$. Integrate term by term: $$\\int_0^{%s}\\left(%s\\right)dx = %s \\approx %s$$ (The exact value is about $%s$.)' % (nterms, nm, asc(poly), L(b), asc(poly), L(val), num_str(float(val), 7), num_str(float(sp.Integral(f, (x, 0, b)).evalf()), 7))
    return P(2, 'series-int', q, NUM(val, tol=1e-6), sol)


L_USELIM = lesson('Series turn hard limits and impossible integrals into polynomial arithmetic.',
                  [('Limits', 'Replace each function with its series and simplify. For example: $$\\lim_{x\\to0}\\frac{\\sin x - x}{x^3} = \\lim\\frac{\\left(x - \\frac{x^3}{6} + \\frac{x^5}{120} - \\cdots\\right) - x}{x^3} = \\lim\\left(-\\frac16 + \\frac{x^2}{120} - \\cdots\\right) = -\\frac16$$ Often faster and safer than L\'Hôpital three times.'),
                   ('Integrals', 'Functions like $e^{-x^2}$, $\\sin(x^2)$, $\\frac{\\sin x}{x}$ have no elementary antiderivative, but their series integrate easily: $$\\int_0^1 e^{-x^2}dx = \\int_0^1\\left(1 - x^2 + \\frac{x^4}{2} - \\cdots\\right)dx = 1 - \\frac13 + \\frac{1}{10} - \\cdots$$'),
                   ('Accuracy', 'If the resulting series alternates, the alternating series error bound tells you how many terms you need.')],
                  ['Not keeping enough terms (you need the first term that survives after canceling).', 'Forgetting to substitute into every power: $e^{-x^2}$ has $(-x^2)^n$.'],
                  'Expand, cancel, divide, then let $x \\to 0$.\nIntegrate series term by term.')


# ---------------------------------------------------------------- 13 recognize a known series
def g_recognize(r, tier):
    k = rnd(r, 2, 5)
    if tier == 1:
        opts = [('\\frac{%d^n}{n!}' % k, 0, sp.exp(k), '$\\sum\\frac{x^n}{n!} = e^x$ with $x = %d$' % k),
                ('\\frac{(-1)^n}{n!}', 0, sp.exp(-1), '$\\sum\\frac{x^n}{n!} = e^x$ with $x = -1$'),
                ('\\frac{1}{%d^n}' % k, 0, sp.Rational(k, k - 1), '$\\sum x^n = \\frac{1}{1-x}$ with $x = \\frac{1}{%d}$' % k),
                ('\\frac{(-1)^{n+1}}{n\\,%d^n}' % k, 1, sp.log(1 + sp.Rational(1, k)), '$\\sum_{n\\ge1}\\frac{(-1)^{n+1}x^n}{n} = \\ln(1+x)$ with $x = \\frac{1}{%d}$' % k),
                ('\\frac{(-1)^n}{2n+1}', 0, sp.pi / 4, '$\\arctan x = \\sum\\frac{(-1)^nx^{2n+1}}{2n+1}$ with $x = 1$: $\\arctan 1$'),
                ('\\frac{(-1)^{n+1}}{n}', 1, sp.log(2), '$\\ln(1 + x)$ with $x = 1$')]
    else:
        opts = [('\\frac{(-1)^n\\pi^{2n+1}}{%d^{2n+1}(2n+1)!}' % k, 0, sp.sin(sp.pi / k), 'this is $\\sin x$ with $x = \\frac{\\pi}{%d}$' % k),
                ('\\frac{(-1)^n\\pi^{2n}}{%d^{2n}(2n)!}' % k, 0, sp.cos(sp.pi / k), 'this is $\\cos x$ with $x = \\frac{\\pi}{%d}$' % k),
                ('\\frac{%d^n}{(n+1)!}' % k, 0, (sp.exp(k) - 1) / k, 'multiply by $%d$: $\\sum\\frac{%d^{n+1}}{(n+1)!} = e^{%d} - 1$, so the sum is $\\frac{e^{%d} - 1}{%d}$' % (k, k, k, k, k)),
                ('\\frac{(\\ln %d)^n}{n!}' % k, 0, k, '$e^x$ with $x = \\ln %d$ gives $e^{\\ln %d} = %d$' % (k, k, k)),
                ('\\frac{(-1)^n}{(2n+1)\\,%d^{2n+1}}' % k, 0, sp.atan(sp.Rational(1, k)), '$\\arctan x$ with $x = \\frac{1}{%d}$' % k),
                ('\\frac{%d^n}{n!}' % k, 1, sp.exp(k) - 1, '$e^{%d}$ minus the missing $n = 0$ term, which is 1' % k)]
    tx, st, val, why = r.choice(opts)
    val = sp.sympify(val)
    disp = {sp.sin(sp.pi / k): '\\sin\\frac{\\pi}{%d}' % k, sp.cos(sp.pi / k): '\\cos\\frac{\\pi}{%d}' % k}.get(val, L(val))
    if not val.is_Rational:
        disp += ' \\approx ' + num_str(float(val), 6)
    q = 'Find the exact sum of %s.' % S(tx, st)
    sol = 'Match it to a known series: %s. $$\\text{Sum} = %s$$' % (why, disp)
    return P(tier, 'recognize', q, NUM(val, tol=1e-6, show='$' + disp + '$'), sol)


L_RECOGNIZE = lesson('Many numerical series are secretly a known power series evaluated at a specific $x$. Spotting the pattern gives you the exact sum.',
                     [('What to look for', '- $n!$ in the denominator: $e^x$.\n- $(2n+1)!$ with alternating signs: $\\sin x$. $(2n)!$: $\\cos x$.\n- Just $x^n$: geometric.\n- $\\frac{1}{n}$ with alternating signs: $\\ln(1+x)$.\n- $\\frac{1}{2n+1}$ with alternating signs: $\\arctan x$.'),
                      ('Then', 'Figure out what $x$ must be (look at the base of the $n$th power), and check the starting index. If the series starts later than the known one, subtract the missing terms.'),
                      ('Example', '$$\\sum_{n=0}^\\infty\\frac{(-1)^n\\pi^{2n}}{4^n(2n)!} = \\sum\\frac{(-1)^n(\\pi/2)^{2n}}{(2n)!} = \\cos\\frac\\pi2 = 0$$')],
                     ['Ignoring a different starting index.', 'Mixing up $\\sin$ and $\\cos$ by the factorial.'],
                     'Match the shape, solve for $x$, plug in.\nAdjust for missing terms.')


SKILLS = {
    'radius-of-convergence': (L_RADIUS, g_radius),
    'interval-of-convergence-with-endpoint-checks': (L_INTERVAL, g_interval),
    'represent-functions-as-power-series': (L_REP, g_rep),
    'differentiate-and-integrate-power-series': (L_DIFFINT, g_diffint),
    'taylor-polynomials': (L_TAYLOR, g_taylor),
    'maclaurin-series-of-ex-sin-x-cos-x-1-1x-ln-1-x-a': (L_MAC, g_maclaurin),
    'build-new-series-by-substitution-and-multiplicat': (L_BUILD, g_build),
    'taylor-series-centered-at-a-0': (L_TAYLOR_A, g_taylor_a),
    'lagrange-error-bound': (L_LAGRANGE, g_lagrange),
    'taylor-s-inequality-and-convergence-to-the-funct': (L_TINEQ, g_tineq),
    'binomial-series': (L_BINOM, g_binom),
    'use-series-to-evaluate-limits-and-integrals': (L_USELIM, g_uselim),
    'sum-a-series-by-recognizing-a-known-function': (L_RECOGNIZE, g_recognize),
}
