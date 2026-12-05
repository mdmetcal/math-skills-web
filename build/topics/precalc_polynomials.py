"""Precalculus · Polynomial functions & theorems."""
import sympy as sp
from framework import *

TOPIC = 'poly-functions'
R = sp.Rational
I = sp.I


# ------------------------------------------------------------------ helpers
import collections
_CTR = collections.Counter()


def kind_of(tier, kinds, site):
    """Round-robin over kinds (per call site and tier) so every problem type gets drawn."""
    _CTR[(site, tier)] += 1
    return kinds[_CTR[(site, tier)] % len(kinds)]

def pexpr(cs):
    """Descending coefficient list -> sympy polynomial."""
    n = len(cs) - 1
    return sp.expand(sum(sp.nsimplify(c) * x ** (n - i) for i, c in enumerate(cs)))


def coeffs(f):
    return [sp.nsimplify(c) for c in sp.Poly(sp.expand(f), x).all_coeffs()]


def dpoly(f, var='x'):
    """LaTeX of a polynomial in descending powers (f: sympy expr or coefficient list)."""
    cs = f if isinstance(f, (list, tuple)) else coeffs(f)
    n = len(cs) - 1
    out = ''
    for i, c in enumerate(cs):
        c = sp.nsimplify(c)
        k = n - i
        if c == 0:
            continue
        mon = '' if k == 0 else var if k == 1 else '%s^{%d}' % (var, k)
        neg = c < 0
        ac = -c if neg else c
        body = L(ac) if k == 0 else (mon if ac == 1 else L(ac) + mon)
        out += ((' - ' if neg else ' + ') + body) if out else (('-' if neg else '') + body)
    return out or '0'


def lin(r):
    """'x - 3', 'x + 3' or 'x' for the factor with zero r."""
    r = sp.nsimplify(r)
    if r == 0:
        return 'x'
    return 'x - %s' % L(r) if r > 0 else 'x + %s' % L(-r)


def fac(a, roots):
    """LaTeX of a * prod (x - r)^m, roots = [(r, m), ...]."""
    a = sp.nsimplify(a)
    lead = '' if a == 1 else '-' if a == -1 else L(a)
    parts = []
    for r, m in roots:
        b = lin(r)
        if b == 'x':
            parts.insert(0, 'x' if m == 1 else 'x^{%d}' % m)
        else:
            parts.append('(%s)' % b + ('' if m == 1 else '^{%d}' % m))
    return lead + ''.join(parts)


def fexpr(a, roots):
    return a * sp.Mul(*[(x - r) ** m for r, m in roots])


def kpoly(cs, at=None):
    """LaTeX of a descending polynomial whose coefficients may include the symbol k.
    With at=c, writes it with x replaced by (c), e.g. '(2)^{3} + k(2)^{2} - 5'."""
    n = len(cs) - 1
    out = ''
    for i, c in enumerate(cs):
        k = n - i
        if c == 0:
            continue
        X = 'x' if at is None else '(%s)' % L(at)
        mon = '' if k == 0 else X if k == 1 else '%s^{%d}' % (X, k)
        if isinstance(c, sp.Symbol):
            neg, body = False, L(c) + mon
        else:
            c = sp.nsimplify(c)
            neg = c < 0
            ac = -c if neg else c
            body = L(ac) if k == 0 else (mon if ac == 1 else L(ac) + mon)
        out += ((' - ' if neg else ' + ') + body) if out else (('-' if neg else '') + body)
    return out


def sgnword(v):
    return 'positive' if v > 0 else 'negative'


def synth(c, cs):
    """Synthetic division of descending coeffs cs by (x - c). Returns (table, quotient coeffs, remainder)."""
    c = sp.nsimplify(c)
    cs = [sp.nsimplify(v) for v in cs]
    bottom = [cs[0]]
    mids = ['']
    for v in cs[1:]:
        m = c * bottom[-1]
        mids.append(m)
        bottom.append(v + m)
    q, rem = bottom[:-1], bottom[-1]
    assert sp.expand(pexpr(cs) - (x - c) * pexpr(q) - rem) == 0 if q else True
    cell = lambda v: '$%s$' % L(v) if v != '' else ''
    rows = ['| $%s$ | %s |' % (L(c), ' | '.join(cell(v) for v in cs)),
            '|---|%s|' % '|'.join(['---'] * len(cs)),
            '| | %s |' % ' | '.join(cell(v) for v in mids),
            '| | %s |' % ' | '.join(cell(v) for v in bottom)]
    return '\n' + '\n'.join(rows) + '\n', q, rem


def poly_graph(f, zeros, alt):
    """Graph of f over a window around its zeros (zeros all integers)."""
    lo, hi = min(zeros) - 2, max(zeros) + 2
    lo, hi = min(lo, -2), max(hi, 2)
    return GRAPH((lo, hi), (-10, 10), curves=[(f, lo, hi)], dots=[(z, 0) for z in zeros], grid=1, ticks=2, alt=alt, samples=240)


def fit_scale(f0, zeros):
    """Largest a in {1, 1/2, 1/4, ...} so |a f0| stays under 8 between the zeros (and a bit past them)."""
    lo, hi = min(zeros) - 0.6, max(zeros) + 0.6
    fn = sp.lambdify(x, f0, 'math')
    mx = max(abs(fn(lo + (hi - lo) * i / 200)) for i in range(201))
    a = R(1)
    while mx * a > 8:
        a /= 2
    if mx * a < 1.2:
        return None
    return a


EB = ['Falls on the left and rises on the right: $f(x) \\to -\\infty$ as $x \\to -\\infty$, and $f(x) \\to \\infty$ as $x \\to \\infty$',
      'Rises on the left and falls on the right: $f(x) \\to \\infty$ as $x \\to -\\infty$, and $f(x) \\to -\\infty$ as $x \\to \\infty$',
      'Rises on both sides: $f(x) \\to \\infty$ as $x \\to -\\infty$ and as $x \\to \\infty$',
      'Falls on both sides: $f(x) \\to -\\infty$ as $x \\to -\\infty$ and as $x \\to \\infty$']


def eb_index(f):
    right = sp.limit(f, x, sp.oo)
    left = sp.limit(f, x, -sp.oo)
    assert right in (sp.oo, -sp.oo) and left in (sp.oo, -sp.oo)
    return {(-sp.oo, sp.oo): 0, (sp.oo, -sp.oo): 1, (sp.oo, sp.oo): 2, (-sp.oo, -sp.oo): 3}[(left, right)]


def eb_reason(n, a):
    even = n % 2 == 0
    if even:
        return 'Degree $%d$ is **even**, so both ends point the same way. The leading coefficient $%s$ is %s, so both ends go %s.' % (n, L(a), sgnword(a), 'up' if a > 0 else 'down')
    return 'Degree $%d$ is **odd**, so the ends point opposite ways. The leading coefficient $%s$ is %s, so the right end goes %s and the left end goes %s.' % (n, L(a), sgnword(a), 'up' if a > 0 else 'down', 'down' if a > 0 else 'up')


def shuffled_terms(r, cs):
    n = len(cs) - 1
    terms = [(c, n - i) for i, c in enumerate(cs) if c != 0]
    r.shuffle(terms)
    out = ''
    for c, k in terms:
        mon = '' if k == 0 else 'x' if k == 1 else 'x^{%d}' % k
        neg = c < 0
        ac = -c if neg else c
        body = L(ac) if k == 0 else (mon if ac == 1 else L(ac) + mon)
        out += ((' - ' if neg else ' + ') + body) if out else (('-' if neg else '') + body)
    return out


# ------------------------------------------------------------------ 1. end behavior
def g_end(r, tier):
    if tier == 1:
        n = r.randint(2, 6)
        a = rnd(r, -5, 5, (0,))
        cs = [a] + [0] * n
        for k in r.sample(range(1, n + 1), min(n, r.randint(2, 3))):
            cs[k] = rnd(r, -9, 9, (0,))
        f = pexpr(cs)
        shown = shuffled_terms(r, cs)
        kind = kind_of(tier, ['choice', 'choice', 'lim'], 153)
        if kind == 'choice':
            q = 'Describe the end behavior of $f(x) = %s$.' % shown
            idx = eb_index(f)
            sol = 'Only the leading term matters far from the origin, because the highest power grows fastest. The leading term is $%s$.\n%s\nSo: %s.' % (L(a * x ** n), eb_reason(n, a), EB[idx][0].lower() + EB[idx][1:])
            return P(1, 'eb-std', q, CHOICE(EB, idx), sol)
        side = r.choice([1, -1])
        val = sp.limit(f, x, side * sp.oo)
        opts = ['$\\infty$', '$-\\infty$', '$0$', '$%s$' % L(a)]
        q = 'Let $f(x) = %s$. Find $\\displaystyle\\lim_{x \\to %s} f(x)$.' % (shown, '\\infty' if side > 0 else '-\\infty')
        sign = a * (side ** n)
        sol = 'The leading term $%s$ wins as $x \\to %s$. Plug in a huge %s number: $x^{%d}$ is %s, and multiplying by $%s$ makes the whole term %s. So $f(x) \\to %s$.' % (
            L(a * x ** n), '\\infty' if side > 0 else '-\\infty', 'positive' if side > 0 else 'negative', n,
            'positive' if (side > 0 or n % 2 == 0) else 'negative', L(a), sgnword(sign), '\\infty' if val == sp.oo else '-\\infty')
        return P(1, 'eb-lim', q, CHOICE(opts, 0 if val == sp.oo else 1), sol)
    kind = kind_of(tier, ['fac', 'graph', 'lead', 'graph'], 168)
    if kind in ('fac', 'lead'):
        pieces = []
        a = r.choice([1, -1, 2, -2, 3, -3])
        nf = r.randint(2, 4)
        for _ in range(nf):
            t = r.choice(['x-r', 'r-x', 'bx+c', 'x2'])
            m = r.choice([1, 1, 2, 3])
            if t == 'x-r':
                e = x - rnd(r, -5, 5, (0,))
            elif t == 'r-x':
                e = rnd(r, 1, 6) - x
            elif t == 'bx+c':
                e = rnd(r, 2, 3) * x + rnd(r, -5, 5, (0,))
            else:
                e = x ** 2 + rnd(r, 1, 6)
            if any(sp.expand(e - e2) == 0 or sp.expand(e + e2) == 0 for e2, _ in pieces):
                continue
            pieces.append((e, m))
        if len(pieces) < 2:
            return None
        f = a * sp.Mul(*[e ** m for e, m in pieces])
        n = sp.degree(f, x)
        lc = sp.Poly(sp.expand(f), x).LC()
        lead_parts = []
        for e, m in pieces:
            le = sp.Poly(e, x).LC()
            de = sp.degree(e, x)
            lead_parts.append('$(%s)^{%d}$' % (L(le * x ** de), m) if m > 1 else '$%s$' % L(le * x ** de))
        shown = (L(a) if a not in (1, -1) else ('-' if a == -1 else '')) + ''.join('\\left(%s\\right)' % L(e) + ('^{%d}' % m if m > 1 else '') for e, m in pieces)
        work = 'Multiply the leading term of each factor: %s%s. That gives $%s$, so the degree is $%d$ and the leading coefficient is $%s$.' % (
            '$%s$ times ' % L(a) if a != 1 else '', ' times '.join(lead_parts), L(lc * x ** n), n, L(lc))
        if kind == 'lead':
            q = 'Find the leading coefficient of $f(x) = %s$ (without multiplying everything out).' % shown
            return P(2, 'eb-lead', q, NUM(lc), 'The leading term of a product is the product of the leading terms. ' + work)
        idx = eb_index(f)
        q = 'Describe the end behavior of $f(x) = %s$.' % shown
        sol = 'You don\'t need to expand. ' + work + '\n' + eb_reason(n, lc) + '\nSo: %s.' % (EB[idx][0].lower() + EB[idx][1:])
        return P(2, 'eb-fac', q, CHOICE(EB, idx), sol)
    zs = sorted(r.sample(range(-4, 5), r.randint(2, 4)))
    roots = [(z, r.choice([1, 1, 2])) for z in zs]
    s = r.choice([1, -1])
    f0 = fexpr(s, roots)
    a = fit_scale(f0, zs)
    if a is None:
        return None
    f = a * f0
    n = sp.degree(f, x)
    lc = sp.Poly(sp.expand(f), x).LC()
    opts = ['Even degree, positive leading coefficient', 'Even degree, negative leading coefficient', 'Odd degree, positive leading coefficient', 'Odd degree, negative leading coefficient']
    idx = (0 if n % 2 == 0 else 2) + (0 if lc > 0 else 1)
    q = 'The graph of a polynomial $f$ is shown. What must be true about its degree and leading coefficient?' + poly_graph(f, zs, 'graph of a polynomial')
    left, right = sp.limit(f, x, -sp.oo), sp.limit(f, x, sp.oo)
    sol = 'Look only at the two ends of the graph. The left end goes %s and the right end goes %s.\n- %s\n- The right end goes %s, which means the leading coefficient is %s.\nSo: %s. (This graph is $y = %s$, degree $%d$.)' % (
        'up' if left == sp.oo else 'down', 'up' if right == sp.oo else 'down',
        'Both ends point the same way, so the degree is even.' if n % 2 == 0 else 'The ends point opposite ways, so the degree is odd.',
        'up' if right == sp.oo else 'down', sgnword(lc), opts[idx][0].lower() + opts[idx][1:], fac(a * s, roots), n)
    return P(2, 'eb-graph', q, CHOICE(opts, idx), sol)


L_END = lesson(
    'End behavior is what a graph does at the far left and far right edges. For a polynomial it only depends on one term: the one with the highest power.',
    [('Why only the leading term matters', 'Take $f(x) = 2x^3 - 50x^2 + 7$. At $x = 1000$ the first term is $2{,}000{,}000{,}000$ and the second is only $-50{,}000{,}000$. The biggest power always wins in the long run, so far from the origin $f$ behaves like $2x^3$.'),
     ('The four cases', 'Look at the degree $n$ and the sign of the leading coefficient $a$.\n| | $a > 0$ | $a < 0$ |\n|---|---|---|\n| $n$ even | up on both sides | down on both sides |\n| $n$ odd | down left, up right | up left, down right |\nEven degree acts like $x^2$ (both ends together). Odd degree acts like $x^3$ (ends split). A negative $a$ flips the picture upside down.' + GRAPH((-3, 3), (-6, 6), curves=[(x ** 2, -2.4, 2.4), (x ** 3 / 2, -2.3, 2.3)], labels=[(-2.9, 5.2, 'y = x^2'), (1.1, -4.5, 'y = x^3/2')], alt='x^2 rises on both sides; x^3/2 falls on the left and rises on the right')),
     ('Worked example', '$f(x) = 4 + 3x^2 - 2x^5$. Don\'t be fooled by the order: the leading term is $-2x^5$.\n1. Degree $5$ is odd, so the ends go opposite ways.\n2. $a = -2$ is negative, so the right end goes down.\n3. Answer: rises on the left, falls on the right. In limit notation, $f(x) \\to \\infty$ as $x \\to -\\infty$ and $f(x) \\to -\\infty$ as $x \\to \\infty$.'),
     ('Factored form', 'You don\'t have to expand. Multiply the leading term of each factor. For $f(x) = -(x - 1)^2(2x + 3)$: $-1 \\cdot x^2 \\cdot 2x = -2x^3$. Degree 3, leading coefficient $-2$.')],
    ['Using the first term written instead of the highest power.', 'Forgetting a negative inside a factor like $(4 - x)$: its leading term is $-x$.', 'Adding exponents wrong in factored form: $(x - 1)^2(x + 2)^3$ has degree $5$, not $6$.'],
    'Leading term $ax^n$ decides everything.\nEven $n$: ends match. Odd $n$: ends split.\n$a > 0$: right end up. $a < 0$: right end down.')


# ------------------------------------------------------------------ 2. zeros and multiplicity
BEH = ['It crosses the $x$-axis', 'It touches the $x$-axis and turns around', 'It crosses the $x$-axis, flattening out as it passes through']


def beh_index(m):
    return 0 if m == 1 else 1 if m % 2 == 0 else 2


def beh_why(m):
    if m == 1:
        return 'Multiplicity $1$ is odd, so the sign of $f$ changes there and the graph crosses, like a line does.'
    if m % 2 == 0:
        return 'Multiplicity $%d$ is even, so the factor is never negative near that zero; the sign of $f$ doesn\'t change and the graph bounces off the axis, like $x^2$.' % m
    return 'Multiplicity $%d$ is odd, so the sign changes and the graph crosses. Because it\'s bigger than 1, it flattens out as it crosses, like $x^3$.' % m


def g_mult(r, tier):
    if tier == 1:
        zs = r.sample(range(-6, 7), r.randint(2, 3))
        roots = [(z, r.choice([1, 2, 3, 4])) for z in zs]
        a = r.choice([1, -1, 2, -3, 3, R(1, 2)])
        f = fac(a, roots)
        z, m = r.choice(roots)
        if kind_of(tier, [True, False], 257):
            q = 'For $f(x) = %s$, what is the multiplicity of the zero $x = %d$?' % (f, z)
            sol = 'The zero $x = %d$ comes from the factor $%s$. Its exponent is $%d$, so the multiplicity is $%d$.' % (z, fac(1, [(z, m)]), m, m)
            if m == 1:
                sol += ' (No exponent written means an exponent of $1$.)'
            return P(1, 'zm-mult', q, NUM(m), sol)
        q = 'Let $f(x) = %s$. What does the graph of $f$ do at $x = %d$?' % (f, z)
        sol = 'Find the exponent on the factor for $x = %d$: it\'s $%d$. %s' % (z, m, beh_why(m))
        return P(1, 'zm-behave', q, CHOICE(BEH, beh_index(m)), sol)
    kind = kind_of(tier, ['hidden', 'hidden', 'count'], 266)
    if kind == 'hidden':
        c = rnd(r, 1, 5)
        d = rnd(r, -5, 5, (0, c, -c))
        blocks = [
            (x ** 2 - c ** 2, '$%s = (x - %d)(x + %d)$' % (L(x ** 2 - c ** 2), c, c)),
            (x ** 2 - 2 * c * x + c ** 2, '$%s = (x - %d)^2$' % (dpoly(x ** 2 - 2 * c * x + c ** 2), c)),
            (x ** 2 + 2 * c * x + c ** 2, '$%s = (x + %d)^2$' % (dpoly(x ** 2 + 2 * c * x + c ** 2), c)),
            (x ** 3 - c ** 2 * x, '$%s = x(x - %d)(x + %d)$' % (dpoly(x ** 3 - c ** 2 * x), c, c)),
        ]
        b1, b2 = r.sample(blocks, 2)
        m3 = r.choice([1, 2, 3])
        oroot = r.choice([d, 0, c, -c])
        other = (x - oroot) ** m3
        f = b1[0] * b2[0] * other
        rts = sp.roots(sp.Poly(sp.expand(f), x))
        z = r.choice(sorted(rts))
        m = rts[z]
        shown = '%s\\left(%s\\right)\\left(%s\\right)' % (fac(1, [(oroot, m3)]), dpoly(b1[0]), dpoly(b2[0]))
        q = 'Let $f(x) = %s$. What is the multiplicity of the zero $x = %s$?' % (shown, L(z))
        full = fac(1, sorted(rts.items()))
        sol = 'Factor each piece first, because a zero can hide in more than one factor.\n- %s\n- %s\nAll together, $f(x) = %s$.\nThe factor for $x = %s$ appears with total exponent $%d$, so the multiplicity is $%d$.' % (b1[1], b2[1], full, L(z), m, m)
        assert sp.expand(fexpr(1, sorted(rts.items())) - f) == 0
        return P(2, 'zm-hidden', q, NUM(m), sol)
    zs = r.sample(range(-6, 7), r.randint(3, 4))
    roots = [(z, r.choice([1, 2, 3, 4])) for z in zs]
    k = rnd(r, 1, 9)
    a = r.choice([1, -1, 2])
    f = fac(a, roots) + '(x^{2} + %d)' % k
    cross = sum(1 for z, m in roots if m % 2 == 1)
    q = 'At how many points does the graph of $f(x) = %s$ cross (not just touch) the $x$-axis?' % f
    lines = ['- $x = %d$: multiplicity $%d$, %s' % (z, m, 'odd, so it crosses.' if m % 2 else 'even, so it only touches.') for z, m in sorted(roots)]
    sol = 'The graph crosses at zeros with **odd** multiplicity and bounces at zeros with even multiplicity.\n' + '\n'.join(lines) + '\n- $x^2 + %d$ is always positive, so it adds no $x$-intercepts.\nIt crosses at $%d$ point%s.' % (k, cross, '' if cross == 1 else 's')
    return P(2, 'zm-count', q, NUM(cross), sol)


L_MULT = lesson(
    'A zero of a polynomial is an $x$ where $f(x) = 0$: an $x$-intercept of the graph. Multiplicity counts how many times its factor shows up, and it tells you what the graph does there.',
    [('Reading zeros from factors', 'If $f(x) = (x - 2)^3(x + 1)$, set each factor to zero: $x = 2$ and $x = -1$.\nThe exponent on a factor is the multiplicity of that zero. Here $x = 2$ has multiplicity $3$ and $x = -1$ has multiplicity $1$.\nWatch the sign: $(x + 1)$ gives the zero $-1$, not $1$.'),
     ('What multiplicity does to the graph', '- **Odd** multiplicity (1, 3, 5, ...): the graph **crosses** the axis. With multiplicity 1 it goes straight through; with 3 or more it flattens out like $x^3$ while crossing.\n- **Even** multiplicity (2, 4, ...): the graph **touches** the axis and turns around, like $x^2$.\nWhy: near $x = 2$, $(x - 2)^2$ is positive on both sides, so $f$ keeps its sign. $(x - 2)^3$ changes sign, so $f$ does too.' + GRAPH((-3, 4), (-6, 6), curves=[(R(1, 2) * (x - 2) ** 2 * (x + 1), -2.3, 3.6)], dots=[(-1, 0), (2, 0)], labels=[(-1.4, 0.6, '-1'), (2.1, 0.7, '2 (touches)')], alt='graph of (1/2)(x - 2)^2 (x + 1): crosses at -1, touches at 2')),
     ('Worked example', '$f(x) = x^2(x - 4)(x + 3)^3$.\n- $x = 0$, multiplicity 2: touches.\n- $x = 4$, multiplicity 1: crosses.\n- $x = -3$, multiplicity 3: crosses with a flattening.\nThe multiplicities add up to the degree: $2 + 1 + 3 = 6$.'),
     ('Hidden repeats', 'Factor everything first. In $(x^2 - 9)(x - 3)$, the first piece is $(x - 3)(x + 3)$, so $x = 3$ actually has multiplicity $2$. A factor like $x^2 + 4$ has no real zeros at all.')],
    ['Reading the zero of $(x + 5)$ as $5$. It\'s $-5$.', 'Reporting multiplicity before factoring a piece like $x^2 - 6x + 9 = (x - 3)^2$.', 'Thinking every zero is a crossing point. Even multiplicity bounces.'],
    'Zero of $(x - c)^m$: $x = c$, multiplicity $m$.\nOdd $m$: crosses. Even $m$: touches and turns.\n$m \\ge 3$: flattens at the axis.')


# ------------------------------------------------------------------ 3. graph polynomial functions
def g_graph(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['yint', 'turn', 'match', 'match'], 315)
        if kind == 'yint':
            zs = r.sample(range(-5, 6), r.randint(2, 3))
            roots = [(z, r.choice([1, 1, 2])) for z in zs]
            a = r.choice([1, -1, 2, -2, R(1, 2)])
            f = fexpr(a, roots)
            y0 = f.subs(x, 0)
            q = 'Find the $y$-intercept of $f(x) = %s$.' % fac(a, roots)
            prod = ' \\cdot '.join('(%s)' % L(-z) + ('^{%d}' % m if m > 1 else '') for z, m in roots)
            sol = 'The $y$-intercept is $f(0)$. Replace every $x$ with $0$: $$f(0) = %s%s = %s$$' % (L(a) + ' \\cdot ' if a != 1 else '', prod, L(y0))
            return P(1, 'gp-yint', q, NUM(y0), sol)
        if kind == 'turn':
            n = r.randint(3, 7)
            cs = [rnd(r, -4, 4, (0,))] + [rnd(r, -6, 6) for _ in range(n)]
            if cs[-1] == 0:
                cs[-1] = 1
            what = kind_of(tier, ['turn', 'zeros'], 331)
            q = 'What is the greatest number of %s the graph of $f(x) = %s$ could have?' % ('turning points' if what == 'turn' else '$x$-intercepts', dpoly(cs))
            if what == 'turn':
                sol = 'A polynomial of degree $n$ has at most $n - 1$ turning points (the places where it switches between rising and falling). Degree here is $%d$, so at most $%d$.' % (n, n - 1)
                return P(1, 'gp-count', q, NUM(n - 1), sol)
            sol = 'A polynomial of degree $n$ has at most $n$ real zeros, so at most $n$ $x$-intercepts. Degree here is $%d$, so at most $%d$.' % (n, n)
            return P(1, 'gp-count', q, NUM(n), sol)
        zs = sorted(r.sample(range(-4, 5), 3))
        s = r.choice([1, -1])
        roots = [(z, 1) for z in zs]
        f0 = fexpr(s, roots)
        a = fit_scale(f0, zs)
        if a is None:
            return None
        cands = [(a * s, roots), (-a * s, roots), (a * s, [(-z, 1) for z in zs]), (-a * s, [(-z, 1) for z in zs])]
        texs = ['$y = %s$' % fac(c, rr) for c, rr in cands]
        if len(set(texs)) < 4:
            return None
        order = list(range(4)); r.shuffle(order)
        q = 'Which equation matches the graph?' + poly_graph(a * f0, zs, 'cubic with three x-intercepts')
        lt = sp.limit(a * f0, x, sp.oo)
        sol = '1. **Zeros**: the graph crosses at $x = %s$, so the factors are %s.\n2. **End behavior**: the right end goes %s, so the leading coefficient is %s.\nThat gives $y = %s$.' % (
            ', '.join(str(z) for z in zs), ', '.join('$%s$' % fac(1, [(z, 1)]) for z in zs), 'up' if lt == sp.oo else 'down', sgnword(a * s), fac(a * s, roots))
        return P(1, 'gp-match', q, CHOICE([texs[i] for i in order], order.index(0)), sol)
    kind = kind_of(tier, ['match2', 'match2', 'sign'], 355)
    if kind == 'match2':
        zs = sorted(r.sample(range(-4, 5), r.randint(2, 3)))
        ms = [r.choice([1, 2, 2, 3]) for _ in zs]
        if all(m == 1 for m in ms) or sum(ms) > 6:
            return None
        s = r.choice([1, -1])
        roots = list(zip(zs, ms))
        f0 = fexpr(s, roots)
        a = fit_scale(f0, zs)
        if a is None:
            return None
        i = next(j for j, m in enumerate(ms) if m > 1)
        swap = 1 if ms[i] % 2 == 0 else 2
        wrong_m = [(z, swap if j == i else m) for j, (z, m) in enumerate(roots)]
        cands = [(a * s, roots), (-a * s, roots), (a * s, wrong_m), (a * s, [(-z, m) for z, m in roots])]
        texs = ['$y = %s$' % fac(c, rr) for c, rr in cands]
        if len(set(texs)) < 4:
            return None
        order = list(range(4)); r.shuffle(order)
        lt = sp.limit(a * f0, x, sp.oo)
        lines = ['- $x = %d$: %s' % (z, 'crosses straight through, so multiplicity 1.' if m == 1 else 'touches and turns, so even multiplicity (2).' if m % 2 == 0 else 'crosses while flattening, so odd multiplicity of at least 3.') for z, m in roots]
        q = 'Which equation matches the graph?' + poly_graph(a * f0, zs, 'polynomial graph')
        sol = 'Read the behavior at each $x$-intercept:\n' + '\n'.join(lines) + '\nThe right end goes %s, so the leading coefficient is %s. That gives $y = %s$.' % ('up' if lt == sp.oo else 'down', sgnword(a * s), fac(a * s, roots))
        return P(2, 'gp-match2', q, CHOICE([texs[i] for i in order], order.index(0)), sol)
    zs = sorted(r.sample(range(-6, 7), r.randint(3, 4)))
    roots = [(z, r.choice([1, 1, 2, 3])) for z in zs]
    a = r.choice([1, -1, 2, -2])
    f = fexpr(a, roots)
    j = r.randint(0, len(zs) - 2)
    p, q_ = zs[j], zs[j + 1]
    if q_ - p < 2:
        return None
    mid = p + 1
    v = f.subs(x, mid)
    q = 'Let $f(x) = %s$. Is $f(x)$ positive or negative on the interval $(%d, %d)$?' % (fac(a, roots), p, q_)
    sol = 'The zeros split the number line into intervals, and $f$ keeps one sign on each interval. Pick a test point inside: $x = %s$. $$f(%s) = %s$$ That\'s %s, so $f(x)$ is **%s** on all of $(%d, %d)$.' % (
        L(mid), L(mid), L(v), sgnword(v), sgnword(v), p, q_)
    return P(2, 'gp-sign', q, CHOICE(['Positive', 'Negative'], 0 if v > 0 else 1), sol)


L_GRAPH = lesson(
    'To sketch a polynomial you don\'t need a table of a hundred points. Four facts give you the whole shape: end behavior, the zeros, what happens at each zero, and the $y$-intercept.',
    [('The method', '1. **End behavior** from the leading term (degree and sign).\n2. **Zeros** from the factors: those are the $x$-intercepts.\n3. **Multiplicity** at each zero: odd crosses, even touches.\n4. **$y$-intercept**: plug in $x = 0$.\n5. Connect the dots smoothly, left to right. A degree $n$ graph has at most $n - 1$ turning points.'),
     ('Worked example', '$f(x) = -(x + 2)(x - 1)^2$.\n1. Leading term $-x^3$: rises on the left, falls on the right.\n2. Zeros: $x = -2$ (mult 1) and $x = 1$ (mult 2).\n3. Crosses at $-2$, touches at $1$.\n4. $f(0) = -(2)(1) = -2$.\nStart high on the left, cross down through $-2$, dip to a low point, come back up to touch at $1$, then fall forever.' + GRAPH((-4, 3), (-6, 6), curves=[(-(x + 2) * (x - 1) ** 2, -3.3, 2.8)], dots=[(-2, 0), (1, 0), (0, -2)], labels=[(0.15, -2.6, '(0, -2)')], alt='graph of -(x + 2)(x - 1)^2')),
     ('Signs between zeros', 'Between two neighboring zeros, $f$ can\'t change sign (it would need another zero to do that). So one test point per interval tells you whether the graph is above or below the axis there.'),
     ('Matching a graph to an equation', 'Read the zeros off the axis (they give the factors), check crossing vs. touching (they give odd vs. even exponents), then check the right end (it gives the sign of the leading coefficient).')],
    ['Using the wrong sign in a factor: a zero at $-3$ means the factor $(x + 3)$.', 'Drawing a crossing at an even-multiplicity zero.', 'Drawing more turns than the degree allows.'],
    'Ends, zeros, multiplicity, $y$-intercept.\nOdd: cross. Even: bounce.\nAt most $n - 1$ turns.\nTest a point to get the sign between zeros.')


# ------------------------------------------------------------------ 4. synthetic division
def g_synth(r, tier):
    if tier == 1:
        c = rnd(r, -4, 4, (0,))
        qc = [rnd(r, 1, 3)] + [rnd(r, -6, 6) for _ in range(2)]
        rem = rnd(r, -9, 9)
        p = sp.expand((x - c) * pexpr(qc) + rem)
        cs = coeffs(p)
        if max(abs(v) for v in cs) > 30:
            return None
        tab, qq, rr = synth(c, cs)
        assert rr == rem and [sp.nsimplify(v) for v in qq] == qc
        what = kind_of(tier, ['quot', 'rem'], 418)
        q = 'Use synthetic division to divide $%s$ by $%s$. %s' % (dpoly(cs), lin(c), 'Enter the quotient.' if what == 'quot' else 'Enter the remainder.')
        sol = 'Divisor $%s$ means you use $%d$ in the box. Write the coefficients, bring down the first one, then repeat: multiply by $%d$, write it under the next coefficient, add.' % (lin(c), c, c) + tab + 'The last number, $%s$, is the remainder. The others are the quotient\'s coefficients, one degree lower than the original: $%s$.' % (L(rr), dpoly(qq))
        if what == 'quot':
            return P(1, 'sd-quot', q, EXPR(pexpr(qq), show=dpoly(qq)), sol)
        return P(1, 'sd-rem', q, NUM(rr), sol)
    kind = kind_of(tier, ['missing', 'missing', 'linear'], 424)
    if kind == 'missing':
        c = rnd(r, -3, 3, (0,))
        n = r.choice([4, 4, 5])
        cs = [rnd(r, 1, 2)] + [0] * n
        for k in r.sample(range(1, n + 1), 2):
            cs[k] = rnd(r, -7, 7, (0,))
        tab, qq, rr = synth(c, cs)
        if max(abs(v) for v in qq) > 40:
            return None
        q = 'Divide $%s$ by $%s$. Enter the quotient.' % (dpoly(cs), lin(c))
        sol = 'This polynomial skips some powers, so put a $0$ in for each missing term. The coefficients are $%s$. Use $%d$ in the box.' % (', '.join(L(v) for v in cs), c) + tab + 'Remainder $%s$. Quotient (degree $%d$): $$%s$$' % (L(rr), n - 1, dpoly(qq))
        return P(2, 'sd-missing', q, EXPR(pexpr(qq), show=dpoly(qq)), sol)
    b = r.choice([2, 3])
    k = rnd(r, -5, 5, (0,))
    if sp.gcd(b, k) != 1:
        return None
    qc = [rnd(r, 1, 3)] + [rnd(r, -5, 5) for _ in range(2)]
    rem = rnd(r, -6, 6)
    p = sp.expand((b * x - k) * pexpr(qc) + rem)
    cs = coeffs(p)
    root = R(k, b)
    tab, qq, rr = synth(root, cs)
    assert rr == rem
    big = [v * 1 for v in qq]
    assert [v / b for v in big] == qc
    q = 'Divide $%s$ by $%s$. Enter the quotient.' % (dpoly(cs), dpoly(b * x - k))
    sol = 'Synthetic division needs a divisor like $x - c$. Write $%s = %d\\left(%s\\right)$ and divide by $%s$ first, using $%s$ in the box.' % (dpoly(b * x - k), b, lin(root), lin(root), L(root)) + tab + 'That gives $%s$ with remainder $%s$. But we divided by $%s$, which is $%d$ times smaller than $%s$, so divide that quotient by $%d$: $$%s$$ (The remainder stays $%s$.)' % (
        dpoly(qq), L(rr), lin(root), b, dpoly(b * x - k), b, dpoly(qc), L(rem))
    return P(2, 'sd-linear', q, EXPR(pexpr(qc), show=dpoly(qc)), sol)


L_SYNTH = lesson(
    'Synthetic division is a fast shortcut for dividing a polynomial by $x - c$. It uses only the coefficients, so there\'s much less writing than long division.',
    [('The steps', '1. Put $c$ in the box. For $x - 3$ use $3$; for $x + 3$ use $-3$.\n2. Write the coefficients in order from the highest power down. Put $0$ for any missing power.\n3. Bring the first coefficient straight down.\n4. Multiply it by $c$, write the result under the next coefficient, and add.\n5. Repeat to the end. The last number is the **remainder**; the rest are the **quotient**, one degree lower.'),
     ('Worked example', 'Divide $2x^3 - 3x^2 - 5x + 7$ by $x - 2$.\n| $2$ | $2$ | $-3$ | $-5$ | $7$ |\n|---|---|---|---|---|\n| | | $4$ | $2$ | $-6$ |\n| | $2$ | $1$ | $-3$ | $1$ |\nBring down $2$. $2 \\cdot 2 = 4$, $-3 + 4 = 1$. $1 \\cdot 2 = 2$, $-5 + 2 = -3$. $-3 \\cdot 2 = -6$, $7 - 6 = 1$.\nQuotient $2x^2 + x - 3$, remainder $1$. So $$\\frac{2x^3 - 3x^2 - 5x + 7}{x - 2} = 2x^2 + x - 3 + \\frac{1}{x - 2}$$'),
     ('Missing terms', 'For $x^4 - 5x^2 + 4$, the coefficients are $1, 0, -5, 0, 4$. Skip the zeros and every column after that is off by one.'),
     ('Dividing by ax - b', 'For $2x - 1$, factor it as $2\\left(x - \\frac12\\right)$. Use $\\frac12$ in the box, then divide the quotient\'s coefficients by $2$. The remainder doesn\'t change.')],
    ['Using $3$ instead of $-3$ for the divisor $x + 3$.', 'Leaving out zero coefficients for missing powers.', 'Subtracting instead of adding in each column (that\'s long division\'s habit, not synthetic division\'s).', 'Forgetting the quotient is one degree lower than the original.'],
    'Box: $c$ from $x - c$.\nBring down, multiply, add, repeat.\nLast number: remainder. The rest: quotient.\nZeros for missing powers.')


# ------------------------------------------------------------------ 5. remainder theorem
def g_rem(r, tier):
    if tier == 1:
        n = r.choice([3, 3, 4])
        cs = [rnd(r, 1, 3) * r.choice([1, -1])] + [rnd(r, -6, 6) for _ in range(n)]
        c = rnd(r, -3, 3, (0,))
        p = pexpr(cs)
        v = p.subs(x, c)
        tab, qq, rr = synth(c, cs)
        assert rr == v
        sub = kpoly(cs, at=c)
        if kind_of(tier, [True, False], 477):
            q = 'Find the remainder when $p(x) = %s$ is divided by $%s$.' % (dpoly(cs), lin(c))
            sol = 'By the remainder theorem, the remainder when dividing by $x - c$ is just $p(c)$. Here $c = %d$: $$p(%d) = %s = %s$$ Synthetic division agrees:' % (c, c, sub, L(v)) + tab + 'The last number is $%s$.' % L(v)
            return P(1, 'rt-rem', q, NUM(v), sol)
        q = 'Use synthetic division and the remainder theorem to find $p(%d)$ for $p(x) = %s$.' % (c, dpoly(cs))
        sol = 'Divide by $%s$; the remainder equals $p(%d)$.' % (lin(c), c) + tab + 'So $p(%d) = %s$. Check by plugging in: $%s = %s$.' % (c, L(v), sub, L(v))
        return P(1, 'rt-eval', q, NUM(v), sol)
    kind = kind_of(tier, ['k', 'lin', 'two'], 484)
    k = sp.Symbol('k')
    if kind == 'k':
        kv = rnd(r, -6, 6, (0,))
        c = rnd(r, -3, 3, (0,))
        b1, b2 = rnd(r, -6, 6), rnd(r, -9, 9)
        pos = r.choice([1, 2])
        cs = [1, kv if pos == 1 else b1, b1 if pos == 1 else kv, b2]
        Rv = pexpr(cs).subs(x, c)
        csk = [1, k if pos == 1 else b1, b1 if pos == 1 else k, b2]
        pk = sum(cc * x ** (3 - i) for i, cc in enumerate(csk))
        eq = sp.expand(pk.subs(x, c))
        sol_k = sp.solve(sp.Eq(eq, Rv), k)
        assert sol_k == [kv]
        q = 'When $p(x) = %s$ is divided by $%s$, the remainder is $%s$. Find $k$.' % (kpoly(csk), lin(c), L(Rv))
        sol = 'Remainder theorem: the remainder is $p(%d)$. So set $p(%d) = %s$: $$%s = %s$$ Simplify: $%s = %s$, so $k = %d$.' % (
            c, c, L(Rv), kpoly(csk, at=c), L(Rv), L(eq), L(Rv), kv)
        return P(2, 'rt-findk', q, NUM(kv), sol)
    if kind == 'lin':
        b = r.choice([2, 3])
        kk = rnd(r, -4, 4, (0,))
        if sp.gcd(b, kk) != 1:
            return None
        cs = [rnd(r, 1, 4)] + [rnd(r, -6, 6) for _ in range(3)]
        p = pexpr(cs)
        root = R(kk, b)
        v = p.subs(x, root)
        q = 'Find the remainder when $p(x) = %s$ is divided by $%s$.' % (dpoly(cs), dpoly(b * x - kk))
        sol = 'The divisor is zero at $x = %s$. Dividing by $%s$ leaves the same remainder as $p(%s)$ (the remainder is a constant, and plugging in $x = %s$ kills the quotient term). $$p\\left(%s\\right) = %s$$' % (L(root), dpoly(b * x - kk), L(root), L(root), L(root), L(v))
        return P(2, 'rt-linear', q, NUM(v), sol)
    a_, b_ = rnd(r, -5, 5), rnd(r, -5, 5)
    d = rnd(r, -6, 6, (0,))
    c1, c2 = r.sample([1, -1, 2, -2], 2)
    A, B = sp.symbols('a b')
    pab = x ** 3 + A * x ** 2 + B * x + d
    real = pab.subs({A: a_, B: b_})
    R1, R2 = real.subs(x, c1), real.subs(x, c2)
    e1, e2 = sp.expand(pab.subs(x, c1)), sp.expand(pab.subs(x, c2))
    solv = sp.solve([sp.Eq(e1, R1), sp.Eq(e2, R2)], [A, B])
    assert solv[A] == a_ and solv[B] == b_
    want = r.choice(['a', 'b'])
    q = 'The polynomial $p(x) = x^3 + ax^2 + bx %s$ leaves remainder $%s$ when divided by $%s$ and remainder $%s$ when divided by $%s$. Find $%s$.' % (('+ %d' % d) if d > 0 else ('- %d' % -d), L(R1), lin(c1), L(R2), lin(c2), want)
    sol = 'Each remainder is a value of $p$:\n- $p(%d) = %s$ gives $%s = %s$.\n- $p(%d) = %s$ gives $%s = %s$.\nSolve the system: $a = %d$, $b = %d$. So $%s = %d$.' % (
        c1, L(R1), L(e1), L(R1), c2, L(R2), L(e2), L(R2), a_, b_, want, a_ if want == 'a' else b_)
    return P(2, 'rt-system', q, NUM(a_ if want == 'a' else b_), sol)


L_REM = lesson(
    'The remainder theorem says that dividing a polynomial by $x - c$ leaves remainder $p(c)$. That gives you two ways to get the same number, and you can pick the easier one.',
    [('The theorem', 'When you divide $p(x)$ by $x - c$ you get $p(x) = (x - c)q(x) + R$. Plug in $x = c$: the first part becomes $0 \\cdot q(c) = 0$, so $p(c) = R$.\n**The remainder from dividing by $x - c$ equals $p(c)$.**'),
     ('Worked example', 'Find the remainder when $p(x) = x^3 - 4x^2 + 2x + 5$ is divided by $x + 2$.\nHere $c = -2$ (careful with the sign). $$p(-2) = (-2)^3 - 4(-2)^2 + 2(-2) + 5 = -8 - 16 - 4 + 5 = -23$$ The remainder is $-23$. Synthetic division with $-2$ gives the same last number.'),
     ('Which way is easier?', 'Plugging in is quick for small $c$. Synthetic division is often easier for big powers or big $c$, because you only multiply and add small numbers. Either way works; use one to check the other.'),
     ('Unknown coefficients', 'If you\'re told the remainder, turn it into an equation. "$x^3 + kx - 4$ leaves remainder $2$ when divided by $x - 2$" means $p(2) = 2$: $8 + 2k - 4 = 2$, so $k = -1$.\nFor a divisor like $2x - 1$, the remainder is $p\\left(\\frac12\\right)$, the value where the divisor is zero.')],
    ['Plugging in $2$ when dividing by $x + 2$. Use $c = -2$.', 'Sign slips with negative bases: $-4(-2)^2 = -16$, not $16$.', 'Thinking the remainder theorem gives the quotient. It only gives the remainder.'],
    'Divide by $x - c$: remainder $= p(c)$.\n$x + 2$ means $c = -2$.\nKnown remainder? Set $p(c)$ equal to it and solve.')


# ------------------------------------------------------------------ 6. factor theorem
def g_factor(r, tier):
    if tier == 1:
        if kind_of(tier, [True, False], 544):
            c = rnd(r, -4, 4, (0,))
            qc = [1] + [rnd(r, -5, 5) for _ in range(2)]
            yes = r.random() < 0.5
            rem = 0 if yes else rnd(r, -6, 6, (0,))
            p = sp.expand((x - c) * pexpr(qc) + rem)
            v = p.subs(x, c)
            assert (v == 0) == yes
            q = 'Is $%s$ a factor of $p(x) = %s$?' % (lin(c), dpoly(p))
            sol = 'Factor theorem: $%s$ is a factor exactly when $p(%d) = 0$. $$p(%d) = %s$$ %s' % (
                lin(c), c, c, L(v), 'That\'s $0$, so **yes**, it\'s a factor.' if yes else 'That\'s not $0$, so **no**. Dividing would leave remainder $%s$.' % L(v))
            return P(1, 'ft-is', q, CHOICE(['Yes', 'No'], 0 if yes else 1), sol)
        z1, z2, z3 = r.sample(range(-6, 7), 3)
        p = sp.expand((x - z1) * (x - z2) * (x - z3))
        tab, qq, rr = synth(z1, coeffs(p))
        assert rr == 0
        want = r.choice(['larger', 'smaller'])
        ans = max(z2, z3) if want == 'larger' else min(z2, z3)
        q = 'Given that $x = %d$ is a zero of $p(x) = %s$, find the other two zeros. Enter the %s one.' % (z1, dpoly(p), want)
        sol = 'Since $%d$ is a zero, $%s$ is a factor. Divide it out:' % (z1, lin(z1)) + tab + 'Remainder $0$, as expected. The quotient is $%s = (%s)(%s)$.\nThe other zeros are $%d$ and $%d$, and the %s is $%d$.' % (dpoly(qq), lin(z2), lin(z3), min(z2, z3), max(z2, z3), want, ans)
        return P(1, 'ft-rest', q, NUM(ans), sol)
    kind = kind_of(tier, ['k', 'quartic', 'k', 'quartic', 'quartic'], 565)
    if kind == 'k':
        k = sp.Symbol('k')
        c = rnd(r, -3, 3, (0,))
        kv = rnd(r, -8, 8, (0,))
        pos = r.choice([1, 2])
        tmpl = [rnd(r, 1, 2), rnd(r, -6, 6), rnd(r, -6, 6), 0]
        tmpl[pos] = kv
        tmpl[3] = -pexpr(tmpl).subs(x, c)
        if tmpl[3] == 0 or abs(tmpl[3]) > 40:
            return None
        tk = list(tmpl); tk[pos] = k
        pk = sum(cc * x ** (3 - i) for i, cc in enumerate(tk))
        eq = sp.expand(pk.subs(x, c))
        sk = sp.solve(eq, k)
        assert sk == [kv]
        assert pexpr(tmpl).subs(x, c) == 0
        q = 'Find $k$ so that $%s$ is a factor of $p(x) = %s$.' % (lin(c), kpoly(tk))
        sol = 'By the factor theorem, $%s$ is a factor exactly when $p(%d) = 0$. $$p(%d) = %s = %s$$ Set that equal to $0$ and solve: $k = %s$.' % (lin(c), c, c, kpoly(tk, at=c), L(eq), L(kv))
        return P(2, 'ft-findk', q, NUM(kv), sol)
    z1, z2 = r.sample(range(-4, 5), 2)
    m = rnd(r, -3, 3)
    n_ = rnd(r, 1, 5)
    disc_kind = kind_of(tier, ['irr', 'irr', 'cx'], 591)
    quad = x ** 2 - 2 * m * x + (m ** 2 - n_ if disc_kind == 'irr' else m ** 2 + n_)
    if disc_kind == 'irr' and sp.sqrt(n_).is_Integer:
        return None
    p = sp.expand((x - z1) * (x - z2) * quad)
    if max(abs(v) for v in coeffs(p)) > 60:
        return None
    zs = sp.solve(quad, x)
    if disc_kind == 'irr':
        ans = max(zs, key=lambda e: float(e))
        q = 'Given that $x = %d$ and $x = %d$ are zeros of $p(x) = %s$, find the remaining zeros. Enter the larger one.' % (z1, z2, dpoly(p))
        tail = 'The larger one is $%s$.' % L(ans)
    else:
        ans = None
        q = 'Given that $x = %d$ and $x = %d$ are zeros of $p(x) = %s$, how many of its zeros are real (counting multiplicity)?' % (z1, z2, dpoly(p))
        tail = 'The number under the square root is negative, so those two zeros are nonreal. Only the two known zeros are real: exactly $2$ real zeros.'
        if z1 == z2:
            return None
    t1, q1, r1 = synth(z1, coeffs(p))
    t2, q2, r2 = synth(z2, q1)
    assert r1 == 0 and r2 == 0 and sp.expand(pexpr(q2) - quad) == 0
    sol = 'Divide out both known zeros, one after the other.\nFirst by $%s$:' % lin(z1) + t1 + 'Then divide that quotient by $%s$:' % lin(z2) + t2 + 'What\'s left is $%s$. Solve with the quadratic formula (or complete the square): $$x = %s$$ %s' % (
        dpoly(quad), ((L(m) + ' \\pm ') if m != 0 else '\\pm ') + ('\\sqrt{%d}' % n_ if disc_kind == 'irr' else '\\sqrt{-%d} = %s\\pm \\sqrt{%d}\\,i' % (n_, (L(m) + ' ') if m != 0 else '', n_)), tail)
    if ans is None:
        return P(2, 'ft-real', q, NUM(2), sol)
    return P(2, 'ft-quartic', q, NUM(ans), sol)


L_FACTOR = lesson(
    'The factor theorem connects zeros and factors: $x - c$ is a factor of $p(x)$ exactly when $p(c) = 0$. Once you know one zero, you can divide it out and shrink the problem.',
    [('The theorem', 'From the remainder theorem, dividing by $x - c$ leaves remainder $p(c)$. A factor divides evenly (remainder $0$), so:\n**$x - c$ is a factor of $p(x)$ if and only if $p(c) = 0$.**\nSo "$c$ is a zero", "$x - c$ is a factor" and "$c$ is an $x$-intercept" all say the same thing.'),
     ('Worked example: is it a factor?', 'Is $x + 3$ a factor of $x^3 + 2x^2 - 5x - 6$? Test $c = -3$: $$(-3)^3 + 2(-3)^2 - 5(-3) - 6 = -27 + 18 + 15 - 6 = 0$$ Yes, it\'s a factor.'),
     ('Worked example: finding the rest', '$x = 2$ is a zero of $p(x) = x^3 - 3x^2 - 4x + 12$. Divide by $x - 2$:\n| $2$ | $1$ | $-3$ | $-4$ | $12$ |\n|---|---|---|---|---|\n| | | $2$ | $-2$ | $-12$ |\n| | $1$ | $-1$ | $-6$ | $0$ |\nSo $p(x) = (x - 2)(x^2 - x - 6) = (x - 2)(x - 3)(x + 2)$. Zeros: $2, 3, -2$.'),
     ('Bigger polynomials', 'With two known zeros of a quartic, divide twice. You\'re left with a quadratic, which the quadratic formula always finishes, even when the zeros are irrational or complex.')],
    ['Mixing up the zero and the factor: the zero $-3$ goes with the factor $x + 3$.', 'Stopping after one division when the quotient still factors.', 'Getting a nonzero remainder and continuing anyway. That means you divided by something that isn\'t a factor.'],
    '$x - c$ is a factor $\\iff p(c) = 0$.\nKnow a zero? Divide it out.\nFinish the leftover quadratic by factoring or the formula.')


# ------------------------------------------------------------------ 7. rational root theorem
def cands(p0, qn):
    ps = sp.divisors(abs(p0))
    qs = sp.divisors(abs(qn))
    return sorted({s * R(a, b) for a in ps for b in qs for s in (1, -1)})


def g_rrt(r, tier):
    if tier == 1:
        lead = r.choice([1, 2, 3, 4])
        const = r.choice([2, 3, 4, 5, 6, 8, 9, 10, 12])
        mid = [rnd(r, -7, 7) for _ in range(r.choice([2, 3]))]
        cs = [lead] + mid + [const * r.choice([1, -1])]
        cl = cands(const, lead)
        if kind_of(tier, [True, False], 643):
            q = 'According to the rational root theorem, how many different possible rational zeros does $p(x) = %s$ have?' % dpoly(cs)
            sol = 'Possible rational zeros are $\\pm\\frac{p}{q}$ with $p$ a factor of the constant term $%d$ and $q$ a factor of the leading coefficient $%d$.\n- Factors of $%d$: $%s$.\n- Factors of $%d$: $%s$.\nAll the fractions, with duplicates removed: $$%s$$ That\'s $%d$ different numbers.' % (
                abs(cs[-1]), lead, const, ', '.join(map(str, sp.divisors(const))), lead, ', '.join(map(str, sp.divisors(lead))), '\\pm ' + ', \\pm '.join(L(v) for v in cl if v > 0), len(cl))
            return P(1, 'rr-count', q, NUM(len(cl)), sol)
        pos = [v for v in cl if v > 0]
        bad = [R(a, b) for a in range(1, 13) for b in range(1, 7) if R(a, b) not in cl and R(a, b).q > 1 and R(a, b) <= 12]
        bad = [v for v in bad if v.p in sp.divisors(lead) or v.q in sp.divisors(const) or v.q > 1]
        if len(pos) < 3 or not bad:
            return None
        good = r.sample(pos, 3)
        wrong = r.choice(bad)
        signs = [r.choice([1, -1]) for _ in range(4)]
        opts = ['$%s$' % L(s * v) for s, v in zip(signs, good + [wrong])]
        order = list(range(4)); r.shuffle(order)
        q = 'Which of these is **not** a possible rational zero of $p(x) = %s$?' % dpoly(cs)
        sol = 'Possible rational zeros are $\\pm\\frac{p}{q}$: $p$ divides the constant $%d$, $q$ divides the leading coefficient $%d$. The full list is $$%s$$ $%s$ is not on it%s.' % (
            abs(cs[-1]), lead, '\\pm ' + ', \\pm '.join(L(v) for v in pos), L(signs[3] * wrong),
            ': its numerator $%d$ doesn\'t divide $%d$' % (wrong.p, const) if const % wrong.p else ': its denominator $%d$ doesn\'t divide $%d$' % (wrong.q, lead))
        return P(1, 'rr-not', q, CHOICE([opts[i] for i in order], order.index(3)), sol)
    kind = kind_of(tier, ['frac', 'frac', 'irr'], 663)
    b = r.choice([2, 3, 4])
    a_ = rnd(r, -5, 5, (0,))
    if sp.gcd(a_, b) != 1:
        return None
    root = R(a_, b)
    if kind == 'frac':
        z1, z2 = r.sample(range(-4, 5), 2)
        p = sp.expand((b * x - a_) * (x - z1) * (x - z2))
        if 0 in (z1, z2):
            return None
        cs = coeffs(p)
        rts = sp.roots(sp.Poly(p, x))
        assert root in rts
        tab, qq, rr = synth(z1, cs)
        assert rr == 0
        q = 'The polynomial $p(x) = %s$ has exactly one zero that is not an integer. Find it.' % dpoly(cs)
        sol = 'Candidates are $\\pm\\frac{\\text{factor of } %d}{\\text{factor of } %d}$. Try integers first. $p(%d) = 0$, so divide by $%s$:' % (abs(cs[-1]), cs[0], z1, lin(z1)) + tab + 'The quotient factors: $%s = (%s)(%s)$.\nThe zeros are $%d$, $%d$ and $%s$. The non-integer zero is $%s$.' % (
            dpoly(qq), dpoly(b * x - a_), lin(z2), z1, z2, L(root), L(root))
        assert sp.expand(pexpr(qq) - (b * x - a_) * (x - z2)) == 0
        return P(2, 'rr-frac', q, NUM(root), sol)
    m = rnd(r, -2, 2)
    n_ = r.choice([2, 3, 5, 6, 7])
    quad = x ** 2 - 2 * m * x + m ** 2 - n_
    p = sp.expand((b * x - a_) * quad)
    cs = coeffs(p)
    if max(abs(v) for v in cs) > 50:
        return None
    tab, qq, rr = synth(root, cs)
    assert rr == 0
    q = 'The polynomial $p(x) = %s$ has one rational zero. Use it to find all the zeros, and enter the largest zero.' % dpoly(cs)
    zs = sp.solve(p, x)
    big = max(zs, key=lambda e: float(e))
    sol = 'Rational candidates: $\\pm\\frac{\\text{factor of } %d}{\\text{factor of } %d}$. Testing them (easy integers first, then fractions), $p\\left(%s\\right) = 0$. Divide by $%s$:' % (abs(cs[-1]), cs[0], L(root), lin(root)) + tab + 'The quotient is $%s = %d\\left(%s\\right)$. Solve $%s = 0$: $$x = %s$$ The zeros are $%s$ and $%s$. The largest is $%s \\approx %s$.' % (
        dpoly(qq), b, dpoly(quad), dpoly(quad), (L(m) + ' \\pm ' if m else '\\pm ') + L(sp.sqrt(n_)), L(root), (L(m) + ' \\pm ' if m else '\\pm ') + L(sp.sqrt(n_)), L(big), num_str(float(big), 4))
    return P(2, 'rr-irr', q, NUM(big), sol)


L_RRT = lesson(
    'The rational root theorem gives you a short list of fractions that could be zeros of a polynomial with integer coefficients. It turns "guess a zero" into "check a finite list."',
    [('The theorem', 'If $p(x) = a_n x^n + \\dots + a_0$ has integer coefficients, every rational zero, written in lowest terms as $\\frac{p}{q}$, has\n- $p$ a factor of the constant term $a_0$, and\n- $q$ a factor of the leading coefficient $a_n$.\nSo the candidates are $\\pm \\frac{\\text{factors of } a_0}{\\text{factors of } a_n}$.'),
     ('Worked example', 'For $2x^3 - 3x^2 - 11x + 6$: factors of $6$ are $1, 2, 3, 6$; factors of $2$ are $1, 2$. Candidates: $$\\pm 1, \\pm 2, \\pm 3, \\pm 6, \\pm \\tfrac12, \\pm \\tfrac32$$ Test them. $p(3) = 54 - 27 - 33 + 6 = 0$, so $3$ is a zero. Divide by $x - 3$ to get $2x^2 + 3x - 2 = (2x - 1)(x + 2)$. Zeros: $3, \\frac12, -2$.'),
     ('Saving time', '- Test easy integers like $\\pm 1, \\pm 2$ first.\n- As soon as one works, divide it out and work with the smaller quotient.\n- Once you\'re down to a quadratic, use factoring or the quadratic formula, which also catches irrational zeros the theorem can\'t list.'),
     ('What it doesn\'t promise', 'The list is only candidates. A polynomial may have none of them as zeros (like $x^2 - 2$, whose zeros $\\pm\\sqrt2$ are irrational).')],
    ['Flipping the fraction: the constant term\'s factors go on **top**.', 'Forgetting the $\\pm$, which doubles the list.', 'Counting duplicates like $\\frac{2}{2}$ and $1$ separately.'],
    'Candidates: $\\pm \\frac{\\text{factor of constant}}{\\text{factor of leading coeff}}$.\nTest, divide, repeat.\nFinish the quadratic with the formula.')


# ------------------------------------------------------------------ 8. fundamental theorem of algebra
def cx(a, b):
    """LaTeX for a + bi."""
    z = a + b * I
    return L(z).replace('i', ' i').replace('  i', ' i').replace('- i', '- i').strip() if False else L(z)


def g_fta(r, tier):
    if tier == 1:
        if kind_of(tier, [True, False], 720):
            parts = []
            for _ in range(r.randint(2, 3)):
                t = r.choice(['lin', 'quad', 'mono'])
                m = r.choice([1, 2, 3])
                if t == 'lin':
                    c0 = rnd(r, -6, 6, (0,))
                    parts.append(('(%s)' % lin(c0), m, m, x - c0))
                elif t == 'quad':
                    c0 = rnd(r, 1, 9)
                    parts.append(('(x^{2} + %d)' % c0, m, 2 * m, x ** 2 + c0))
                else:
                    parts.append(('x', m, m, x))
            names = set(p[0] for p in parts)
            if len(names) < len(parts):
                return None
            parts.sort(key=lambda p: p[0] != 'x')
            tex = ''.join(p[0] + ('' if p[1] == 1 else '^{%d}' % p[1]) for p in parts)
            deg = sum(p[2] for p in parts)
            f = sp.Mul(*[p[3] ** p[1] for p in parts])
            assert sp.degree(sp.expand(f), x) == deg
            q = 'Counting multiplicity, how many complex zeros does $f(x) = %s$ have?' % tex
            sol = 'The fundamental theorem of algebra says a degree $n$ polynomial has exactly $n$ complex zeros, counting multiplicity. So you just need the degree. Add up the degree of each factor: %s. The degree is $%d$, so there are $%d$ zeros (some real, some not).' % (
                ' + '.join('$%d$' % p[2] for p in parts), deg, deg)
            return P(1, 'fta-count', q, NUM(deg), sol)
        a, b = rnd(r, -6, 6), rnd(r, 1, 6) * r.choice([1, -1])
        if a == 0 and r.random() < 0.6:
            a = rnd(r, 1, 6)
        z = a + b * I
        opts = [L(sp.conjugate(z)), L(-z), L(-sp.conjugate(z)), L(b + a * I)]
        if len(set(opts)) < 4:
            return None
        opts = ['$%s$' % o for o in opts]
        order = list(range(4)); r.shuffle(order)
        q = 'A polynomial with real coefficients has $%s$ as a zero. Which number must also be a zero?' % L(z)
        sol = 'For polynomials with **real** coefficients, nonreal zeros come in conjugate pairs: if $a + bi$ is a zero, so is $a - bi$. Flip the sign of the imaginary part only: the conjugate of $%s$ is $%s$.' % (L(z), L(sp.conjugate(z)))
        return P(1, 'fta-conj', q, CHOICE([opts[i] for i in order], order.index(0)), sol)
    if r.random() < 0.6:
        a, b = rnd(r, -3, 3), rnd(r, 1, 4)
        c = rnd(r, -5, 5, (0,))
        lead = r.choice([1, 1, 2])
        quad = x ** 2 - 2 * a * x + a ** 2 + b ** 2
        p = sp.expand(lead * (x - c) * quad)
        z = a + b * I
        assert sp.expand(p.subs(x, z)) == 0
        q = 'The polynomial $p(x) = %s$ has $%s$ as a zero. Find its real zero.' % (dpoly(p), L(z))
        sol = ('Real coefficients, so the conjugate $%s$ is a zero too. Multiply their factors:\n$$(x - (%s))(x - (%s)) = (x - %s)^2 + %d = %s$$ ' % (L(sp.conjugate(z)), L(z), L(sp.conjugate(z)), L(a), b ** 2, dpoly(quad)) if a != 0 else
               'Real coefficients, so the conjugate $%s$ is a zero too. Multiply their factors: $(x - %s)(x + %s) = x^2 + %d$. ' % (L(sp.conjugate(z)), L(z), L(z), b ** 2))
        sol = sol.replace('(x - 0)^2', 'x^2')
        sol += 'Divide that quadratic out of $p(x)$ (long division, or match coefficients): $$p(x) = \\left(%s\\right)\\left(%s\\right)$$ The leftover linear factor gives the real zero $x = %d$.' % (dpoly(quad), dpoly(lead * (x - c)), c)
        assert sp.expand(quad * lead * (x - c) - p) == 0
        return P(2, 'fta-real', q, NUM(c), sol)
    k = rnd(r, 1, 3)
    pieces = []
    for _ in range(2):
        t = r.choice(['pos', 'neg'])
        v = r.choice([1, 2, 3, 4, 5, 9])
        pieces.append((x ** 2 + v) if t == 'pos' else (x ** 2 - v))
    if pieces[0] == pieces[1]:
        return None
    f = x ** k * pieces[0] * pieces[1]
    rts = sp.roots(sp.Poly(sp.expand(f), x))
    nonreal = sum(m for z, m in rts.items() if not z.is_real)
    real = sum(m for z, m in rts.items() if z.is_real)
    assert real + nonreal == k + 4
    expanded = sp.expand(pieces[0] * pieces[1])
    q = 'Counting multiplicity, how many **nonreal** zeros does $f(x) = %s\\left(%s\\right)$ have?' % ('x' if k == 1 else 'x^{%d}' % k, dpoly(expanded))
    lines = []
    for pc in pieces:
        v = pc.subs(x, 0)
        lines.append('- $%s = 0$ gives $x^2 = %s$: %s' % (dpoly(pc), L(-v), 'two real zeros, $\\pm %s$.' % L(sp.sqrt(-v)) if v < 0 else 'two nonreal zeros, $\\pm %s$.' % L(sp.sqrt(v) * I)))
    sol = 'Degree $%d$, so $%d$ zeros in all. Factor the quartic part as a quadratic in $x^2$: $$%s = \\left(%s\\right)\\left(%s\\right)$$\n- $%s$ gives $x = 0$ with multiplicity $%d$ (real).\n%s\nNonreal zeros: $%d$.' % (
        k + 4, k + 4, dpoly(expanded), dpoly(pieces[0]), dpoly(pieces[1]), 'x' if k == 1 else 'x^{%d}' % k, k, '\n'.join(lines), nonreal)
    return P(2, 'fta-nonreal', q, NUM(nonreal), sol)


L_FTA = lesson(
    'The fundamental theorem of algebra guarantees that every polynomial has zeros, as long as you allow complex numbers. In fact it tells you exactly how many.',
    [('The theorem', 'A polynomial of degree $n \\ge 1$ has exactly $n$ complex zeros, **counting multiplicity**. Equivalently, it factors completely into $n$ linear factors over the complex numbers.\nExample: $x^3 - x^2 + 4x - 4 = (x - 1)(x^2 + 4) = (x - 1)(x - 2i)(x + 2i)$. Degree 3, three zeros: $1, 2i, -2i$.'),
     ('Conjugate pairs', 'If the coefficients are all **real**, nonreal zeros come in pairs $a + bi$ and $a - bi$. So:\n- Given one nonreal zero, you get its partner for free.\n- An odd-degree polynomial with real coefficients always has at least one real zero.\n- Each pair multiplies to a real quadratic: $(x - (a + bi))(x - (a - bi)) = (x - a)^2 + b^2$.'),
     ('Worked example', '$p(x) = x^3 - 5x^2 + 11x - 15$ has zero $1 + 2i$. Find the others.\n1. Conjugate: $1 - 2i$ is a zero too.\n2. Their quadratic: $(x - 1)^2 + 4 = x^2 - 2x + 5$.\n3. Divide: $p(x) = (x^2 - 2x + 5)(x - 3)$.\nZeros: $1 + 2i$, $1 - 2i$, $3$.'),
     ('Counting real vs. nonreal', 'Factor as far as you can over the reals. Each factor $x^2 + c$ with $c > 0$ (or any quadratic with negative discriminant) contributes two nonreal zeros. Everything else is real.')],
    ['Forgetting to count multiplicity: $(x - 2)^3$ is three zeros, not one.', 'Writing the conjugate of $3 + 4i$ as $-3 + 4i$. Only the imaginary part flips.', 'Applying the pairing rule when coefficients aren\'t real.'],
    'Degree $n$: exactly $n$ complex zeros, with multiplicity.\nReal coefficients: $a \\pm bi$ come in pairs.\nOdd degree: at least one real zero.')


# ------------------------------------------------------------------ 9. Descartes' rule of signs
def changes(cs):
    s = [c for c in cs if c != 0]
    return sum(1 for a, b in zip(s, s[1:]) if a * b < 0)


def signs_str(cs):
    return ' \\; '.join('+' if c > 0 else '-' for c in cs if c != 0)


def poss(v):
    return list(range(v, -1, -2))


def poss_str(v):
    p = poss(v)
    return ' or '.join(str(t) for t in p) if len(p) <= 2 else ', '.join(str(t) for t in p[:-1]) + ' or ' + str(p[-1])


def neg_coeffs(cs):
    n = len(cs) - 1
    return [c * (-1) ** (n - i) for i, c in enumerate(cs)]


def rand_poly(r, n):
    cs = [rnd(r, 1, 4) * r.choice([1, -1])] + [rnd(r, -7, 7) for _ in range(n - 1)] + [rnd(r, -9, 9, (0,))]
    return cs


def g_desc(r, tier):
    n = r.randint(3, 6) if tier == 1 else r.randint(4, 7)
    cs = rand_poly(r, n)
    vp = changes(cs)
    nc = neg_coeffs(cs)
    vn = changes(nc)
    if tier == 1:
        if kind_of(tier, [True, False], 842):
            q = 'Use Descartes\' rule of signs: what is the greatest possible number of positive real zeros of $p(x) = %s$?' % dpoly(cs)
            sol = 'Count sign changes in the coefficients of $p(x)$, left to right (skip zeros): $$%s$$ That\'s $%d$ change%s, so at most $%d$ positive real zeros (the actual number is %s).' % (signs_str(cs), vp, '' if vp == 1 else 's', vp, poss_str(vp))
            return P(1, 'ds-pos', q, NUM(vp), sol)
        q = 'Use Descartes\' rule of signs: what is the greatest possible number of negative real zeros of $p(x) = %s$?' % dpoly(cs)
        sol = 'For negative zeros, count sign changes in $p(-x)$. Replacing $x$ with $-x$ flips the sign of every odd-power term: $$p(-x) = %s$$ Signs: $%s$. That\'s $%d$ change%s, so at most $%d$ negative real zeros.' % (dpoly(nc), signs_str(nc), vn, '' if vn == 1 else 's', vn)
        return P(1, 'ds-neg', q, NUM(vn), sol)
    if kind_of(tier, [True, False], 849):
        which = kind_of(tier, ['pos', 'neg'], 850)
        v = vp if which == 'pos' else vn
        if v < 2 and r.random() < 0.7:
            return None
        opts_v = [poss_str(v)]
        for alt in ('exact', 'all', 'up', 'down'):
            if alt == 'exact' and v >= 2:
                s = str(v)
            elif alt == 'all':
                s = ', '.join(str(t) for t in range(v, 0, -1)) + ' or 0' if v >= 2 else None
            elif alt == 'up':
                s = poss_str(v + 1)
            elif alt == 'down' and v >= 1:
                s = poss_str(v - 1)
            else:
                s = None
            if s and s not in opts_v:
                opts_v.append(s)
        opts_v = opts_v[:4]
        if len(opts_v) < 3:
            return None
        order = list(range(len(opts_v))); r.shuffle(order)
        q = 'According to Descartes\' rule of signs, what are the possible numbers of %s real zeros of $p(x) = %s$?' % ('positive' if which == 'pos' else 'negative', dpoly(cs))
        if which == 'pos':
            sol = 'Signs of $p(x)$: $%s$. That\'s $%d$ sign change%s.' % (signs_str(cs), v, '' if v == 1 else 's')
        else:
            sol = 'Use $p(-x) = %s$. Signs: $%s$. That\'s $%d$ sign change%s.' % (dpoly(nc), signs_str(nc), v, '' if v == 1 else 's')
        sol += ' The number of %s zeros is either that count or less than it by an even number (nonreal zeros come in pairs), so: %s.' % ('positive' if which == 'pos' else 'negative', poss_str(v))
        return P(2, 'ds-list', q, CHOICE([opts_v[i] for i in order], order.index(0)), sol)
    mn = n - vp - vn
    assert mn >= 0
    q = 'Use Descartes\' rule of signs to find the **least** number of nonreal zeros that $p(x) = %s$ can have.' % dpoly(cs)
    sol = 'Degree $%d$, so $%d$ zeros in all (counting multiplicity), and $0$ isn\'t one of them since the constant term isn\'t $0$.\n- Signs of $p(x)$: $%s$, so at most $%d$ positive zeros.\n- $p(-x) = %s$, signs $%s$, so at most $%d$ negative zeros.\nAt most $%d + %d = %d$ real zeros, so at least $%d - %d = %d$ nonreal zeros.' % (
        n, n, signs_str(cs), vp, dpoly(nc), signs_str(nc), vn, vp, vn, vp + vn, n, vp + vn, mn)
    return P(2, 'ds-min', q, NUM(mn), sol)


L_DESC = lesson(
    'Descartes\' rule of signs tells you how many positive and negative real zeros a polynomial could have, just by looking at the signs of its coefficients. It\'s a quick way to narrow down the search before testing roots.',
    [('Positive zeros', 'Write $p(x)$ in descending order and read the signs of the coefficients left to right, skipping any zero coefficients. Count how many times the sign switches.\nThe number of **positive** real zeros equals that count, or is less than it by an even number ($2, 4, \\dots$).'),
     ('Negative zeros', 'Do the same thing for $p(-x)$. Replacing $x$ with $-x$ flips the sign of every **odd**-power term and leaves even-power terms alone. The sign changes in $p(-x)$ bound the number of **negative** real zeros the same way.'),
     ('Worked example', '$p(x) = 2x^4 - 3x^3 - x^2 + 5x - 6$. Signs: $+ \\; - \\; - \\; + \\; -$. Changes: $+\\to-$, $-\\to+$, $+\\to-$, so $3$. Positive zeros: $3$ or $1$.\n$p(-x) = 2x^4 + 3x^3 - x^2 - 5x - 6$. Signs: $+ \\; + \\; - \\; - \\; -$. One change, so exactly $1$ negative zero.\nDegree 4 means 4 zeros total, so the rest are nonreal: at least $4 - 3 - 1 = 0$ of them.'),
     ('Why "minus an even number"', 'Nonreal zeros come in conjugate pairs, so whenever the count drops below the maximum, it drops by 2 at a time.')],
    ['Counting the number of negative coefficients instead of the number of **changes**.', 'Flipping the signs of the even-power terms when forming $p(-x)$.', 'Saying the number is "3, 2, 1 or 0". It drops by 2: "3 or 1".'],
    'Sign changes in $p(x)$: max positive zeros.\nSign changes in $p(-x)$: max negative zeros.\nActual count: the max, or less by 2, 4, ...')


# ------------------------------------------------------------------ 10. write a polynomial from its zeros
def g_write(r, tier):
    if tier == 1:
        zs = r.sample(range(-5, 6), r.randint(2, 3))
        ms = [r.choice([1, 1, 2]) for _ in zs]
        roots = list(zip(zs, ms))
        if sum(ms) > 4:
            return None
        a = 1 if kind_of(tier, [True, False], 911) else r.choice([2, -1, 3, -2])
        f = sp.expand(fexpr(a, roots))
        zdesc = ', '.join('$%d$%s' % (z, '' if m == 1 else ' (multiplicity %d)' % m) for z, m in roots)
        q = 'Write a polynomial of least degree with leading coefficient $%s$ and zeros %s.' % (L(a), zdesc)
        sol = 'Each zero $c$ gives a factor $(x - c)$, raised to its multiplicity. Put the leading coefficient in front: $$f(x) = %s$$ Multiply out: $$f(x) = %s$$' % (fac(a, roots), dpoly(f))
        return P(1, 'wz-monic' if a == 1 else 'wz-lead', q, EXPR(f, show=dpoly(f)), sol)
    kind = kind_of(tier, ['point', 'complex', 'point', 'radical'], 911)
    if kind == 'point':
        zs = r.sample(range(-4, 5), 3)
        ms = [r.choice([1, 2]) for _ in zs]
        if sum(ms) > 5:
            return None
        roots = list(zip(zs, ms))
        a = r.choice([1, -1, 2, -2, 3, R(1, 2), -R(1, 2)])
        px = rnd(r, -3, 3, tuple(zs))
        f0 = fexpr(1, roots)
        py = a * f0.subs(x, px)
        if py.q != 1 or abs(py) > 200:
            return None
        A = sp.Symbol('a')
        sa = sp.solve(sp.Eq(A * f0.subs(x, px), py), A)
        assert sa == [a]
        f = sp.expand(a * f0)
        zdesc = ', '.join('$%d$%s' % (z, '' if m == 1 else ' (multiplicity %d)' % m) for z, m in roots)
        q = 'A polynomial of least degree has zeros %s, and its graph passes through $(%d, %s)$. Find the polynomial.' % (zdesc, px, L(py))
        sol = 'Start with the factors and an unknown leading coefficient: $f(x) = a%s$.\nUse the point: $f(%d) = %s$ gives $%s\\,a = %s$, so $a = %s$.\n$$f(x) = %s = %s$$' % (
            fac(1, roots), px, L(py), L(f0.subs(x, px)), L(py), L(a), fac(a, roots), dpoly(f))
        return P(2, 'wz-point', q, EXPR(f, show=dpoly(f)), sol)
    c = rnd(r, -4, 4, (0,))
    if kind == 'complex':
        a, b = rnd(r, -3, 3), rnd(r, 1, 3)
        z = a + b * I
        quad = sp.expand((x - z) * (x - sp.conjugate(z)))
        pair = '$%s$ and $%s$' % (L(z), L(sp.conjugate(z)))
        how = '$$\\big((%s) - %s\\big)\\big((%s) + %s\\big) = (%s)^2 - (%s)^2 = %s$$ ' % (lin(a), L(b * I), lin(a), L(b * I), lin(a), L(b * I), dpoly(quad)) if a != 0 else '$$(x - %s)(x + %s) = x^2 - (%s)^2 = %s$$ ' % (L(z), L(z), L(z), dpoly(quad))
        given = L(z)
    else:
        a = rnd(r, -3, 3)
        n_ = r.choice([2, 3, 5, 6, 7])
        z = a + sp.sqrt(n_)
        quad = sp.expand((x - z) * (x - (a - sp.sqrt(n_))))
        pair = '$%s$ and $%s$' % (L(z), L(a - sp.sqrt(n_)))
        how = '$$\\big((%s) - \\sqrt{%d}\\big)\\big((%s) + \\sqrt{%d}\\big) = (%s)^2 - %d = %s$$ ' % (lin(a), n_, lin(a), n_, lin(a), n_, dpoly(quad))
        how = how.replace('(x)', 'x')
        given = L(z)
    assert all(v.is_Rational for v in coeffs(quad))
    f = sp.expand((x - c) * quad)
    q = 'Write the polynomial of least degree with **rational** coefficients and leading coefficient $1$ that has zeros $%d$ and $%s$.' % (c, given)
    if kind == 'complex':
        q = q.replace('**rational**', '**real**')
    sol = ('Nonreal zeros of a polynomial with real coefficients come in conjugate pairs, so ' if kind == 'complex' else 'Irrational zeros like $a + \\sqrt{n}$ of a polynomial with rational coefficients come in pairs with $a - \\sqrt{n}$, so ') + pair + ' are both zeros. Multiply their factors as a difference of squares: ' + how + 'Now include the factor $(%s)$: $$f(x) = (%s)\\left(%s\\right) = %s$$' % (lin(c), lin(c), dpoly(quad), dpoly(f))
    return P(2, 'wz-' + kind, q, EXPR(f, show=dpoly(f)), sol)


L_WRITE = lesson(
    'This is the factor theorem in reverse: if you know where a polynomial is zero, you know its factors, and you can multiply them back together.',
    [('The recipe', '1. Each zero $c$ gives a factor $(x - c)$. A zero of multiplicity $m$ gives $(x - c)^m$.\n2. Put a leading coefficient $a$ in front: $f(x) = a(x - c_1)(x - c_2)\\cdots$\n3. If you\'re given $a$, use it. If you\'re given a point, plug it in and solve for $a$.\n4. Multiply out if the problem wants standard form.'),
     ('Worked example', 'Zeros $-1$ and $3$ (multiplicity 2), passing through $(1, 8)$.\n1. $f(x) = a(x + 1)(x - 3)^2$.\n2. $f(1) = a(2)(-2)^2 = 8a$. Set $8a = 8$, so $a = 1$.\n3. $f(x) = (x + 1)(x^2 - 6x + 9) = x^3 - 5x^2 + 3x + 9$.'),
     ('Partner zeros', 'If the coefficients must be **real**, a nonreal zero $a + bi$ drags in $a - bi$. If they must be **rational**, an irrational zero $a + \\sqrt{n}$ drags in $a - \\sqrt{n}$. Multiply each pair first; it\'s a difference of squares and comes out clean: $$(x - (2 + i))(x - (2 - i)) = (x - 2)^2 - i^2 = x^2 - 4x + 5$$'),
     ('Least degree', '"Least degree" means don\'t add extra factors: use exactly the listed zeros (plus any forced partners) with their multiplicities.')],
    ['Writing $(x + 3)$ for the zero $3$. The zero $c$ gives $(x - c)$.', 'Forgetting the conjugate partner, which leaves imaginary coefficients.', 'Ignoring multiplicity: a double zero needs a squared factor.', 'Solving for $a$ using a zero instead of the given point.'],
    'Zero $c$, multiplicity $m$: $(x - c)^m$.\nUnknown $a$? Use the given point.\n$a \\pm bi$ and $a \\pm \\sqrt n$ come in pairs.')


SKILLS = {
    'end-behavior': (L_END, g_end),
    'zeros-and-multiplicity': (L_MULT, g_mult),
    'graph-polynomial-functions': (L_GRAPH, g_graph),
    'synthetic-division': (L_SYNTH, g_synth),
    'remainder-theorem': (L_REM, g_rem),
    'factor-theorem': (L_FACTOR, g_factor),
    'rational-root-theorem': (L_RRT, g_rrt),
    'fundamental-theorem-of-algebra': (L_FTA, g_fta),
    'descartes-rule-of-signs': (L_DESC, g_desc),
    'write-a-polynomial-from-its-zeros': (L_WRITE, g_write),
}
