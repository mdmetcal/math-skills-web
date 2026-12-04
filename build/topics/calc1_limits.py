"""Calculus 1 · Limits & continuity."""
import sympy as sp
from framework import *

TOPIC = 'limits'
oo = sp.oo
DNE = 'Does not exist (DNE)'
TYPE_DNE = ' Type DNE if it does not exist.'


def ex(v, d=4):
    v = sp.nsimplify(v) if isinstance(v, float) else sp.sympify(v)
    return L(v) + ('' if v.is_Rational else r' \approx ' + num_str(float(v), d))


def LIM(a, side=''):
    s = {'': '', '-': '^-', '+': '^+'}[side]
    a = a if isinstance(a, str) else L(a)
    return '\\lim_{x\\to %s%s}' % (a, s)


def DLIM(a, side=''):
    return '\\displaystyle' + LIM(a, side)


def check_lim(e, a, val, side='+-'):
    got = sp.limit(e, x, a, side)
    assert sp.simplify(got - val) == 0, (e, a, got, val)


def ans_lim(v):
    return NUMDIV(v, show=DNE) if v is None else NUMDIV(v)


# ------------------------------------------------------------------ graphs of piecewise functions
SLOPES = [sp.Rational(-1), sp.Rational(-1, 2), sp.Rational(1, 2), sp.Integer(1), sp.Rational(1, 3), sp.Rational(-1, 3)]


def piece_graph(r, n_breaks):
    """Random piecewise-linear f with 1 or 2 breakpoints. Returns (graph line, info list)."""
    cs = sorted(r.sample([-3, -2, -1, 0, 1, 2, 3], n_breaks)) if n_breaks == 2 else [r.choice([-2, -1, 0, 1, 2])]
    if n_breaks == 2 and cs[1] - cs[0] < 2:
        return None
    info = []
    for c in cs:
        kind = r.choice(['hole', 'jump', 'jump', 'cont'])
        A = rnd(r, -3, 3)
        B = A if kind in ('hole', 'cont') else rnd(r, -3, 3, (A,))
        if kind == 'cont':
            val = A
        elif kind == 'hole':
            val = r.choice([None, rnd(r, -3, 3, (A,))])
        else:
            val = r.choice([A, B, None, rnd(r, -3, 3, (A, B))])
        info.append({'c': c, 'kind': kind, 'A': A, 'B': B, 'val': val})
    curves, dots = [], []
    m0, m2 = r.choice(SLOPES), r.choice(SLOPES)
    first, last = info[0], info[-1]
    curves.append((first['A'] + m0 * (x - first['c']), -6, first['c']))
    if n_breaks == 2:
        a, b = info[0], info[1]
        curves.append((a['B'] + sp.Rational(b['A'] - a['B'], b['c'] - a['c']) * (x - a['c']), a['c'], b['c']))
    curves.append((last['B'] + m2 * (x - last['c']), last['c'], 6))
    for p in info:
        if p['kind'] == 'cont':
            continue
        for yv in {p['A'], p['B']}:
            if yv != p['val']:
                dots.append((p['c'], yv, True))
        if p['val'] is not None:
            dots.append((p['c'], p['val'], False))
    g = GRAPH((-5, 5), (-5, 5), curves=curves, dots=dots, alt='Graph of a piecewise function f')
    return g, info


def g_graph(r, tier):
    res = piece_graph(r, 1 if tier == 1 else 2)
    if res is None:
        return None
    g, info = res
    p = r.choice(info)
    c, A, B, val = p['c'], p['A'], p['B'], p['val']
    intro = 'The graph of $f$ is shown. Open circles are points that are **not** on the graph; filled dots are.' + g
    read = 'Look at $x = %d$. Coming from the left, the graph heads to height $%d$. Coming from the right, it heads to height $%d$. ' % (c, A, B)
    vtxt = ('There is a filled dot at $(%d, %d)$, so $f(%d) = %d$.' % (c, val, c, val)) if val is not None else 'There is no filled dot at $x = %d$, so $f(%d)$ is undefined.' % (c, c)
    two = A if A == B else None
    if tier == 1:
        ask = r.choice(['two', 'left', 'right', 'value'])
    else:
        ask = r.choice(['two', 'combo', 'combo2', 'right'])
    if ask == 'two':
        q = intro + 'Find $%s f(x)$.%s' % (DLIM(c), TYPE_DNE)
        sol = read + ('Both sides agree, so the limit is $%d$. (The value $f(%d)$ doesn\'t matter for the limit.)' % (A, c) if two is not None else 'The two sides disagree ($%d \\ne %d$), so the two-sided limit does not exist.' % (A, B))
        return P(tier, 'graph-two', q, ans_lim(two), sol)
    if ask in ('left', 'right'):
        v = A if ask == 'left' else B
        q = intro + 'Find $%s f(x)$.' % DLIM(c, '-' if ask == 'left' else '+')
        sol = read + 'The %s-hand limit only cares about the %s side, so it is $%d$.' % (ask, ask, v)
        return P(tier, 'graph-side', q, NUMDIV(v), sol)
    if ask == 'value':
        q = intro + 'Find $f(%d)$. Type DNE if $f(%d)$ is undefined.' % (c, c)
        sol = 'The value of the function is the height of the **filled** dot (or the curve itself) at $x = %d$, not where the curve is heading. %s' % (c, vtxt)
        return P(tier, 'graph-value', q, NUMDIV(val, show='Undefined (DNE)') if val is None else NUMDIV(val), sol)
    if ask == 'combo':
        if val is None:
            return None
        tot = A + val
        q = intro + 'Find $%s f(x) + f(%d)$.' % (DLIM(c, '-'), c)
        sol = read + 'So $%s f(x) = %d$. %s\nTotal: $%d + %s = %d$.' % (LIM(c, '-'), A, vtxt, A, L(val), tot)
        return P(tier, 'graph-combo', q, NUMDIV(tot), sol)
    other = info[0] if p is info[1] else info[1]
    tot = B * other['A']
    q = intro + 'Find $\\left(%s f(x)\\right)\\cdot\\left(%s f(x)\\right)$.' % (DLIM(c, '+'), DLIM(other['c'], '-'))
    sol = 'At $x = %d$ from the right the graph heads to $%d$. At $x = %d$ from the left it heads to $%d$. Product: $%d\\cdot %s = %d$.' % (c, B, other['c'], other['A'], B, L(other['A']), tot)
    return P(tier, 'graph-combo2', q, NUMDIV(tot), sol)


_EXG = GRAPH((-4, 4), (-2, 5), curves=[(1 + x / 2, -4, 1), (4 - x, 1, 4)], dots=[(1, sp.Rational(3, 2), True), (1, 3, True), (1, 1, False)], alt='Example: a jump at x = 1')
_EXH = GRAPH((-4, 4), (-2, 5), curves=[(x + 1, -4, 4)], dots=[(2, 3, True), (2, 0, False)], alt='Example: a hole at x = 2')
L_GRAPH = lesson(
    'A limit asks where a function is **heading** as $x$ gets close to some number, not what happens exactly at that number. Reading limits off a graph is the best way to build that intuition.',
    [('What a limit means', '$\\lim_{x\\to a} f(x) = L$ means: as $x$ gets closer and closer to $a$ (from both sides, without ever equalling $a$), $f(x)$ gets closer and closer to $L$.\nOn a graph: trace the curve toward $x = a$ with your finger from the left, then from the right. Where your finger is heading is the limit.'),
     ('One-sided limits and jumps', '$\\lim_{x\\to a^-}$ means approach from the left only; $\\lim_{x\\to a^+}$ means from the right only. The two-sided limit exists only when both one-sided limits exist and are equal.\nExample: in this graph, at $x = 1$ the left side heads to $1.5$, the right side heads to $3$, and the filled dot is at $(1, 1)$.' + _EXG + 'So $\\lim_{x\\to 1^-} f(x) = 1.5$, $\\lim_{x\\to 1^+} f(x) = 3$, the two-sided limit does **not exist**, and $f(1) = 1$.'),
     ('Holes: the value doesn\'t matter', 'Here the line $y = x + 1$ has a hole at $x = 2$ and a stray filled dot at $(2, 0)$.' + _EXH + 'Both sides head to $3$, so $\\lim_{x\\to 2} f(x) = 3$, even though $f(2) = 0$. The limit is about the neighborhood, never the point itself.'),
     ('Open vs filled dots', '- **Open circle**: the curve gets there but the point is missing.\n- **Filled dot**: that\'s the actual function value.\n- To find $f(a)$, look for the filled dot. To find the limit, ignore it and look at the curve.')],
    ['Reporting $f(a)$ when asked for the limit (or the other way around).', 'Saying a two-sided limit exists when the left and right sides head to different heights.', 'Thinking a limit can\'t exist if $f(a)$ is undefined. Holes have limits.'],
    'Limit = where the graph is heading.\nLeft and right must agree for the two-sided limit.\n$f(a)$ = the filled dot.\nHoles still have limits.')


# ------------------------------------------------------------------ tables
def g_table(r, tier):
    if tier == 1:
        fam = r.choice(['factor', 'sin', 'exp', 'rat'])
        a = rnd(r, -3, 4, (0,)); k = rnd(r, 2, 5)
        if fam == 'factor':
            e = (x ** 2 - a ** 2) / (x - a); pt = a; txt = '\\frac{x^2 - %d}{x - %s}' % (a * a, L(a)) if a > 0 else '\\frac{x^2 - %d}{x + %d}' % (a * a, -a)
        elif fam == 'sin':
            e = sp.sin(k * x) / x; pt = 0; txt = '\\frac{\\sin(%dx)}{x}' % k
        elif fam == 'exp':
            e = (sp.exp(k * x) - 1) / x; pt = 0; txt = '\\frac{e^{%dx} - 1}{x}' % k
        else:
            b = rnd(r, 1, 4)
            num = sp.expand((x - a) * (x + b))
            e = num / (x - a); pt = a; txt = '\\frac{%s}{%s}' % (L(num), L(x - a))
        hs = [sp.Rational(1, 10), sp.Rational(1, 100), sp.Rational(1, 1000)]
        val = sp.limit(e, x, pt)
        typ = 'table'
    else:
        fam = r.choice(['sqrt', 'cos', 'jump', 'ln', 'osc'])
        k = rnd(r, 1, 9, (4,)) if fam != 'sqrt' else r.choice([1, 4, 9, 16, 25])
        pt = 0
        if fam == 'sqrt':
            e = (sp.sqrt(x + k) - sp.sqrt(k)) / x; txt = '\\frac{\\sqrt{x + %d} - %s}{x}' % (k, L(sp.sqrt(k)))
        elif fam == 'cos':
            k = rnd(r, 1, 4); e = (1 - sp.cos(k * x)) / x ** 2; txt = '\\frac{1 - \\cos(%sx)}{x^2}' % ('' if k == 1 else k)
        elif fam == 'jump':
            k = rnd(r, 2, 6); e = k * sp.Abs(x) / x + x; txt = '\\frac{%d\\left|x\\right|}{x} + x' % k
        elif fam == 'ln':
            k = rnd(r, 2, 6); e = sp.log(1 + k * x) / x; txt = '\\frac{\\ln(1 + %dx)}{x}' % k
        else:
            e = x * sp.sin(1 / x); txt = 'x\\sin\\left(\\frac{1}{x}\\right)'
        hs = [sp.Rational(1, 10), sp.Rational(1, 100), sp.Rational(1, 1000)]
        lv, rv = sp.limit(e, x, pt, '-'), sp.limit(e, x, pt, '+')
        val = lv if lv == rv else None
        typ = 'table2'
    rows = ['| $x$ | $f(x)$ |', '|---|---|']
    xs = [pt - h for h in hs] + [pt + h for h in reversed(hs)]
    for xv in xs:
        fv = float(sp.N(e.subs(x, xv), 15))
        rows.append('| $%s$ | $%s$ |' % (num_str(float(xv), 3), num_str(fv, 6)))
    q = 'Here are values of $f(x) = %s$ near $x = %s$:\n%s\nUse the table to estimate $%s f(x)$.%s' % (txt, L(pt), '\n'.join(rows), DLIM(pt), TYPE_DNE if tier == 2 else '')
    if val is None:
        sol = 'From the left the values approach $%s$, but from the right they approach $%s$. The two sides disagree, so the limit does not exist.' % (L(lv), L(rv))
    else:
        sol = 'Read the table toward $x = %s$ from both sides: the outputs for $x$ just below $%s$ close in on $%s$, and so do the outputs for $x$ just above it. Both sides agree, so $$%s f(x) = %s$$' % (L(pt), L(pt), num_str(float(val), 4), LIM(pt), ex(val))
        if fam == 'osc':
            sol += '\n(The function wiggles, but $|x\\sin(1/x)| \\le |x|$, so it gets squeezed to $0$.)'
    return P(tier, typ + '-' + fam, q, ans_lim(val) if val is None else NUMDIV(val, tol=max(2e-3, abs(float(val)) * 2e-3)), sol)


L_TABLE = lesson(
    'When you can\'t (or don\'t want to) do algebra, you can estimate a limit numerically: plug in $x$ values closer and closer to $a$ and watch where the outputs are heading.',
    [('The method', '1. Pick $x$ values approaching $a$ from the **left**: $a - 0.1$, $a - 0.01$, $a - 0.001$.\n2. Pick values from the **right**: $a + 0.1$, $a + 0.01$, $a + 0.001$.\n3. If both columns settle toward the same number, that\'s your estimate. If they head to different numbers, the limit doesn\'t exist.'),
     ('Worked example', 'Estimate $\\lim_{x\\to 0}\\frac{\\sin(3x)}{x}$.\n| $x$ | $f(x)$ |\n|---|---|\n| $-0.1$ | $2.95520$ |\n| $-0.01$ | $2.99955$ |\n| $-0.001$ | $2.999996$ |\n| $0.001$ | $2.999996$ |\n| $0.01$ | $2.99955$ |\n| $0.1$ | $2.95520$ |\nBoth sides are closing in on $3$, so the limit is about $3$. (Later you\'ll see why it\'s exactly 3.)'),
     ('Recognizing exact values', 'Tables give decimals, so learn to spot the exact number: $0.33332$ is heading to $\\frac13$, $0.24999$ to $\\frac14$, $2.71826$ to $e$. When in doubt, a decimal like $0.3333$ is a fine answer too.')],
    ['Only checking one side. A limit can look fine from the left and be different from the right.', 'Trusting the far-away rows (like $x = a \\pm 0.1$) more than the close ones.', 'Plugging in $x = a$ itself. That\'s exactly the value the limit ignores, and it\'s often undefined.'],
    'Approach from both sides.\nWatch the rows closest to $a$.\nSides agree: that\'s the limit. Sides disagree: DNE.')


# ------------------------------------------------------------------ limit laws
A_, B_ = sp.symbols('A B')


def g_laws(r, tier):
    a = rnd(r, -3, 4)
    Av, Bv = rnd(r, -5, 6, (0,)), rnd(r, -4, 5, (0,))
    if tier == 1:
        c1, c2 = rnd(r, 2, 5), rnd(r, 2, 5)
        forms = [(c1 * A_ - c2 * B_, '%df(x) - %dg(x)' % (c1, c2), 'constant multiple and difference'),
                 (A_ * B_, 'f(x)g(x)', 'product'),
                 (A_ + c1 * B_, 'f(x) + %dg(x)' % c1, 'sum and constant multiple'),
                 (A_ ** 2 - B_, '\\left[f(x)\\right]^2 - g(x)', 'power and difference'),
                 (A_ / B_, '\\frac{f(x)}{g(x)}', 'quotient (allowed since the bottom limit isn\'t 0)')]
        expr, txt, laws = r.choice(forms)
        val = expr.subs({A_: Av, B_: Bv})
        q = 'Suppose $%s f(x) = %d$ and $%s g(x) = %d$. Find $%s \\left(%s\\right)$.' % (DLIM(a), Av, LIM(a), Bv, DLIM(a), txt)
        sol = 'Limit laws let you take the limit of each piece and combine (%s): replace $f(x)$ by $%d$ and $g(x)$ by $%d$: $$%s = %s$$' % (laws, Av, Bv, txt.replace('f(x)', '(%d)' % Av).replace('g(x)', '(%d)' % Bv), ex(val))
        return P(1, 'laws-fg', q, NUMDIV(val), sol)
    fam = r.choice(['poly', 'rat', 'mixed', 'root'])
    if fam == 'poly':
        cs = [rnd(r, -4, 4) for _ in range(3)]
        e = cs[0] * x ** 3 + cs[1] * x ** 2 + cs[2] * x + rnd(r, -9, 9)
        if e.is_number:
            return None
        val = e.subs(x, a)
        q = 'Use the limit laws to find $%s \\left(%s\\right)$.' % (DLIM(a), L(e))
        sol = 'Polynomials are built from $x$ and constants using sums, products and powers, so the limit laws say you can substitute directly: $$%s\\Big|_{x = %d} = %s$$' % (L(e), a, L(val))
    elif fam == 'rat':
        n1 = x ** 2 + rnd(r, -5, 5) * x + rnd(r, -6, 6); d1 = x + rnd(r, -6, 6)
        if d1.subs(x, a) == 0:
            return None
        e = n1 / d1; val = e.subs(x, a)
        q = 'Find $%s %s$.' % (DLIM(a), L(e))
        sol = 'The denominator at $x = %d$ is $%s \\ne 0$, so the quotient law applies and you can substitute directly: $$\\frac{%s}{%s} = %s$$' % (a, L(d1.subs(x, a)), L(n1.subs(x, a)), L(d1.subs(x, a)), ex(val))
    elif fam == 'root':
        Av = r.choice([4, 9, 16, 25]); c = rnd(r, 2, 4)
        val = sp.sqrt(Av) + c * Bv
        q = 'If $%s f(x) = %d$ and $%s g(x) = %d$, find $%s \\left(\\sqrt{f(x)} + %d\\,g(x)\\right)$.' % (DLIM(a), Av, LIM(a), Bv, DLIM(a), c)
        sol = 'Root law: $\\lim\\sqrt{f(x)} = \\sqrt{\\lim f(x)} = \\sqrt{%d} = %s$. Constant multiple: $\\lim %d g(x) = %d\\cdot %s$.\nTotal: $%s$.' % (Av, L(sp.sqrt(Av)), c, c, L(Bv), L(val))
    else:
        c = rnd(r, 2, 4)
        e_val = (Av * a + c) / (Bv ** 2)
        val = sp.Rational(Av * a + c, Bv ** 2)
        q = 'If $%s f(x) = %d$ and $%s g(x) = %d$, find $%s \\dfrac{x f(x) + %d}{\\left[g(x)\\right]^2}$.' % (DLIM(a), Av, LIM(a), Bv, DLIM(a), c)
        sol = 'Take each limit: $\\lim x = %d$, $\\lim f(x) = %d$, $\\lim [g(x)]^2 = %d^2 = %d$ (not 0, so the quotient law is fine).\n$$\\frac{(%d)(%d) + %d}{%d} = %s$$' % (a, Av, Bv, Bv ** 2, a, Av, c, Bv ** 2, ex(val))
    return P(2, 'laws-' + fam, q, NUMDIV(val), sol)


L_LAWS = lesson(
    'The limit laws say limits play nicely with arithmetic: the limit of a sum is the sum of the limits, and so on. They are why you can usually just plug in.',
    [('The laws', 'If $\\lim_{x\\to a} f(x) = A$ and $\\lim_{x\\to a} g(x) = B$ (both finite), then\n- Sum/difference: $\\lim (f \\pm g) = A \\pm B$\n- Constant multiple: $\\lim c\\,f = cA$\n- Product: $\\lim fg = AB$\n- Quotient: $\\lim \\frac fg = \\frac AB$, **only if** $B \\ne 0$\n- Power and root: $\\lim f^n = A^n$, $\\lim \\sqrt[n]{f} = \\sqrt[n]{A}$ (for even $n$, need $A \\ge 0$)'),
     ('Worked example', 'Given $\\lim_{x\\to 2} f(x) = 3$ and $\\lim_{x\\to 2} g(x) = -1$: $$\\lim_{x\\to 2}\\left(4f(x) - [g(x)]^2\\right) = 4(3) - (-1)^2 = 11$$'),
     ('Direct substitution', 'Because of these laws, polynomials and rational functions (with nonzero denominator) can be evaluated by plugging in: $\\lim_{x\\to 2}(x^2 + 3x) = 4 + 6 = 10$.\nIf plugging in gives $\\frac{0}{0}$, the laws don\'t apply directly. That\'s a signal to do algebra first (next skill).')],
    ['Using the quotient law when the denominator\'s limit is 0.', 'Forgetting to square a negative correctly: $(-1)^2 = 1$.', 'Mixing up $f(a)$ and $\\lim_{x\\to a}f(x)$. The laws are about limits.'],
    'Limits split across $+$, $-$, $\\times$, $\\div$, powers.\nQuotient law needs a nonzero bottom.\nPolynomials: just plug in.')


# ------------------------------------------------------------------ algebraic limits
def g_alg(r, tier):
    if tier == 1:
        fam = r.choice(['factor', 'factor2', 'rationalize', 'diffsq'])
        a = rnd(r, -5, 5, (0,))
        if fam == 'factor':
            b = rnd(r, -6, 6, (-a,))
            num = sp.expand((x - a) * (x + b)); e = num / (x - a); val = a + b
            q = 'Find $%s \\dfrac{%s}{%s}$.' % (DLIM(a), L(num), L(x - a))
            sol = 'Plugging in $x = %d$ gives $\\frac{0}{0}$, so simplify first. Factor the top: $%s = (%s)(%s)$.\nCancel the common factor $(%s)$ (fine, since $x \\ne %d$ in a limit): $$%s (%s) = %s$$' % (a, L(num), L(x - a), L(x + b), L(x - a), a, LIM(a), L(x + b), L(val))
        elif fam == 'factor2':
            b, c = rnd(r, -5, 5, (a,)), rnd(r, -5, 5, (a,))
            num, den = sp.expand((x - a) * (x - b)), sp.expand((x - a) * (x - c))
            e = num / den; val = sp.Rational(a - b, a - c)
            q = 'Find $%s \\dfrac{%s}{%s}$.' % (DLIM(a), L(num), L(den))
            sol = 'Direct substitution gives $\\frac00$. Factor both: $$\\frac{(%s)(%s)}{(%s)(%s)} = \\frac{%s}{%s}$$ Now plug in $x = %d$: $\\frac{%d}{%d} = %s$.' % (L(x - a), L(x - b), L(x - a), L(x - c), L(x - b), L(x - c), a, a - b, a - c, L(val))
        elif fam == 'diffsq':
            a = abs(a) + 1
            e = (x ** 2 - a ** 2) / (x - a); val = 2 * a
            q = 'Find $%s \\dfrac{x^2 - %d}{x - %d}$.' % (DLIM(a), a * a, a)
            sol = 'It\'s $\\frac00$ at $x = %d$. Difference of squares: $x^2 - %d = (x - %d)(x + %d)$. Cancel to get $x + %d$, then plug in: $%d + %d = %d$.' % (a, a * a, a, a, a, a, a, 2 * a)
        else:
            m = rnd(r, 1, 5); k = rnd(r, -3, 6); c = m * m - k
            e = (sp.sqrt(x + k) - m) / (x - c); val = sp.Rational(1, 2 * m)
            q = 'Find $%s \\dfrac{\\sqrt{%s} - %d}{%s}$.' % (DLIM(c), L(x + k), m, L(x - c))
            sol = ('At $x = %d$ this is $\\frac00$. Multiply top and bottom by the conjugate $\\sqrt{%s} + %d$:\n'
                   '$$\\frac{(%s) - %d}{(%s)(\\sqrt{%s} + %d)} = \\frac{%s}{(%s)(\\sqrt{%s} + %d)} = \\frac{1}{\\sqrt{%s} + %d}$$\n'
                   'Now plug in: $\\frac{1}{%d + %d} = %s$.') % (c, L(x + k), m, L(x + k), m * m, L(x - c), L(x + k), m, L(x - c), L(x - c), L(x + k), m, L(x + k), m, m, m, L(val))
        check_lim(e, a if fam != 'rationalize' else c, val)
        return P(1, 'alg-' + fam, q, NUMDIV(val), sol)
    fam = r.choice(['cube', 'complex', 'rat2', 'factor-h', 'quad-ratl'])
    if fam == 'cube':
        a = rnd(r, -3, 3, (0,))
        e = (x ** 3 - a ** 3) / (x - a); val = 3 * a * a
        q = 'Find $%s \\dfrac{x^3 %s}{%s}$.' % (DLIM(a), ('- %d' % a ** 3) if a > 0 else ('+ %d' % -a ** 3), L(x - a))
        sol = 'Difference (or sum) of cubes: $x^3 - a^3 = (x - a)(x^2 + ax + a^2)$ with $a = %d$.\nCancel $(%s)$, leaving $x^2 + (%d)x + %d$. Plug in $x = %d$: $%d + %d + %d = %d$.' % (a, L(x - a), a, a * a, a, a * a, a * a, a * a, 3 * a * a)
        check_lim(e, a, val)
    elif fam == 'complex':
        a = rnd(r, 2, 9)
        e = (1 / x - sp.Rational(1, a)) / (x - a); val = sp.Rational(-1, a * a)
        q = 'Find $%s \\dfrac{\\frac{1}{x} - \\frac{1}{%d}}{%s}$.' % (DLIM(a), a, L(x - a))
        sol = 'Combine the top over a common denominator: $\\frac1x - \\frac1{%d} = \\frac{%d - x}{%dx}$.\nSo the expression is $\\frac{%d - x}{%dx(%s)} = \\frac{-(%s)}{%dx(%s)} = -\\frac{1}{%dx}$.\nPlug in $x = %d$: $-\\frac{1}{%d}$.' % (a, a, a, a, a, L(x - a), L(x - a), a, L(x - a), a, a, a * a)
        check_lim(e, a, val)
    elif fam == 'rat2':
        m = rnd(r, 2, 4); n_ = m + rnd(r, 1, 3)
        e = (sp.sqrt(x + m * m) - m) / (sp.sqrt(x + n_ * n_) - n_); val = sp.Rational(n_, m)
        q = 'Find $%s \\dfrac{\\sqrt{x + %d} - %d}{\\sqrt{x + %d} - %d}$.' % (DLIM(0), m * m, m, n_ * n_, n_)
        sol = ('Both top and bottom are $0$ at $x = 0$. Rationalize both by multiplying by both conjugates:\n'
               '$$\\frac{x}{\\sqrt{x + %d} + %d}\\cdot\\frac{\\sqrt{x + %d} + %d}{x} = \\frac{\\sqrt{x + %d} + %d}{\\sqrt{x + %d} + %d}$$\n'
               'Plug in $x = 0$: $\\frac{%d + %d}{%d + %d} = %s$.') % (m * m, m, n_ * n_, n_, n_ * n_, n_, m * m, m, n_, n_, m, m, L(val))
        check_lim(e, 0, val)
    elif fam == 'factor-h':
        a, b = rnd(r, 1, 4), rnd(r, -5, 5, (0,))
        e = ((x + a) ** 2 - a ** 2 + b * x) / x; val = 2 * a + b
        q = 'Find $%s \\dfrac{(x + %d)^2 - %d %s}{x}$.' % (DLIM(0), a, a * a, ('+ %dx' % b) if b > 0 else ('- %dx' % -b))
        sol = 'Expand the top: $x^2 + %dx + %d - %d %s = x^2 + %dx$.\nDivide by $x$: $x + %d$. Plug in $0$: $%d$.' % (2 * a, a * a, a * a, ('+ %dx' % b) if b > 0 else ('- %dx' % -b), 2 * a + b, 2 * a + b, 2 * a + b)
        check_lim(e, 0, val)
    else:
        a = rnd(r, -4, 4, (0,)); p, s = rnd(r, 1, 3), rnd(r, -5, 5, (-a,))
        num = sp.expand((x - a) * (p * x + s)); den = sp.expand((x - a) ** 2 * 0 + (x ** 2 - a ** 2))
        e = num / den; val = sp.Rational(p * a + s, 2 * a)
        if a == 0:
            return None
        q = 'Find $%s \\dfrac{%s}{%s}$.' % (DLIM(a), L(num), L(den))
        sol = 'At $x = %d$ both top and bottom are $0$. Factor: $$\\frac{(%s)(%s)}{(%s)(%s)} = \\frac{%s}{%s}$$ Plug in $x = %d$: $\\frac{%d}{%d} = %s$.' % (a, L(x - a), L(p * x + s), L(x - a), L(x + a), L(p * x + s), L(x + a), a, p * a + s, 2 * a, L(val))
        check_lim(e, a, val)
    return P(2, 'alg-' + fam, q, NUMDIV(val), sol)


L_ALG = lesson(
    'When plugging in gives $\\frac{0}{0}$, the limit isn\'t automatically undefined. It means there\'s a hidden common factor. Do some algebra to cancel it, then plug in.',
    [('Why $\\frac00$ is a clue', '$\\frac00$ is called an **indeterminate form**: the answer could be anything. A limit never uses the value at $x = a$ itself, so if two expressions agree everywhere except at $a$, they have the same limit there. Canceling a factor of $(x - a)$ gives such an expression.'),
     ('Factoring', 'Find $\\lim_{x\\to 3}\\frac{x^2 - x - 6}{x - 3}$.\n1. Plug in: $\\frac{9 - 3 - 6}{0} = \\frac00$. Indeterminate.\n2. Factor: $\\frac{(x - 3)(x + 2)}{x - 3}$.\n3. Cancel: $x + 2$.\n4. Plug in: $3 + 2 = 5$.\nHandy factorizations: $a^2 - b^2 = (a - b)(a + b)$, $a^3 - b^3 = (a - b)(a^2 + ab + b^2)$.'),
     ('Rationalizing', 'For square roots, multiply by the **conjugate**. Find $\\lim_{x\\to 0}\\frac{\\sqrt{x + 9} - 3}{x}$:\n$$\\frac{\\sqrt{x + 9} - 3}{x}\\cdot\\frac{\\sqrt{x + 9} + 3}{\\sqrt{x + 9} + 3} = \\frac{x}{x(\\sqrt{x + 9} + 3)} = \\frac{1}{\\sqrt{x + 9} + 3}$$\nPlug in: $\\frac{1}{6}$.'),
     ('Complex fractions', 'If there are fractions inside fractions, combine them over a common denominator first. Then a factor usually cancels.')],
    ['Writing "$\\frac00$, so DNE". $\\frac00$ means do more work.', 'Multiplying only the top by the conjugate.', 'Canceling terms that are added, like $\\frac{x + 3}{x} \\to 3$. Only cancel **factors**.'],
    'Plug in first.\n$\\frac{\\text{nonzero}}{\\text{nonzero}}$: done. $\\frac00$: factor, rationalize, or combine fractions.\nCancel the common factor, then plug in.')


# ------------------------------------------------------------------ one-sided limits
def g_onesided(r, tier):
    c = rnd(r, -3, 3)
    if tier == 1:
        m1, b1, m2, b2 = rnd(r, -3, 3, (0,)), rnd(r, -5, 5), rnd(r, -3, 3, (0,)), rnd(r, -5, 5)
        p1, p2 = m1 * x + b1, x ** 2 + b2 if r.random() < 0.5 else m2 * x + b2
        side = r.choice(['-', '+', ''])
        lv, rv = p1.subs(x, c), p2.subs(x, c)
        val = lv if side == '-' else rv if side == '+' else (lv if lv == rv else None)
        q = 'Let $$f(x) = \\begin{cases} %s & x < %d \\\\ %s & x \\ge %d \\end{cases}$$ Find $%s f(x)$.%s' % (L(p1), c, L(p2), c, DLIM(c, side), TYPE_DNE if side == '' else '')
        sol = 'For $x < %d$, use the top piece: $\\lim_{x\\to %d^-} f(x) = %s = %s$.\nFor $x > %d$, use the bottom piece: $\\lim_{x\\to %d^+} f(x) = %s = %s$.\n' % (c, c, L(p1).replace('x', '(%d)' % c), L(lv), c, c, L(p2).replace('x', '(%d)' % c), L(rv))
        if side == '':
            sol += 'The two-sided limit exists only if these agree. ' + ('They do, so it\'s $%s$.' % L(lv) if val is not None else 'They don\'t, so the limit does not exist.')
        else:
            sol += 'You were asked for the %s-hand limit: $%s$.' % ('left' if side == '-' else 'right', L(val))
        return P(1, 'piece-' + ('two' if side == '' else 'one'), q, ans_lim(val), sol)
    fam = r.choice(['abs', 'floor', 'findk', 'abs2'])
    if fam in ('abs', 'abs2'):
        a = rnd(r, -4, 4); k = rnd(r, 2, 6); side = r.choice(['-', '+'])
        if fam == 'abs':
            e = k * sp.Abs(x - a) / (x - a); txt = '\\frac{%d\\left|%s\\right|}{%s}' % (k, L(x - a), L(x - a))
        else:
            b = rnd(r, 1, 4)
            e = (x ** 2 - a ** 2) / sp.Abs(x - a) if a != 0 else (x ** 2 + b * x) / sp.Abs(x)
            txt = ('\\frac{x^2 - %d}{\\left|%s\\right|}' % (a * a, L(x - a))) if a != 0 else '\\frac{x^2 + %dx}{\\left|x\\right|}' % b
        val = sp.limit(e, x, a, side)
        q = 'Find $%s %s$.' % (DLIM(a, side), txt)
        neg = side == '-'
        absr = ('-(%s)' % L(x - a)) if neg else L(x - a)
        sol = 'When $x \\to %d^{%s}$, $%s$ is %s, so $\\left|%s\\right| = %s$.\n' % (a, side, L(x - a), 'negative' if neg else 'positive', L(x - a), absr)
        if fam == 'abs':
            sol += 'Then $$\\frac{%d\\left|%s\\right|}{%s} = \\frac{%d\\cdot %s}{%s} = %s$$ for every $x$ on that side, so the limit is $%s$.' % (k, L(x - a), L(x - a), k, '\\left(' + absr + '\\right)' if neg else absr, L(x - a), L(val), L(val))
        elif a != 0:
            sol += 'Factor the top: $x^2 - %d = (%s)(%s)$. Then $$\\frac{(%s)(%s)}{%s} = %s(%s)$$ Plug in $x = %d$: the limit is $%s$.' % (a * a, L(x - a), L(x + a), L(x - a), L(x + a), absr, '-' if neg else '', L(x + a), a, L(val))
        else:
            sol += 'Factor the top: $x^2 + %dx = x(x + %d)$. Then $$\\frac{x(x + %d)}{%s} = %s(x + %d)$$ Plug in $x = 0$: the limit is $%s$.' % (b, b, b, absr, '-' if neg else '', b, L(val))
        return P(2, 'one-' + fam, q, NUMDIV(val), sol)
    if fam == 'floor':
        n0 = rnd(r, -3, 4); k = rnd(r, 2, 4); side = r.choice(['-', '+'])
        fl = n0 - 1 if side == '-' else n0
        val = k * fl + n0
        q = 'Let $\\lfloor x\\rfloor$ be the greatest integer $\\le x$. Find $%s \\left(%d\\lfloor x\\rfloor + x\\right)$.' % (DLIM(n0, side), k)
        sol = 'Just %s $%d$, $\\lfloor x\\rfloor = %d$ (for example $\\lfloor %s\\rfloor = %d$). And $x \\to %d$.\nSo the limit is $%d(%d) + (%d) = %d$.' % ('left of' if side == '-' else 'right of', n0, fl, num_str(n0 - 0.1 if side == '-' else n0 + 0.1, 1), fl, n0, k, fl, n0, val)
        return P(2, 'one-floor', q, NUMDIV(val), sol)
    k = sp.Symbol('k')
    m, b = rnd(r, 1, 4), rnd(r, -5, 5)
    p1 = k * x + b; p2 = x ** 2 - m * k
    if c == 0:
        return None
    ks = sp.solve(sp.Eq(p1.subs(x, c), p2.subs(x, c)), k)
    if len(ks) != 1:
        return None
    kv = ks[0]
    q = 'Let $$f(x) = \\begin{cases} kx %s & x < %d \\\\ x^2 - %dk & x \\ge %d \\end{cases}$$ Find the value of $k$ for which $%s f(x)$ exists.' % (('+ %d' % b) if b > 0 else ('- %d' % -b) if b < 0 else '', c, m, c, DLIM(c))
    sol = 'The limit exists when the one-sided limits match.\nLeft: $%s$. Right: $%s$.\nSet them equal: $%s = %s$, so $k = %s$.' % (L(p1.subs(x, c)), L(p2.subs(x, c)), L(p1.subs(x, c)), L(p2.subs(x, c)), L(kv))
    return P(2, 'one-findk', q, NUM(kv), sol)


L_ONESIDED = lesson(
    'A one-sided limit looks at only one side of a point: $x \\to a^-$ from the left (values less than $a$), $x \\to a^+$ from the right. They\'re essential for piecewise functions, absolute values, and anything with a jump.',
    [('The key fact', '$$\\lim_{x\\to a} f(x) = L \\iff \\lim_{x\\to a^-} f(x) = L \\text{ and } \\lim_{x\\to a^+} f(x) = L$$\nIf the one-sided limits differ, the two-sided limit does not exist.'),
     ('Piecewise functions', 'Let $f(x) = 2x + 1$ for $x < 1$ and $f(x) = x^2 + 4$ for $x \\ge 1$.\n- Left of 1, use $2x + 1$: $\\lim_{x\\to 1^-} f(x) = 3$.\n- Right of 1, use $x^2 + 4$: $\\lim_{x\\to 1^+} f(x) = 5$.\n- They differ, so $\\lim_{x\\to 1} f(x)$ does not exist.'),
     ('Absolute values', 'Rewrite $|x - a|$ depending on the side: for $x > a$ it\'s $x - a$; for $x < a$ it\'s $-(x - a)$.\nExample: $\\lim_{x\\to 2^-}\\frac{|x - 2|}{x - 2} = \\lim_{x\\to 2^-}\\frac{-(x - 2)}{x - 2} = -1$, while from the right it\'s $+1$.')],
    ['Using the wrong piece (check which inequality matches the side you approach from).', 'Forgetting the minus sign when removing $|x - a|$ on the left side.', 'Concluding a two-sided limit exists after checking only one side.'],
    '$a^-$: from the left (smaller $x$). $a^+$: from the right.\nTwo-sided limit exists only when both sides agree.\n$|x - a| = -(x - a)$ on the left.')


# ------------------------------------------------------------------ infinite limits
INF_OPTS = ['$\\infty$', '$-\\infty$', 'Does not exist (the sides go to different infinities)', 'A finite number']


def inf_choice(v):
    return CHOICE(INF_OPTS, 0 if v == oo else 1 if v == -oo else 2)


def g_inflim(r, tier):
    if tier == 1:
        fam = r.choice(['simple', 'va'])
        if fam == 'simple':
            a = rnd(r, -4, 4); k = rnd(r, 1, 6) * r.choice([1, -1]); nn = r.choice([1, 2]); side = r.choice(['-', '+', ''])
            e = k / (x - a) ** nn
            lv, rv = sp.limit(e, x, a, '-'), sp.limit(e, x, a, '+')
            v = lv if side == '-' else rv if side == '+' else (lv if lv == rv else None)
            q = 'Find $%s %s$.' % (DLIM(a, side), L(e))
            sol = 'The top is $%d$ and the bottom $%s$ goes to $0$, so the fraction blows up. Check the sign.\n' % (k, L((x - a) ** nn))
            if nn == 2:
                sol += 'The bottom is a square, so it\'s positive on both sides. A %s number over a tiny positive number is $%s$ on both sides.' % ('positive' if k > 0 else 'negative', L(lv))
            else:
                sol += 'Left of $%d$, $x - %s < 0$, giving $%s$. Right of $%d$, $x - %s > 0$, giving $%s$.' % (a, L(a), L(lv), a, L(a), L(rv))
            if side == '' and v is None:
                sol += ' The sides disagree, so the two-sided limit does not exist.'
            else:
                sol += ' So the answer is $%s$.' % L(v)
            return P(1, 'inf-simple', q, inf_choice(v), sol)
        a, b = r.sample(range(-5, 6), 2)
        e = (x - a) / ((x - a) * (x - b))
        q = 'The function $f(x) = \\dfrac{%s}{%s}$ is undefined at two values of $x$. Where is its vertical asymptote? Give the $x$-value.' % (L(x - a), L(sp.expand((x - a) * (x - b))))
        sol = 'Factor the bottom: $(%s)(%s)$. The factor $(%s)$ cancels with the top, so $x = %d$ is a **hole**, not an asymptote.\nThe factor $(%s)$ remains in the denominator, so $f \\to \\pm\\infty$ as $x \\to %d$: the vertical asymptote is $x = %d$.' % (L(x - a), L(x - b), L(x - a), a, L(x - b), b, b)
        assert sp.limit(e, x, b, '+').is_infinite and sp.limit(e, x, a).is_finite
        return P(1, 'inf-va', q, NUM(b), sol)
    fam = r.choice(['rat', 'log', 'tan', 'rat2'])
    side = r.choice(['-', '+'])
    if fam == 'rat':
        a = rnd(r, -4, 4); b = rnd(r, -4, 4, (a,)); c = rnd(r, -5, 5, (a,))
        e = (x - c) / ((x - a) * (x - b))
        v = sp.limit(e, x, a, side)
        q = 'Find $%s \\dfrac{%s}{%s}$.' % (DLIM(a, side), L(x - c), L(sp.expand((x - a) * (x - b))))
        sg = lambda t: 'positive' if t > 0 else 'negative'
        sol = 'Factor the bottom: $(%s)(%s)$. Plug $x = %d$ into everything except the factor that goes to $0$:\n- the top $%s \\to %d$ (%s)\n- $%s \\to %d$ (%s)\n- $%s \\to 0$ through %s values, since $x$ is %s $%d$\nCombine the signs: the fraction is %s and huge, so the limit is $%s$.' % (
            L(x - a), L(x - b), a, L(x - c), a - c, sg(a - c), L(x - b), a - b, sg(a - b), L(x - a), 'negative' if side == '-' else 'positive', 'just below' if side == '-' else 'just above', a, sg(v), L(v))
    elif fam == 'rat2':
        a = rnd(r, -4, 4); k = rnd(r, 1, 5)
        e = (x + k - a) / (a - x) ** 2 * r.choice([1, -1])
        v = sp.limit(e, x, a, side)
        q = 'Find $%s %s$.' % (DLIM(a, side), L(e))
        sol = 'The bottom is a square, so it\'s a tiny **positive** number on both sides. The top goes to $%s$. So the fraction goes to $%s$ (from either side).' % (L(sp.numer(sp.together(e)).subs(x, a)), L(v))
    elif fam == 'log':
        k = rnd(r, 1, 4)
        e = sp.log(x - k); side = '+'
        v = -oo
        q = 'Find $%s \\ln(%s)$.' % (DLIM(k, '+'), L(x - k))
        sol = 'As $x \\to %d^+$, the input $x - %d \\to 0^+$. Since $\\ln t \\to -\\infty$ as $t \\to 0^+$, the limit is $-\\infty$. (The line $x = %d$ is a vertical asymptote.)' % (k, k, k)
    else:
        k = r.choice([1, 2, 3])
        e = k * sp.tan(x); a = sp.pi / 2
        v = sp.limit(e, x, a, side)
        q = 'Find $%s %s\\tan x$.' % (DLIM(sp.pi / 2, side), '' if k == 1 else k)
        sol = '$\\tan x = \\frac{\\sin x}{\\cos x}$. Near $\\frac\\pi2$, $\\sin x \\to 1$ and $\\cos x \\to 0$. %s, $\\cos x$ is %s, so the limit is $%s$.' % ('Just left of $\\frac\\pi2$ (first quadrant)' if side == '-' else 'Just right of $\\frac\\pi2$ (second quadrant)', 'a small positive number' if side == '-' else 'a small negative number', L(v))
    assert v in (oo, -oo)
    return P(2, 'inf-' + fam, q, inf_choice(v), sol)


_EXV = GRAPH((-3, 5), (-6, 6), curves=[(1 / (x - 1), -3, 5)], vlines=[1], alt='y = 1/(x - 1) with a vertical asymptote at x = 1')
L_INFLIM = lesson(
    'Sometimes a function doesn\'t settle at a number. It shoots up or down without bound. We write $\\lim_{x\\to a} f(x) = \\infty$ (or $-\\infty$), and the line $x = a$ is a **vertical asymptote**.',
    [('Spotting them', 'If plugging in gives $\\frac{\\text{nonzero}}{0}$, the limit is infinite (or one-sided infinite). Your only job is to figure out the **sign** on each side.\nExample: $f(x) = \\frac{1}{x - 1}$.' + _EXV + 'Just left of 1, $x - 1$ is a tiny negative number, so $f \\to -\\infty$. Just right of 1, $f \\to +\\infty$. The two-sided limit does not exist.'),
     ('Sign analysis, step by step', '1. Factor the denominator.\n2. Plug in $a$ everywhere except the factor that goes to 0.\n3. Decide whether that factor is a tiny positive or tiny negative number on the side you\'re approaching.\n4. Multiply the signs.\nExample: $\\lim_{x\\to 2^+}\\frac{x + 1}{(x - 2)(x + 3)}$: top $\\to 3$, $(x + 3) \\to 5$, $(x - 2) \\to 0^+$. Signs: $\\frac{+}{(+)(+)}$, so $+\\infty$.'),
     ('Holes vs asymptotes', 'A zero of the denominator is a vertical asymptote **only if it doesn\'t cancel**. In $\\frac{x - 3}{(x - 3)(x + 1)}$, $x = 3$ cancels (a hole) and $x = -1$ is the asymptote.\nEven powers like $(x - a)^2$ are positive on both sides, so the function goes the same direction on both sides.')],
    ['Calling every zero of the denominator an asymptote without checking for cancellation.', 'Getting the sign wrong on one side. Test a number like $a - 0.01$ if unsure.', 'Saying $\\frac{5}{0} = 0$.'],
    '$\\frac{\\text{nonzero}}{0}$: infinite limit. Find the sign on each side.\nCanceled factor: hole. Leftover factor: vertical asymptote.\nEven power: same direction both sides.')


# ------------------------------------------------------------------ limits at infinity
def g_liminf(r, tier):
    if tier == 1:
        fam = r.choice(['same', 'lower', 'same3'])
        a, c = rnd(r, -7, 7, (0,)), rnd(r, 1, 7)
        if fam == 'same':
            e = (a * x ** 2 + rnd(r, -5, 5) * x + rnd(r, -5, 5)) / (c * x ** 2 + rnd(r, -5, 5)); val = sp.Rational(a, c); why = 'The degrees are equal (both 2), so the limit is the ratio of leading coefficients: $\\frac{%d}{%d}$.' % (a, c)
        elif fam == 'same3':
            e = (a * x ** 3 - 2 * x) / (c * x ** 3 + rnd(r, 1, 9) * x ** 2 + 1); val = sp.Rational(a, c); why = 'Same degree (3) top and bottom: ratio of leading coefficients $\\frac{%d}{%d}$.' % (a, c)
        else:
            e = (a * x + rnd(r, -5, 5)) / (c * x ** 2 + rnd(r, 1, 9)); val = 0; why = 'The bottom has the higher degree, so the fraction shrinks to $0$.'
        side = r.choice([oo, -oo])
        assert sp.limit(e, x, side) == val
        q = 'Find $%s %s$.' % (DLIM(side), L(e))
        sol = 'Divide every term by the highest power of $x$ in the denominator. Every term with $x$ in its denominator goes to $0$. ' + why + ' So the limit is $%s$.' % L(val)
        return P(1, 'inf-' + fam, q, NUM(val), sol)
    fam = r.choice(['sqrtneg', 'sqrtpos', 'conj', 'exp', 'ha'])
    a, c = rnd(r, 1, 5), rnd(r, 1, 5)
    if fam in ('sqrtneg', 'sqrtpos'):
        side = -oo if fam == 'sqrtneg' else oo
        a2 = r.choice([1, 4, 9, 16]); d = rnd(r, -5, 5)
        e = sp.sqrt(a2 * x ** 2 + rnd(r, 1, 6)) / (c * x + d)
        val = sp.limit(e, x, side)
        q = 'Find $%s %s$.' % (DLIM(side), L(e))
        sol = 'Factor $x^2$ out of the square root, remembering $\\sqrt{x^2} = |x|$, and %s.\nTop: $\\sqrt{%d x^2 + \\dots} \\approx %s|x|$. Bottom $\\approx %dx$.\nSo the ratio $\\to \\frac{%s|x|}{%dx} = %s$.' % ('for $x \\to -\\infty$, $|x| = -x$' if side == -oo else 'for $x \\to \\infty$, $|x| = x$', a2, L(sp.sqrt(a2)), c, L(sp.sqrt(a2)), c, L(val))
    elif fam == 'conj':
        b = rnd(r, -8, 8, (0,))
        e = sp.sqrt(x ** 2 + b * x) - x; val = sp.Rational(b, 2)
        q = 'Find $%s \\left(%s\\right)$.' % (DLIM(oo), L(e))
        sol = 'This is $\\infty - \\infty$, so multiply by the conjugate:\n$$\\frac{(x^2 + %s) - x^2}{\\sqrt{x^2 + %s} + x} = \\frac{%dx}{\\sqrt{x^2 + %s} + x}$$\nDivide top and bottom by $x$: $\\frac{%d}{\\sqrt{1 + %s/x} + 1} \\to \\frac{%d}{2} = %s$.' % (L(b * x), L(b * x), b, L(b * x), b, L(b), b, L(val))
    elif fam == 'exp':
        side = r.choice([oo, -oo]); p, s = rnd(r, 1, 6), rnd(r, 1, 6)
        e = (p * sp.exp(x) + rnd(r, 1, 5)) / (s * sp.exp(x) + 1) if r.random() < 0.6 else (p * sp.exp(x) - 3) / (s * sp.exp(x) + 2)
        val = sp.limit(e, x, side)
        q = 'Find $%s %s$.' % (DLIM(side), L(e))
        sol = ('As $x \\to \\infty$, $e^x$ dominates. Divide top and bottom by $e^x$: the constants become $\\frac{c}{e^x} \\to 0$, leaving $%s$.' if side == oo else 'As $x \\to -\\infty$, $e^x \\to 0$. Drop the $e^x$ terms and keep the constants: $%s$.') % ex(val)
    else:
        p = rnd(r, 1, 5)
        e = p * x / sp.sqrt(x ** 2 + 1)
        opts = ['$y = %d$ only' % p, '$y = %d$ and $y = -%d$' % (p, p), '$y = 0$ only', 'There are none']
        q = 'Which horizontal asymptotes does $f(x) = \\dfrac{%dx}{\\sqrt{x^2 + 1}}$ have?' % p
        sol = 'Check both directions. As $x \\to \\infty$, $\\sqrt{x^2 + 1} \\approx x$, so $f \\to %d$. As $x \\to -\\infty$, $\\sqrt{x^2 + 1} \\approx |x| = -x$, so $f \\to -%d$.\nTwo different horizontal asymptotes: $y = %d$ and $y = -%d$.' % (p, p, p, p)
        assert sp.limit(e, x, oo) == p and sp.limit(e, x, -oo) == -p
        return P(2, 'inf-ha', q, CHOICE(opts, 1), sol)
    return P(2, 'inf-' + fam, q, NUM(val), sol)


_EXHA = GRAPH((-10, 10), (-2, 4), curves=[((2 * x ** 2 + 1) / (x ** 2 + 3), -10, 10)], hlines=[2], alt='Graph approaching y = 2')
L_LIMINF = lesson(
    'Limits at infinity ask what happens to $f(x)$ as $x$ grows without bound ($x \\to \\infty$) or heads far left ($x \\to -\\infty$). If $f$ settles toward a number $L$, the line $y = L$ is a **horizontal asymptote**.',
    [('Rational functions: compare degrees', 'Look at the highest powers on top and bottom.\n- Bottom degree bigger: limit is $0$.\n- Same degree: limit is the ratio of leading coefficients.\n- Top degree bigger: no horizontal asymptote (it heads to $\\pm\\infty$).\nExample: $\\lim_{x\\to\\infty}\\frac{2x^2 + 1}{x^2 + 3} = \\frac{2}{1} = 2$.' + _EXHA),
     ('Why it works', 'Divide every term by the highest power in the denominator:\n$$\\frac{2x^2 + 1}{x^2 + 3} = \\frac{2 + 1/x^2}{1 + 3/x^2} \\to \\frac{2 + 0}{1 + 0} = 2$$\nAny constant over a power of $x$ goes to $0$.'),
     ('Square roots and $-\\infty$', '$\\sqrt{x^2} = |x|$, which equals $-x$ when $x$ is negative. So $\\lim_{x\\to -\\infty}\\frac{\\sqrt{4x^2 + 1}}{x} = \\frac{2|x|}{x} = -2$, while at $+\\infty$ it\'s $2$. Always check both directions.\nFor $\\infty - \\infty$ forms like $\\sqrt{x^2 + 6x} - x$, multiply by the conjugate.'),
     ('Exponentials', 'As $x \\to \\infty$, $e^x$ beats any constant; as $x \\to -\\infty$, $e^x \\to 0$. So $\\frac{3e^x + 1}{e^x + 2} \\to 3$ to the right and $\\to \\frac12$ to the left.')],
    ['Assuming the limit at $-\\infty$ matches the limit at $\\infty$.', 'Treating $\\sqrt{x^2}$ as $x$ for negative $x$.', 'Thinking a graph can never cross its horizontal asymptote (it can; the asymptote only describes the far ends).'],
    'Compare degrees: bottom bigger $\\to 0$, equal $\\to$ ratio of leading coefficients.\n$\\sqrt{x^2} = |x|$.\nCheck $x \\to \\infty$ and $x \\to -\\infty$ separately.')


# ------------------------------------------------------------------ squeeze theorem
def g_squeeze(r, tier):
    if tier == 1:
        fam = r.choice(['bounds', 'trig0', 'trigc'])
        if fam == 'bounds':
            a, m, v = rnd(r, -4, 4), rnd(r, -4, 4), rnd(r, -6, 6)
            lo = sp.expand(m * (x - a) + v); hi = sp.expand((x - a) ** 2 + m * (x - a) + v)
            q = 'Suppose $%s \\le f(x) \\le %s$ for all $x$ near $%d$. Find $%s f(x)$.' % (L(lo), L(hi), a, DLIM(a))
            sol = 'Find the limits of the two bounds at $x = %d$:\n- Lower: $%s \\to %d$.\n- Upper: $%s \\to %d$.\nBoth squeeze toward $%d$, so by the squeeze theorem $%s f(x) = %d$.' % (a, L(lo), v, L(hi), v, v, LIM(a), v)
            assert lo.subs(x, a) == v == hi.subs(x, a)
            return P(1, 'sq-bounds', q, NUM(v), sol)
        k = rnd(r, 1, 5); nn = r.choice([1, 2, 3]); fn = r.choice(['sin', 'cos']); c = 0 if fam == 'trig0' else rnd(r, -5, 5, (0,))
        e = c + x ** nn * (sp.sin(sp.Rational(k) / x) if fn == 'sin' else sp.cos(sp.Rational(k) / x))
        xn = 'x' if nn == 1 else 'x^%d' % nn
        q = 'Find $%s \\left(%s%s\\%s\\left(\\frac{%d}{x}\\right)\\right)$.' % (DLIM(0), ('%d + ' % c) if c else '', xn, fn, k)
        absx = '|x|' if nn == 1 else xn if nn == 2 else '|x|^3'
        sol = 'You can\'t plug in (the $\\%s(%d/x)$ part wiggles infinitely fast). But $-1 \\le \\%s\\left(\\frac{%d}{x}\\right) \\le 1$, so $$-%s \\le %s\\%s\\left(\\tfrac{%d}{x}\\right) \\le %s$$ Both bounds go to $0$, so the middle does too.' % (fn, k, fn, k, absx, xn, fn, k, absx)
        sol += (' Adding $%d$, the limit is $%d$.' % (c, c)) if c else ' The limit is $0$.'
        return P(1, 'sq-trig', q, NUM(c), sol)
    fam = r.choice(['ratio', 'decay', 'bounds2', 'cosx2'])
    if fam == 'ratio':
        a, b = rnd(r, 1, 6), rnd(r, 1, 6)
        e = (a * x + sp.sin(x)) / (b * x + sp.cos(x)); val = sp.Rational(a, b)
        q = 'Find $%s \\dfrac{%dx + \\sin x}{%dx + \\cos x}$.' % (DLIM(oo), a, b)
        sol = 'Divide top and bottom by $x$: $\\frac{%d + \\frac{\\sin x}{x}}{%d + \\frac{\\cos x}{x}}$.\nSqueeze: $-\\frac1x \\le \\frac{\\sin x}{x} \\le \\frac1x$ for $x > 0$, and both bounds $\\to 0$, so $\\frac{\\sin x}{x} \\to 0$ (same for cosine).\nLimit: $\\frac{%d}{%d} = %s$.' % (a, b, a, b, L(val))
    elif fam == 'decay':
        k = rnd(r, 2, 6); c = rnd(r, -5, 5)
        val = c
        q = 'Find $%s \\left(%d + \\dfrac{%d + \\cos x}{x^2}\\right)$.' % (DLIM(oo), c, k) if c else 'Find $%s \\dfrac{%d + \\cos x}{x^2}$.' % (DLIM(oo), k)
        sol = 'Since $-1 \\le \\cos x \\le 1$: $\\frac{%d}{x^2} \\le \\frac{%d + \\cos x}{x^2} \\le \\frac{%d}{x^2}$. Both bounds go to $0$ as $x \\to \\infty$, so the fraction goes to $0$ by the squeeze theorem.' % (k - 1, k, k + 1)
        sol += (' The limit is $%d + 0 = %d$.' % (c, c)) if c else ' The limit is $0$.'
    elif fam == 'bounds2':
        a, v, m = rnd(r, 1, 4), rnd(r, -5, 5), rnd(r, 1, 3)
        lo = v - m * (x - a) ** 2; hi = v + m * sp.Abs(x - a)
        val = v
        q = 'If $%s \\le g(x) \\le %d + %d\\left|%s\\right|$ for all $x$, find $%s \\left(g(x)\\right)^2$.' % (L(sp.expand(lo)), v, m, L(x - a), DLIM(a))
        sol = 'Lower bound at $x = %d$: $%d$. Upper bound: $%d + 0 = %d$. They match, so $%s g(x) = %d$ by the squeeze theorem.\nThen by the power law, $%s (g(x))^2 = %d^2 = %d$.' % (a, v, v, v, LIM(a), v, LIM(a), v, v * v)
        val = v * v
    else:
        k = rnd(r, 1, 4); p = rnd(r, 2, 5)
        val = 0
        q = 'Find $%s x^{%d}\\cos^2\\left(\\dfrac{%d}{x}\\right)$.' % (DLIM(0), p, k)
        bound = 'x^{%d}' % p if p % 2 == 0 else '|x|^{%d}' % p
        sol = 'Since $0 \\le \\cos^2(\\cdot) \\le 1$, we get $-%s \\le x^{%d}\\cos^2\\left(\\frac{%d}{x}\\right) \\le %s$. Both bounds go to $0$ as $x \\to 0$, so the limit is $0$.' % (bound, p, k, bound)
    return P(2, 'sq-' + fam, q, NUM(val), sol)


L_SQUEEZE = lesson(
    'The squeeze theorem handles functions you can\'t compute directly, by trapping them between two simpler functions that have the same limit.',
    [('The theorem', 'If $g(x) \\le f(x) \\le h(x)$ for all $x$ near $a$, and $$\\lim_{x\\to a} g(x) = \\lim_{x\\to a} h(x) = L,$$ then $\\lim_{x\\to a} f(x) = L$ too. The middle function has nowhere else to go.'),
     ('The classic example', 'Find $\\lim_{x\\to 0} x^2\\sin\\left(\\frac1x\\right)$.\n1. You can\'t plug in, and $\\sin(1/x)$ has no limit at $0$.\n2. But sine is always between $-1$ and $1$: $-1 \\le \\sin\\frac1x \\le 1$.\n3. Multiply by $x^2 \\ge 0$: $-x^2 \\le x^2\\sin\\frac1x \\le x^2$.\n4. Both $-x^2$ and $x^2$ go to $0$, so the limit is $0$.' + GRAPH((-1, 1), (-1, 1), curves=[(x ** 2, -1, 1), (-x ** 2, -1, 1), (x ** 2 * sp.sin(1 / x), -1, -0.02), (x ** 2 * sp.sin(1 / x), 0.02, 1)], grid=0.5, samples=500, alt='x^2 sin(1/x) squeezed between x^2 and -x^2')),
     ('Using given bounds', 'If you\'re told $4x - 9 \\le f(x) \\le x^2 - 4x + 7$ near $x = 4$: the lower bound $\\to 7$ and the upper $\\to 16 - 16 + 7 = 7$. They agree, so $\\lim_{x\\to 4} f(x) = 7$.\nAt infinity, the same idea gives $\\lim_{x\\to\\infty}\\frac{\\sin x}{x} = 0$, since $-\\frac1x \\le \\frac{\\sin x}{x} \\le \\frac1x$.')],
    ['Using bounds whose limits are different (then the theorem tells you nothing).', 'Multiplying an inequality by something negative without flipping it. Use $|x|$ to be safe.', 'Trying to use $\\lim \\sin(1/x)$ as if it existed.'],
    'Trap $f$ between $g$ and $h$.\nSame limit for $g$ and $h$ $\\Rightarrow$ same limit for $f$.\nBounded wiggle $\\times$ something $\\to 0$ gives $0$.')


# ------------------------------------------------------------------ special trig limits
def g_trig(r, tier):
    a, b = rnd(r, 2, 9), rnd(r, 2, 9)
    if tier == 1:
        fam = r.choice(['sin', 'tan', 'cos1', 'sinsin'])
        if fam == 'sin':
            e = sp.sin(a * x) / (b * x); val = sp.Rational(a, b); txt = '\\frac{\\sin(%dx)}{%dx}' % (a, b)
            sol = 'Make the inside of the sine match the bottom: $$\\frac{\\sin(%dx)}{%dx} = \\frac{%d}{%d}\\cdot\\frac{\\sin(%dx)}{%dx}$$ As $x \\to 0$, $\\frac{\\sin(%dx)}{%dx} \\to 1$, so the limit is $%s$.' % (a, b, a, b, a, a, a, a, L(val))
        elif fam == 'tan':
            e = sp.tan(a * x) / (b * x); val = sp.Rational(a, b); txt = '\\frac{\\tan(%dx)}{%dx}' % (a, b)
            sol = 'Write $\\tan(%dx) = \\frac{\\sin(%dx)}{\\cos(%dx)}$: $$\\frac{\\sin(%dx)}{%dx}\\cdot\\frac{%d}{%d}\\cdot\\frac{1}{\\cos(%dx)} \\to 1\\cdot\\frac{%d}{%d}\\cdot 1 = %s$$' % (a, a, a, a, a, a, b, a, a, b, L(val))
        elif fam == 'cos1':
            e = (1 - sp.cos(a * x)) / (b * x); val = 0; txt = '\\frac{1 - \\cos(%dx)}{%dx}' % (a, b)
            sol = 'Use the second special limit $\\lim_{\\theta\\to 0}\\frac{1 - \\cos\\theta}{\\theta} = 0$: $$\\frac{1 - \\cos(%dx)}{%dx} = \\frac{%d}{%d}\\cdot\\frac{1 - \\cos(%dx)}{%dx} \\to \\frac{%d}{%d}\\cdot 0 = 0$$' % (a, b, a, b, a, a, a, b)
        else:
            if a == b:
                return None
            e = sp.sin(a * x) / sp.sin(b * x); val = sp.Rational(a, b); txt = '\\frac{\\sin(%dx)}{\\sin(%dx)}' % (a, b)
            sol = 'Multiply and divide to create two special limits: $$\\frac{\\sin(%dx)}{%dx}\\cdot\\frac{%dx}{\\sin(%dx)}\\cdot\\frac{%dx}{%dx} \\to 1\\cdot 1\\cdot\\frac{%d}{%d} = %s$$' % (a, a, b, b, a, b, a, b, L(val))
        check_lim(e, 0, val)
        return P(1, 'trig-' + fam, q_trig(txt), NUM(val), sol)
    fam = r.choice(['cos2', 'sin2', 'xcot', 'mix', 'shift'])
    if fam == 'cos2':
        e = (1 - sp.cos(a * x)) / (b * x ** 2); val = sp.Rational(a * a, 2 * b); txt = '\\frac{1 - \\cos(%dx)}{%dx^2}' % (a, b)
        sol = 'Multiply by the conjugate $1 + \\cos(%dx)$: $$\\frac{1 - \\cos^2(%dx)}{%dx^2(1 + \\cos(%dx))} = \\frac{\\sin^2(%dx)}{%dx^2}\\cdot\\frac{1}{1 + \\cos(%dx)}$$\n$\\frac{\\sin^2(%dx)}{x^2} = %d\\left(\\frac{\\sin(%dx)}{%dx}\\right)^2 \\to %d$, and $\\frac{1}{1 + \\cos(%dx)} \\to \\frac12$.\nLimit: $\\frac{%d}{%d}\\cdot\\frac12 = %s$.' % (a, a, b, a, a, b, a, a, a * a, a, a, a * a, a, a * a, b, L(val))
    elif fam == 'sin2':
        e = sp.sin(a * x) ** 2 / (b * x ** 2); val = sp.Rational(a * a, b); txt = '\\frac{\\sin^2(%dx)}{%dx^2}' % (a, b)
        sol = '$$\\frac{\\sin^2(%dx)}{%dx^2} = \\frac{%d}{%d}\\left(\\frac{\\sin(%dx)}{%dx}\\right)^2 \\to \\frac{%d}{%d}\\cdot 1^2 = %s$$' % (a, b, a * a, b, a, a, a * a, b, L(val))
    elif fam == 'xcot':
        e = b * x / sp.tan(a * x); val = sp.Rational(b, a); txt = '%sx\\cot(%dx)' % ('' if b == 1 else b, a)
        sol = '$\\cot(%dx) = \\frac{\\cos(%dx)}{\\sin(%dx)}$, so $$%sx\\cot(%dx) = \\frac{%d}{%d}\\cdot\\frac{%dx}{\\sin(%dx)}\\cdot\\cos(%dx) \\to \\frac{%d}{%d}\\cdot 1\\cdot 1 = %s$$' % (a, a, a, '' if b == 1 else b, a, b, a, a, a, a, b, a, L(val))
    elif fam == 'mix':
        e = (sp.sin(a * x) + b * x) / (sp.tan(b * x) + x); val = sp.Rational(a + b, b + 1); txt = '\\frac{\\sin(%dx) + %dx}{\\tan(%dx) + x}' % (a, b, b)
        sol = 'Divide top and bottom by $x$: $$\\frac{\\frac{\\sin(%dx)}{x} + %d}{\\frac{\\tan(%dx)}{x} + 1} \\to \\frac{%d + %d}{%d + 1} = %s$$ using $\\frac{\\sin(kx)}{x} \\to k$ and $\\frac{\\tan(kx)}{x} \\to k$.' % (a, b, b, a, b, b, L(val))
    else:
        e = sp.sin(x - a) / (x ** 2 - a * a); val = sp.Rational(1, 2 * a); txt = '\\frac{\\sin(x - %d)}{x^2 - %d}' % (a, a * a)
        sol = 'Let $t = x - %d \\to 0$. Factor the bottom: $(x - %d)(x + %d)$. $$\\frac{\\sin(x - %d)}{x - %d}\\cdot\\frac{1}{x + %d} \\to 1\\cdot\\frac{1}{%d} = %s$$' % (a, a, a, a, a, a, 2 * a, L(val))
        check_lim(e, a, val)
        return P(2, 'trig-shift', 'Find $%s %s$.' % (DLIM(a), txt), NUM(val), sol)
    check_lim(e, 0, val)
    return P(2, 'trig-' + fam, q_trig(txt), NUM(val), sol)


def q_trig(txt):
    return 'Find $%s %s$.' % (DLIM(0), txt)


L_TRIG = lesson(
    'Two limits involving sine and cosine show up everywhere in calculus (they\'re how we get the derivative of $\\sin x$). Memorize them, then learn to massage other limits into their shape.',
    [('The two special limits', '$$\\lim_{\\theta\\to 0}\\frac{\\sin\\theta}{\\theta} = 1 \\qquad \\lim_{\\theta\\to 0}\\frac{1 - \\cos\\theta}{\\theta} = 0$$ ($\\theta$ in radians.) The first is proved with the squeeze theorem. The key is that the thing inside the sine must **exactly match** the thing in the denominator, and both must go to $0$.'),
     ('Making them match', 'Find $\\lim_{x\\to 0}\\frac{\\sin(5x)}{3x}$. The inside is $5x$, so we want $5x$ underneath: $$\\frac{\\sin(5x)}{3x} = \\frac53\\cdot\\frac{\\sin(5x)}{5x} \\to \\frac53\\cdot 1 = \\frac53$$\nShortcut you can trust once you see why: $\\frac{\\sin(ax)}{bx} \\to \\frac ab$ and $\\frac{\\tan(ax)}{bx} \\to \\frac ab$.'),
     ('Harder shapes', '- Ratio of sines: $\\frac{\\sin 4x}{\\sin 7x} = \\frac{\\sin 4x}{4x}\\cdot\\frac{7x}{\\sin 7x}\\cdot\\frac{4}{7} \\to \\frac47$.\n- Squared: $\\frac{\\sin^2(3x)}{x^2} = 9\\left(\\frac{\\sin 3x}{3x}\\right)^2 \\to 9$.\n- Cosine over $x^2$: multiply by $1 + \\cos(ax)$ to turn $1 - \\cos^2$ into $\\sin^2$. Result: $\\frac{1 - \\cos(ax)}{x^2} \\to \\frac{a^2}{2}$.')],
    ['Writing $\\frac{\\sin 5x}{x} \\to 1$ (it\'s $5$).', 'Canceling the $x$ in $\\frac{\\sin x}{x}$, like $\\sin$ were a number multiplying $x$.', 'Using degrees. These limits are for radians.'],
    '$\\frac{\\sin\\theta}{\\theta} \\to 1$, $\\frac{1 - \\cos\\theta}{\\theta} \\to 0$.\n$\\frac{\\sin ax}{bx} \\to \\frac ab$, $\\frac{\\tan ax}{bx} \\to \\frac ab$.\n$\\frac{1 - \\cos ax}{x^2} \\to \\frac{a^2}{2}$.')


# ------------------------------------------------------------------ continuity & discontinuity types
DTYPES = ['Continuous at that point', 'Removable discontinuity (a hole)', 'Jump discontinuity', 'Infinite discontinuity (vertical asymptote)']


def g_cont(r, tier):
    if tier == 2 and r.random() < 0.5:
        res = piece_graph(r, 2)
        if res is None:
            return None
        g, info = res
        p = r.choice(info)
        if p['kind'] == 'hole' or (p['kind'] == 'cont'):
            idx = 0 if p['kind'] == 'cont' else 1
        else:
            idx = 2
        q = 'The graph of $f$ is shown (open circles are missing points, filled dots are actual values).' + g + 'What happens at $x = %d$?' % p['c']
        sol = {0: 'The curve passes through $x = %d$ with no break, so $f$ is continuous there.' % p['c'],
               1: 'Both sides head to the same height $%d$, but $f(%d)$ %s. The limit exists but doesn\'t equal the value: a removable discontinuity.' % (p['A'], p['c'], 'is undefined' if p['val'] is None else 'is $%d$ instead' % p['val']),
               2: 'The left side heads to $%d$ and the right side to $%d$. The one-sided limits differ: a jump discontinuity.' % (p['A'], p['B'])}[idx]
        return P(2, 'cont-graph', q, CHOICE(DTYPES, idx), sol)
    a = rnd(r, -4, 4); b = rnd(r, -4, 4, (a,))
    fam = r.choice(['hole', 'va', 'piece-jump', 'piece-cont']) if tier == 1 else r.choice(['piece3', 'abs', 'trig', 'defined-hole'])
    if fam == 'hole':
        e = sp.expand((x - a) * (x - b)) / (x - a)
        q = 'Classify the behavior of $f(x) = \\dfrac{%s}{%s}$ at $x = %d$.' % (L(sp.expand((x - a) * (x - b))), L(x - a), a)
        sol = '$f(%d)$ is undefined (division by 0), so $f$ is not continuous there. But the factor cancels: $f(x) = %s$ for $x \\ne %d$, so $\\lim_{x\\to %d} f(x) = %d$ exists. A limit that exists at a missing point is a removable discontinuity.' % (a, L(x - b), a, a, a - b)
        return P(tier, 'cont-formula', q, CHOICE(DTYPES, 1), sol)
    if fam == 'va':
        q = 'Classify the behavior of $f(x) = \\dfrac{%s}{%s}$ at $x = %d$.' % (L(x - b), L(x - a), a)
        sol = 'At $x = %d$ the bottom is $0$ but the top is $%d \\ne 0$. Nothing cancels, so $f \\to \\pm\\infty$: an infinite discontinuity (vertical asymptote).' % (a, a - b)
        return P(tier, 'cont-formula', q, CHOICE(DTYPES, 3), sol)
    if fam in ('piece-jump', 'piece-cont'):
        m = rnd(r, -3, 3, (0,)); c = rnd(r, -5, 5)
        lv = m * a + c
        rv = lv if fam == 'piece-cont' else lv + rnd(r, -3, 3, (0,))
        p2 = sp.expand(x ** 2 - a * a + rv)
        q = 'Classify the behavior of $$f(x) = \\begin{cases} %s & x < %d \\\\ %s & x \\ge %d \\end{cases}$$ at $x = %d$.' % (L(m * x + c), a, L(p2), a, a)
        sol = 'Left limit: $%s$. Right limit and value: $f(%d) = %s$.\n' % (L(lv), a, L(rv)) + ('All three match, so $f$ is continuous at $x = %d$.' % a if fam == 'piece-cont' else 'The one-sided limits differ, so there is a jump discontinuity.')
        return P(tier, 'cont-piece', q, CHOICE(DTYPES, 0 if fam == 'piece-cont' else 2), sol)
    if fam == 'piece3':
        lv = rnd(r, -4, 4); val = rnd(r, -4, 4, (lv,))
        q = 'Classify the behavior of $$f(x) = \\begin{cases} %s & x \\ne %d \\\\ %d & x = %d \\end{cases}$$ at $x = %d$.' % (L(sp.expand((x - a) ** 2 + lv)), a, val, a, a)
        sol = 'As $x \\to %d$, $f(x) \\to %d$ (from both sides). But $f(%d) = %d$. The limit exists but differs from the value: a removable discontinuity (redefining $f(%d) = %d$ would fix it).' % (a, lv, a, val, a, lv)
        return P(2, 'cont-piece3', q, CHOICE(DTYPES, 1), sol)
    if fam == 'abs':
        q = 'Classify the behavior of $f(x) = \\dfrac{\\left|%s\\right|}{%s}$ at $x = %d$.' % (L(x - a), L(x - a), a)
        sol = 'Right of $%d$, $f(x) = 1$; left of $%d$, $f(x) = -1$. The one-sided limits are $-1$ and $1$, finite but different: a jump discontinuity.' % (a, a)
        return P(2, 'cont-abs', q, CHOICE(DTYPES, 2), sol)
    if fam == 'trig':
        k = rnd(r, 2, 6)
        if r.random() < 0.5:
            q = 'Classify the behavior of $f(x) = \\dfrac{\\sin(%dx)}{x}$ at $x = 0$.' % k
            sol = '$f(0)$ is undefined, but $\\lim_{x\\to 0}\\frac{\\sin(%dx)}{x} = %d$ exists. So it\'s a removable discontinuity.' % (k, k)
            return P(2, 'cont-trig', q, CHOICE(DTYPES, 1), sol)
        q = 'Classify the behavior of $f(x) = \\dfrac{\\cos(%dx)}{x^2}$ at $x = 0$.' % k
        sol = 'Near $0$, the top is close to $1$ and the bottom is a tiny positive number, so $f \\to \\infty$: an infinite discontinuity.'
        return P(2, 'cont-trig', q, CHOICE(DTYPES, 3), sol)
    val = rnd(r, -6, 6)
    lim = a - b
    idx = 0 if val == lim else 1
    q = 'Let $f(x) = \\dfrac{%s}{%s}$ for $x \\ne %d$, and $f(%d) = %d$. Classify the behavior at $x = %d$.' % (L(sp.expand((x - a) * (x - b))), L(x - a), a, a, val, a)
    sol = 'For $x \\ne %d$, $f(x) = %s$, so $\\lim_{x\\to %d} f(x) = %d$. The value is $f(%d) = %d$. ' % (a, L(x - b), a, lim, a, val) + ('They match, so $f$ is continuous there.' if idx == 0 else 'They don\'t match: a removable discontinuity.')
    return P(2, 'cont-defhole', q, CHOICE(DTYPES, idx), sol)


_G_TYPES = GRAPH((-6, 6), (-4, 5), curves=[(x / 2 + 3, -6, 0), (1 + 1 / (x - 3), 0, 6)], dots=[(-3, 1.5, True), (-3, 0, False), (0, 3, True), (0, sp.Rational(2, 3), False)], vlines=[3], alt='Three discontinuities: a hole at x = -3, a jump at x = 0, an asymptote at x = 3')
L_CONT = lesson(
    'A function is continuous at a point if you can draw through it without lifting your pencil. Precisely, $f$ is continuous at $a$ when $\\lim_{x\\to a} f(x) = f(a)$.',
    [('The three conditions', 'For $f$ to be continuous at $x = a$, all three must hold:\n1. $f(a)$ is defined.\n2. $\\lim_{x\\to a} f(x)$ exists.\n3. They are equal.\nIf any one fails, $f$ has a discontinuity at $a$.'),
     ('Types of discontinuity', '- **Removable** (a hole): the limit exists, but $f(a)$ is missing or wrong.\n- **Jump**: the one-sided limits exist but are different.\n- **Infinite**: the function blows up (vertical asymptote).' + _G_TYPES + 'At $x = -3$: hole (removable). At $x = 0$: jump. At $x = 3$: infinite.'),
     ('Classifying from a formula', '- Rational function, denominator $0$ at $a$: if the factor cancels it\'s removable; if not, it\'s infinite.\n- Piecewise: compute the left limit, right limit and value. Different one-sided limits means a jump; same limits but different value means removable.\n- Polynomials, $\\sin$, $\\cos$, $e^x$ are continuous everywhere; rational functions are continuous wherever the denominator isn\'t zero.')],
    ['Calling a hole an asymptote because the denominator is $0$.', 'Checking only that $f(a)$ exists and stopping there.', 'Thinking a removable discontinuity means the function is continuous.'],
    'Continuous at $a$: $\\lim_{x\\to a}f(x) = f(a)$.\nRemovable: limit exists, value missing or different.\nJump: one-sided limits differ.\nInfinite: blows up.')


# ------------------------------------------------------------------ removing a discontinuity
def g_remove(r, tier):
    if tier == 1:
        fam = r.choice(['quad', 'rat', 'sqrt'])
        a = rnd(r, -5, 5, (0,))
        if fam == 'quad':
            b = rnd(r, -6, 6, (-a,))
            num = sp.expand((x - a) * (x + b)); e = num / (x - a); val = a + b
            txt = '\\frac{%s}{%s}' % (L(num), L(x - a))
            how = 'Factor and cancel: $\\frac{(%s)(%s)}{%s} = %s$. At $x = %d$ that\'s $%d$.' % (L(x - a), L(x + b), L(x - a), L(x + b), a, val)
        elif fam == 'rat':
            b = rnd(r, -5, 5, (a,)); c = rnd(r, -5, 5, (a,))
            e = (x - a) * (x - b) / ((x - a) * (x - c)); val = sp.Rational(a - b, a - c)
            txt = '\\frac{%s}{%s}' % (L(sp.expand((x - a) * (x - b))), L(sp.expand((x - a) * (x - c))))
            how = 'Factor: $\\frac{(%s)(%s)}{(%s)(%s)} = \\frac{%s}{%s}$. At $x = %d$: $%s$.' % (L(x - a), L(x - b), L(x - a), L(x - c), L(x - b), L(x - c), a, L(val))
        else:
            m = rnd(r, 1, 5); a = m * m
            e = (x - a) / (sp.sqrt(x) - m); val = 2 * m
            txt = '\\frac{x - %d}{\\sqrt{x} - %d}' % (a, m)
            how = 'Factor the top as a difference of squares: $x - %d = (\\sqrt x - %d)(\\sqrt x + %d)$. Cancel to get $\\sqrt x + %d$, which is $%d$ at $x = %d$.' % (a, m, m, m, val, a)
        check_lim(e, a, val)
        q = 'The function $f(x) = %s$ is undefined at $x = %d$. What value should $f(%d)$ be given to make $f$ continuous there?' % (txt, a, a)
        sol = 'To fill a hole, define $f(a)$ to be the limit there. ' + how + ' So set $f(%d) = %s$.' % (a, L(val))
        return P(1, 'rem-' + fam, q, NUM(val), sol)
    k, mm = sp.symbols('k m')
    fam = r.choice(['k1', 'k1b', 'k2', 'trig'])
    c = rnd(r, 1, 3) * r.choice([1, -1])
    if fam == 'k1':
        p1 = k * x + rnd(r, -5, 5); p2 = x ** 2 + rnd(r, -5, 5)
    elif fam == 'k1b':
        p1 = k * x ** 2 - rnd(r, 1, 4); p2 = rnd(r, 2, 5) * x + k
    elif fam == 'trig':
        a = rnd(r, 2, 6)
        val = a
        q = 'Find $k$ so that $$f(x) = \\begin{cases} \\dfrac{\\sin(%dx)}{x} & x \\ne 0 \\\\ k & x = 0\\end{cases}$$ is continuous at $0$.' % a
        sol = 'We need $k = \\lim_{x\\to 0}\\frac{\\sin(%dx)}{x} = %d\\cdot\\lim\\frac{\\sin(%dx)}{%dx} = %d$.' % (a, a, a, a, a)
        return P(2, 'rem-trig', q, NUM(val), sol)
    else:
        a1, a2 = rnd(r, 1, 4), rnd(r, 1, 4)
        p1 = k * x + mm; p2 = None
        c1, c2 = -a1, a2
        v1, v2 = rnd(r, -5, 5), rnd(r, -5, 5)
        s = sp.solve([sp.Eq(k * c1 + mm, v1), sp.Eq(k * c2 + mm, v2)], [k, mm], dict=True)[0]
        q = 'Find $k$ and $m$ so that $$f(x) = \\begin{cases} %d & x < %d \\\\ kx + m & %d \\le x \\le %d \\\\ %d & x > %d\\end{cases}$$ is continuous everywhere. Give the value of $k$.' % (v1, c1, c1, c2, v2, c2)
        sol = 'The middle line must meet both outer pieces. At $x = %d$: $%s = %d$. At $x = %d$: $%s = %d$.\nSubtract: $%dk = %d$, so $k = %s$ (and $m = %s$).' % (c1, L(k * c1 + mm), v1, c2, L(k * c2 + mm), v2, c2 - c1, v2 - v1, L(s[k]), L(s[mm]))
        return P(2, 'rem-km', q, NUM(s[k]), sol)
    ks = sp.solve(sp.Eq(p1.subs(x, c), p2.subs(x, c)), k)
    if len(ks) != 1:
        return None
    kv = ks[0]
    q = 'Find the value of $k$ that makes $$f(x) = \\begin{cases} %s & x < %d \\\\ %s & x \\ge %d \\end{cases}$$ continuous at $x = %d$.' % (L(p1), c, L(p2), c, c)
    sol = 'Continuity at $x = %d$ needs the left limit to equal the right limit (which is also $f(%d)$).\nLeft: $%s$. Right: $%s$.\nSolve $%s = %s$: $k = %s$.' % (c, c, L(sp.expand(p1.subs(x, c))), L(sp.expand(p2.subs(x, c))), L(sp.expand(p1.subs(x, c))), L(sp.expand(p2.subs(x, c))), L(kv))
    assert sp.simplify(p1.subs({k: kv, x: c}) - p2.subs({k: kv, x: c})) == 0
    return P(2, 'rem-' + fam, q, NUM(kv), sol)


L_REMOVE = lesson(
    'A removable discontinuity is a single missing (or misplaced) point. You can "remove" it by redefining the function there to equal the limit. The same idea lets you pick constants that glue piecewise functions together.',
    [('Filling a hole', 'If $\\lim_{x\\to a} f(x) = L$ exists but $f(a)$ is undefined or different, define $f(a) = L$. Now $f$ is continuous at $a$.\nExample: $f(x) = \\frac{x^2 - 9}{x - 3}$ is undefined at $3$. Since $\\frac{(x - 3)(x + 3)}{x - 3} = x + 3$, the limit is $6$. Define $f(3) = 6$.'),
     ('Gluing piecewise functions', 'Find $k$ so $f(x) = kx + 1$ for $x < 2$ and $f(x) = x^2 - k$ for $x \\ge 2$ is continuous.\n1. Left limit at 2: $2k + 1$.\n2. Right limit (and value): $4 - k$.\n3. Set equal: $2k + 1 = 4 - k$, so $k = 1$.\nWith two unknowns you need two gluing points, which gives two equations.'),
     ('When it can\'t be done', 'Jumps and vertical asymptotes are **not** removable. No single value can make the left and right sides meet, or tame a function that blows up.')],
    ['Plugging $a$ into the original formula (that\'s the $\\frac00$ you\'re trying to fix).', 'Setting the pieces equal as functions instead of at the boundary point.', 'Forgetting that the value $f(a)$ must also match, not just the two sides.'],
    'Removable: define $f(a) = \\lim_{x\\to a}f(x)$.\nPiecewise: set the pieces equal at the break point and solve.')


# ------------------------------------------------------------------ IVT
def g_ivt(r, tier):
    if tier == 1:
        fam = r.choice(['interval', 'guarantee', 'value'])
        if fam == 'interval':
            roots = None
            for _ in range(20):
                c3 = r.choice([1, -1]); cs = [c3, rnd(r, -3, 3), rnd(r, -4, 4), rnd(r, -3, 3)]
                f = cs[0] * x ** 3 + cs[1] * x ** 2 + cs[2] * x + cs[3]
                vals = [f.subs(x, i) for i in range(-3, 4)]
                ch = [i for i in range(-3, 3) if vals[i + 3] * vals[i + 4] < 0]
                if len(ch) == 1 and all(v != 0 for v in vals):
                    roots = ch[0]; break
            if roots is None:
                return None
            ints = [(i, i + 1) for i in range(-3, 3)]
            r.shuffle(ints); opts = [roots] + [i for (i, _) in ints if i != roots][:3]; r.shuffle(opts)
            labels = ['$[%d, %d]$' % (i, i + 1) for i in opts]
            q = 'Which interval must contain a root of $f(x) = %s$, according to the Intermediate Value Theorem?' % L(f)
            sol = '$f$ is a polynomial, so it\'s continuous. Check the signs at the endpoints:\n' + '\n'.join('- $f(%d) = %s$, $f(%d) = %s$%s' % (i, L(f.subs(x, i)), i + 1, L(f.subs(x, i + 1)), ' (sign change!)' if i == roots else '') for i in sorted(opts)) + '\nOnly $[%d, %d]$ has a sign change, so the IVT guarantees a root there.' % (roots, roots + 1)
            return P(1, 'ivt-interval', q, CHOICE(labels, opts.index(roots)), sol)
        if fam == 'guarantee':
            a, b = rnd(r, -3, 2), 0
            b = a + rnd(r, 2, 5)
            fa, fb = rnd(r, -6, 6), rnd(r, -6, 6)
            N = rnd(r, -6, 6)
            cont = r.random() < 0.8
            between = min(fa, fb) <= N <= max(fa, fb)
            guaranteed = cont and between
            q = '%s $f(%d) = %d$ and $f(%d) = %d$. Does the Intermediate Value Theorem guarantee some $c$ in $[%d, %d]$ with $f(c) = %d$?' % ('$f$ is continuous on $[%d, %d]$,' % (a, b) if cont else '$f$ is defined on $[%d, %d]$ but has a jump at $x = %s$,' % (a, b, num_str((a + b) / 2, 1)), a, fa, b, fb, a, b, N)
            if not cont:
                sol = 'The IVT needs $f$ to be **continuous** on the whole interval. With a jump, there\'s no guarantee (the graph could skip over $%d$).' % N
            elif between:
                sol = '$f$ is continuous and $%d$ is between $f(%d) = %d$ and $f(%d) = %d$, so yes: the IVT guarantees such a $c$.' % (N, a, fa, b, fb)
            else:
                sol = '$%d$ is not between $%d$ and $%d$, so the IVT says nothing. (It might happen, but it isn\'t guaranteed.)' % (N, fa, fb)
            return P(1, 'ivt-guarantee', q, CHOICE(['Yes, it is guaranteed', 'No, it is not guaranteed'], 0 if guaranteed else 1), sol)
        a = rnd(r, 0, 2); b = a + rnd(r, 2, 4); fa, fb = rnd(r, -8, -1), rnd(r, 1, 9)
        cands = list(range(fa - 3, fb + 4))
        Ns = r.sample([v for v in cands if fa <= v <= fb], 1) + r.sample([v for v in cands if v < fa or v > fb], 3)
        r.shuffle(Ns)
        good = [v for v in Ns if fa <= v <= fb][0]
        q = 'A continuous function has $f(%d) = %d$ and $f(%d) = %d$. Which value must $f$ take somewhere in $[%d, %d]$?' % (a, fa, b, fb, a, b)
        sol = 'By the IVT, $f$ takes every value between $%d$ and $%d$. Of the choices only $%d$ is in that range. The others might or might not be hit.' % (fa, fb, good)
        return P(1, 'ivt-value', q, CHOICE(['$%d$' % v for v in Ns], Ns.index(good)), sol)
    fam = r.choice(['bisect', 'equation', 'transcend'])
    if fam == 'bisect':
        k = r.choice([2, 3, 5, 6, 7, 10, 11])
        deg = r.choice([2, 3])
        f = x ** deg - k
        lo = int(sp.floor(sp.real_root(k, deg)))
        a0, b0 = lo, lo + 1
        a, b = sp.Integer(a0), sp.Integer(b0); steps = []
        for _ in range(2):
            m = (a + b) / 2
            fm = f.subs(x, m)
            steps.append('$f(%s) = %s$ is %s, so the root is in $[%s, %s]$.' % (L(m), L(fm), 'negative' if fm < 0 else 'positive', L(m if fm < 0 else a), L(b if fm < 0 else m)))
            a, b = (m, b) if fm < 0 else (a, m)
        mid = (a + b) / 2
        q = 'Use two steps of the bisection method on $f(x) = %s$, starting from $[%d, %d]$, and give the midpoint of the final interval.' % (L(f), a0, b0)
        sol = '$f(%d) = %s < 0$ and $f(%d) = %s > 0$, so by the IVT there\'s a root in $[%d, %d]$. Bisection halves the interval each time, keeping the half with a sign change.\n' % (a0, L(f.subs(x, a0)), b0, L(f.subs(x, b0)), a0, b0) + '\n'.join(steps) + '\nMidpoint: $%s = %s$.' % (L(mid), num_str(float(mid), 4))
        assert f.subs(x, a0) < 0 < f.subs(x, b0)
        return P(2, 'ivt-bisect', q, NUM(mid), sol)
    if fam == 'equation':
        k = r.choice([3, 4, 5, 6, 7, 8, 9, 12, 15, 18, 20, 25, 28, 35, 40, 50, 60, 65])
        f = x ** 3 + x
        cands = [(i, i + 1) for i in range(0, 4)]
        root_iv = [iv for iv in cands if (f.subs(x, iv[0]) - k) * (f.subs(x, iv[1]) - k) <= 0]
        if len(root_iv) != 1:
            return None
        good = root_iv[0]
        opts = ['$[%d, %d]$' % iv for iv in cands]
        q = 'The equation $x^3 + x = %d$ has a solution in which interval?' % k
        sol = 'Let $g(x) = x^3 + x - %d$, which is continuous. A solution is a root of $g$. Values: ' % k + ', '.join('$g(%d) = %s$' % (i, L(f.subs(x, i) - k)) for i in range(0, 5)) + '.\nThe sign changes on $[%d, %d]$, so the IVT puts a solution there.' % good
        return P(2, 'ivt-eq', q, CHOICE(opts, cands.index(good)), sol)
    k = rnd(r, 2, 4)
    choices = [(sp.cos(x) - x, '\\cos x = x', (0, 1)), (sp.exp(-x) - x, 'e^{-x} = x', (0, 1)), (sp.log(x) + x - k, '\\ln x = %d - x' % k, (1, k)), (x * sp.exp(x) - k, 'xe^x = %d' % k, (0, k))]
    choices += [(sp.exp(x) - x, 'e^x = x', (0, 2)), (x ** 2 + 1 - x, 'x^2 + 1 = x', (0, k)), (sp.cos(x) + 2 - x / 10, '\\cos x + 2 = \\frac{x}{10}', (0, k))]
    g, eqt, (a, b) = r.choice(choices)
    ga, gb = g.subs(x, a), g.subs(x, b)
    yes = bool(sp.N(ga * gb) < 0)
    q = 'Use the IVT to decide: must the equation $%s$ have a solution in $[%d, %d]$?' % (eqt, a, b)
    sol = 'Move everything to one side: $g(x) = %s$, continuous on $[%d, %d]$.\n$g(%d) = %s \\approx %s$ and $g(%d) = %s \\approx %s$. ' % (L(g), a, b, a, L(ga), num_str(float(ga), 3), b, L(gb), num_str(float(gb), 3))
    sol += 'They have opposite signs, so $g$ has a root in between: yes, a solution is guaranteed.' if yes else 'They have the same sign, so the IVT gives no guarantee. (There might be solutions, or none; the IVT just can\'t tell you.)'
    return P(2, 'ivt-transc', q, CHOICE(['Yes, a solution is guaranteed', 'No, the IVT does not guarantee one'], 0 if yes else 1), sol)


L_IVT = lesson(
    'The Intermediate Value Theorem (IVT) says a continuous function can\'t skip values. It\'s the standard way to prove an equation has a solution without actually solving it.',
    [('The theorem', 'If $f$ is **continuous** on $[a, b]$ and $N$ is any number between $f(a)$ and $f(b)$, then there is at least one $c$ in $(a, b)$ with $f(c) = N$.\nPicture walking from height $f(a)$ to height $f(b)$ without jumping: you must pass every height in between.'),
     ('Finding roots', 'Most common use: if $f(a)$ and $f(b)$ have **opposite signs**, then $0$ is between them, so $f$ has a root in $(a, b)$.\nExample: $f(x) = x^3 - 2x - 1$. $f(1) = -2 < 0$ and $f(2) = 3 > 0$. Polynomials are continuous, so there\'s a root between 1 and 2.'),
     ('Solving equations', 'To show $\\cos x = x$ has a solution, rewrite it as $g(x) = \\cos x - x = 0$. Then $g(0) = 1 > 0$ and $g(1) = \\cos 1 - 1 \\approx -0.46 < 0$, so there\'s a solution in $(0, 1)$.\n**Bisection** turns this into an approximation: check the midpoint, keep the half where the sign changes, repeat.'),
     ('What the IVT does not say', '- It needs continuity. A jump can skip values.\n- It guarantees **at least one** $c$, not exactly one.\n- If $N$ isn\'t between $f(a)$ and $f(b)$, it says nothing either way.')],
    ['Forgetting to mention (or check) continuity.', 'Concluding there\'s no root because $f(a)$ and $f(b)$ have the same sign (there could be two roots).', 'Thinking the IVT tells you where the root is exactly.'],
    'Continuous on $[a, b]$ + $N$ between $f(a)$ and $f(b)$ $\\Rightarrow$ $f(c) = N$ for some $c$.\nSign change $\\Rightarrow$ root.\nBisection narrows it down.')


# ------------------------------------------------------------------ epsilon-delta
def g_eps(r, tier):
    if tier == 1:
        fam = r.choice(['linear', 'linear-neg', 'graph-read'])
        m = rnd(r, 2, 9) * (-1 if fam == 'linear-neg' else 1); b = rnd(r, -9, 9); a = rnd(r, -4, 4)
        eps = r.choice([sp.Rational(1, 10), sp.Rational(1, 100), sp.Rational(1, 2), sp.Rational(3, 100), sp.Rational(1, 20)])
        Lv = m * a + b; d = eps / abs(m)
        xa, fl = L(x - a), L(sp.Symbol('f(x)') - Lv)
        q = 'For $%s \\left(%s\\right) = %d$, where $f(x) = %s$, and $\\varepsilon = %s$: find the largest $\\delta$ such that $0 < |%s| < \\delta$ guarantees $|%s| < %s$.' % (DLIM(a), L(m * x + b), Lv, L(m * x + b), L(eps), xa, fl, L(eps))
        sol = 'Work backward from what you need: $$|(%s) - (%d)| = |%s| = %d|%s| < %s$$ This holds exactly when $|%s| < %s \\div %d = %s$. So $\\delta = %s$ (any smaller $\\delta$ works too).' % (L(m * x + b), Lv, L(sp.expand(m * x + b - Lv)), abs(m), xa, L(eps), xa, L(eps), abs(m), L(d), ex(d))
        return P(1, 'eps-linear', q, NUM(d, tol=float(d) * 1e-3), sol)
    fam = r.choice(['quad-num', 'proof-linear', 'proof-quad'])
    if fam == 'quad-num':
        a = rnd(r, 1, 4); eps = r.choice([sp.Rational(1, 10), sp.Rational(1, 2), sp.Integer(1) if a > 1 else sp.Rational(1, 4), sp.Rational(1, 20)])
        d1 = sp.sqrt(a * a + eps) - a; d2 = a - sp.sqrt(a * a - eps)
        assert d1 < d2
        d = d1
        q = 'For $%s x^2 = %d$ with $\\varepsilon = %s$, find the largest $\\delta$ that works. Round to 4 decimals.' % (DLIM(a), a * a, L(eps))
        sol = ('We need $%d - %s < x^2 < %d + %s$, i.e. $\\sqrt{%s} < x < \\sqrt{%s}$ (for $x$ near $%d$).\n'
               'Distance from $%d$ to the right end: $\\sqrt{%s} - %d \\approx %s$. To the left end: $%d - \\sqrt{%s} \\approx %s$.\n'
               'The interval $(%d - \\delta, %d + \\delta)$ must fit inside, so $\\delta$ is the smaller distance: $\\delta \\approx %s$.') % (
            a * a, L(eps), a * a, L(eps), L(a * a - eps), L(a * a + eps), a, a, L(a * a + eps), a, num_str(float(d1), 5), a, L(a * a - eps), num_str(float(d2), 5), a, a, num_str(float(d), 4))
        return P(2, 'eps-quad', q, NUM(d, tol=6e-5), sol)
    if fam == 'proof-linear':
        m = rnd(r, 2, 9) * r.choice([1, -1]); b = rnd(r, -9, 9); a = rnd(r, -4, 4); Lv = m * a + b
        q = 'Prove using the $\\varepsilon$-$\\delta$ definition that $%s \\left(%s\\right) = %d$.' % (DLIM(a), L(m * x + b), Lv)
        xa, fl = L(x - a), L(sp.Symbol('f(x)') - Lv)
        show = ('**Proof.** Let $\\varepsilon > 0$. Choose $\\delta = \\frac{\\varepsilon}{%d}$. Suppose $0 < |%s| < \\delta$. Then\n'
                '$$|(%s) - (%d)| = |%s| = %d|%s| < %d\\cdot\\frac{\\varepsilon}{%d} = \\varepsilon.$$\n'
                'So for every $\\varepsilon > 0$ there is a $\\delta > 0$ that works, and the limit is $%d$. $\\blacksquare$') % (abs(m), xa, L(m * x + b), Lv, L(sp.expand(m * x + b - Lv)), abs(m), xa, abs(m), abs(m), Lv)
        sol = 'Scratch work first: you want $|%s| < \\varepsilon$. Simplify: $|f(x) - (%d)| = %d|%s|$. So making $|%s| < \\frac{\\varepsilon}{%d}$ is enough. Then write the proof forward: given $\\varepsilon$, choose $\\delta$, assume $|x - a| < \\delta$, show $|f(x) - L| < \\varepsilon$.' % (fl, Lv, abs(m), xa, xa, abs(m))
        return P(2, 'eps-proof', q, SELF(show), sol)
    a = rnd(r, 1, 4); c = rnd(r, -3, 3)
    f = x ** 2 + c * x; Lv = a * a + c * a; K = 2 * a + abs(c) + 1
    q = 'Prove using the $\\varepsilon$-$\\delta$ definition that $%s \\left(%s\\right) = %d$.' % (DLIM(a), L(f), Lv)
    show = ('**Proof.** Let $\\varepsilon > 0$ and choose $\\delta = \\min\\left(1, \\frac{\\varepsilon}{%d}\\right)$. Suppose $0 < |x - %d| < \\delta$.\n'
            'Factor: $|%s - %d| = |x - %d|\\,|%s|$.\n'
            'Since $|x - %d| < 1$, we have $%d < x < %d$, so $|%s| < %d$.\n'
            'Therefore $|f(x) - %d| < %d|x - %d| < %d\\cdot\\frac{\\varepsilon}{%d} = \\varepsilon$. $\\blacksquare$') % (
        K, a, L(f), Lv, a, L(x + a + c), a, a - 1, a + 1, L(x + a + c), K, Lv, K, a, K, K)
    sol = 'Scratch work: $f(x) - %d$ factors as $(x - %d)(%s)$. The first factor is small; the second one needs a bound. Restrict $\\delta \\le 1$ so $x$ stays in $(%d, %d)$; there $|%s| \\le |x| + %d < %d + %d = %d$. Then $\\delta = \\min(1, \\varepsilon/%d)$ does the job. (Any valid bound is fine; yours may use a different constant.)' % (Lv, a, L(x + a + c), a - 1, a + 1, L(x + a + c), a + abs(c), a + 1, a + abs(c), K, K)
    assert sp.expand((x - a) * (x + a + c)) == sp.expand(f - Lv)
    return P(2, 'eps-proof', q, SELF(show), sol)


_GE = GRAPH((0, 4), (0, 8), curves=[(2 * x + 1, 0, 4)], hlines=[4.5, 5, 5.5], vlines=[1.75, 2, 2.25], alt='The line y = 2x + 1 with an epsilon band around 5 and a delta band around 2')
L_EPS = lesson(
    'The $\\varepsilon$-$\\delta$ definition makes "gets close to" precise. It\'s the foundation everything else in calculus rests on, and it\'s the first real proof technique in analysis.',
    [('The definition', '$\\lim_{x\\to a} f(x) = L$ means: for every $\\varepsilon > 0$ there is a $\\delta > 0$ such that $$0 < |x - a| < \\delta \\implies |f(x) - L| < \\varepsilon.$$\nIn words: however tight a tolerance $\\varepsilon$ someone demands around $L$, you can find a window $\\delta$ around $a$ that keeps $f(x)$ inside it.' + _GE + 'Here $f(x) = 2x + 1$, $a = 2$, $L = 5$, $\\varepsilon = 0.5$: keeping $x$ within $\\delta = 0.25$ of $2$ keeps $f(x)$ within $0.5$ of $5$.'),
     ('Finding δ for a line', 'Take $\\lim_{x\\to 2}(3x - 1) = 5$. We need $|(3x - 1) - 5| < \\varepsilon$.\n$|3x - 6| = 3|x - 2|$, so we need $|x - 2| < \\frac{\\varepsilon}{3}$. Choose $\\delta = \\frac\\varepsilon3$.\nFor a line with slope $m$, $\\delta = \\frac{\\varepsilon}{|m|}$.'),
     ('Writing the proof', '1. **Scratch work** (not part of the proof): start from $|f(x) - L| < \\varepsilon$ and work backward to a condition on $|x - a|$.\n2. **Proof**: "Let $\\varepsilon > 0$. Choose $\\delta = \\dots$. Suppose $0 < |x - a| < \\delta$. Then $|f(x) - L| = \\dots < \\varepsilon$."'),
     ('Quadratics: bound the extra factor', 'For $\\lim_{x\\to 3} x^2 = 9$: $|x^2 - 9| = |x - 3|\\,|x + 3|$. Restrict $\\delta \\le 1$, so $2 < x < 4$ and $|x + 3| < 7$. Then $|x^2 - 9| < 7|x - 3|$, so $\\delta = \\min\\left(1, \\frac\\varepsilon7\\right)$ works.')],
    ['Choosing $\\delta$ that depends on $x$ (it can depend only on $\\varepsilon$ and $a$).', 'Presenting the scratch work backward as the proof.', 'For nonlinear functions, forgetting to bound the leftover factor.'],
    'For every $\\varepsilon$ there\'s a $\\delta$.\nLines: $\\delta = \\varepsilon/|m|$.\nScratch work backward, proof forward.\nNonlinear: restrict $\\delta \\le 1$, bound the extra factor, take a min.')


SKILLS = {
    'limits-from-graphs': (L_GRAPH, g_graph),
    'limits-from-tables': (L_TABLE, g_table),
    'limit-laws': (L_LAWS, g_laws),
    'algebraic-limits-factoring-rationalizing': (L_ALG, g_alg),
    'one-sided-limits': (L_ONESIDED, g_onesided),
    'infinite-limits-and-vertical-asymptotes': (L_INFLIM, g_inflim),
    'limits-at-infinity-and-horizontal-asymptotes': (L_LIMINF, g_liminf),
    'squeeze-theorem': (L_SQUEEZE, g_squeeze),
    'special-trig-limits': (L_TRIG, g_trig),
    'continuity-and-types-of-discontinuity': (L_CONT, g_cont),
    'remove-a-discontinuity': (L_REMOVE, g_remove),
    'intermediate-value-theorem': (L_IVT, g_ivt),
    'the-definition-of-a-limit': (L_EPS, g_eps),
}
