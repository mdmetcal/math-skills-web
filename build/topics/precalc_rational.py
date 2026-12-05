"""Precalculus · Rational expressions & equations."""
import sympy as sp
from framework import *
from precalc_polynomials import dpoly, lin, coeffs, pexpr, kind_of as _kind_of

TOPIC = 'rational-expr'
R = sp.Rational


def kind_of(tier, kinds, site):
    return _kind_of(tier, kinds, 'rat-' + str(site))


def fr(n, d):
    """\\frac with both parts as descending polynomials."""
    return '\\frac{%s}{%s}' % (dpoly(n), dpoly(d))


def ff(e):
    """Factored LaTeX of a rational expression."""
    return L(sp.factor(sp.cancel(e)))


def facl(e):
    """Factored LaTeX of a polynomial."""
    return L(sp.factor(e))


def RANS(e):
    """EXPR answer for a rational expression, shown factored."""
    e = sp.cancel(e)
    return EXPR(e, show=ff(e))


def lf(a, b):
    """Linear factor a x - b as sympy."""
    return a * x - b


def pf(f):
    """Factor in parentheses unless it is a single symbol."""
    return '(%s)' % L(f) if isinstance(f, sp.Add) else L(f)


def roots_of(e):
    return sorted(set(sp.solve(e, x)))


def excl(den):
    zs = roots_of(den)
    return ', '.join('$x \\ne %s$' % L(z) for z in zs)


# ------------------------------------------------------------------ 1. simplify
def g_simplify(r, tier):
    if tier == 1:
        a, b, c = r.sample([v for v in range(-6, 7) if v != 0], 3)
        k1, k2 = r.choice([(1, 1), (1, 1), (2, 1), (1, 2), (3, 1)])
        num = sp.expand(k1 * (x - a) * (x - b))
        den = sp.expand(k2 * (x - a) * (x - c))
        res = sp.cancel(num / den)
        assert sp.simplify(res - k1 * (x - b) / (k2 * (x - c))) == 0
        work = 'Factor the top and bottom: $$%s = \\frac{%s(%s)(%s)}{%s(%s)(%s)}$$' % (fr(num, den), '' if k1 == 1 else k1, lin(a), lin(b), '' if k2 == 1 else k2, lin(a), lin(c))
        if kind_of(tier, [True, False], 'simp1'):
            q = 'Simplify $$%s$$' % fr(num, den)
            sol = work + 'Cancel the common factor $(%s)$: $$%s$$ (with $x \\ne %d$ and $x \\ne %d$, the values that made the original denominator zero).' % (lin(a), ff(res), a, c)
            return P(1, 'sr-simp', q, RANS(res), sol)
        q = 'The expression $\\displaystyle %s$ simplifies to a fraction with fewer factors. Which value of $x$ is excluded from the domain of the original expression but **no longer visible** in the simplified form? (It shows up as a hole in the graph.)' % fr(num, den)
        sol = work + 'The original denominator is zero at $x = %d$ and $x = %d$. After cancelling $(%s)$, the simplified form $%s$ only shows $x = %d$ as a problem. The hidden excluded value is $x = %d$.' % (a, c, lin(a), ff(res), c, a)
        return P(1, 'sr-hole', q, NUM(a), sol)
    kind = kind_of(tier, ['neg', 'cubes', 'neg', 'gcf'], 'simp2')
    if kind == 'neg':
        c, d, e = r.sample([v for v in range(-6, 7) if v != 0], 3)
        m1, m2 = r.choice([1, 2, 3]), r.choice([1, 2, 3])
        num = sp.expand(m1 * (c - x) * (x - d))
        den = sp.expand(m2 * (x - c) * (x - e))
        res = sp.cancel(num / den)
        q = 'Simplify $$%s$$' % fr(num, den)
        sol = 'Factor both. The top has a factor that is the **opposite** of one on the bottom: $$%s = \\frac{%s(%s)(%s)}{%s(%s)(%s)}$$ Since $%s = -(%s)$, those factors cancel and leave $-1$: $$%s$$' % (
            fr(num, den), '' if m1 == 1 else m1, L(c - x), lin(d), '' if m2 == 1 else m2, lin(c), lin(e), L(c - x), lin(c), ff(res))
        return P(2, 'sr-neg', q, RANS(res), sol)
    if kind == 'cubes':
        a = r.choice([1, 2, 3])
        s = r.choice([1, -1])
        b = rnd(r, -5, 5, (0, a, -a))
        num = x ** 3 - s * a ** 3
        den = sp.expand((x - s * a) * (x - b))
        res = sp.cancel(num / den)
        q = 'Simplify $$%s$$' % fr(num, den)
        tri = sp.quo(num, x - s * a, x)
        sol = 'The top is a %s of cubes: $a^3 %s b^3 = (a %s b)(a^2 %s ab + b^2)$, so $$%s = (%s)\\left(%s\\right)$$ The bottom factors as $(%s)(%s)$. Cancel $(%s)$: $$%s$$' % (
            'difference' if s == 1 else 'sum', '-' if s == 1 else '+', '-' if s == 1 else '+', '+' if s == 1 else '-', dpoly(num), lin(s * a), dpoly(tri), lin(s * a), lin(b), lin(s * a), ff(res))
        assert sp.expand((x - s * a) * tri - num) == 0
        return P(2, 'sr-cubes', q, RANS(res), sol)
    g = r.choice([2, 3, 4, 5])
    a, b = r.sample([v for v in range(-5, 6) if v != 0], 2)
    p = r.choice([2, 3])
    num = sp.expand(g * x * (x - a) * (x + a))
    den = sp.expand(g * p * x ** 2 * (x - a) * 1) if r.random() < 0.5 else sp.expand(p * g * x * (x - a) * (x - b))
    res = sp.cancel(num / den)
    q = 'Simplify $$%s$$' % fr(num, den)
    sol = 'Pull out the greatest common factor first, then factor what\'s left: $$%s = \\frac{%s}{%s}$$ Cancel everything common to the top and bottom: $$%s$$' % (fr(num, den), facl(num), facl(den), ff(res))
    return P(2, 'sr-gcf', q, RANS(res), sol)


L_SIMP = lesson(
    'A rational expression is a fraction with polynomials on top and bottom. Simplifying it works exactly like reducing $\\frac{6}{8}$ to $\\frac34$: factor, then cancel what\'s common.',
    [('The method', '1. Factor the numerator completely.\n2. Factor the denominator completely.\n3. Note the excluded values: anything that makes the **original** denominator zero.\n4. Cancel common **factors** (things multiplied), never common terms (things added).'),
     ('Worked example', '$$\\frac{x^2 - x - 6}{x^2 - 9} = \\frac{(x - 3)(x + 2)}{(x - 3)(x + 3)} = \\frac{x + 2}{x + 3}$$ Excluded values: $x \\ne 3$ and $x \\ne -3$. Notice $x = 3$ disappears after cancelling, but it\'s still excluded. On a graph it\'s a hole.'),
     ('Opposite factors', '$(3 - x)$ and $(x - 3)$ aren\'t the same, they\'re opposites: $3 - x = -(x - 3)$. So $\\frac{3 - x}{x - 3} = -1$. Pull out the $-1$ when you see a factor written backwards.'),
     ('Factoring toolkit', '- Greatest common factor: $2x^2 - 8x = 2x(x - 4)$.\n- Difference of squares: $x^2 - 25 = (x - 5)(x + 5)$.\n- Trinomials: $x^2 + 5x + 6 = (x + 2)(x + 3)$.\n- Cubes: $x^3 - 8 = (x - 2)(x^2 + 2x + 4)$ and $x^3 + 8 = (x + 2)(x^2 - 2x + 4)$.')],
    ['Cancelling terms: $\\frac{x + 2}{x + 5}$ is **not** $\\frac{2}{5}$. Only factors cancel.', 'Forgetting excluded values that cancel away.', 'Treating $(3 - x)$ as $(x - 3)$ and losing a minus sign.'],
    'Factor top and bottom.\nCancel common factors only.\nExcluded values come from the original denominator.\n$\\frac{a - b}{b - a} = -1$.')


# ------------------------------------------------------------------ 2. multiply and divide
def lin_pool(r, n, tier):
    """n distinct linear factors a x - b."""
    out = []
    while len(out) < n:
        a = 1 if tier == 1 or r.random() < 0.6 else r.choice([2, 3])
        b = rnd(r, -6, 6)
        if a > 1 and (b == 0 or sp.gcd(a, b) != 1):
            continue
        f = lf(a, b)
        if any(sp.simplify(f / g).is_constant() for g in out):
            continue
        out.append(f)
    return out


def g_muldiv(r, tier):
    f = lin_pool(r, 6, tier)
    k1 = 1 if tier == 1 else r.choice([1, 2, 3])
    k2 = 1 if tier == 1 else r.choice([1, 2, 4])
    A_n, A_d = sp.expand(k1 * f[0] * f[1]), sp.expand(f[2] * f[3])
    B_n, B_d = sp.expand(f[2] * f[4]), sp.expand(k2 * f[0] * f[5])
    if any(sp.degree(e, x) < 1 for e in (A_n, A_d, B_n, B_d)):
        return None
    if max(max(abs(c) for c in coeffs(e)) for e in (A_n, A_d, B_n, B_d)) > 40:
        return None
    res = sp.cancel(A_n / A_d * B_n / B_d)
    mult = kind_of(tier, [True, False], 'md%d' % tier)
    if mult:
        q = 'Multiply and simplify: $$%s \\cdot %s$$' % (fr(A_n, A_d), fr(B_n, B_d))
        sol = 'Factor everything first: $$\\frac{%s}{%s} \\cdot \\frac{%s}{%s}$$ Now cancel any factor that appears on a top and a bottom (they can be in different fractions): $%s$ and $%s$ cancel.%s $$%s$$' % (
            facl(A_n), facl(A_d), facl(B_n), facl(B_d), pf(f[0]), pf(f[2]), '' if k1 == k2 == 1 else ' Reduce the numbers too.', ff(res))
        return P(tier, 'md-mult', q, RANS(res), sol)
    q = 'Divide and simplify: $$%s \\div %s$$' % (fr(A_n, A_d), fr(B_d, B_n))
    sol = 'Dividing by a fraction means multiplying by its reciprocal. Flip the second fraction: $$%s \\cdot %s$$ Factor everything: $$\\frac{%s}{%s} \\cdot \\frac{%s}{%s}$$ Cancel $%s$ and $%s$.%s $$%s$$' % (
        fr(A_n, A_d), fr(B_n, B_d), facl(A_n), facl(A_d), facl(B_n), facl(B_d), pf(f[0]), pf(f[2]), '' if k1 == k2 == 1 else ' Reduce the numbers too.', ff(res))
    return P(tier, 'md-div', q, RANS(res), sol)


L_MULDIV = lesson(
    'Multiplying rational expressions works just like multiplying fractions: tops times tops, bottoms times bottoms. The trick is to factor and cancel **before** you multiply anything out.',
    [('Multiplying', '1. Factor every numerator and denominator.\n2. Cancel any factor that appears in some numerator and some denominator. It doesn\'t have to be in the same fraction.\n3. Multiply what\'s left. Leave the answer factored.'),
     ('Dividing', 'Flip the second fraction and multiply: $$\\frac{A}{B} \\div \\frac{C}{D} = \\frac{A}{B} \\cdot \\frac{D}{C}$$ Then factor and cancel as usual.'),
     ('Worked example', '$$\\frac{x^2 - 4}{x^2 + 3x} \\div \\frac{x + 2}{x^2 + 2x - 3}$$ Flip and factor: $$\\frac{(x - 2)(x + 2)}{x(x + 3)} \\cdot \\frac{(x + 3)(x - 1)}{x + 2}$$ Cancel $(x + 2)$ and $(x + 3)$: $$\\frac{(x - 2)(x - 1)}{x}$$'),
     ('Why factor first?', 'If you multiply out first you get big degree-4 polynomials that you then have to factor back down. Factoring first keeps everything small.')],
    ['Flipping the first fraction instead of the second when dividing.', 'Cancelling across a plus sign, like the $x$ in $\\frac{x + 1}{x}$.', 'Multiplying everything out before cancelling and getting lost.'],
    'Factor everything.\nDivide: flip the second fraction.\nCancel top-bottom pairs.\nMultiply what\'s left.')


# ------------------------------------------------------------------ 3. add and subtract
def g_addsub(r, tier):
    if tier == 1:
        if kind_of(tier, [True, False], 'as1'):
            c = rnd(r, -6, 6, (0,))
            a1, b1, a2, b2 = rnd(r, 1, 5), rnd(r, -8, 8), rnd(r, 1, 5), rnd(r, -8, 8)
            sgn = r.choice([1, -1])
            e = (a1 * x + b1) / (x - c) + sgn * (a2 * x + b2) / (x - c)
            top = sp.expand(a1 * x + b1 + sgn * (a2 * x + b2))
            if top == 0 or sp.degree(top, x) < 1:
                return None
            res = sp.cancel(e)
            q = '%s and simplify: $$%s %s %s$$' % ('Add' if sgn > 0 else 'Subtract', fr(a1 * x + b1, x - c), '+' if sgn > 0 else '-', fr(a2 * x + b2, x - c))
            sol = 'Same denominator, so combine the numerators over it.%s $$\\frac{(%s) %s (%s)}{%s} = %s$$%s' % (
                ' Put the second numerator in parentheses so the minus sign hits **both** terms.' if sgn < 0 else '', dpoly(a1 * x + b1), '+' if sgn > 0 else '-', dpoly(a2 * x + b2), lin(c), fr(top, x - c),
                ' Check whether it reduces: $%s$.' % ff(res) if sp.denom(res) != x - c or sp.factor(top) != top else ' Nothing cancels, so that\'s the answer.')
            return P(1, 'as-same', q, RANS(res), sol)
        p, q_ = r.sample([v for v in range(-6, 7) if v != 0], 2)
        a, b = rnd(r, -6, 6, (0,)), rnd(r, -6, 6, (0,))
        e = sp.Rational(a) / (x - p) + sp.Rational(b) / (x - q_)
        res = sp.cancel(sp.together(e))
        top = sp.expand(a * (x - q_) + b * (x - p))
        if top == 0:
            return None
        ql = 'Write as a single fraction: $$\\frac{%d}{%s} %s \\frac{%d}{%s}$$' % (a, lin(p), '+' if b > 0 else '-', abs(b), lin(q_))
        sol = 'The common denominator is $(%s)(%s)$. Rewrite each fraction over it: $$\\frac{%d(%s)}{(%s)(%s)} %s \\frac{%d(%s)}{(%s)(%s)}$$ Combine the tops: $%d(%s) %s %d(%s) = %s$. $$%s$$' % (
            lin(p), lin(q_), a, lin(q_), lin(p), lin(q_), '+' if b > 0 else '-', abs(b), lin(p), lin(p), lin(q_), a, lin(q_), '+' if b > 0 else '-', abs(b), lin(p), dpoly(top), ff(res))
        return P(1, 'as-unlike', ql, RANS(res), sol)
    kind = kind_of(tier, ['shared', 'xover'], 'as2')
    if kind == 'shared':
        p = rnd(r, 1, 6)
        c = rnd(r, -6, 6, (0, p, -p))
        a = rnd(r, 1, 6)
        b = rnd(r, 1, 5)
        form = r.choice(['sq', 'tri'])
        if form == 'sq':
            d1 = x ** 2 - p ** 2
            other = x + p
            miss = x - p
        else:
            d1 = sp.expand((x - p) * (x - c))
            other = x - c
            miss = x - p
        n1 = r.choice([a * x, sp.Integer(a), a * x + rnd(r, -5, 5, (0,))])
        e = n1 / d1 - b / other
        res = sp.cancel(sp.together(e))
        top = sp.expand(n1 - b * miss)
        if top == 0:
            return None
        q = 'Simplify: $$%s - \\frac{%d}{%s}$$' % (fr(n1, d1), b, dpoly(other))
        sol = 'Factor the first denominator: $%s = %s$. So the least common denominator is $%s$; the second fraction is missing the factor $(%s)$. $$%s - \\frac{%d(%s)}{%s}$$ Subtract the numerators (distribute the minus sign!): $%s - %d(%s) = %s$. $$\\frac{%s}{%s}%s$$' % (
            dpoly(d1), facl(d1), facl(d1), L(miss), fr(n1, d1).replace(dpoly(d1), facl(d1)), b, L(miss), facl(d1), pf(n1), b, L(miss), dpoly(top), dpoly(top), facl(d1),
            '' if sp.degree(sp.denom(res), x) == 2 else ' = ' + ff(res))
        return P(2, 'as-shared', q, RANS(res), sol)
    a = rnd(r, 1, 5)
    b = rnd(r, -5, 5, (0,))
    k = rnd(r, 1, 4)
    if kind_of(tier, [True, False], 'ascross'):
        n1, d1, n2, d2, sg = x, x - a, k * x, x + b, -1
    else:
        n1, d1, n2, d2, sg = x + a, x - b, sp.Integer(k), x, 1
    if sp.expand(d1 - d2) == 0:
        return None
    e = n1 / d1 + sg * n2 / d2
    res = sp.cancel(sp.together(e))
    top = sp.expand(n1 * d2 + sg * n2 * d1)
    q = 'Write as a single simplified fraction: $$%s %s %s$$' % (fr(n1, d1), '+' if sg > 0 else '-', fr(n2, d2))
    sol = 'The denominators share no factors, so the common denominator is their product, $%s%s$. Multiply each numerator by the **other** fraction\'s denominator: $$\\frac{%s%s %s %s%s}{%s%s}$$ Expand the top: $%s %s (%s) = %s$.%s $$%s$$' % (
        pf(d1), pf(d2), pf(n1), pf(d2), '+' if sg > 0 else '-', pf(n2), pf(d1), pf(d1), pf(d2),
        dpoly(sp.expand(n1 * d2)), '+' if sg > 0 else '-', dpoly(sp.expand(n2 * d1)), dpoly(top),
        ' Factor the top to check for cancelling; nothing cancels with the bottom here, so:' if sp.degree(sp.denom(res), x) == 2 else ' Factor the top and cancel:', ff(res))
    if sp.degree(sp.denom(res), x) < 2:
        return None
    return P(2, 'as-cross', q, RANS(res), sol)


L_ADDSUB = lesson(
    'Adding rational expressions is like adding $\\frac12 + \\frac13$: you need a common denominator first. The least common denominator (LCD) comes from factoring.',
    [('The method', '1. Factor every denominator.\n2. Build the LCD: every factor that appears, as many times as it appears in any one denominator.\n3. Rewrite each fraction over the LCD by multiplying top and bottom by its missing factors.\n4. Add or subtract the numerators. Keep the LCD on the bottom.\n5. Simplify the top and cancel if possible.'),
     ('Worked example', '$$\\frac{5}{x^2 - 4} - \\frac{1}{x - 2}$$ Factor: $x^2 - 4 = (x - 2)(x + 2)$. The LCD is $(x - 2)(x + 2)$, and the second fraction is missing $(x + 2)$: $$\\frac{5}{(x - 2)(x + 2)} - \\frac{x + 2}{(x - 2)(x + 2)} = \\frac{5 - x - 2}{(x - 2)(x + 2)} = \\frac{3 - x}{(x - 2)(x + 2)}$$'),
     ('Subtraction warning', 'When you subtract, the minus sign applies to the **whole** second numerator. Put it in parentheses: $5 - (x + 2) = 3 - x$, not $5 - x + 2$.'),
     ('No shared factors', 'If the denominators share nothing, the LCD is just their product: $$\\frac{2}{x} + \\frac{3}{x + 1} = \\frac{2(x + 1) + 3x}{x(x + 1)} = \\frac{5x + 2}{x(x + 1)}$$')],
    ['Adding denominators: $\\frac{1}{x} + \\frac{1}{y}$ is not $\\frac{2}{x + y}$.', 'Not distributing the minus sign across the second numerator.', 'Using a bigger common denominator than needed and then forgetting to simplify.'],
    'Factor the denominators.\nLCD: each factor, highest power.\nMissing factors multiply top and bottom.\nParentheses around subtracted numerators.')


# ------------------------------------------------------------------ 4. complex fractions
def g_complex(r, tier):
    if tier == 1:
        if kind_of(tier, [True, False], 'cf1'):
            a, b, c, d = rnd(r, 1, 5), rnd(r, 1, 9), rnd(r, 1, 5), rnd(r, 1, 9)
            sb, sd = r.choice([1, -1]), r.choice([1, -1])
            top = a + sb * sp.Integer(b) / x
            bot = c + sd * sp.Integer(d) / x
            res = sp.cancel(top / bot)
            if sp.degree(sp.numer(res), x) < 1:
                return None
            q = 'Simplify the complex fraction: $$\\dfrac{%d %s \\frac{%d}{x}}{%d %s \\frac{%d}{x}}$$' % (a, '+' if sb > 0 else '-', b, c, '+' if sd > 0 else '-', d)
            sol = 'The only small denominator is $x$, so multiply the top and bottom of the big fraction by $x$. Every piece gets multiplied: $$\\frac{%d x %s %d}{%d x %s %d}$$ %s' % (
                a, '+' if sb > 0 else '-', b, c, '+' if sd > 0 else '-', d, 'Nothing cancels, so that\'s it.' if sp.degree(sp.denom(res), x) == 1 and sp.Poly(sp.numer(res), x).LC() == a else 'Simplify: $$%s$$' % ff(res))
            return P(1, 'cf-basic', q, RANS(res), sol)
        a = rnd(r, 2, 9)
        e = (1 / x - sp.Integer(1) / a) / (x - a)
        res = sp.cancel(e)
        flip = r.random() < 0.5
        if flip:
            e = (sp.Integer(1) / a - 1 / x) / (x - a)
            res = sp.cancel(e)
        q = 'Simplify: $$\\dfrac{%s}{x - %d}$$' % ('\\frac{1}{x} - \\frac{1}{%d}' % a if not flip else '\\frac{1}{%d} - \\frac{1}{x}' % a, a)
        topc = '\\frac{%d - x}{%d x}' % (a, a) if not flip else '\\frac{x - %d}{%d x}' % (a, a)
        sol = 'Combine the top into one fraction: $%s = %s$. Dividing by $(x - %d)$ is multiplying by $\\frac{1}{x - %d}$: $$%s \\cdot \\frac{1}{x - %d}$$ %s $$%s$$' % (
            '\\frac{1}{x} - \\frac{1}{%d}' % a if not flip else '\\frac{1}{%d} - \\frac{1}{x}' % a, topc, a, a, topc, a,
            'Since $%d - x = -(x - %d)$, the $(x - %d)$ cancels and leaves a $-1$:' % (a, a, a) if not flip else 'The $(x - %d)$ cancels:' % a, ff(res))
        return P(1, 'cf-diff', q, RANS(res), sol)
    kind = kind_of(tier, ['shift', 'squares', 'twoden'], 'cf2')
    if kind == 'shift':
        a = rnd(r, 1, 6)
        sg = r.choice([1, -1])
        e = (1 / (x + sg * a) - sp.Integer(sg) / a) / x
        res = sp.cancel(e)
        topn = sp.expand(a - sg * (x + sg * a))
        assert sp.simplify(res - topn / (a * (x + sg * a) * x)) == 0
        q = 'Simplify: $$\\dfrac{\\frac{1}{%s} %s \\frac{1}{%d}}{x}$$' % (dpoly(x + sg * a), '-' if sg > 0 else '+', a)
        sol = 'Combine the top over the common denominator $%d(%s)$: $$\\frac{1}{%s} %s \\frac{1}{%d} = \\frac{%d %s (%s)}{%d(%s)} = \\frac{%s}{%d(%s)}$$ Dividing by $x$ means multiplying by $\\frac{1}{x}$: $$\\frac{%s}{%d(%s)} \\cdot \\frac{1}{x}$$ The $x$ cancels: $$%s$$' % (
            a, dpoly(x + sg * a), dpoly(x + sg * a), '-' if sg > 0 else '+', a, a, '-' if sg > 0 else '+', dpoly(x + sg * a), a, dpoly(x + sg * a), L(topn), a, dpoly(x + sg * a), L(topn), a, dpoly(x + sg * a), ff(res))
        return P(2, 'cf-shift', q, RANS(res), sol)
    if kind == 'squares':
        a = rnd(r, 1, 6)
        s = r.choice([1, -1])
        e = (x - sp.Integer(a ** 2) / x) / (1 + sp.Integer(s * a) / x)
        res = sp.cancel(e)
        q = 'Simplify: $$\\dfrac{x - \\frac{%d}{x}}{1 %s \\frac{%d}{x}}$$' % (a ** 2, '+' if s > 0 else '-', a)
        sol = 'Multiply the top and bottom by $x$: $$\\frac{x^2 - %d}{x %s %d}$$ The top is a difference of squares, $(x - %d)(x + %d)$, so the bottom cancels: $$%s$$' % (a ** 2, '+' if s > 0 else '-', a, a, a, ff(res))
        return P(2, 'cf-squares', q, RANS(res), sol)
    a, b = r.sample([v for v in range(-5, 6) if v != 0], 2)
    c = rnd(r, 1, 4)
    e = (sp.Integer(1) / (x - a) + sp.Integer(c) / (x - b)) / (sp.Integer(1) / ((x - a) * (x - b)))
    res = sp.cancel(e)
    q = 'Simplify: $$\\dfrac{\\frac{1}{%s} + \\frac{%d}{%s}}{\\frac{1}{(%s)(%s)}}$$' % (lin(a), c, lin(b), lin(a), lin(b))
    sol = 'Multiply the top and bottom by the LCD of all the small fractions, $(%s)(%s)$:\n- Top: $\\frac{1}{%s}\\cdot(%s)(%s) = %s$ and $\\frac{%d}{%s}\\cdot(%s)(%s) = %s(%s)$.\n- Bottom: becomes $1$.\nSo the expression is $(%s) + %s(%s) = %s$.' % (
        lin(a), lin(b), lin(a), lin(a), lin(b), lin(b), c, lin(b), lin(a), lin(b), '' if c == 1 else c, lin(a), lin(b), '' if c == 1 else c, lin(a), dpoly(res))
    return P(2, 'cf-twoden', q, EXPR(res, show=dpoly(res)), sol)


L_COMPLEX = lesson(
    'A complex fraction has fractions inside its numerator or denominator. The cleanest fix is to multiply the whole thing, top and bottom, by the LCD of all the little fractions. They all clear out at once.',
    [('Method 1: multiply by the LCD', '1. Find the LCD of every small fraction inside.\n2. Multiply the big numerator and big denominator by it (that\'s multiplying by 1).\n3. Distribute to every term, so the small fractions disappear.\n4. Factor and simplify.'),
     ('Worked example', '$$\\dfrac{1 + \\frac{2}{x}}{1 - \\frac{4}{x^2}}$$ The LCD of $\\frac2x$ and $\\frac{4}{x^2}$ is $x^2$. Multiply top and bottom by $x^2$: $$\\frac{x^2 + 2x}{x^2 - 4} = \\frac{x(x + 2)}{(x - 2)(x + 2)} = \\frac{x}{x - 2}$$'),
     ('Method 2: combine, then divide', 'Turn the top into one fraction and the bottom into one fraction, then divide by flipping: $$\\dfrac{\\frac{x + 2}{x}}{\\frac{x^2 - 4}{x^2}} = \\frac{x + 2}{x} \\cdot \\frac{x^2}{(x - 2)(x + 2)} = \\frac{x}{x - 2}$$ Same answer. Method 1 is usually faster.'),
     ('Sign tip', 'Expressions like $\\frac{1}{x} - \\frac{1}{3}$ combine to $\\frac{3 - x}{3x}$. If the bottom of the big fraction is $(x - 3)$, the $3 - x$ cancels to $-1$.')],
    ['Multiplying only the first term of the numerator by the LCD.', 'Forgetting that $3 - x = -(x - 3)$ and losing the minus sign.', 'Flipping the wrong fraction in method 2.'],
    'Multiply top and bottom by the LCD of the small fractions.\nDistribute to every term.\nFactor and cancel.')


# ------------------------------------------------------------------ 5. solve rational equations
def g_solve(r, tier):
    if tier == 1:
        if kind_of(tier, [True, False], 'sv1'):
            a, b = r.sample(range(1, 10), 2)
            p, q_ = r.sample(range(-6, 7), 2)
            sol_x = sp.solve(sp.Eq(a * (x + q_), b * (x + p)), x)
            if len(sol_x) != 1:
                return None
            v = sol_x[0]
            if v in (-p, -q_) or v.q > 4:
                return None
            assert sp.simplify(sp.Integer(a) / (v + p) - sp.Integer(b) / (v + q_)) == 0
            q = 'Solve for $x$: $$\\frac{%d}{%s} = \\frac{%d}{%s}$$' % (a, dpoly(x + p), b, dpoly(x + q_))
            sol = 'Note the excluded values: $x \\ne %d$ and $x \\ne %d$. Cross-multiply: $$%d(%s) = %d(%s)$$ $$%s = %s$$ Solve: $x = %s$. That\'s not an excluded value, so it works.' % (
                -p, -q_, a, dpoly(x + q_), b, dpoly(x + p), dpoly(sp.expand(a * (x + q_))), dpoly(sp.expand(b * (x + p))), L(v))
            return P(1, 'sv-cross', q, NUM(v), sol)
        a, b = rnd(r, 1, 9), rnd(r, 1, 9)
        m = r.choice([2, 3, 4])
        c = rnd(r, 1, 6)
        e = sp.Eq(sp.Integer(a) / x + sp.Integer(b) / (m * x), c)
        v = sp.solve(e, x)
        if len(v) != 1:
            return None
        v = v[0]
        q = 'Solve for $x$: $$\\frac{%d}{x} + \\frac{%d}{%dx} = %d$$' % (a, b, m, c)
        sol = 'The LCD is $%dx$ (and $x \\ne 0$). Multiply every term by $%dx$: $$%d + %d = %dx$$ So $%d = %dx$ and $x = %s$.' % (m, m, a * m, b, c * m, a * m + b, c * m, L(v))
        assert v == sp.Rational(a * m + b, c * m)
        return P(1, 'sv-lcd', q, NUM(v), sol)
    kind = kind_of(tier, ['xplus', 'two', 'two'], 'sv2')
    if kind == 'xplus':
        r1, r2 = r.sample([v for v in range(-8, 9) if v != 0], 2)
        b, a = r1 + r2, r1 * r2
        q = 'Solve $$x + \\frac{%d}{x} = %d$$ Enter the larger solution.' % (a, b) if a > 0 else 'Solve $$x - \\frac{%d}{x} = %d$$ Enter the larger solution.' % (-a, b)
        vs = sp.solve(sp.Eq(x + sp.Integer(a) / x, b), x)
        assert sorted(vs) == sorted([r1, r2])
        sol = 'Multiply every term by $x$ (with $x \\ne 0$): $$x^2 %s %d = %s$$ Move everything to one side: $%s = 0$, which factors as $(%s)(%s) = 0$. So $x = %d$ or $x = %d$. Neither is $0$, so both work. The larger is $%d$.' % (
            '+' if a > 0 else '-', abs(a), L(b * x) if b else '0', dpoly(x ** 2 - b * x + a), lin(r1), lin(r2), min(r1, r2), max(r1, r2), max(r1, r2))
        return P(2, 'sv-quad', q, NUM(max(r1, r2)), sol)
    for _ in range(60):
        A, B = rnd(r, 1, 6), rnd(r, 1, 6)
        p, q_ = r.sample(range(-5, 6), 2)
        eq = sp.Eq(sp.Integer(A) / (x - p) + sp.Integer(B) / (x - q_), 1)
        vs = sp.solve(eq, x)
        if len(vs) == 2 and all(v.is_Integer for v in vs) and not any(v in (p, q_) for v in vs):
            break
    else:
        return None
    cleared = sp.expand(A * (x - q_) + B * (x - p) - (x - p) * (x - q_))
    q = 'Solve $$\\frac{%d}{%s} + \\frac{%d}{%s} = 1$$ Enter the larger solution.' % (A, lin(p), B, lin(q_))
    sol = 'Excluded: $x \\ne %d, %d$. Multiply every term by $(%s)(%s)$: $$%d(%s) + %d(%s) = (%s)(%s)$$ Expand and collect on one side: $$%s = 0$$ Solutions: $x = %s$ and $x = %s$. Neither is excluded, so the larger is $%s$.' % (
        p, q_, lin(p), lin(q_), A, lin(q_), B, lin(p), lin(p), lin(q_), dpoly(-cleared), L(min(vs)), L(max(vs)), L(max(vs)))
    return P(2, 'sv-two', q, NUM(max(vs)), sol)


L_SOLVE = lesson(
    'To solve an equation with fractions in it, get rid of the fractions. Multiply both sides by the LCD and you\'re left with an ordinary linear or quadratic equation.',
    [('The method', '1. Factor the denominators and write down the excluded values (where any denominator is $0$).\n2. Multiply **every term on both sides** by the LCD.\n3. Solve the resulting polynomial equation.\n4. Throw out any answer that\'s an excluded value. Check the rest.'),
     ('Worked example', 'Solve $\\frac{3}{x} + \\frac{1}{2x} = 7$. The LCD is $2x$, and $x \\ne 0$. Multiply every term by $2x$: $$6 + 1 = 14x$$ So $x = \\frac{7}{14} = \\frac12$. That\'s allowed, so it\'s the solution.'),
     ('Proportions', 'When it\'s one fraction equal to another, cross-multiply: $\\frac{a}{b} = \\frac{c}{d}$ becomes $ad = bc$. For $\\frac{4}{x + 1} = \\frac{3}{x - 2}$: $4(x - 2) = 3(x + 1)$, so $4x - 8 = 3x + 3$ and $x = 11$.'),
     ('When it turns quadratic', '$x + \\frac{6}{x} = 5$ times $x$ gives $x^2 + 6 = 5x$, so $x^2 - 5x + 6 = 0$ and $x = 2$ or $x = 3$. Move everything to one side and factor (or use the quadratic formula).')],
    ['Multiplying only some terms by the LCD (the plain numbers need it too).', 'Skipping the excluded-value check.', 'Cross-multiplying when there\'s more than one fraction on a side. Clear with the LCD instead.'],
    'List excluded values first.\nMultiply every term by the LCD.\nSolve the polynomial equation.\nReject excluded values.')


# ------------------------------------------------------------------ 6. extraneous solutions
def quad_family(r):
    """x/(x - p) + c/(x + q) = d/((x - p)(x + q)), built so the cleared equation has roots p (extraneous) and v."""
    while True:
        p, q_ = rnd(r, -5, 5, (0,)), rnd(r, -5, 5, (0,))
        v = rnd(r, -7, 7)
        if p + q_ == 0 or v in (p, -q_):
            continue
        c = -(q_ + p + v)
        d = -c * p - p * v
        if c == 0:
            continue
        lhs = x / (x - p) + sp.Integer(c) / (x + q_)
        rhs = sp.Integer(d) / ((x - p) * (x + q_))
        cleared = sp.expand(x * (x + q_) + c * (x - p) - d)
        cand = sorted(sp.solve(cleared, x))
        assert set(cand) == {p, v}
        valid = [s for s in sp.solve(sp.Eq(lhs, rhs), x)]
        assert valid == [v]
        return p, q_, c, d, v, cleared


def g_extr(r, tier):
    if tier == 1:
        p, q_, c, d, v, cleared = quad_family(r)
        eqt = '\\frac{x}{%s} %s \\frac{%d}{%s} = \\frac{%s}{(%s)(%s)}' % (lin(p), '+' if c > 0 else '-', abs(c), lin(-q_), L(d), lin(p), lin(-q_))
        steps = 'Excluded values: $x \\ne %d$ and $x \\ne %d$. Multiply every term by $(%s)(%s)$: $$x(%s) %s %d(%s) = %s$$ Collect on one side: $$%s = 0$$ This factors as $(%s)(%s) = 0$, so the candidates are $x = %d$ and $x = %d$.' % (
            p, -q_, lin(p), lin(-q_), lin(-q_), '+' if c > 0 else '-', abs(c), lin(p), L(d), dpoly(cleared), lin(p), lin(v), p, v)
        if kind_of(tier, [True, False], 'ex1'):
            q = 'Solve $$%s$$' % eqt
            sol = steps + ' But $x = %d$ makes a denominator zero, so it\'s **extraneous**. The only solution is $x = %d$.' % (p, v)
            return P(1, 'ex-solve', q, NUM(v), sol)
        opts = ['$x = %d$' % p, '$x = %d$' % v, 'Neither; both solutions check', 'Both are extraneous; there is no solution']
        order = list(range(4)); r.shuffle(order)
        q = 'Clearing the denominators in $$%s$$ gives the candidates $x = %d$ and $x = %d$. Which candidate is extraneous?' % (eqt, min(p, v), max(p, v))
        sol = steps + ' Check each against the excluded values: $x = %d$ makes the denominator $%s$ equal $0$, so it\'s extraneous. $x = %d$ is fine.' % (p, lin(p), v)
        return P(1, 'ex-which', q, CHOICE([opts[i] for i in order], order.index(0)), sol)
    kind = kind_of(tier, ['none', 'hidden', 'none', 'hidden'], 'ex2')
    if kind == 'none':
        c1, c2 = rnd(r, 1, 5), rnd(r, 1, 5)
        p, q_ = r.sample([v for v in range(-5, 6) if v != 0], 2)
        bad = r.random() < 0.6
        if bad:
            target = r.choice([p, q_])
            c3 = c1 * (target - q_) + c2 * (target - p)
        else:
            c3 = rnd(r, -15, 15)
        cand = sp.Rational(c3 + c1 * q_ + c2 * p, c1 + c2)
        assert sp.expand(c1 * (cand - q_) + c2 * (cand - p) - c3) == 0
        if c3 == 0 or (not bad and (cand in (p, q_) or cand.q > 3)):
            return None
        sols = sp.solve(sp.Eq(sp.Integer(c1) / (x - p) + sp.Integer(c2) / (x - q_), sp.Integer(c3) / ((x - p) * (x - q_))), x)
        assert (sols == []) == bad
        opts = ['No solution', '$x = %s$' % L(cand)]
        for t in [p, q_, cand + 1, -cand, cand - 2]:
            o = '$x = %s$' % L(t)
            if o not in opts:
                opts.append(o)
            if len(opts) == 4:
                break
        correct = 0 if bad else 1
        order = list(range(4)); r.shuffle(order)
        q = 'Solve $$\\frac{%d}{%s} + \\frac{%d}{%s} = \\frac{%s}{%s}$$' % (c1, lin(p), c2, lin(q_), L(c3), dpoly(sp.expand((x - p) * (x - q_))))
        sol = 'Factor the right-hand denominator: $%s = (%s)(%s)$. Excluded values: $x \\ne %d, %d$.\nMultiply everything by $(%s)(%s)$: $$%d(%s) + %d(%s) = %s$$ $$%s = %s$$ so $x = %s$.' % (
            dpoly(sp.expand((x - p) * (x - q_))), lin(p), lin(q_), p, q_, lin(p), lin(q_), c1, lin(q_), c2, lin(p), L(c3), dpoly(sp.expand(c1 * (x - q_) + c2 * (x - p))), L(c3), L(cand))
        sol += (' But that\'s an excluded value: it makes a denominator zero. The only candidate is extraneous, so there is **no solution**.' if bad else ' That\'s not excluded, so it checks out. The solution is $x = %s$.' % L(cand))
        return P(2, 'ex-none', q, CHOICE([opts[i] for i in order], order.index(correct)), sol)
    p, q_, c, d, v, cleared = quad_family(r)
    den = sp.expand((x - p) * (x + q_))
    q = 'Solve $$\\frac{x}{%s} %s \\frac{%d}{%s} = \\frac{%s}{%s}$$' % (lin(p), '+' if c > 0 else '-', abs(c), lin(-q_), L(d), dpoly(den))
    sol = 'First factor the denominator on the right: $%s = (%s)(%s)$. So $x \\ne %d$ and $x \\ne %d$.\nMultiply every term by $(%s)(%s)$: $$x(%s) %s %d(%s) = %s$$ $$%s = 0$$ $$(%s)(%s) = 0$$ Candidates: $x = %d$ and $x = %d$. Since $x = %d$ is excluded, it\'s extraneous. The solution is $x = %d$.' % (
        dpoly(den), lin(p), lin(-q_), p, -q_, lin(p), lin(-q_), lin(-q_), '+' if c > 0 else '-', abs(c), lin(p), L(d), dpoly(cleared), lin(p), lin(v), p, v, p, v)
    return P(2, 'ex-hidden', q, NUM(v), sol)


L_EXTR = lesson(
    'When you multiply both sides of an equation by an expression with $x$ in it, you can create "solutions" that don\'t actually work in the original. Those fakes are called extraneous solutions, and you have to catch them.',
    [('Where they come from', 'Multiplying by the LCD is only legal when the LCD isn\'t zero. If a candidate makes it zero, you secretly multiplied both sides by $0$, which makes any equation "true." So that candidate has to go.'),
     ('Worked example', 'Solve $\\frac{x}{x - 3} = \\frac{3}{x - 3} + 2$. Excluded: $x \\ne 3$.\nMultiply every term by $(x - 3)$: $x = 3 + 2(x - 3)$, so $x = 2x - 3$ and $x = 3$.\nBut $x = 3$ is excluded: plugging it in gives $\\frac{3}{0}$. It\'s extraneous, so the equation has **no solution**.'),
     ('The habit that catches them', '1. Before you multiply, write down every excluded value (factor the denominators to find them all).\n2. Solve.\n3. Cross off any candidate on your excluded list.\n4. If none are left, the answer is "no solution."'),
     ('Quadratic case', 'Sometimes clearing denominators gives a quadratic with two candidates and only one survives. Example: candidates $x = 2$ and $x = -5$ with $x \\ne 2$ excluded leaves just $x = -5$.')],
    ['Reporting every root of the cleared equation without checking.', 'Missing an excluded value hidden in an unfactored denominator like $x^2 - x - 6$.', 'Deciding "no solution" too fast when only one of two candidates is bad.'],
    'Excluded values first.\nClear, solve, then cross off.\nNothing left: no solution.')


# ------------------------------------------------------------------ 7. graph rational functions
def g_rgraph(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['va', 'ha', 'hole'], 'gr1')
        if kind == 'va':
            a, b = r.sample([v for v in range(-6, 7) if v != 0], 2)
            c = rnd(r, -6, 6, (0, a, b))
            f = (x - c) / ((x - a) * (x - b))
            want = r.choice(['larger', 'smaller'])
            ans = max(a, b) if want == 'larger' else min(a, b)
            q = 'Find the vertical asymptotes of $\\displaystyle f(x) = %s$. Enter the %s one, as the number $c$ in $x = c$.' % (fr(x - c, sp.expand((x - a) * (x - b))), want)
            sol = 'Factor the denominator: $%s = (%s)(%s)$. It\'s zero at $x = %d$ and $x = %d$. The numerator $%s$ isn\'t zero at either one, so nothing cancels and both are vertical asymptotes. The %s is $x = %d$.' % (
                dpoly(sp.expand((x - a) * (x - b))), lin(a), lin(b), a, b, lin(c), want, ans)
            return P(1, 'gr-va', q, NUM(ans), sol)
        if kind == 'ha':
            case = r.choice(['eq', 'eq', 'low'])
            a = rnd(r, 1, 6) * r.choice([1, -1])
            b = rnd(r, 1, 5)
            if case == 'eq':
                n_ = a * x ** 2 + rnd(r, -5, 5) * x + rnd(r, -6, 6)
                d_ = b * x ** 2 + rnd(r, -5, 5) * x + rnd(r, 1, 6)
            else:
                n_ = a * x + rnd(r, -6, 6)
                d_ = b * x ** 2 + rnd(r, -5, 5) * x + rnd(r, 1, 6)
            ha = sp.limit(n_ / d_, x, sp.oo)
            q = 'Find the horizontal asymptote of $\\displaystyle f(x) = %s$. Enter the number $c$ in $y = c$.' % fr(n_, d_)
            if case == 'eq':
                sol = 'Compare degrees: top and bottom are both degree $2$. When the degrees are equal, the horizontal asymptote is the ratio of the leading coefficients, $%d$ over $%d$: $$y = %s$$ (For huge $x$, the $x^2$ terms dominate and everything else is negligible.)' % (a, b, L(ha))
            else:
                sol = 'The top has degree $1$ and the bottom has degree $2$. When the bottom\'s degree is bigger, the fraction shrinks toward $0$ as $x$ grows, so the horizontal asymptote is $y = 0$.'
            return P(1, 'gr-ha', q, NUM(ha), sol)
        a, b, c = r.sample([v for v in range(-6, 7) if v != 0], 3)
        n_, d_ = sp.expand((x - a) * (x - b)), sp.expand((x - a) * (x - c))
        q = 'The graph of $\\displaystyle f(x) = %s$ has a hole. Find the $x$-coordinate of the hole.' % fr(n_, d_)
        sol = 'Factor: $$f(x) = \\frac{(%s)(%s)}{(%s)(%s)}$$ The factor $(%s)$ cancels. A zero of the denominator that cancels gives a **hole**; one that doesn\'t gives a vertical asymptote. So there\'s a hole at $x = %d$ (and a vertical asymptote at $x = %d$).' % (lin(a), lin(b), lin(a), lin(c), lin(a), a, c)
        return P(1, 'gr-hole', q, NUM(a), sol)
    kind = kind_of(tier, ['holey', 'slant', 'match'], 'gr2')
    if kind == 'holey':
        a, b, c = r.sample([v for v in range(-6, 7) if v != 0], 3)
        k = r.choice([1, 2, 3, -1])
        n_, d_ = sp.expand(k * (x - a) * (x - b)), sp.expand((x - a) * (x - c))
        simp = sp.cancel(n_ / d_)
        y = simp.subs(x, a)
        q = 'The graph of $\\displaystyle f(x) = %s$ has a hole. Find the $y$-coordinate of the hole.' % fr(n_, d_)
        sol = 'Factor and cancel: $$f(x) = \\frac{%s(%s)(%s)}{(%s)(%s)} = %s, \\quad x \\ne %d$$ The hole is at $x = %d$. Its height is the value of the **simplified** form there: $$%s = %s$$ So the hole is at $\\left(%d, %s\\right)$.' % (
            '' if k == 1 else ('-' if k == -1 else k), lin(a), lin(b), lin(a), lin(c), ff(simp), a, a, ff(simp).replace('x', str(a) if a > 0 else '(%d)' % a), L(y), a, L(y))
        return P(2, 'gr-holey', q, NUM(y), sol)
    if kind == 'slant':
        d = rnd(r, -5, 5, (0,))
        m = r.choice([1, 1, 2, 3])
        b = rnd(r, -6, 6)
        rem = rnd(r, -9, 9, (0,))
        n_ = sp.expand((m * x + b) * (x - d) + rem)
        qq, rr = sp.div(sp.Poly(n_, x), sp.Poly(x - d, x))
        assert qq.as_expr() == m * x + b and rr.as_expr() == rem
        q = 'Find the slant (oblique) asymptote of $\\displaystyle f(x) = %s$. Enter the line as $mx + b$.' % fr(n_, x - d)
        sol = 'The top\'s degree is exactly one more than the bottom\'s, so there\'s a slant asymptote. Divide (synthetic division by $%d$ works): $$%s = %s + \\frac{%d}{%s}$$ As $x \\to \\pm\\infty$, the fraction $\\frac{%d}{%s}$ goes to $0$, so the graph approaches the line $$y = %s$$' % (
            d, fr(n_, x - d), dpoly(m * x + b), rem, lin(d), rem, lin(d), dpoly(m * x + b))
        return P(2, 'gr-slant', q, EXPR(m * x + b, show=dpoly(m * x + b)), sol)
    h, k = rnd(r, -3, 3, (0,)), rnd(r, -3, 3, (0,))
    a = r.choice([1, 2, -1, -2])
    f = k + sp.Integer(a) / (x - h)
    n_ = sp.expand(k * (x - h) + a)
    if n_.is_number:
        return None
    cands = [(k, h, a), (k, -h, a), (h, k, a), (-k, h, a)]
    texs = []
    for kk, hh, aa in cands:
        nn = sp.expand(kk * (x - hh) + aa)
        texs.append('$y = %s$' % fr(nn, x - hh) if not nn.is_number else '$y = \\frac{%s}{%s}$' % (L(nn), lin(hh)))
    if len(set(texs)) < 4:
        return None
    order = list(range(4)); r.shuffle(order)
    g = GRAPH((-7, 7), (-7, 7), curves=[(f, -7, h - 0.02), (f, h + 0.02, 7)], vlines=[h], hlines=[k], grid=1, ticks=2, alt='rational function with dashed asymptotes', samples=300)
    q = 'The graph of a rational function is shown, with its asymptotes dashed. Which equation matches it?' + g
    sol = 'Read the asymptotes off the graph: vertical $x = %d$ and horizontal $y = %d$.\n- Vertical asymptote $x = %d$ means the denominator is $%s$.\n- Horizontal asymptote $y = %d$ means the ratio of leading coefficients is $%d$, so the top starts with $%s$.\nOnly one choice has both: $y = %s$. (It\'s the same as $y = %d + \\frac{%d}{%s}$.)' % (
        h, k, h, lin(h), k, k, L(k * x), fr(n_, x - h), k, a, lin(h))
    return P(2, 'gr-match', q, CHOICE([texs[i] for i in order], order.index(0)), sol)


L_RGRAPH = lesson(
    'Rational functions have features polynomials don\'t: vertical asymptotes, holes, and horizontal or slant asymptotes. Each one comes from a quick check on the formula.',
    [('Step 1: factor and cancel', 'Factor the top and bottom completely.\n- A factor that **cancels** gives a **hole** at its zero. The hole\'s $y$-value is the simplified function evaluated there.\n- A denominator factor that **doesn\'t cancel** gives a **vertical asymptote**.\nExample: $f(x) = \\frac{(x - 2)(x + 1)}{(x - 2)(x - 3)}$ has a hole at $x = 2$ (height $\\frac{2 + 1}{2 - 3} = -3$) and a vertical asymptote $x = 3$.'),
     ('Step 2: end behavior', 'Compare the degree of the top ($n$) with the bottom ($d$):\n- $n < d$: horizontal asymptote $y = 0$.\n- $n = d$: horizontal asymptote $y = \\frac{\\text{leading coeff of top}}{\\text{leading coeff of bottom}}$.\n- $n = d + 1$: slant asymptote, the quotient from dividing top by bottom (ignore the remainder).\n- $n > d + 1$: no line asymptote.'),
     ('Worked example', '$f(x) = \\frac{2x - 2}{x + 1}$.\n- Vertical asymptote: $x = -1$.\n- Equal degrees: $y = \\frac{2}{1} = 2$.\n- $x$-intercept: top is zero at $x = 1$. $y$-intercept: $f(0) = -2$.' + GRAPH((-6, 5), (-5, 8), curves=[((2 * x - 2) / (x + 1), -6, -1.05), ((2 * x - 2) / (x + 1), -0.95, 5)], vlines=[-1], hlines=[2], dots=[(1, 0), (0, -2)], grid=1, ticks=2, alt='graph of (2x - 2)/(x + 1) with asymptotes x = -1 and y = 2')),
     ('Slant example', '$\\frac{x^2 + 1}{x - 1} = x + 1 + \\frac{2}{x - 1}$, so the slant asymptote is $y = x + 1$.')],
    ['Calling every zero of the denominator a vertical asymptote. Cancel first; cancelled ones are holes.', 'Using the original (unsimplified) formula to find a hole\'s height, which gives $\\frac00$.', 'Mixing up the degree rules: $y = 0$ is for a **bigger** bottom.'],
    'Cancelled factor: hole.\nLeftover denominator zero: vertical asymptote.\nDegrees: smaller top $\\to y = 0$; equal $\\to$ ratio; one bigger $\\to$ slant.')


# ------------------------------------------------------------------ 8. variation
def g_var(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['direct', 'inverse'], 'var1')
        x1 = rnd(r, 2, 9)
        k = sp.Integer(rnd(r, 2, 9)) if r.random() < 0.7 else R(rnd(r, 1, 9), rnd(r, 2, 4))
        if kind == 'direct':
            y1 = k * x1
            if not y1.is_Integer:
                return None
            x2 = rnd(r, 2, 20, (x1,))
            y2 = k * x2
            ctx = r.choice([('y', 'x', None), ('the cost $C$ of a bulk order (in dollars)', 'the weight $w$ (in pounds)', 'C w'), ('the distance $d$ a car travels at a steady speed (in miles)', 'the time $t$ (in hours)', 'd t')])
            if ctx[2] is None:
                q = '$y$ varies directly with $x$, and $y = %s$ when $x = %d$. Find $y$ when $x = %d$.' % (L(y1), x1, x2)
                Y, X = 'y', 'x'
            else:
                Y, X = ctx[2].split()
                q = '%s varies directly with %s. When $%s = %d$, $%s = %s$. Find $%s$ when $%s = %d$.' % (ctx[0][0].upper() + ctx[0][1:], ctx[1], X, x1, Y, L(y1), Y, X, x2)
            sol = 'Direct variation means $%s = k%s$. Find $k$ from the given pair: $%s = k \\cdot %d$, so $k = %s$. Now use it: $$%s = %s \\cdot %d = %s$$' % (Y, X, L(y1), x1, L(k), Y, L(k), x2, L(y2))
            return P(1, 'var-direct', q, NUM(y2), sol)
        kk = sp.Integer(rnd(r, 2, 12)) * x1
        y1 = kk / x1
        x2 = rnd(r, 2, 16, (x1,))
        y2 = kk / x2
        ctx = r.choice([None, 'workers', 'speed'])
        if ctx is None:
            q = '$y$ varies inversely with $x$, and $y = %s$ when $x = %d$. Find $y$ when $x = %d$.' % (L(y1), x1, x2)
            Y, X = 'y', 'x'
        elif ctx == 'workers':
            q = 'The time $t$ (in hours) to paint a house varies inversely with the number of painters $n$. With $%d$ painters it takes $%s$ hours. How many hours does it take with $%d$ painters?' % (x1, L(y1), x2)
            Y, X = 't', 'n'
        else:
            q = 'The time $t$ (in hours) for a trip varies inversely with the average speed $s$. At $%d0$ miles per hour the trip takes $%s$ hours. How many hours does it take at $%d0$ miles per hour?' % (x1, L(y1), x2)
            Y, X = 't', 's'
            kk2 = kk * 10
            sol = 'Inverse variation means $t = \\frac{k}{s}$, so $k = ts = %s \\cdot %d0 = %s$ (that\'s the trip\'s distance in miles). Then $$t = \\frac{%s}{%d0} = %s$$' % (L(y1), x1, L(kk2), L(kk2), x2, L(y2))
            return P(1, 'var-inverse', q, NUM(y2), sol)
        sol = 'Inverse variation means $%s = \\frac{k}{%s}$, so $k = %s%s$ is constant. From the given pair, $k = %s \\cdot %d = %s$. Then $$%s = \\frac{%s}{%d} = %s$$' % (Y, X, Y, X, L(y1), x1, L(kk), Y, L(kk), x2, L(y2))
        return P(1, 'var-inverse', q, NUM(y2), sol)
    kind = kind_of(tier, ['joint', 'combined', 'scale'], 'var2')
    if kind == 'joint':
        k = sp.Integer(rnd(r, 2, 6)) if r.random() < 0.6 else R(1, rnd(r, 2, 4))
        a1, b1 = rnd(r, 2, 8), rnd(r, 2, 8)
        z1 = k * a1 * b1
        if not z1.is_Integer:
            return None
        a2, b2 = rnd(r, 2, 12), rnd(r, 2, 12)
        z2 = k * a2 * b2
        q = '$z$ varies jointly with $x$ and $y$. When $x = %d$ and $y = %d$, $z = %s$. Find $z$ when $x = %d$ and $y = %d$.' % (a1, b1, L(z1), a2, b2)
        sol = 'Joint variation means $z = kxy$. From the given values: $%s = k \\cdot %d \\cdot %d$, so $k = %s$. Then $$z = %s \\cdot %d \\cdot %d = %s$$' % (L(z1), a1, b1, L(k), L(k), a2, b2, L(z2))
        return P(2, 'var-joint', q, NUM(z2), sol)
    if kind == 'combined':
        ctx = r.choice(['plain', 'light', 'gravity'])
        if ctx == 'light':
            d1 = rnd(r, 2, 6)
            i1 = rnd(r, 2, 12) * 9
            k = i1 * d1 ** 2
            d2 = rnd(r, 2, 9, (d1,))
            i2 = sp.Rational(k, d2 ** 2)
            q = 'The brightness $I$ of a light varies inversely with the square of the distance $d$ from it. At $%d$ meters the brightness is $%d$ units. Find the brightness at $%d$ meters.' % (d1, i1, d2)
            sol = '$I = \\frac{k}{d^2}$. From the data: $k = I d^2 = %d \\cdot %d^2 = %d$. At $d = %d$: $$I = \\frac{%d}{%d^2} = \\frac{%d}{%d} = %s$$' % (i1, d1, k, d2, k, d2, k, d2 ** 2, L(i2))
            return P(2, 'var-combined', q, NUM(i2), sol)
        a1, b1 = rnd(r, 2, 6), rnd(r, 2, 6)
        k = rnd(r, 1, 6)
        y1 = sp.Rational(k * a1 ** 2, b1)
        a2, b2 = rnd(r, 2, 8), rnd(r, 2, 8)
        y2 = sp.Rational(k * a2 ** 2, b2)
        q = '$y$ varies directly with the square of $x$ and inversely with $z$. When $x = %d$ and $z = %d$, $y = %s$. Find $y$ when $x = %d$ and $z = %d$.' % (a1, b1, L(y1), a2, b2)
        sol = 'Write the model: $y = \\frac{kx^2}{z}$. Plug in the first set: $%s = \\frac{k \\cdot %d}{%d}$, so $k = %s \\cdot \\frac{%d}{%d} = %d$. Then $$y = \\frac{%d \\cdot %d^2}{%d} = %s$$' % (L(y1), a1 ** 2, b1, L(y1), b1, a1 ** 2, k, k, a2, b2, L(y2))
        return P(2, 'var-combined', q, NUM(y2), sol)
    m = r.choice([2, 3, 4, R(1, 2)])
    form = r.choice(['sq', 'inv', 'invsq', 'cube'])
    fact = {'sq': m ** 2, 'inv': 1 / sp.nsimplify(m), 'invsq': 1 / sp.nsimplify(m) ** 2, 'cube': m ** 3}[form]
    desc = {'sq': 'directly with the square of $x$', 'inv': 'inversely with $x$', 'invsq': 'inversely with the square of $x$', 'cube': 'directly with the cube of $x$'}[form]
    model = {'sq': 'kx^2', 'inv': '\\frac{k}{x}', 'invsq': '\\frac{k}{x^2}', 'cube': 'kx^3'}[form]
    verb = {2: 'doubled', 3: 'tripled', 4: 'multiplied by $4$', R(1, 2): 'cut in half'}[m]
    q = '$y$ varies %s. If $x$ is %s, by what factor is $y$ multiplied?' % (desc, verb)
    rep = {'sq': 'k(%sx)^2 = %s \\cdot kx^2', 'inv': '\\frac{k}{%sx} = %s \\cdot \\frac{k}{x}', 'invsq': '\\frac{k}{(%sx)^2} = %s \\cdot \\frac{k}{x^2}', 'cube': 'k(%sx)^3 = %s \\cdot kx^3'}[form]
    mt = L(m) if m != R(1, 2) else '\\tfrac12'
    sol = 'The model is $y = %s$. Replace $x$ with $%sx$: $$%s$$ So $y$ is multiplied by $%s$.' % (model, mt, rep % (mt, L(fact)), L(fact))
    return P(2, 'var-scale', q, NUM(fact), sol)


L_VAR = lesson(
    'Variation is a way of describing how one quantity changes with others using a single constant $k$. Find $k$ from one set of data, then use it to predict.',
    [('The types', '- **Direct**: $y = kx$. Double $x$, double $y$.\n- **Inverse**: $y = \\frac{k}{x}$. Double $x$, halve $y$. Equivalently $xy = k$.\n- **Joint**: $z = kxy$. Varies directly with both.\n- **Combined**: mix them, like $y = \\frac{kx^2}{z}$ ("directly with the square of $x$, inversely with $z$").'),
     ('The method', '1. Translate the sentence into an equation with $k$.\n2. Plug in the given values and solve for $k$.\n3. Write the equation with that $k$.\n4. Plug in the new values.'),
     ('Worked example', 'The time to fill a pool varies inversely with the number of hoses. With 3 hoses it takes 8 hours. With 4 hoses? $t = \\frac{k}{n}$, so $k = 3 \\cdot 8 = 24$ and $t = \\frac{24}{4} = 6$ hours.'),
     ('Scaling shortcut', 'If $y = kx^2$ and $x$ triples, $y$ is multiplied by $3^2 = 9$. If $y = \\frac{k}{x^2}$ and $x$ doubles, $y$ is multiplied by $\\frac{1}{4}$. The constant $k$ never matters for "by what factor" questions.')],
    ['Writing $y = x + k$ for direct variation. It\'s a product, $y = kx$.', 'Forgetting to square in "inversely with the square."', 'Finding $k$ and then forgetting to use the **new** values.'],
    'Direct: $y = kx$. Inverse: $y = k/x$. Joint: $z = kxy$.\nFind $k$ from the data, then predict.')


SKILLS = {
    'simplify-rational-expressions': (L_SIMP, g_simplify),
    'multiply-and-divide-rational-expressions': (L_MULDIV, g_muldiv),
    'add-and-subtract-rational-expressions': (L_ADDSUB, g_addsub),
    'complex-fractions': (L_COMPLEX, g_complex),
    'solve-rational-equations': (L_SOLVE, g_solve),
    'extraneous-solutions': (L_EXTR, g_extr),
    'graph-rational-functions-asymptotes-and-holes': (L_RGRAPH, g_rgraph),
    'direct-inverse-and-joint-variation': (L_VAR, g_var),
}
