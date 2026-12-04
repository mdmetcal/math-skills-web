"""Precalculus · Transformations of graphs."""
import sympy as sp
from framework import *

TOPIC = 'graph-transforms'
R = sp.Rational


def cbrt_pts(a, b, n=80):
    out = []
    for i in range(n + 1):
        v = a + (b - a) * i / n
        out.append([v, math.copysign(abs(v) ** (1 / 3), v)])
    return out


def domain_pts(e, center=0.0):
    """Five test points near center where e is real and finite (for EXPR answers)."""
    out = []
    for off in [0.23, 0.41, 0.58, 0.72, 0.86, 1.13, 1.37, 1.61, 1.93, 2.27, -0.31, -0.53, -0.77]:
        v = center + off
        try:
            val = complex(sp.N(e.subs(x, v)))
        except (TypeError, ValueError):
            continue
        if abs(val.imag) < 1e-12 and math.isfinite(val.real):
            out.append(round(v, 4))
        if len(out) == 5:
            return out
    raise AssertionError('no test points for %s' % e)


def sgn_tex(v):
    return '+ %s' % L(v) if v >= 0 else '- %s' % L(-v)


def xminus(h):
    """'x - 3' or 'x + 3' as LaTeX."""
    return 'x' if h == 0 else ('x - %s' % L(h) if h > 0 else 'x + %s' % L(-h))


# parent functions: name, sympy expr (or None), plot spec, domain, range
PARENTS = {
    'linear': (x, 'all real numbers', 'all real numbers'),
    'quadratic': (x ** 2, 'all real numbers', '$[0, \\infty)$'),
    'cubic': (x ** 3, 'all real numbers', 'all real numbers'),
    'square root': (sp.sqrt(x), '$[0, \\infty)$', '$[0, \\infty)$'),
    'absolute value': (sp.Abs(x), 'all real numbers', '$[0, \\infty)$'),
    'reciprocal': (1 / x, 'all reals except $0$', 'all reals except $0$'),
    'exponential': (2 ** x, 'all real numbers', '$(0, \\infty)$'),
    'logarithmic': (sp.log(x), '$(0, \\infty)$', 'all real numbers'),
}
SHIFTABLE = ['quadratic', 'cubic', 'square root', 'absolute value', 'reciprocal', 'exponential']


def shift_words(h, k):
    parts = []
    if h:
        parts.append('%s %s' % ('right' if h > 0 else 'left', L(abs(h))))
    if k:
        parts.append('%s %s' % ('up' if k > 0 else 'down', L(abs(k))))
    return ' and '.join(parts)


def nice(A, name, h, k):
    """Display form a f(x - h) + k for an EXPR answer."""
    inner = xminus(h)
    base = {'quadratic': '(%s)^2', 'cubic': '(%s)^3', 'absolute value': '|%s|', 'square root': '\\sqrt{%s}'}
    if name == 'reciprocal':
        core = '\\frac{%s}{%s}' % (L(abs(A)), inner)
        lead = '-' if A < 0 else ''
    else:
        core = base[name] % inner
        lead = '-' if A == -1 else '' if A == 1 else L(A)
        if name in ('quadratic', 'cubic') and h == 0:
            core = 'x^%d' % (2 if name == 'quadratic' else 3)
    return lead + core + ('' if k == 0 else ' ' + sgn_tex(k))


# ------------------------------------------------------------------ 1. shifts
def g_shift(r, tier):
    h, k = rnd(r, -5, 5, (0,)), rnd(r, -5, 5, (0,))
    name = r.choice(SHIFTABLE)
    f = PARENTS[name][0]
    g = f.subs(x, x - h) + k
    if tier == 1:
        if r.random() < 0.5:
            q = 'The graph of $f(x) = %s$ is shifted %s. Write the equation of the new graph.' % (L(f), shift_words(h, k))
            sol = '- A horizontal shift changes the **input**: right $h$ means replace $x$ with $(x - h)$; left means $(x + h)$.\n- A vertical shift changes the **output**: add $k$ to move up, subtract to move down.\nShift %s: $x \\to %s$. Shift %s: add $%s$ to the output. $$y = %s$$' % (
                shift_words(h, 0), xminus(h), shift_words(0, k), L(k), L(g))
            return P(1, 'sh-eq', q, EXPR(g, pts=domain_pts(g, h)), sol)
        opts = [shift_words(h, k), shift_words(-h, k), shift_words(h, -k), shift_words(-h, -k)]
        opts = ['%s%s' % (o[0].upper(), o[1:]) for o in opts]
        q = 'How is the graph of $g(x) = %s$ related to the graph of $f(x) = %s$?' % (L(g), L(f))
        sol = '$g(x) = f(%s) %s$.\n- Inside: $%s$ moves the graph %s (the opposite of the sign you see).\n- Outside: $%s$ moves it %s.\nSo: %s.' % (
            xminus(h), sgn_tex(k), xminus(h), shift_words(h, 0), sgn_tex(k), shift_words(0, k), opts[0][0].lower() + opts[0][1:])
        order = list(range(4)); r.shuffle(order)
        return P(1, 'sh-desc', q, CHOICE([opts[i] for i in order], order.index(0)), sol)
    kind = r.choice(['point', 'point', 'feature'])
    if kind == 'point':
        a, b = rnd(r, -5, 5), rnd(r, -5, 5)
        coord = r.choice([0, 1])
        new = (a + h, b + k)
        q = 'The point $(%d, %d)$ is on the graph of $y = f(x)$. Which point must be on the graph of $y = f(%s) %s$? Enter its %s-coordinate.' % (a, b, xminus(h), sgn_tex(k), 'xy'[coord])
        sol = 'Horizontal shift: $f(%s)$ moves every point %s, so $x$ becomes $%d %s = %d$. Vertical shift: $%s$ moves every point %s, so $y$ becomes $%d %s = %d$.\nThe new point is $(%d, %d)$, so the %s-coordinate is $%d$.' % (
            xminus(h), shift_words(h, 0), a, sgn_tex(h), new[0], sgn_tex(k), shift_words(0, k), b, sgn_tex(k), new[1], new[0], new[1], 'xy'[coord], new[coord])
        return P(2, 'sh-point', q, NUM(new[coord]), sol)
    feat = r.choice(['va', 'ha', 'dom', 'rng'])
    if feat in ('va', 'ha'):
        g = 1 / (x - h) + k
        v = h if feat == 'va' else k
        q = 'Find the %s asymptote of $g(x) = %s$. Enter the number $c$ in %s.' % ('vertical' if feat == 'va' else 'horizontal', L(g), '$x = c$' if feat == 'va' else '$y = c$')
        sol = '$g$ is $y = \\frac1x$ shifted %s. The parent has asymptotes $x = 0$ and $y = 0$, and the asymptotes move with the graph: $x = %d$ and $y = %d$. So $c = %d$.' % (shift_words(h, k), h, k, v)
        return P(2, 'sh-feature', q, NUM(v), sol)
    if feat == 'dom':
        g = sp.sqrt(x - h) + k
        q = 'Find the domain of $g(x) = %s$ in interval notation.' % L(g)
        ans = INTERVAL(h, None, True, False)
        sol = '$\\sqrt{x}$ has domain $[0, \\infty)$. Shifting %s moves the starting point to $x = %d$; the vertical shift doesn\'t change the domain. Domain: %s.' % (shift_words(h, 0), h, ans['show'])
        return P(2, 'sh-feature', q, ans, sol)
    g = r.choice([sp.Abs(x - h) + k, (x - h) ** 2 + k, sp.sqrt(x - h) + k])
    ans = INTERVAL(k, None, True, False)
    q = 'Find the range of $g(x) = %s$ in interval notation.' % L(g)
    sol = 'The parent has range $[0, \\infty)$. Shifting %s moves every output, so the range becomes %s. (The horizontal shift doesn\'t affect the range.)' % (shift_words(0, k), ans['show'])
    return P(2, 'sh-feature', q, ans, sol)


L_SHIFT = lesson(
    'Adding a number to a function slides its graph without changing its shape. Where you add it decides the direction: outside the function moves it up or down, inside moves it left or right.',
    [('The rules', 'For $y = f(x - h) + k$:\n- $+k$ outside: shift **up** $k$ ($k > 0$) or down.\n- $x - h$ inside: shift **right** $h$ ($h > 0$). And $x + h$ shifts **left**.\nThe inside one feels backwards. Here\'s why: in $f(x - 3)$, the input that used to be $0$ now happens at $x = 3$, so everything happens 3 units later, to the right.'),
     ('Worked example', '$g(x) = (x + 2)^2 - 5$ is $y = x^2$ shifted **left 2** and **down 5**. The vertex moves from $(0, 0)$ to $(-2, -5)$.' + GRAPH((-6, 4), (-6, 5), curves=[(x ** 2, -3, 3), ((x + 2) ** 2 - 5, -5, 1)], dots=[(0, 0), (-2, -5)], labels=[(0.3, 0.8, 'y = x^2'), (-1.6, -4.8, '(-2, -5)')], alt='y = x^2 and the same parabola moved left 2 and down 5')),
     ('Moving points and features', 'Every point moves the same way: $(a, b)$ on $f$ becomes $(a + h, b + k)$ on $f(x - h) + k$. Asymptotes, vertices and starting points all move along. Horizontal shifts change the domain; vertical shifts change the range.')],
    ['Shifting right for $x + h$. It\'s left.', 'Writing $x^2 - 3$ when you meant to shift right 3 (that\'s down 3; right 3 is $(x - 3)^2$).', 'Thinking a vertical shift changes the domain.'],
    '$f(x - h) + k$: right $h$, up $k$.\n$x + h$ inside: left. $- k$ outside: down.\nPoints: $(a, b) \\to (a + h, b + k)$.')


# ------------------------------------------------------------------ 2. reflections
REFL = ['Reflection across the $x$-axis', 'Reflection across the $y$-axis', 'Reflection across both axes (a $180^\\circ$ rotation about the origin)', 'No reflection']


def g_reflect(r, tier):
    a, b = rnd(r, -5, 5, (0,)), rnd(r, -5, 5, (0,))
    if tier == 1:
        kind = r.choice(['eq', 'point'])
        if kind == 'eq':
            f = r.choice([sp.sqrt(x) + rnd(r, 1, 4), x ** 3 - rnd(r, 1, 4) * x ** 2, 2 ** x + rnd(r, -3, 3), sp.sqrt(x - rnd(r, 1, 4)), (x - rnd(r, 1, 4)) ** 2 + rnd(r, 1, 3), x ** 2 + rnd(r, 1, 5) * x])
            axis = r.choice(['x', 'y'])
            g = -f if axis == 'x' else f.subs(x, -x)
            q = 'Write the equation of the graph of $f(x) = %s$ after it is reflected across the $%s$-axis.' % (L(f), axis)
            sol = ('Reflecting across the $x$-axis flips every output\'s sign: $y = -f(x)$. Negate the **whole** function: $$y = -\\left(%s\\right) = %s$$' % (L(f), L(sp.expand(g)) if not g.has(sp.sqrt) else L(g)) if axis == 'x' else
                   'Reflecting across the $y$-axis flips every input: $y = f(-x)$. Replace each $x$ with $(-x)$: $$y = %s = %s$$' % (L(f.subs(x, sp.Symbol('XX'))).replace('XX', '(-x)'), L(sp.expand(g)) if not g.has(sp.sqrt) else L(g)))
            ctr = -1.0 if axis == 'y' else 1.0
            return P(1, 'rf-eq', q, EXPR(g, pts=domain_pts(g, -5.5 if axis == 'y' else 4.5)), sol)
        which = r.choice(['-f(x)', 'f(-x)'])
        new = (a, -b) if which == '-f(x)' else (-a, b)
        coord = r.choice([0, 1])
        q = 'The point $(%d, %d)$ is on the graph of $y = f(x)$. Which point must be on the graph of $y = %s$? Enter its %s-coordinate.' % (a, b, which, 'xy'[coord])
        sol = ('$y = -f(x)$ is the reflection across the $x$-axis: $x$ stays, $y$ changes sign. $(%d, %d) \\to (%d, %d)$.' if which == '-f(x)' else '$y = f(-x)$ is the reflection across the $y$-axis: $y$ stays, $x$ changes sign. $(%d, %d) \\to (%d, %d)$.') % (a, b, new[0], new[1])
        sol += ' The %s-coordinate is $%d$.' % ('xy'[coord], new[coord])
        return P(1, 'rf-point', q, NUM(new[coord]), sol)
    kind = r.choice(['desc', 'combo', 'eq2'])
    if kind == 'desc':
        f = r.choice([x ** 3 + 2 * x ** 2, sp.sqrt(x) + 1, 2 ** x, x ** 2 - 3 * x, sp.sqrt(x - 1)])
        form = r.choice([0, 1, 2])
        g = [-f, f.subs(x, -x), -f.subs(x, -x)][form]
        q = 'Let $f(x) = %s$. How is the graph of $g(x) = %s$ related to the graph of $f$?' % (L(f), L(sp.expand(g)) if not g.has(sp.sqrt, sp.Pow) or f.is_polynomial(x) else L(g))
        sol = 'Compare $g$ with $f$: ' + ['$g(x) = -f(x)$, every output negated, so it\'s a reflection across the $x$-axis.', '$g(x) = f(-x)$, every input negated, so it\'s a reflection across the $y$-axis.',
                                          '$g(x) = -f(-x)$: both the input and the output are negated, so it\'s reflected across both axes. That\'s the same as rotating the graph $180^\\circ$ about the origin.'][form]
        if f.is_polynomial(x) and (sp.expand(-f) == sp.expand(f.subs(x, -x))):
            return None
        return P(2, 'rf-desc', q, CHOICE(REFL, form), sol)
    if kind == 'combo':
        h, k = rnd(r, -4, 4, (0,)), rnd(r, -4, 4, (0,))
        which = r.choice(['out', 'in'])
        if which == 'out':
            new = (a + h, -b + k); form = '-f(%s) %s' % (xminus(h), sgn_tex(k))
            sol = '$y = -f(%s) %s$: shift %s, reflect across the $x$-axis (negate $y$), then shift %s.\n$x$: $%d \\to %d$. $y$: $%d \\to %d \\to %d$.' % (xminus(h), sgn_tex(k), shift_words(h, 0), shift_words(0, k), a, a + h, b, -b, -b + k)
        else:
            new = (-a + h, b + k); form = 'f(-(%s)) %s' % (xminus(h), sgn_tex(k))
            sol = '$y = f(-(%s)) %s$: reflect across the $y$-axis (negate $x$), then shift %s and %s.\n$x$: $%d \\to %d \\to %d$. $y$: $%d \\to %d$.' % (xminus(h), sgn_tex(k), shift_words(h, 0), shift_words(0, k), a, -a, -a + h, b, b + k)
        coord = r.choice([0, 1])
        q = 'The point $(%d, %d)$ is on the graph of $y = f(x)$. Which point must be on the graph of $y = %s$? Enter its %s-coordinate.' % (a, b, form, 'xy'[coord])
        sol += '\nNew point: $(%d, %d)$, so the %s-coordinate is $%d$.' % (new[0], new[1], 'xy'[coord], new[coord])
        return P(2, 'rf-combo', q, NUM(new[coord]), sol)
    h, k = rnd(r, 1, 5), rnd(r, 1, 5)
    f = r.choice([sp.sqrt(x - h) + k, (x - h) ** 2 + k, sp.Abs(x - h) + k, 2 ** x + k])
    g = -f
    q = 'Reflect the graph of $f(x) = %s$ across the $x$-axis. What is the new equation?' % L(f)
    sol = 'Reflecting across the $x$-axis means $y = -f(x)$: negate the **entire** output, including the $+%d$. $$y = -\\left(%s\\right) = %s$$ A common slip is to negate only the first part and keep $+%d$; that would also move the graph.' % (k, L(f), L(sp.expand(g)) if not f.has(sp.sqrt, sp.Abs) else L(g), k)
    return P(2, 'rf-eq2', q, EXPR(g, pts=domain_pts(g, h + 0.5)), sol)


L_REFLECT = lesson(
    'A negative sign flips a graph over an axis. Put it outside the function to flip top-to-bottom; put it inside to flip left-to-right.',
    [('The rules', '- $y = -f(x)$: reflect across the **$x$-axis**. Each point $(a, b)$ goes to $(a, -b)$.\n- $y = f(-x)$: reflect across the **$y$-axis**. Each point $(a, b)$ goes to $(-a, b)$.\n- $y = -f(-x)$: both. $(a, b)$ goes to $(-a, -b)$, a $180^\\circ$ turn about the origin.'),
     ('Worked example', 'Take $f(x) = \\sqrt{x}$, which starts at the origin and heads right and up.\n- $-\\sqrt{x}$ heads right and **down**.\n- $\\sqrt{-x}$ heads **left** and up; its domain is $(-\\infty, 0]$.' + GRAPH((-5, 5), (-3, 3), curves=[(sp.sqrt(x), 0, 4.9), (-sp.sqrt(x), 0, 4.9), (sp.sqrt(-x), -4.9, 0)], labels=[(3, 2.2, 'y = sqrt(x)'), (3, -2.4, 'y = -sqrt(x)'), (-3.8, 2.2, 'y = sqrt(-x)')], alt='sqrt(x) and its reflections across the x-axis and y-axis')),
     ('Writing the equation', 'Across the $x$-axis, negate the **whole** formula: reflecting $y = x^2 + 3$ gives $y = -(x^2 + 3) = -x^2 - 3$, not $-x^2 + 3$.\nAcross the $y$-axis, replace every $x$ with $(-x)$: reflecting $y = x^3 + 2x^2$ gives $y = (-x)^3 + 2(-x)^2 = -x^3 + 2x^2$.'),
     ('Symmetry check', 'Even functions don\'t change when reflected across the $y$-axis, and odd functions look the same after a $180^\\circ$ turn.')],
    ['Negating only the first term when reflecting across the $x$-axis.', 'Mixing up which axis: a minus outside flips over the $x$-axis (outputs change).', 'Replacing $x$ with $-x$ in only some places.'],
    '$-f(x)$: over the $x$-axis, $(a, b) \\to (a, -b)$.\n$f(-x)$: over the $y$-axis, $(a, b) \\to (-a, b)$.\nNegate the whole output, or every $x$.')


# ------------------------------------------------------------------ 3. stretches
def g_stretch(r, tier):
    a, b = rnd(r, -6, 6, (0,)), rnd(r, -6, 6, (0,))
    c = sp.sympify(r.choice([2, 3, 4, R(1, 2), R(1, 3)]))
    if tier == 1:
        if r.random() < 0.55:
            which = r.choice(['out', 'in'])
            if which == 'out':
                new = (a, c * b); form = '%s f(x)' % L(c)
                sol = '$y = %s f(x)$ multiplies every **output** by $%s$ (a vertical %s). $x$ stays the same: $(%d, %d) \\to (%d, %s)$.' % (L(c), L(c), 'stretch' if c > 1 else 'compression', a, b, a, L(c * b))
            else:
                c = sp.sympify(c)
                new = (R(a) / c, b)
                form = 'f(%dx)' % c if c.is_Integer else 'f\\left(\\frac{x}{%d}\\right)' % (1 / c)
                sol = '$y = %s$ changes the **input**, and inside changes work backwards: divide each $x$-coordinate by the inside factor $%s$ (the same as multiplying by $%s$). That is a horizontal %s. The $y$-coordinate stays put: $(%d, %d) \\to (%s, %d)$.' % (
                    form, L(c), L(1 / c), 'compression' if c > 1 else 'stretch', a, b, L(new[0]), b)
            coord = r.choice([0, 1])
            q = 'The point $(%d, %d)$ is on the graph of $y = f(x)$. Which point must be on the graph of $y = %s$? Enter its %s-coordinate.' % (a, b, form, 'xy'[coord])
            sol += ' The %s-coordinate is $%s$.' % ('xy'[coord], L(new[coord]))
            return P(1, 'st-point', q, NUM(new[coord]), sol)
        which = r.choice(['out', 'in'])
        k = r.choice([2, 3, 4, 5])
        frac = r.choice([True, False])
        if which == 'out':
            form = 'g(x) = %sf(x)' % ('\\tfrac{1}{%d}' % k if frac else str(k))
            correct = ('Vertical compression by a factor of $\\frac{1}{%d}$' % k) if frac else ('Vertical stretch by a factor of $%d$' % k)
        else:
            form = 'g(x) = f\\left(%s\\right)' % ('\\tfrac{x}{%d}' % k if frac else '%dx' % k)
            correct = ('Horizontal stretch by a factor of $%d$' % k) if frac else ('Horizontal compression by a factor of $\\frac{1}{%d}$' % k)
        allopts = ['Vertical stretch by a factor of $%d$' % k, 'Vertical compression by a factor of $\\frac{1}{%d}$' % k, 'Horizontal stretch by a factor of $%d$' % k, 'Horizontal compression by a factor of $\\frac{1}{%d}$' % k]
        q = 'Which transformation turns the graph of $y = f(x)$ into the graph of $%s$?' % form
        sol = ('A number multiplying the **outside** scales the outputs (vertical). Factor bigger than 1 stretches; between 0 and 1 compresses.' if which == 'out' else
               'A number multiplying $x$ **inside** scales the inputs (horizontal), and it works backwards: $f(%s)$ reaches each output %s, so the graph is %s.' % ('kx' if not frac else 'x/k', 'sooner (at $\\frac1k$ of the $x$-value)' if not frac else 'later (at $k$ times the $x$-value)', 'squeezed toward the $y$-axis' if not frac else 'stretched away from the $y$-axis')) + ' Answer: %s.' % (correct[0].lower() + correct[1:])
        return P(1, 'st-desc', q, CHOICE(allopts, allopts.index(correct)), sol)
    kind = r.choice(['finda', 'equiv'])
    if kind == 'finda':
        A = r.choice([2, 3, -2, R(1, 2), 4, -3])
        p = r.choice([1, 4, 9, 16]) if r.random() < 0.5 else rnd(r, 1, 4)
        base = r.choice([sp.sqrt(x), x ** 2, sp.Abs(x), x ** 3])
        if base == sp.sqrt(x) and p not in (1, 4, 9, 16):
            return None
        val = A * base.subs(x, p)
        q = 'The graph of $y = a%s$ passes through the point $(%d, %s)$. Find $a$.' % ('\\sqrt{x}' if base == sp.sqrt(x) else ('|x|' if base == sp.Abs(x) else L(base)), p, L(val))
        sol = 'Plug in the point: $%s = a\\cdot %s = a\\cdot %s$, so $a = %s$. %s' % (L(val), L(base.subs(x, sp.Symbol('XX'))).replace('XX', str(p)).replace('\\left|{%d}\\right|' % p, '|%d|' % p), L(base.subs(x, p)), L(A),
                                                                                 'Since $|a| %s 1$, it\'s a vertical %s%s.' % ('>' if abs(A) > 1 else '<', 'stretch' if abs(A) > 1 else 'compression', ' plus a reflection across the $x$-axis' if A < 0 else ''))
        return P(2, 'st-finda', q, NUM(A), sol)
    k = r.choice([2, 3, 4, 5])
    base, vert, how = r.choice([(x ** 2, k ** 2, '$(%dx)^2 = %d x^2$' % (k, k ** 2)), (sp.Abs(x), k, '$|%dx| = %d|x|$' % (k, k)), (x ** 3, k ** 3, '$(%dx)^3 = %d x^3$' % (k, k ** 3)), (sp.sqrt(x), sp.sqrt(k), '$\\sqrt{%dx} = \\sqrt{%d}\\sqrt{x}$' % (k, k)) if k != 4 else (sp.sqrt(x), 2, '$\\sqrt{4x} = 2\\sqrt{x}$')])
    nm = {x ** 2: 'x^2', sp.Abs(x): '|x|', x ** 3: 'x^3', sp.sqrt(x): '\\sqrt{x}'}[base]
    nmk = {x ** 2: '(%dx)^2' % k, sp.Abs(x): '|%dx|' % k, x ** 3: '(%dx)^3' % k, sp.sqrt(x): '\\sqrt{%dx}' % k}[base]
    q = 'The graph of $y = %s$ is a horizontal compression of $y = %s$. It is also a vertical stretch of $y = %s$ by some factor $c$. Find $c$.' % (nmk, nm, nm)
    sol = 'Rewrite the inside factor as an outside one: %s. So $y = %s$ is the same graph as $y = %s\\cdot %s$, a vertical stretch by $c = %s$.\nFor these functions, a horizontal squeeze and a vertical stretch can give the exact same picture.' % (how, nmk, L(vert), nm, ex_(vert))
    return P(2, 'st-equiv', q, NUM(vert), sol)


def ex_(v):
    v = sp.sympify(v)
    return L(v) + ('' if v.is_Rational else ' \\approx ' + num_str(float(v), 4))


L_STRETCH = lesson(
    'Multiplying by a number changes the shape of a graph: it stretches or squeezes it. Outside the function it acts on heights; inside it acts on horizontal distances, in reverse.',
    [('Vertical: y = a f(x)', 'Every output is multiplied by $a$. Points: $(x, y) \\to (x, a y)$.\n- $a > 1$: vertical stretch (taller, steeper).\n- $0 < a < 1$: vertical compression (flatter).\n- $a < 0$: also flips across the $x$-axis.\nExample: $(2, 4)$ on $y = x^2$ becomes $(2, 12)$ on $y = 3x^2$.'),
     ('Horizontal: y = f(bx)', 'Every input is multiplied by $b$, which squeezes the graph toward the $y$-axis. Points: $(x, y) \\to \\left(\\frac{x}{b}, y\\right)$.\n- $b > 1$: horizontal compression by a factor of $\\frac1b$.\n- $0 < b < 1$: horizontal stretch by a factor of $\\frac1b$.\nExample: if $(6, 1)$ is on $y = f(x)$, then $(3, 1)$ is on $y = f(2x)$, because plugging in $x = 3$ gives $f(6) = 1$.' + GRAPH((-4, 4), (-1, 5), curves=[(x ** 2, -2.2, 2.2), (3 * x ** 2, -1.3, 1.3), ((x / 2) ** 2, -4, 4)], labels=[(2.3, 4.5, 'y = x^2'), (0.2, 4.6, 'y = 3x^2'), (2.6, 1.0, 'y = (x/2)^2')], alt='y = x^2, the taller y = 3x^2, and the wider y = (x/2)^2')),
     ('Why inside is backwards', 'In $f(2x)$, the graph reaches each output twice as soon (at half the $x$-value). So it looks squeezed, even though you multiplied by 2.'),
     ('Finding the factor', 'If $y = a\\sqrt{x}$ passes through $(9, 12)$: $12 = a \\cdot 3$, so $a = 4$.')],
    ['Thinking $f(2x)$ stretches the graph. It compresses it horizontally by $\\frac12$.', 'Multiplying the $x$-coordinate by $b$ instead of dividing.', 'Mixing up "stretch by 2" with "compress by $\\frac12$".'],
    '$a f(x)$: heights $\\times a$. $(x, y) \\to (x, ay)$.\n$f(bx)$: widths $\\div b$. $(x, y) \\to (x/b, y)$.\nInside works backwards.')


# ------------------------------------------------------------------ 4. combining transformations
def g_combine(r, tier):
    a0, b0 = rnd(r, -5, 5), rnd(r, -5, 5)
    if tier == 1:
        if r.random() < 0.5:
            A = r.choice([2, 3, -1, -2, R(1, 2), -3])
            h, k = rnd(r, -5, 5, (0,)), rnd(r, -5, 5, (0,))
            new = (a0 + h, A * b0 + k)
            coord = r.choice([0, 1])
            form = '%sf(%s) %s' % ('-' if A == -1 else L(A), xminus(h), sgn_tex(k))
            q = 'The point $(%d, %d)$ is on the graph of $y = f(x)$. Which point must be on the graph of $y = %s$? Enter its %s-coordinate.' % (a0, b0, form, 'xy'[coord])
            sol = 'Handle $x$ and $y$ separately.\n- $x$: only the inside changes it. $%s$ shifts %s, so $x = %d %s = %d$.\n- $y$: multiply by $%s$ first, then add $%d$: $y = %s\\cdot %s %s = %s$.\nNew point: $(%d, %s)$. The %s-coordinate is $%s$.' % (
                xminus(h), shift_words(h, 0), a0, sgn_tex(h), new[0], L(A), k, L(A), '(%d)' % b0 if b0 < 0 else b0, sgn_tex(k), L(new[1]), new[0], L(new[1]), 'xy'[coord], L(new[coord]))
            return P(1, 'cb-point', q, NUM(new[coord]), sol)
        name = r.choice(['quadratic', 'absolute value', 'square root', 'cubic'])
        f = PARENTS[name][0]
        A = r.choice([2, 3, R(1, 2), 4])
        refl = r.choice([True, False])
        h, k = rnd(r, -5, 5, (0,)), rnd(r, -5, 5, (0,))
        g = (-A if refl else A) * f.subs(x, x - h) + k
        steps = ['vertically stretched by a factor of %s' % L(A) if A > 1 else 'vertically compressed by a factor of $%s$' % L(A)]
        if refl:
            steps.append('reflected across the $x$-axis')
        steps.append('shifted %s' % shift_words(h, 0))
        steps.append('shifted %s' % shift_words(0, k))
        steps[0] = steps[0].replace('factor of %s' % L(A), 'factor of $%s$' % L(A))
        q = 'The graph of $y = %s$ is %s. Write its equation.' % (L(f), ', then '.join(steps))
        sol = 'Build it piece by piece:\n- Stretch/compress and reflect multiply the output: $%s%s$.\n- Shift %s: replace $x$ with $(%s)$.\n- Shift %s: add $%s$ at the end.\n$$y = %s$$' % (
            '-' if refl else '', L(A * f), shift_words(h, 0), xminus(h), shift_words(0, k), L(k), nice(-A if refl else A, name, h, k))
        return P(1, 'cb-eq', q, EXPR(g, pts=domain_pts(g, h), show=nice(-A if refl else A, name, h, k)), sol)
    if r.random() < 0.6:
        A = r.choice([2, -2, 3, -1, R(1, 2)])
        B = r.choice([2, 3, -1, R(1, 2), -2])
        c = rnd(r, -6, 6, (0,))
        k = rnd(r, -5, 5)
        xn = R(a0 - c, B)
        new = (xn, A * b0 + k)
        assert (B * xn + c) == a0
        inner = L(B * x + c)
        form = '%sf\\left(%s\\right) %s' % ('-' if A == -1 else L(A), inner, sgn_tex(k)) if k else '%sf\\left(%s\\right)' % ('-' if A == -1 else L(A), inner)
        coord = r.choice([0, 1])
        q = 'The point $(%d, %d)$ is on the graph of $y = f(x)$. Which point must be on the graph of $y = %s$? Enter its %s-coordinate.' % (a0, b0, form, 'xy'[coord])
        sol = ('The safest method: ask which $x$ makes the inside equal $%d$, since $f$ is only known there.\n- Solve $%s = %d$: $x = %s$.\n- At that $x$, $f(%d) = %d$, so $y = %s\\cdot %s %s = %s$.\nNew point: $\\left(%s, %s\\right)$. The %s-coordinate is $%s$.') % (
            a0, inner, a0, L(xn), a0, b0, L(A), '(%d)' % b0 if b0 < 0 else b0, sgn_tex(k), L(new[1]), L(new[0]), L(new[1]), 'xy'[coord], L(new[coord]))
        return P(2, 'cb-point2', q, NUM(new[coord]), sol)
    p_, q_ = sorted(r.sample(range(-6, 7), 2))
    B = r.choice([2, -1, -2, R(1, 2), 3])
    c = rnd(r, -4, 4, (0,))
    ends = sorted([R(p_ - c, B), R(q_ - c, B)])
    ans = INTERVAL(ends[0], ends[1], True, True)
    q = 'The domain of $f$ is $[%d, %d]$. Find the domain of $g(x) = 3f\\left(%s\\right) - 1$.' % (p_, q_, L(B * x + c))
    sol = '$g(x)$ makes sense exactly when the inside $%s$ is in $[%d, %d]$. Solve $%d \\le %s \\le %d$:%s $$%s \\le x \\le %s$$ (The outside $3(\\ldots) - 1$ affects only the range, not the domain.) Domain: %s.' % (
        L(B * x + c), p_, q_, p_, L(B * x + c), q_, ' dividing by a negative flips the inequalities,' if B < 0 else '', L(ends[0]), L(ends[1]), ans['show'])
    return P(2, 'cb-domain', q, ans, sol)


L_COMBINE = lesson(
    'Real problems stack several transformations: stretch, flip and shift all at once. The trick is keeping track of what happens to $x$ and what happens to $y$.',
    [('The general form', '$$y = a\\,f\\big(b(x - h)\\big) + k$$\n- $a$: vertical stretch by $|a|$ (and flip over the $x$-axis if $a < 0$).\n- $b$: horizontal compression by $\\frac{1}{|b|}$ (and flip over the $y$-axis if $b < 0$).\n- $h$: shift right $h$. $k$: shift up $k$.\nA point $(x, y)$ on $f$ moves to $\\left(\\frac{x}{b} + h,\\ a y + k\\right)$.'),
     ('Order matters', 'Outputs: multiply by $a$ first, then add $k$ (same order as arithmetic). Inputs: undo things in reverse.\nWorked example: $(4, 3)$ is on $f$. Where does it go on $y = -2f(x + 1) + 5$?\n- $x$: inside is $x + 1$, which shifts left 1: $4 \\to 3$.\n- $y$: $-2 \\cdot 3 + 5 = -1$.\nSo $(3, -1)$.'),
     ('When b is involved, solve', 'For $y = f(2x - 6)$, don\'t guess: ask which $x$ makes the inside equal to the old $x$. If $(4, 3)$ is on $f$, solve $2x - 6 = 4$: $x = 5$. So $(5, 3)$ is on the new graph.\nNote $f(2x - 6) = f(2(x - 3))$: compress by $\\frac12$, then shift right 3 (not 6).'),
     ('Building an equation', '"Take $y = x^2$, stretch vertically by 3, reflect over the $x$-axis, shift left 2 and down 4" gives $y = -3(x + 2)^2 - 4$.')],
    ['Adding $k$ before multiplying by $a$.', 'Reading $f(2x - 6)$ as a shift right 6.', 'Applying a horizontal change to the $y$-coordinate.'],
    '$y = a f(b(x - h)) + k$.\n$(x, y) \\to (x/b + h,\\ ay + k)$.\nWith a $b$, solve "inside = old $x$".\nDomain of $f(\\text{inside})$: put the inside in the old domain.')


# ------------------------------------------------------------------ 5. parent functions
NAMES = ['linear', 'quadratic', 'cubic', 'square root', 'cube root', 'absolute value', 'reciprocal', 'exponential', 'logarithmic']
FORMS = {'linear': 'y = x', 'quadratic': 'y = x^2', 'cubic': 'y = x^3', 'square root': 'y = \\sqrt{x}', 'cube root': 'y = \\sqrt[3]{x}', 'absolute value': 'y = |x|', 'reciprocal': 'y = \\frac{1}{x}', 'exponential': 'y = 2^x', 'logarithmic': 'y = \\ln x'}


def parent_graph(name):
    curves = {'linear': [(x, -4.5, 4.5)], 'quadratic': [(x ** 2, -2.2, 2.2)], 'cubic': [(x ** 3, -1.7, 1.7)], 'square root': [(sp.sqrt(x), 0, 4.8)], 'cube root': [cbrt_pts(-4.8, 4.8)],
              'absolute value': [(sp.Abs(x), -4.8, 4.8)], 'reciprocal': [(1 / x, -4.8, -0.2), (1 / x, 0.2, 4.8)], 'exponential': [(2 ** x, -4.8, 2.2)], 'logarithmic': [(sp.log(x), 0.01, 4.8)]}[name]
    return GRAPH((-5, 5), (-5, 5), curves=curves, alt='Graph of a parent function')


def g_parent(r, tier):
    if tier == 1:
        if r.random() < 0.5:
            name = r.choice(NAMES)
            others = r.sample([n for n in NAMES if n != name], 3)
            opts = ['$' + FORMS[n] + '$' for n in [name] + others]
            order = list(range(4)); r.shuffle(order)
            hint = {'linear': 'a straight line through the origin with slope 1', 'quadratic': 'a U-shaped parabola with vertex at the origin', 'cubic': 'an S-curve through the origin, rising on both ends in opposite directions (down on the left, up on the right), flattening at the origin',
                    'square root': 'a half-curve starting at the origin and only going right', 'cube root': 'a sideways S through the origin that keeps going both ways, steep at the origin', 'absolute value': 'a V shape with its corner at the origin',
                    'reciprocal': 'two separate branches with asymptotes on both axes', 'exponential': 'a curve hugging the $x$-axis on the left and shooting up on the right, crossing the $y$-axis at $1$', 'logarithmic': 'a curve hugging the $y$-axis from the right, crossing the $x$-axis at $1$ and rising slowly'}[name]
            q = 'Which parent function is graphed below?' + parent_graph(name)
            sol = 'This is %s. That\'s the graph of $%s$.' % (hint, FORMS[name])
            return P(1, 'pf-identify', q, CHOICE([opts[i] for i in order], order.index(0)), sol)
        name = r.choice(['quadratic', 'square root', 'absolute value', 'exponential', 'logarithmic', 'cubic', 'linear'])
        ask = r.choice(['domain', 'range'])
        ivs = {'quadratic': (INTERVAL(None, None, False, False), INTERVAL(0, None, True, False)), 'square root': (INTERVAL(0, None, True, False), INTERVAL(0, None, True, False)),
               'absolute value': (INTERVAL(None, None, False, False), INTERVAL(0, None, True, False)), 'exponential': (INTERVAL(None, None, False, False), INTERVAL(0, None, False, False)),
               'logarithmic': (INTERVAL(0, None, False, False), INTERVAL(None, None, False, False)), 'cubic': (INTERVAL(None, None, False, False), INTERVAL(None, None, False, False)), 'linear': (INTERVAL(None, None, False, False), INTERVAL(None, None, False, False))}
        ans = ivs[name][0 if ask == 'domain' else 1]
        why = {'quadratic': 'You can square any number, and a square is never negative but can be $0$.', 'square root': 'You can only take the square root of $0$ or a positive number, and the result is never negative.',
               'absolute value': 'Any number has an absolute value, and it\'s never negative.', 'exponential': 'You can raise $2$ to any power, but $2^x$ is always positive and never reaches $0$.',
               'logarithmic': '$\\ln x$ only accepts positive inputs, but its outputs cover every real number.', 'cubic': 'Any number can be cubed, and cubes cover every real number (negative ones too).', 'linear': 'Every input is allowed and every output happens.'}[name]
        q = 'What is the %s of the parent function $%s$? Use interval notation.' % (ask, FORMS[name])
        return P(1, 'pf-domrange', q, ans, why + ' So the %s is %s.' % (ask, ans['show']))
    if r.random() < 0.5:
        props = [('odd, with domain and range both all real numbers, and not a straight line', ['cubic', 'cube root']),
                 ('has a horizontal asymptote', ['exponential', 'reciprocal']),
                 ('has a vertical asymptote', ['logarithmic', 'reciprocal']),
                 ('even', ['quadratic', 'absolute value']),
                 ('has a sharp corner', ['absolute value']),
                 ('is defined only for $x \\ge 0$', ['square root']),
                 ('passes through $(1, 0)$', ['logarithmic']),
                 ('passes through $(0, 1)$', ['exponential'])]
        desc, good = r.choice(props)
        ans = r.choice(good)
        bad = [n for n in NAMES if n not in good]
        opts_names = [ans] + r.sample(bad, 3)
        opts = ['$' + FORMS[n] + '$' for n in opts_names]
        order = list(range(4)); r.shuffle(order)
        q = 'Which of these parent functions %s?' % desc
        sol = 'Picture each graph. Of the choices, only $%s$ %s.%s' % (FORMS[ans], desc, ' ($%s$ also does, but it isn\'t one of the options.)' % FORMS[[g for g in good if g != ans][0]] if len(good) > 1 else '')
        return P(2, 'pf-props', q, CHOICE([opts[i] for i in order], order.index(0)), sol)
    name = r.choice(['quadratic', 'square root', 'absolute value', 'cubic', 'reciprocal', 'exponential'])
    h, k = rnd(r, -3, 3), rnd(r, -3, 3)
    A = r.choice([1, -1, 2, R(1, 2)])
    f = PARENTS[name][0]
    g = A * f.subs(x, x - h) + k
    if name == 'reciprocal':
        curves = [(g, -5, h - 0.05), (g, h + 0.05, 5)]
    else:
        curves = [(g, -5, 5)]
    gr = GRAPH((-5, 5), (-5, 5), curves=curves, alt='A transformed parent function')
    others = r.sample([n for n in NAMES if n not in (name, 'linear')], 3)
    opts = ['$' + FORMS[n] + '$' for n in [name] + others]
    order = list(range(4)); r.shuffle(order)
    q = 'The graph below is a transformation (shift, stretch and/or reflection) of a parent function. Which parent function?' + gr
    sol = 'Shifts, stretches and reflections move and reshape a graph, but its basic shape survives. %s This graph is $y = %s$, a transformed $%s$.' % (
        {'quadratic': 'A parabola is still a parabola.', 'square root': 'A half-curve that starts at a point and bends away is a square root shape.', 'absolute value': 'A V with a sharp corner is absolute value.',
         'cubic': 'An S-curve with a flat spot in the middle is a cubic.', 'reciprocal': 'Two branches separated by asymptotes is the reciprocal shape.', 'exponential': 'A curve that flattens toward a horizontal line on one side and shoots off on the other is exponential.'}[name], L(g), FORMS[name])
    return P(2, 'pf-shape', q, CHOICE([opts[i] for i in order], order.index(0)), sol)


L_PARENT = lesson(
    'A handful of basic "parent" functions show up over and over. Every other graph in algebra and precalc is one of these, moved and reshaped. Knowing their shapes by heart makes everything else easier.',
    [('The family', '| function | shape | domain | range |\n|---|---|---|---|\n| $y = x$ | line | all reals | all reals |\n| $y = x^2$ | U (parabola) | all reals | $[0, \\infty)$ |\n| $y = x^3$ | S-curve | all reals | all reals |\n| $y = \\sqrt{x}$ | half curve | $[0, \\infty)$ | $[0, \\infty)$ |\n| $y = \\sqrt[3]{x}$ | sideways S | all reals | all reals |\n| $y = |x|$ | V | all reals | $[0, \\infty)$ |\n| $y = \\frac1x$ | two branches | $x \\ne 0$ | $y \\ne 0$ |\n| $y = 2^x$ | exponential | all reals | $(0, \\infty)$ |\n| $y = \\ln x$ | log | $(0, \\infty)$ | all reals |'),
     ('Key points to remember', '- $x^2$, $|x|$, $x^3$, $\\sqrt x$, $\\sqrt[3]{x}$ all pass through $(0, 0)$ and $(1, 1)$.\n- $2^x$ passes through $(0, 1)$ and has the asymptote $y = 0$.\n- $\\ln x$ passes through $(1, 0)$ and has the asymptote $x = 0$.\n- $\\frac1x$ has both axes as asymptotes.' + GRAPH((-5, 5), (-5, 5), curves=[(2 ** x, -5, 2.3), (sp.log(x), 0.01, 5)], dots=[(0, 1), (1, 0)], labels=[(1.6, 4.4, 'y = 2^x'), (3.4, 1.6, 'y = ln x')], alt='y = 2^x through (0, 1) and y = ln x through (1, 0)')),
     ('Symmetry', 'Even (mirror in the $y$-axis): $x^2$, $|x|$. Odd (symmetric about the origin): $x$, $x^3$, $\\sqrt[3]{x}$, $\\frac1x$. The others are neither.'),
     ('Recognizing a transformed graph', 'Shifts and stretches don\'t change the basic shape. A V is still absolute value, a U is still quadratic, two branches with asymptotes is still reciprocal.')],
    ['Mixing up $x^3$ and $\\sqrt[3]{x}$: the cubic is flat at the origin, the cube root is steep there.', 'Thinking $2^x$ can be $0$ or negative.', 'Forgetting $\\ln x$ needs $x > 0$.'],
    'Learn the 9 shapes, their domains and ranges.\nKey points: $(0,0)$, $(1,1)$; $2^x$ through $(0,1)$; $\\ln x$ through $(1,0)$.\nTransformations keep the shape.')


# ------------------------------------------------------------------ 6. equation from a transformed graph
def g_fromgraph(r, tier):
    h, k = rnd(r, -3, 3), rnd(r, -3, 3)
    if tier == 1:
        name = r.choice(['quadratic', 'absolute value'])
        A = r.choice([1, -1])
    else:
        name = r.choice(['quadratic', 'absolute value', 'square root', 'square root', 'reciprocal'])
        A = r.choice([2, -2, R(1, 2), R(-1, 2), 3, -1]) if name != 'reciprocal' else r.choice([1, 2, -1, -2])
        if A in (1, -1) and name in ('quadratic', 'absolute value'):
            return None
    f = PARENTS[name][0]
    g = A * f.subs(x, x - h) + k
    if name == 'square root':
        if h > 1:
            h -= 2
        g = A * sp.sqrt(x - h) + k
        p2 = (h + 4, k + 2 * A)
        curves = [(g, h, 5)]
        dots = [(h, k), p2]
        labels = [(h, k + (0.5 if A < 0 else -0.6), '(%d, %d)' % (h, k)), (p2[0] - 0.3, p2[1] + (0.5 if A > 0 else -0.6), '(%s, %s)' % (L(p2[0]), num_str(float(p2[1]), 2)))]
        vl, hl = [], []
    elif name == 'reciprocal':
        curves = [(g, -5.5, h - 0.05), (g, h + 0.05, 5.5)]
        p2 = (h + 1, k + A)
        dots = [p2]
        labels = [(p2[0] + 0.3, p2[1] + 0.4, '(%d, %d)' % (h + 1, k + A))]
        vl, hl = [h], [k]
    else:
        p2 = (h + 1 if tier == 1 else h + 2, None)
        p2 = (p2[0], g.subs(x, p2[0]))
        curves = [(g, -5.5, 5.5)]
        dots = [(h, k), p2]
        labels = [(h, k + (-0.7 if A > 0 else 0.5), '(%d, %d)' % (h, k)), (p2[0] + 0.4, p2[1], '(%d, %s)' % (p2[0], num_str(float(p2[1]), 2)))]
        vl, hl = [], []
    if any(abs(float(d[1])) > 5 for d in dots):
        return None
    gr = GRAPH((-6, 6), (-6, 6), curves=curves, dots=dots, labels=labels, vlines=vl, hlines=hl, alt='Transformed %s graph' % name)
    pform = {'quadratic': 'a(x - h)^2 + k', 'absolute value': 'a|x - h| + k', 'square root': 'a\\sqrt{x - h} + k', 'reciprocal': '\\frac{a}{x - h} + k'}[name]
    q = 'The graph below is a transformation of $%s$. Write its equation.%s' % (FORMS[name], gr) + ('The dashed lines are the asymptotes.' if name == 'reciprocal' else '')
    if name == 'reciprocal':
        sol = 'Use the form $y = %s$. The asymptotes are $x = %d$ and $y = %d$, so $h = %d$ and $k = %d$.\nUse the marked point $(%d, %d)$ to find $a$: $%d = \\frac{a}{%d - %s} + %s$, so $a = %s$.\n$$y = %s$$' % (
            pform, h, k, h, k, h + 1, k + A, k + A, h + 1, '(%d)' % h if h < 0 else h, '(%d)' % k if k < 0 else k, L(A), nice(A, name, h, k))
    else:
        key = 'vertex' if name != 'square root' else 'starting point'
        px, py = dots[1]
        base = {'quadratic': '(%s - %s)^2', 'absolute value': '|%s - %s|', 'square root': '\\sqrt{%s - %s}'}[name] % (L(px), '(%d)' % h if h < 0 else h)
        bval = f.subs(x, px - h)
        sol = 'Use the form $y = %s$. The %s is $(%d, %d)$, so $h = %d$ and $k = %d$.\nUse the other marked point $(%s, %s)$ to find $a$: $%s = a\\cdot %s + %s$, so $%s = a \\cdot %s$ and $a = %s$.\n$$y = %s$$' % (
            pform, key, h, k, h, k, L(px), L(py), L(py), base, '(%d)' % k if k < 0 else k, L(py - k), L(bval), L(A), nice(A, name, h, k))
        if A in (1, -1):
            sol += '\n%s' % ('The graph opens up with the same shape as the parent, so $a = 1$.' if A == 1 else 'The graph is the parent shape flipped upside down, so $a = -1$.')
    pts = domain_pts(g, h)
    return P(tier, 'fg-' + ('basic' if tier == 1 else name.split()[0]), q, EXPR(g, pts=pts, show=nice(A, name, h, k)), sol)


L_FROMGRAPH = lesson(
    'To write the equation of a transformed graph, figure out which parent it came from, read off where the key point moved (that gives the shifts), and use one more point to find the stretch factor.',
    [('The method', '1. Identify the parent from the shape: U is $x^2$, V is $|x|$, half curve is $\\sqrt x$, two branches is $\\frac1x$.\n2. Write the form $y = a f(x - h) + k$.\n3. Find $(h, k)$: the vertex (parabola, V), the starting point (square root), or where the asymptotes cross (reciprocal).\n4. Plug in one other point on the graph to solve for $a$.\n5. Check: if the graph is flipped, $a$ should be negative.'),
     ('Worked example', 'A V-shaped graph has its corner at $(2, -3)$ and passes through $(4, 1)$.\n1. Parent: $|x|$. Form: $y = a|x - 2| - 3$.\n2. Use $(4, 1)$: $1 = a|4 - 2| - 3$, so $4 = 2a$ and $a = 2$.\n3. Equation: $y = 2|x - 2| - 3$.' + GRAPH((-2, 6), (-4, 4), curves=[(2 * sp.Abs(x - 2) - 3, -0.5, 4.5)], dots=[(2, -3), (4, 1)], labels=[(2, -3.6, '(2, -3)'), (4.6, 1, '(4, 1)')], alt='V with corner (2, -3) through (4, 1)')),
     ('Square roots and reciprocals', '- $y = a\\sqrt{x - h} + k$: the graph starts at $(h, k)$. Going right 4 units from the start, the height changes by $a\\sqrt4 = 2a$.\n- $y = \\frac{a}{x - h} + k$: the asymptotes are $x = h$ and $y = k$. One unit right of the vertical asymptote, the graph is at height $k + a$.')],
    ['Sign of $h$: a vertex at $x = 2$ means $(x - 2)$, not $(x + 2)$.', 'Forgetting $a$ entirely when the graph is steeper or flatter than the parent.', 'Using the vertex itself to solve for $a$ (it always gives $k = k$; you need a different point).'],
    'Shape: which parent.\nKey point: $(h, k)$.\nAnother point: solve for $a$.\nFlipped graph: $a < 0$.')


SKILLS = {
    'vertical-and-horizontal-shifts': (L_SHIFT, g_shift),
    'reflections': (L_REFLECT, g_reflect),
    'vertical-and-horizontal-stretches': (L_STRETCH, g_stretch),
    'combine-transformations': (L_COMBINE, g_combine),
    'parent-functions': (L_PARENT, g_parent),
    'write-an-equation-from-a-transformed-graph': (L_FROMGRAPH, g_fromgraph),
}
