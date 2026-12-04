"""Calculus 1 · Derivatives."""
import sympy as sp
from framework import *

TOPIC = 'derivatives'
y, h = sp.symbols('y h', real=True)
D = sp.diff


def ex(v, d=4):
    v = sp.nsimplify(v) if isinstance(v, float) else sp.sympify(v)
    return L(v) + ('' if v.is_Rational else r' \approx ' + num_str(float(v), d))


def dexpr(e, show=None, pts=None):
    return EXPR(sp.simplify(e) if show is None else e, pts=pts, show=show)


def tt(e):
    """Tidy trig: tan^2 + 1 -> sec^2, cot^2 + 1 -> csc^2."""
    e = e.replace(lambda z: z.is_Pow and z.exp == 2 and isinstance(z.base, sp.tan), lambda z: sp.sec(z.base.args[0]) ** 2 - 1)
    e = e.replace(lambda z: z.is_Pow and z.exp == 2 and isinstance(z.base, sp.cot), lambda z: sp.csc(z.base.args[0]) ** 2 - 1)
    return e


def pslope(y0, m, x0, var='x'):
    """'y0 + m(x - x0)' with clean signs."""
    xm = L(sp.Symbol(var) - x0)
    if m == 0:
        return L(y0)
    mt = '' if abs(m) == 1 else L(abs(m)) if not isinstance(m, sp.Add) else '\\left(%s\\right)' % L(abs(m))
    return '%s %s %s(%s)' % (L(y0), '-' if m < 0 else '+', mt, xm)


def poly_tex(e):
    return L(sp.expand(e))


def coef_x(k, pw=''):
    """'3x^2', 'x^2', '-x^2' style monomial."""
    s = '' if k == 1 else '-' if k == -1 else str(k)
    return s + 'x' + pw


# ------------------------------------------------------------------ 1 definition
def g_def(r, tier):
    if tier == 1:
        fam = r.choice(['quad-at', 'recognize', 'quad-at'])
        if fam == 'quad-at':
            a, b, c = rnd(r, -3, 4, (0,)), rnd(r, -6, 6), rnd(r, -9, 9)
            x0 = rnd(r, -3, 3)
            f = a * x ** 2 + b * x + c
            dq = sp.expand((f.subs(x, x0 + h) - f.subs(x, x0)) / h)
            val = dq.subs(h, 0)
            assert val == D(f, x).subs(x, x0)
            q = 'Use the limit definition $f\'(a) = \\displaystyle\\lim_{h\\to 0}\\frac{f(a + h) - f(a)}{h}$ to find $f\'(%d)$ for $f(x) = %s$.' % (x0, L(f))
            sol = ('$f(%d) = %s$ and $f(%d + h) = %s$.\n'
                   'Difference quotient: $$\\frac{f(%d + h) - f(%d)}{h} = \\frac{%s}{h} = %s$$\n'
                   'Let $h \\to 0$: $f\'(%d) = %s$.') % (x0, L(f.subs(x, x0)), x0, L(sp.expand(f.subs(x, x0 + h))), x0, x0, L(sp.expand(f.subs(x, x0 + h) - f.subs(x, x0))), L(dq), x0, L(val))
            return P(1, 'def-quad', q, NUM(val), sol)
        a = rnd(r, 1, 5); n = r.choice([2, 3])
        val = n * a ** (n - 1)
        q = 'The limit $\\displaystyle\\lim_{h\\to 0}\\frac{(%d + h)^%d - %d}{h}$ is the derivative of some function at some point. Evaluate it.' % (a, n, a ** n)
        sol = 'This is $\\lim_{h\\to 0}\\frac{f(a + h) - f(a)}{h}$ with $f(x) = x^%d$ and $a = %d$ (since $%d^%d = %d$). So it equals $f\'(%d) = %d\\cdot %d^{%d} = %d$.\nYou can also expand: the numerator is %s, so the quotient is $%s \\to %d$.' % (
            n, a, a, n, a ** n, a, n, a, n - 1, val, '$%s$' % L(sp.expand((a + h) ** n - a ** n)), L(sp.expand(((a + h) ** n - a ** n) / h)), val)
        return P(1, 'def-recognize', q, NUM(val), sol)
    fam = r.choice(['recip', 'sqrt', 'func', 'recog2'])
    if fam == 'recip':
        k, x0 = rnd(r, 1, 5), rnd(r, -2, 3)
        if x0 + k == 0:
            return None
        f = 1 / (x + k); val = D(f, x).subs(x, x0)
        q = 'Use the limit definition of the derivative to find $f\'(%d)$ for $f(x) = %s$.' % (x0, L(f))
        sol = ('$$\\frac{f(%d + h) - f(%d)}{h} = \\frac{\\frac{1}{%s} - \\frac{1}{%d}}{h}$$\n'
               'Combine the top: $\\frac{%d - (%s)}{%d(%s)} = \\frac{-h}{%d(%s)}$. Dividing by $h$ leaves $\\frac{-1}{%d(%s)}$.\n'
               'Let $h \\to 0$: $-\\frac{1}{%d} = %s$.') % (x0, x0, L(h + x0 + k), x0 + k, x0 + k, L(h + x0 + k), x0 + k, L(h + x0 + k), x0 + k, L(h + x0 + k), x0 + k, L(h + x0 + k), (x0 + k) ** 2, L(val))
        return P(2, 'def-recip', q, NUM(val), sol)
    if fam == 'sqrt':
        m = rnd(r, 1, 5); k = rnd(r, -3, 5); x0 = m * m - k
        f = sp.sqrt(x + k); val = D(f, x).subs(x, x0)
        assert val == sp.Rational(1, 2 * m)
        q = 'Use the limit definition of the derivative to find $f\'(%d)$ for $f(x) = %s$.' % (x0, L(f))
        sol = ('$f(%d) = %d$, so the difference quotient is $\\frac{\\sqrt{%s} - %d}{h}$.\n'
               'Multiply by the conjugate: $$\\frac{(%s) - %d}{h(\\sqrt{%s} + %d)} = \\frac{1}{\\sqrt{%s} + %d}$$\n'
               'Let $h \\to 0$: $\\frac{1}{%d + %d} = %s$.') % (x0, m, L(h + m * m), m, L(h + m * m), m * m, L(h + m * m), m, L(h + m * m), m, m, m, L(val))
        return P(2, 'def-sqrt', q, NUM(val), sol)
    if fam == 'func':
        a, b, c = rnd(r, -3, 3, (0,)), rnd(r, -5, 5), rnd(r, -5, 5)
        f = a * x ** 3 + b * x ** 2 + c * x if r.random() < 0.5 else a * x ** 2 + b * x + c
        num = sp.expand(f.subs(x, x + h) - f)
        q = 'Use the limit definition $f\'(x) = \\displaystyle\\lim_{h\\to 0}\\frac{f(x + h) - f(x)}{h}$ to find $f\'(x)$ for $f(x) = %s$.' % L(f)
        sol = 'Expand $f(x + h) - f(x) = %s$. Every term has a factor of $h$; divide it out: $$%s$$ Now let $h \\to 0$ (every term with $h$ vanishes): $$f\'(x) = %s$$' % (L(num), L(sp.expand(num / h)), L(D(f, x)))
        return P(2, 'def-func', q, EXPR(D(f, x)), sol)
    opts = [(sp.sin, '\\sin', sp.pi / 6, '\\frac{\\pi}{6}'), (sp.cos, '\\cos', sp.pi / 3, '\\frac{\\pi}{3}'), (sp.exp, 'e^', 2, '2'), (sp.log, '\\ln', 3, '3'), (sp.sin, '\\sin', sp.pi / 4, '\\frac{\\pi}{4}')]
    fn, tex, a, at = r.choice(opts)
    fa = fn(a); val = D(fn(x), x).subs(x, a)
    if tex == 'e^':
        expr_tex = '\\frac{e^{%s + h} - %s}{h}' % (at, L(fa))
    else:
        expr_tex = '\\frac{%s\\left(%s + h\\right) - %s}{h}' % (tex, at, L(fa))
    q = 'Evaluate $\\displaystyle\\lim_{h\\to 0}%s$ by recognizing it as a derivative.' % expr_tex
    nm = {'\\sin': '\\sin x', '\\cos': '\\cos x', 'e^': 'e^x', '\\ln': '\\ln x'}[tex]
    sol = 'This is $\\lim_{h\\to 0}\\frac{f(a + h) - f(a)}{h}$ with $f(x) = %s$ and $a = %s$ (check: $f(a) = %s$). So it equals $f\'(%s)$, where $f\'(x) = %s$: $$f\'(%s) = %s$$' % (nm, at, L(fa), at, L(D(fn(x), x)), at, ex(val))
    return P(2, 'def-recog', q, NUM(val), sol)


L_DEF = lesson(
    'The derivative measures how fast a function is changing at a point: the slope of the tangent line. It\'s defined as a limit of slopes of secant lines.',
    [('The definition', '$$f\'(a) = \\lim_{h\\to 0}\\frac{f(a + h) - f(a)}{h}$$\nThe fraction is the slope between the points at $x = a$ and $x = a + h$ (a **difference quotient**). As $h \\to 0$ the second point slides into the first, and the secant line becomes the tangent line.'),
     ('Worked example', 'Find $f\'(3)$ for $f(x) = x^2 - 2x$.\n1. $f(3) = 3$, and $f(3 + h) = (3 + h)^2 - 2(3 + h) = 3 + 4h + h^2$.\n2. $\\frac{f(3 + h) - f(3)}{h} = \\frac{4h + h^2}{h} = 4 + h$.\n3. Let $h \\to 0$: $f\'(3) = 4$.\nThe pattern is always the same: expand, cancel the $f(a)$ terms, factor out and cancel $h$, then let $h \\to 0$.'),
     ('Fractions and roots', 'For $\\frac{1}{x}$-type functions, combine the fractions in the numerator before canceling $h$. For square roots, multiply by the conjugate. These are the same tricks as in algebraic limits.'),
     ('Reading a limit as a derivative', '$\\lim_{h\\to 0}\\frac{e^{2 + h} - e^2}{h}$ matches the definition with $f(x) = e^x$, $a = 2$, so it equals $f\'(2) = e^2$. If you know the derivative rules, recognizing the pattern is the fast way.')],
    ['Writing $f(a) + h$ instead of $f(a + h)$.', 'Setting $h = 0$ before canceling (you get $\\frac00$).', 'Dropping the $-f(a)$ term.'],
    '$f\'(a) = \\lim_{h\\to 0}\\frac{f(a + h) - f(a)}{h}$.\nExpand, cancel, divide by $h$, let $h \\to 0$.\nIt\'s the slope of the tangent line.')


# ------------------------------------------------------------------ 2 differentiability vs continuity
DC = ['Differentiable (and so continuous)', 'Continuous but not differentiable', 'Not continuous (so not differentiable)']


def g_diffcont(r, tier):
    a = rnd(r, -3, 3)
    if tier == 2 and r.random() < 0.45:
        c = rnd(r, -3, 3, (0,)); k = rnd(r, 1, 3)
        A, B = sp.symbols('A B')
        f1 = k * x ** 2
        sol_ab = sp.solve([sp.Eq(f1.subs(x, c), A * c + B), sp.Eq(D(f1, x).subs(x, c), A)], [A, B], dict=True)[0]
        which = r.choice(['A', 'B'])
        q = 'Find constants $m$ and $b$ so that $$f(x) = \\begin{cases} %s & x \\le %d \\\\ mx + b & x > %d \\end{cases}$$ is differentiable at $x = %d$. Give the value of $%s$.' % (L(f1), c, c, c, 'm' if which == 'A' else 'b')
        sol = ('Two conditions:\n1. **Continuous**: the pieces meet, $%s = %dm + b$.\n2. **Same slope**: the derivatives match, $%s = m$ (derivative of $%s$ at $%d$).\n'
               'So $m = %s$, and then $b = %s - (%s)(%d) = %s$.') % (L(f1.subs(x, c)), c, L(D(f1, x).subs(x, c)), L(f1), c, L(sol_ab[A]), L(f1.subs(x, c)), L(sol_ab[A]), c, L(sol_ab[B]))
        return P(2, 'dc-solve', q, NUM(sol_ab[A] if which == 'A' else sol_ab[B]), sol)
    fams = ['abs', 'poly', 'cbrt', 'piece-smooth', 'piece-corner', 'jump'] if tier == 1 else ['twothirds', 'piece-smooth', 'piece-corner', 'xabs', 'rat-hole', 'jump2']
    fam = r.choice(fams)
    if fam == 'abs':
        k = rnd(r, 1, 4)
        tx = '%s\\left|%s\\right|' % ('' if k == 1 else k, L(x - a)); idx = 1
        why = 'It\'s continuous (no breaks), but the graph has a sharp corner at $x = %d$: the slope is $-%d$ on the left and $%d$ on the right. Different one-sided slopes means no derivative.' % (a, k, k)
    elif fam == 'poly':
        e = x ** 3 - rnd(r, 1, 5) * x + rnd(r, -5, 5); tx = L(e); idx = 0
        why = 'Polynomials are smooth everywhere: $f\'(x) = %s$ exists at every $x$, including $x = %d$.' % (L(D(e, x)), a)
    elif fam == 'cbrt':
        tx = '\\sqrt[3]{%s}' % L(x - a); idx = 1
        why = 'It\'s continuous, but $f\'(x) = \\frac{1}{3(%s)^{2/3}}$ blows up at $x = %d$: the graph has a **vertical tangent** there, and a vertical line has no slope.' % (L(x - a), a)
    elif fam == 'twothirds':
        tx = '(%s)^{2/3}' % L(x - a); idx = 1
        why = 'It\'s continuous, but $f\'(x) = \\frac{2}{3(%s)^{1/3}}$ goes to $-\\infty$ from the left and $+\\infty$ from the right. That\'s a **cusp**: not differentiable.' % L(x - a)
    elif fam == 'xabs':
        tx = '%s\\left|%s\\right|' % ('x' if a == 0 else '(%s)' % L(x - a), L(x - a)); idx = 0
        why = 'For $x > %d$ this is $(%s)^2$ and for $x < %d$ it\'s $-(%s)^2$. Both pieces have slope $0$ at $x = %d$, so the one-sided derivatives match: differentiable (the absolute value\'s corner gets flattened by the extra factor).' % (a, L(x - a), a, L(x - a), a)
    elif fam == 'rat-hole':
        b = rnd(r, -3, 3, (a,))
        tx = '\\frac{%s}{%s}' % (L(sp.expand((x - a) * (x - b))), L(x - a)); idx = 2
        why = '$f(%d)$ is undefined (it\'s a hole), so $f$ isn\'t continuous there, and a function must be continuous to be differentiable.' % a
    elif fam in ('jump', 'jump2'):
        v = rnd(r, -3, 3); jmp = rnd(r, 1, 3)
        tx = None
        q = 'Is $$f(x) = \\begin{cases} %s & x < %d \\\\ %s & x \\ge %d \\end{cases}$$ differentiable at $x = %d$?' % (L(x + v - a), a, L(x + v - a + jmp), a, a)
        sol = 'Left limit: $%d$. Right value: $%d$. The pieces don\'t meet, so $f$ isn\'t even continuous at $%d$, and differentiable functions must be continuous. (Even though both pieces have slope $1$!)' % (v, v + jmp, a)
        return P(tier, 'dc-classify', q, CHOICE(DC, 2), sol)
    else:
        v = rnd(r, -4, 4); m1 = rnd(r, -3, 3)
        m2 = m1 if fam == 'piece-smooth' else rnd(r, -3, 3, (m1,))
        p1 = sp.expand((x - a) ** 2 + m1 * (x - a) + v); p2 = sp.expand(m2 * (x - a) + v)
        q = 'Is $$f(x) = \\begin{cases} %s & x < %d \\\\ %s & x \\ge %d \\end{cases}$$ differentiable at $x = %d$?' % (L(p1), a, L(p2), a, a)
        sol = 'Continuity: both pieces equal $%d$ at $x = %d$, so it\'s continuous.\nSlopes: left piece $\\frac{d}{dx}(%s) = %s$, which is $%d$ at $x = %d$. Right piece has slope $%d$.\n' % (v, a, L(p1), L(D(p1, x)), m1, a, m2)
        sol += 'The slopes match, so $f$ is differentiable there.' if m1 == m2 else 'The slopes don\'t match (a corner), so $f$ is continuous but not differentiable.'
        return P(tier, 'dc-piece', q, CHOICE(DC, 0 if m1 == m2 else 1), sol)
    q = 'Is $f(x) = %s$ differentiable at $x = %d$?' % (tx, a)
    return P(tier, 'dc-classify', q, CHOICE(DC, idx), why)


L_DIFFCONT = lesson(
    'Differentiable means "has a tangent line with a real slope". Every differentiable function is continuous, but a continuous function can still fail to have a derivative.',
    [('The one-way relationship', '**Differentiable $\\Rightarrow$ continuous.** If $f\'(a)$ exists, there can\'t be a hole or jump at $a$.\nThe reverse is false: $|x|$ is continuous at $0$ but has no derivative there.\nSo if a function isn\'t continuous at $a$, you know right away it isn\'t differentiable.'),
     ('Three ways to fail', '- **Corner**: different slopes from the left and right, like $|x|$ at $0$.\n- **Cusp**: slopes go to $+\\infty$ on one side and $-\\infty$ on the other, like $x^{2/3}$ at $0$.\n- **Vertical tangent**: the slope is infinite, like $\\sqrt[3]{x}$ at $0$.\n- And any **discontinuity** (hole, jump, asymptote).' + GRAPH((-3, 3), (-1, 3), curves=[(sp.Abs(x), -3, 3), (sp.Abs(x) ** sp.Rational(2, 3), -3, 3)], alt='|x| (corner) and x^(2/3) (cusp) at 0')),
     ('Checking a piecewise function', 'For $f(x) = x^2$ when $x \\le 1$ and $f(x) = 2x - 1$ when $x > 1$:\n1. Continuous? Left value $1$, right limit $2 - 1 = 1$. Yes.\n2. Same slope? Left: $2x = 2$ at $x = 1$. Right: $2$. Yes.\nBoth hold, so $f$ is differentiable at $1$. To **make** a piecewise function differentiable, write those two conditions as equations and solve for the unknowns.')],
    ['Thinking continuous implies differentiable.', 'Checking slopes but forgetting to check continuity first.', 'Plugging the break point into $f\'$ of the wrong piece.'],
    'Differentiable $\\Rightarrow$ continuous (not the reverse).\nFails at corners, cusps, vertical tangents, and discontinuities.\nPiecewise: values match AND slopes match.')


# ------------------------------------------------------------------ 3 power rule
def g_power(r, tier):
    if tier == 1:
        fam = r.choice(['pos', 'neg', 'sqrt', 'frac'])
        c = rnd(r, 1, 9) * r.choice([1, 1, -1])
        if fam == 'pos':
            n = rnd(r, 2, 12); f = c * x ** n; ftx = L(f)
            how = 'Bring the exponent down and subtract 1: $%d\\cdot %d x^{%d}$.' % (c, n, n - 1)
        elif fam == 'neg':
            n = rnd(r, 1, 6); f = c * x ** (-n); ftx = L(f)
            how = 'Rewrite as $%s$. Power rule: $%d\\cdot(-%d)x^{-%d}$.' % (L(c) + 'x^{-%d}' % n, c, n, n + 1)
        elif fam == 'sqrt':
            n = r.choice([2, 3, 4]); m = rnd(r, 1, n + 2)
            if sp.gcd(m, n) != 1:
                return None
            f = c * x ** sp.Rational(m, n); ftx = '%s\\sqrt%s{x%s}' % ('' if c == 1 else '-' if c == -1 else c, '' if n == 2 else '[%d]' % n, '' if m == 1 else '^{%d}' % m)
            how = 'Rewrite the root as a power: $%s x^{%s}$. Power rule: $%s\\cdot\\frac{%d}{%d}x^{%s}$.' % (L(c) if c != 1 else '', L(sp.Rational(m, n)), L(c), m, n, L(sp.Rational(m, n) - 1))
        else:
            n = rnd(r, 1, 5); f = sp.Rational(c, 1) / x ** n; ftx = '\\frac{%d}{x^{%d}}' % (c, n) if n > 1 else '\\frac{%d}{x}' % c
            how = 'Rewrite as $%dx^{-%d}$, then power rule: $%d\\cdot(-%d)x^{-%d}$.' % (c, n, c, n, n + 1)
        d = D(f, x)
        q = 'Find $f\'(x)$ for $f(x) = %s$.' % ftx
        sol = 'Power rule: $\\frac{d}{dx}x^n = nx^{n-1}$. ' + how + '\n$$f\'(x) = %s$$' % L(d)
        return P(1, 'pow-' + fam, q, EXPR(d), sol)
    fam = r.choice(['expand', 'divide', 'eval', 'mixedroot'])
    if fam == 'expand':
        a, b = rnd(r, 1, 5), rnd(r, -5, 5, (0,))
        f = x ** a * (x ** 2 + b) if r.random() < 0.5 else (x + b) ** 2
        ftx = L(f) if f.is_Pow else 'x^{%d}(x^2 %s)' % (a, ('+ %d' % b) if b > 0 else ('- %d' % -b)) if a > 1 else 'x(x^2 %s)' % (('+ %d' % b) if b > 0 else ('- %d' % -b))
        d = D(f, x)
        q = 'Find $f\'(x)$ for $f(x) = %s$.' % ftx
        sol = 'There\'s no "power rule for products", so expand first: $f(x) = %s$. Then differentiate term by term: $$f\'(x) = %s$$' % (L(sp.expand(f)), L(sp.expand(d)))
        return P(2, 'pow-expand', q, EXPR(d, show=L(sp.expand(d))), sol)
    if fam == 'divide':
        a, b = rnd(r, 1, 6), rnd(r, -6, 6, (0,))
        f = (a * x ** 2 + b) / sp.sqrt(x)
        q = 'Find $f\'(x)$ for $f(x) = \\dfrac{%s}{\\sqrt{x}}$.' % L(a * x ** 2 + b)
        f2 = a * x ** sp.Rational(3, 2) + b * x ** sp.Rational(-1, 2)
        d = D(f2, x)
        assert sp.simplify(d - D(f, x)) == 0
        sol = 'Split the fraction and write each term as a power of $x$: $$f(x) = %sx^{3/2} %s x^{-1/2}$$ Power rule on each: $$f\'(x) = %s$$' % ('' if a == 1 else a, ('+ %d' % b) if b > 0 else ('- %d' % -b), L(d))
        return P(2, 'pow-divide', q, EXPR(d), sol)
    if fam == 'mixedroot':
        a, b = rnd(r, 2, 6), rnd(r, 2, 6)
        f = a * x ** sp.Rational(2, 3) - b / x ** 2
        d = D(f, x)
        q = 'Find $f\'(x)$ for $f(x) = %d\\sqrt[3]{x^2} - \\dfrac{%d}{x^2}$.' % (a, b)
        sol = 'Rewrite: $f(x) = %dx^{2/3} - %dx^{-2}$. Power rule: $$f\'(x) = %d\\cdot\\tfrac23 x^{-1/3} - %d(-2)x^{-3} = %s$$' % (a, b, a, b, L(d))
        return P(2, 'pow-root', q, EXPR(d), sol)
    n = r.choice([sp.Rational(1, 2), sp.Rational(3, 2), sp.Rational(-1, 2), sp.Integer(-2), sp.Rational(1, 3)])
    x0 = r.choice([4, 9, 16]) if n.q == 2 else r.choice([8, 27, 1]) if n.q == 3 else rnd(r, 1, 4)
    c = rnd(r, 1, 6)
    f = c * x ** n; val = D(f, x).subs(x, x0)
    q = 'If $f(x) = %s$, find $f\'(%d)$.' % (L(f), x0)
    sol = '$f\'(x) = %s\\cdot %s x^{%s} = %s$. At $x = %d$: $$f\'(%d) = %s$$' % (c, L(n), L(n - 1), L(D(f, x)), x0, x0, ex(val))
    return P(2, 'pow-eval', q, NUM(val), sol)


L_POWER = lesson(
    'The power rule is the workhorse of differentiation: it handles $x$ to any power, including negative and fractional powers, so roots and reciprocals too.',
    [('The rule', '$$\\frac{d}{dx}x^n = nx^{n-1}$$ Bring the exponent down in front, then lower the exponent by one. It works for **any** real $n$.\nWith a constant in front, the constant just comes along: $\\frac{d}{dx}5x^3 = 15x^2$.\nSpecial cases: $\\frac{d}{dx}x = 1$ and $\\frac{d}{dx}c = 0$.'),
     ('Rewrite first', 'Turn roots and fractions into powers before differentiating:\n- $\\sqrt{x} = x^{1/2}$, so $\\frac{d}{dx}\\sqrt x = \\frac12x^{-1/2} = \\frac{1}{2\\sqrt x}$.\n- $\\frac{4}{x^3} = 4x^{-3}$, so its derivative is $-12x^{-4} = -\\frac{12}{x^4}$.\n- $\\sqrt[3]{x^2} = x^{2/3}$, derivative $\\frac23x^{-1/3}$.'),
     ('Products and quotients of powers', 'The power rule doesn\'t split over products. For $x^2(x^3 + 1)$, expand to $x^5 + x^2$ first: derivative $5x^4 + 2x$.\nFor $\\frac{x^2 + 3}{\\sqrt x}$, split it: $x^{3/2} + 3x^{-1/2}$, derivative $\\frac32x^{1/2} - \\frac32x^{-3/2}$.')],
    ['Subtracting 1 wrong for negative exponents: $x^{-3}$ becomes $-3x^{-4}$, not $-3x^{-2}$.', 'Differentiating $\\frac{1}{x^3}$ as $\\frac{1}{3x^2}$.', 'Using the power rule on $2^x$ (the variable is in the exponent, a different rule).'],
    '$\\frac{d}{dx}x^n = nx^{n-1}$ for any $n$.\nRewrite roots and fractions as powers.\nExpand products before using it.')


# ------------------------------------------------------------------ 4 sum & constant multiple
def g_sum(r, tier):
    if tier == 1:
        cs = [rnd(r, -6, 6) for _ in range(4)]
        deg = r.choice([3, 4, 5])
        f = sum(c * x ** (deg - i) for i, c in enumerate(cs)) + rnd(r, -9, 9)
        if cs[0] == 0:
            return None
        if r.random() < 0.4:
            k = rnd(r, 2, 7); f = f + k * sp.sqrt(x)
        d = D(f, x)
        q = 'Differentiate $f(x) = %s$.' % L(f)
        terms = sp.Add.make_args(f)
        sol = 'Differentiate term by term (sum rule), keeping each constant multiplier (constant multiple rule). Constants alone have derivative $0$.\n' + '\n'.join('- $\\frac{d}{dx}\\left(%s\\right) = %s$' % (L(t), L(D(t, x))) for t in sorted(terms, key=lambda t: -sp.degree(t, x) if t.is_polynomial(x) else 0)) + '\n$$f\'(x) = %s$$' % L(d)
        return P(1, 'sum-poly', q, EXPR(d), sol)
    fam = r.choice(['mixed', 'eval', 'simplify'])
    if fam == 'mixed':
        a, b, c = rnd(r, 2, 6), rnd(r, 2, 9), rnd(r, 2, 6)
        f = a * x ** 3 - b / x + c * sp.sqrt(x) + sp.pi
        d = D(f, x)
        q = 'Differentiate $f(x) = %dx^3 - \\dfrac{%d}{x} + %d\\sqrt{x} + \\pi$.' % (a, b, c)
        sol = 'Rewrite as powers: $%dx^3 - %dx^{-1} + %dx^{1/2} + \\pi$. Note $\\pi$ is just a constant, so its derivative is $0$.\n$$f\'(x) = %dx^2 + %dx^{-2} + \\tfrac{%d}{2}x^{-1/2} = %s$$' % (a, b, c, 3 * a, b, c, L(d))
        return P(2, 'sum-mixed', q, EXPR(d), sol)
    if fam == 'simplify':
        a, b, c = rnd(r, 1, 5), rnd(r, -6, 6, (0,)), rnd(r, -6, 6, (0,))
        num = a * x ** 3 + b * x ** 2 + c
        f = num / x
        d = D(f, x)
        q = 'Differentiate $f(x) = \\dfrac{%s}{x}$ without using the quotient rule.' % L(num)
        sol = 'Divide each term by $x$: $f(x) = %s$, i.e. $%s$. Now differentiate term by term: $$f\'(x) = %s$$' % (L(sp.expand(f)), L(a * x ** 2 + b * x) + (' + %d x^{-1}' % c if c > 0 else ' - %d x^{-1}' % -c), L(sp.expand(d)))
        return P(2, 'sum-simplify', q, EXPR(d, show=L(sp.expand(d))), sol)
    cs = [rnd(r, -5, 5) for _ in range(3)]
    f = cs[0] * x ** 4 + cs[1] * x ** 2 + cs[2] * x ** (-1) + rnd(r, -5, 5)
    x0 = r.choice([-2, -1, 1, 2, 3])
    if cs[0] == 0:
        return None
    val = D(f, x).subs(x, x0)
    q = 'If $f(x) = %s$, find the slope of the graph at $x = %d$.' % (L(f), x0)
    sol = 'The slope is $f\'(%d)$. Term by term: $f\'(x) = %s$.\nPlug in $x = %d$: $f\'(%d) = %s$.' % (x0, L(D(f, x)), x0, x0, ex(val))
    return P(2, 'sum-eval', q, NUM(val), sol)


L_SUM = lesson(
    'These two rules let you differentiate any polynomial one term at a time. Combined with the power rule, they cover a huge share of everyday derivatives.',
    [('The rules', '- **Sum/difference**: $(f \\pm g)\' = f\' \\pm g\'$. Differentiate each term separately.\n- **Constant multiple**: $(cf)\' = c\\,f\'$. Constants in front just ride along.\n- **Constant**: $\\frac{d}{dx}c = 0$. A flat line has slope $0$.'),
     ('Worked example', 'Differentiate $f(x) = 4x^3 - 5x^2 + 7x - 9$.\n- $4x^3 \\to 12x^2$\n- $-5x^2 \\to -10x$\n- $7x \\to 7$\n- $-9 \\to 0$\nSo $f\'(x) = 12x^2 - 10x + 7$.'),
     ('Mixing in other powers', 'Rewrite anything that isn\'t a plain power first. $f(x) = 2\\sqrt x - \\frac{3}{x} = 2x^{1/2} - 3x^{-1}$, so $f\'(x) = x^{-1/2} + 3x^{-2} = \\frac{1}{\\sqrt x} + \\frac{3}{x^2}$.\nA fraction with a single term on the bottom can be split: $\\frac{x^3 + 2}{x} = x^2 + 2x^{-1}$.\nConstants like $\\pi$, $e^2$ or $\\ln 5$ are numbers: their derivative is $0$.')],
    ['Treating $\\pi$ or $e^2$ as variables.', 'Losing a minus sign: the derivative of $-3x^{-1}$ is $+3x^{-2}$.', 'Forgetting that a lone constant term disappears.'],
    'Differentiate term by term.\nConstants in front stay; constants alone vanish.\nRewrite roots and fractions as powers first.')


# ------------------------------------------------------------------ 5 product rule
def table_fg(r, x0):
    vals = {'f': rnd(r, -5, 6, (0,)), 'fp': rnd(r, -4, 5), 'g': rnd(r, -5, 6, (0,)), 'gp': rnd(r, -4, 5)}
    tbl = '| $x$ | $f(x)$ | $f\'(x)$ | $g(x)$ | $g\'(x)$ |\n|---|---|---|---|---|\n| $%d$ | $%d$ | $%d$ | $%d$ | $%d$ |' % (x0, vals['f'], vals['fp'], vals['g'], vals['gp'])
    return vals, tbl


def g_product(r, tier):
    if tier == 1:
        fam = r.choice(['polypoly', 'xexp', 'xtrig', 'xln'])
        n = rnd(r, 1, 4); a = rnd(r, -5, 5, (0,))
        if fam == 'polypoly':
            u = x ** 2 + a; v = rnd(r, 2, 5) * x - rnd(r, 1, 6)
        elif fam == 'xexp':
            u = x ** n; v = sp.exp(x)
        elif fam == 'xtrig':
            u = x ** n; v = r.choice([sp.sin(x), sp.cos(x)])
        else:
            u = x ** n; v = sp.log(x)
        f = u * v; d = D(f, x)
        q = 'Use the product rule to differentiate $f(x) = %s$.' % ('\\left(%s\\right)\\left(%s\\right)' % (L(u), L(v)) if fam == 'polypoly' else L(f))
        sol = 'Product rule: $(uv)\' = u\'v + uv\'$ with $u = %s$, $v = %s$.\n$u\' = %s$, $v\' = %s$.\n$$f\'(x) = \\left(%s\\right)\\left(%s\\right) + \\left(%s\\right)\\left(%s\\right)%s$$' % (
            L(u), L(v), L(D(u, x)), L(D(v, x)), L(D(u, x)), L(v), L(u), L(D(v, x)), (' = %s' % L(sp.expand(d))) if fam == 'polypoly' else '')
        return P(1, 'prod-' + fam, q, EXPR(d, show=L(sp.expand(d)) if fam == 'polypoly' else None), sol)
    fam = r.choice(['table', 'triple', 'eval', 'table'])
    if fam == 'table':
        x0 = rnd(r, -2, 4); v, tbl = table_fg(r, x0)
        k = rnd(r, 2, 5)
        if r.random() < 0.5:
            val = v['fp'] * v['g'] + v['f'] * v['gp']
            q = 'Use the table to find $h\'(%d)$ if $h(x) = f(x)g(x)$.\n%s' % (x0, tbl)
            sol = '$h\' = f\'g + fg\'$, so $$h\'(%d) = f\'(%d)g(%d) + f(%d)g\'(%d) = (%d)(%d) + (%d)(%d) = %d$$' % (x0, x0, x0, x0, x0, v['fp'], v['g'], v['f'], v['gp'], val)
        else:
            val = k * v['f'] + k * x0 * v['fp']
            q = 'Use the table to find $h\'(%d)$ if $h(x) = %dx\\,f(x)$.\n%s' % (x0, k, tbl)
            sol = 'Product of $%dx$ and $f(x)$: $h\'(x) = %d\\,f(x) + %dx\\,f\'(x)$.\n$$h\'(%d) = %d(%d) + %d(%d)(%d) = %d$$' % (k, k, k, x0, k, v['f'], k, x0, v['fp'], val)
        return P(2, 'prod-table', q, NUM(val), sol)
    if fam == 'triple':
        n = rnd(r, 1, 3)
        u, v, w = x ** n, sp.exp(x), r.choice([sp.sin(x), sp.cos(x)])
        d = D(u * v * w, x)
        q = 'Differentiate $f(x) = %s$.' % L(u * v * w)
        sol = 'For three factors, $(uvw)\' = u\'vw + uv\'w + uvw\'$: differentiate one factor at a time.\n$$f\'(x) = %s + %s + %s$$' % (L(D(u, x) * v * w), L(u * D(v, x) * w), L(u * v * D(w, x)))
        return P(2, 'prod-triple', q, EXPR(d), sol)
    a = rnd(r, 1, 4); b = rnd(r, -4, 4, (0,)); x0 = rnd(r, -2, 2)
    u = x ** 2 + b * x; v = sp.exp(a * x) if False else (x ** 3 - a)
    f = u * v; val = D(f, x).subs(x, x0)
    q = 'Find $f\'(%d)$ for $f(x) = \\left(%s\\right)\\left(%s\\right)$.' % (x0, L(u), L(v))
    sol = '$f\'(x) = (%s)(%s) + (%s)(%s)$.\nAt $x = %d$: $(%s)(%s) + (%s)(%s) = %s$.' % (L(D(u, x)), L(v), L(u), L(D(v, x)), x0, L(D(u, x).subs(x, x0)), L(v.subs(x, x0)), L(u.subs(x, x0)), L(D(v, x).subs(x, x0)), L(val))
    return P(2, 'prod-eval', q, NUM(val), sol)


L_PRODUCT = lesson(
    'The derivative of a product is **not** the product of the derivatives. The product rule tells you what it actually is.',
    [('The rule', '$$\\frac{d}{dx}\\big[u\\,v\\big] = u\'v + uv\'$$ "Derivative of the first times the second, plus the first times the derivative of the second."\nWhy not $u\'v\'$? Try $x\\cdot x = x^2$: the true derivative is $2x$, but $u\'v\' = 1$.'),
     ('Worked example', 'Differentiate $f(x) = x^3\\sin x$.\n- $u = x^3$, $u\' = 3x^2$\n- $v = \\sin x$, $v\' = \\cos x$\n$$f\'(x) = 3x^2\\sin x + x^3\\cos x$$'),
     ('Tables and three factors', 'If you only know values, plug them in: if $f(2) = 3$, $f\'(2) = -1$, $g(2) = 4$, $g\'(2) = 5$, then $(fg)\'(2) = (-1)(4) + (3)(5) = 11$.\nFor three factors, differentiate one at a time and add: $(uvw)\' = u\'vw + uv\'w + uvw\'$.')],
    ['Writing $(uv)\' = u\'v\'$.', 'Dropping one of the two terms.', 'Multiplying out messy products when the product rule is faster (or vice versa: for two short polynomials, expanding first is fine).'],
    '$(uv)\' = u\'v + uv\'$.\nThree factors: one derivative per term, add them up.')


# ------------------------------------------------------------------ 6 quotient rule
def g_quotient(r, tier):
    if tier == 1:
        fam = r.choice(['linlin', 'quadlin', 'xexp', 'trig'])
        a, b, c, d0 = rnd(r, 1, 5), rnd(r, -5, 5), rnd(r, 1, 5), rnd(r, 1, 6)
        if fam == 'linlin':
            u, v = a * x + b, c * x + d0
            if sp.simplify(u / v).is_number:
                return None
        elif fam == 'quadlin':
            u, v = x ** 2 + b, x + d0
        elif fam == 'xexp':
            u, v = x ** a, sp.exp(x)
        else:
            u, v = sp.sin(x), x + d0 if r.random() < 0.5 else 1 + sp.cos(x)
        f = u / v; dd = D(f, x)
        num = sp.simplify(D(u, x) * v - u * D(v, x))
        q = 'Use the quotient rule to differentiate $f(x) = \\dfrac{%s}{%s}$.' % (L(u), L(v))
        sol = 'Quotient rule: $\\left(\\frac uv\\right)\' = \\frac{u\'v - uv\'}{v^2}$ with $u = %s$, $v = %s$, $u\' = %s$, $v\' = %s$.\n$$f\'(x) = \\frac{(%s)(%s) - (%s)(%s)}{(%s)^2} = \\frac{%s}{(%s)^2}$$' % (
            L(u), L(v), L(D(u, x)), L(D(v, x)), L(D(u, x)), L(v), L(u), L(D(v, x)), L(v), L(sp.expand(num)) if num.is_polynomial(x) else L(num), L(v))
        show = '\\frac{%s}{(%s)^2}' % (L(sp.expand(num)) if num.is_polynomial(x) else L(num), L(v))
        return P(1, 'quot-' + fam, q, EXPR(dd, show=show), sol)
    fam = r.choice(['table', 'eval', 'tan', 'rat'])
    if fam == 'table':
        x0 = rnd(r, -2, 4); v, tbl = table_fg(r, x0)
        val = sp.Rational(v['fp'] * v['g'] - v['f'] * v['gp'], v['g'] ** 2)
        q = 'Use the table to find $h\'(%d)$ if $h(x) = \\dfrac{f(x)}{g(x)}$.\n%s' % (x0, tbl)
        sol = '$$h\'(%d) = \\frac{f\'(%d)g(%d) - f(%d)g\'(%d)}{[g(%d)]^2} = \\frac{(%d)(%d) - (%d)(%d)}{(%d)^2} = %s$$' % (x0, x0, x0, x0, x0, x0, v['fp'], v['g'], v['f'], v['gp'], v['g'], ex(val))
        return P(2, 'quot-table', q, NUM(val), sol)
    if fam == 'tan':
        fn = r.choice(['tan', 'sec', 'cot'])
        e = {'tan': sp.sin(x) / sp.cos(x), 'sec': 1 / sp.cos(x), 'cot': sp.cos(x) / sp.sin(x)}[fn]
        ans = {'tan': '\\sec^2 x', 'sec': '\\sec x\\tan x', 'cot': '-\\csc^2 x'}[fn]
        k = rnd(r, 1, 3)
        q = 'Use the quotient rule (writing $\\%s x$ in terms of sine and cosine) to find the derivative of $%s\\%s x$.' % (fn, '' if k == 1 else k, fn)
        steps = {'tan': '$\\frac{\\sin x}{\\cos x}$: $\\frac{\\cos x\\cos x - \\sin x(-\\sin x)}{\\cos^2 x} = \\frac{1}{\\cos^2 x} = \\sec^2 x$',
                 'sec': '$\\frac{1}{\\cos x}$: $\\frac{0\\cdot\\cos x - 1\\cdot(-\\sin x)}{\\cos^2 x} = \\frac{\\sin x}{\\cos^2 x} = \\sec x\\tan x$',
                 'cot': '$\\frac{\\cos x}{\\sin x}$: $\\frac{-\\sin x\\sin x - \\cos x\\cos x}{\\sin^2 x} = \\frac{-1}{\\sin^2 x} = -\\csc^2 x$'}[fn]
        sol = 'Write it as ' + steps + ' (using $\\sin^2 x + \\cos^2 x = 1$).\nWith the constant: $%s%s$.' % ('' if k == 1 else k, ans)
        d = k * D(e, x)
        return P(2, 'quot-trig', q, EXPR(d, show=('' if k == 1 else str(k)) + ans), sol)
    if fam == 'rat':
        a, b = rnd(r, 1, 4), rnd(r, 1, 6)
        u, v = x ** 2 - a, x ** 2 + b
        f = u / v; dd = sp.simplify(D(f, x))
        q = 'Differentiate $f(x) = \\dfrac{%s}{%s}$ and simplify.' % (L(u), L(v))
        sol = '$$f\'(x) = \\frac{2x(%s) - (%s)(2x)}{(%s)^2} = \\frac{%s}{(%s)^2}$$ The $x^3$ terms cancel.' % (L(v), L(u), L(v), L(sp.expand(2 * x * v - u * 2 * x)), L(v))
        return P(2, 'quot-rat', q, EXPR(dd, show='\\frac{%s}{(%s)^2}' % (L(sp.expand(2 * x * v - u * 2 * x)), L(v))), sol)
    a, b = rnd(r, 1, 5), rnd(r, 1, 5); x0 = rnd(r, 0, 3)
    u, v = a * x ** 2 + 1, x + b
    val = D(u / v, x).subs(x, x0)
    q = 'Find $f\'(%d)$ for $f(x) = \\dfrac{%s}{%s}$.' % (x0, L(u), L(v))
    sol = '$f\'(x) = \\frac{(%s)(%s) - (%s)(1)}{(%s)^2}$.\nAt $x = %d$: $\\frac{(%s)(%s) - (%s)}{(%s)^2} = %s$.' % (L(D(u, x)), L(v), L(u), L(v), x0, L(D(u, x).subs(x, x0)), L(v.subs(x, x0)), L(u.subs(x, x0)), L(v.subs(x, x0)), ex(val))
    return P(2, 'quot-eval', q, NUM(val), sol)


L_QUOTIENT = lesson(
    'To differentiate one function divided by another, use the quotient rule. The order of the terms in the numerator matters, so it helps to have a way to remember it.',
    [('The rule', '$$\\frac{d}{dx}\\left[\\frac{u}{v}\\right] = \\frac{u\'v - uv\'}{v^2}$$ A classic memory aid: "low d-high minus high d-low, over the square of what\'s below." The minus sign means the order matters: the derivative of the **top** comes first.'),
     ('Worked example', 'Differentiate $f(x) = \\frac{x^2}{x + 1}$.\n- $u = x^2$, $u\' = 2x$; $v = x + 1$, $v\' = 1$.\n$$f\'(x) = \\frac{2x(x + 1) - x^2(1)}{(x + 1)^2} = \\frac{x^2 + 2x}{(x + 1)^2}$$\nUsually you simplify the top and leave the bottom squared.'),
     ('When to skip it', 'If the bottom is a single power of $x$ or a constant, rewriting is faster: $\\frac{x^3 + 1}{x} = x^2 + x^{-1}$, and $\\frac{\\sin x}{5} = \\frac15\\sin x$.\nWith values from a table, plug straight in: $\\left(\\frac fg\\right)\'(a) = \\frac{f\'(a)g(a) - f(a)g\'(a)}{g(a)^2}$.')],
    ['Swapping the order in the numerator (gives the wrong sign).', 'Forgetting to square the denominator.', 'Canceling terms between the top and the squared bottom that aren\'t common factors.'],
    '$\\left(\\frac uv\\right)\' = \\frac{u\'v - uv\'}{v^2}$.\nTop\'s derivative first.\nSimple bottoms: rewrite instead.')


# ------------------------------------------------------------------ 7 chain rule
def g_chain(r, tier):
    if tier == 1:
        fam = r.choice(['powlin', 'powquad', 'sinpoly', 'exppoly', 'sqrt'])
        a, b, n = rnd(r, 2, 5), rnd(r, -4, 4, (0,)), rnd(r, 2, 5)
        if fam == 'powlin':
            inner = a * x + b; f = inner ** n; outer = 'u^{%d}' % n; outd = '%du^{%d}' % (n, n - 1)
        elif fam == 'powquad':
            inner = x ** 2 + b; f = inner ** n; outer = 'u^{%d}' % n; outd = '%du^{%d}' % (n, n - 1)
        elif fam == 'sinpoly':
            inner = a * x ** 2; fn = r.choice([sp.sin, sp.cos]); f = fn(inner); outer = '\\%s u' % fn.__name__; outd = '\\cos u' if fn == sp.sin else '-\\sin u'
        elif fam == 'exppoly':
            inner = a * x ** 2 + b * x if r.random() < 0.5 else a * x; f = sp.exp(inner); outer = 'e^u'; outd = 'e^u'
        else:
            inner = x ** 2 + a; f = sp.sqrt(inner); outer = '\\sqrt u'; outd = '\\frac{1}{2\\sqrt u}'
        d = D(f, x)
        q = 'Differentiate $f(x) = %s$.' % L(f)
        sol = 'Chain rule: $\\frac{d}{dx}f(g(x)) = f\'(g(x))\\,g\'(x)$. Here the inside is $u = %s$ and the outside is $%s$.\n- Outside derivative: $%s$, evaluated at $u = %s$.\n- Inside derivative: $%s$.\n$$f\'(x) = %s$$' % (L(inner), outer, outd, L(inner), L(D(inner, x)), L(d))
        return P(1, 'chain-' + fam, q, EXPR(d), sol)
    fam = r.choice(['nested', 'trigpow', 'table', 'expsin', 'rootrat'])
    a, b = rnd(r, 2, 5), rnd(r, 1, 5)
    if fam == 'table':
        x0 = rnd(r, 0, 3); g0 = rnd(r, -2, 4, (x0,))
        gv, gp, fv, fp = g0, rnd(r, -4, 5, (0,)), rnd(r, -5, 5), rnd(r, -4, 5, (0,))
        tbl = '| $x$ | $f(x)$ | $f\'(x)$ | $g(x)$ | $g\'(x)$ |\n|---|---|---|---|---|\n| $%d$ | $%d$ | $%d$ | $%d$ | $%d$ |\n| $%d$ | $%d$ | $%d$ | $%d$ | $%d$ |' % (
            x0, rnd(r, -5, 5), rnd(r, -5, 5), gv, gp, g0, fv, fp, rnd(r, -5, 5), rnd(r, -5, 5))
        val = fp * gp
        q = 'Use the table to find $h\'(%d)$ if $h(x) = f(g(x))$.\n%s' % (x0, tbl)
        sol = '$h\'(x) = f\'(g(x))\\,g\'(x)$. At $x = %d$: $g(%d) = %d$, so $$h\'(%d) = f\'(%d)\\cdot g\'(%d) = (%d)(%d) = %d$$ Careful: $f\'$ is evaluated at $g(%d) = %d$, not at $%d$.' % (x0, x0, g0, x0, g0, x0, fp, gp, val, x0, g0, x0)
        return P(2, 'chain-table', q, NUM(val), sol)
    if fam == 'nested':
        f = sp.sin(sp.sqrt(x ** 2 + b)) if r.random() < 0.5 else sp.cos(a * x) ** 3
    elif fam == 'trigpow':
        f = sp.sin(a * x) ** r.choice([2, 3, 4]) if r.random() < 0.5 else sp.tan(x ** 2) * 1
    elif fam == 'expsin':
        f = sp.exp(sp.sin(a * x)) if r.random() < 0.5 else sp.exp(-b * x ** 2) * 1
    else:
        f = sp.sqrt((x + b) / (x ** 2 + 1)) if r.random() < 0.3 else (x ** 2 + 1) ** sp.Rational(-a, 2) if a % 2 else 1 / (x ** 3 + b) ** a
    d = tt(D(f, x))
    layers = []
    e = f
    while True:
        if isinstance(e, sp.Pow) and not e.base == x and e.base.has(x):
            layers.append('the power $(\\cdot)^{%s}$' % L(e.exp)); e = e.base
        elif isinstance(e, (sp.sin, sp.cos, sp.tan, sp.exp)) and e.args[0] != x:
            nm = type(e).__name__
            layers.append('$%s$' % {'sin': '\\sin(\\cdot)', 'cos': '\\cos(\\cdot)', 'tan': '\\tan(\\cdot)', 'exp': 'e^{(\\cdot)}'}[nm]); e = e.args[0]
        else:
            layers.append('$%s$' % L(e)); break
    q = 'Differentiate $f(x) = %s$.' % L(f)
    sol = 'Peel the layers from the outside in: ' + ', then '.join(layers) + '. Each layer contributes its own derivative, evaluated at what\'s inside it, and you multiply them all:\n$$f\'(x) = %s$$' % L(d)
    return P(2, 'chain-' + fam, q, EXPR(d), sol)


L_CHAIN = lesson(
    'The chain rule handles compositions, a function inside another function, like $(3x + 1)^5$ or $\\sin(x^2)$. It\'s the most-used rule in calculus after the power rule.',
    [('The rule', '$$\\frac{d}{dx}f\\big(g(x)\\big) = f\'\\big(g(x)\\big)\\cdot g\'(x)$$ "Derivative of the outside (leave the inside alone), times the derivative of the inside."\nIn Leibniz notation with $u = g(x)$: $\\frac{dy}{dx} = \\frac{dy}{du}\\cdot\\frac{du}{dx}$.'),
     ('Worked examples', '- $(3x + 1)^5$: outside $u^5 \\to 5u^4$, inside $3x + 1 \\to 3$. Answer: $15(3x + 1)^4$.\n- $\\sin(x^2)$: outside $\\sin u \\to \\cos u$, inside $x^2 \\to 2x$. Answer: $2x\\cos(x^2)$.\n- $\\sqrt{x^2 + 9}$: outside $\\sqrt u \\to \\frac{1}{2\\sqrt u}$, inside $\\to 2x$. Answer: $\\frac{x}{\\sqrt{x^2 + 9}}$.'),
     ('Several layers', 'For $\\sin^3(2x) = \\big(\\sin(2x)\\big)^3$ there are three layers: cube, sine, $2x$. Peel from the outside in, one factor per layer: $$3\\sin^2(2x)\\cdot\\cos(2x)\\cdot 2 = 6\\sin^2(2x)\\cos(2x)$$\nWith a table: $(f\\circ g)\'(a) = f\'(g(a))\\,g\'(a)$. Find $g(a)$ first, then look up $f\'$ **there**.')],
    ['Forgetting to multiply by the inside\'s derivative (the most common calculus mistake of all).', 'Changing the inside while differentiating the outside: $\\frac{d}{dx}\\sin(x^2)$ is $\\cos(x^2)\\cdot 2x$, not $\\cos(2x)$.', 'In tables, evaluating $f\'$ at $a$ instead of at $g(a)$.'],
    'Outside derivative (inside unchanged) $\\times$ inside derivative.\nOne factor per layer.\nTables: $f\'(g(a))\\,g\'(a)$.')


# ------------------------------------------------------------------ 8 trig derivatives
TRIGD = '| $f$ | $f\'$ |\n|---|---|\n| $\\sin x$ | $\\cos x$ |\n| $\\cos x$ | $-\\sin x$ |\n| $\\tan x$ | $\\sec^2 x$ |\n| $\\sec x$ | $\\sec x\\tan x$ |\n| $\\csc x$ | $-\\csc x\\cot x$ |\n| $\\cot x$ | $-\\csc^2 x$ |'


def g_trigd(r, tier):
    if tier == 1:
        fam = r.choice(['combo', 'xtrig', 'sectan', 'chain'])
        a, b, k = rnd(r, -6, 6, (0,)), rnd(r, -6, 6, (0,)), rnd(r, 2, 6)
        if fam == 'combo':
            f = a * sp.sin(x) + b * sp.cos(x)
        elif fam == 'xtrig':
            f = a * x ** 2 + b * sp.tan(x)
        elif fam == 'sectan':
            f = a * sp.sec(x) + b * sp.cot(x) if r.random() < 0.5 else a * sp.csc(x) + b * x
        else:
            f = a * sp.sin(k * x) if r.random() < 0.5 else b * sp.cos(k * x)
        d = tt(D(f, x))
        q = 'Differentiate $f(x) = %s$.' % L(f)
        sol = 'Use the basic trig derivatives:\n' + TRIGD + '\nTerm by term%s: $$f\'(x) = %s$$' % (' (with the chain rule for the inside $%dx$)' % k if fam == 'chain' else '', L(d))
        return P(1, 'trig-' + fam, q, EXPR(d), sol)
    fam = r.choice(['eval', 'prodtrig', 'quottrig', 'tangent'])
    if fam == 'eval':
        fn, at = r.choice([(sp.tan(x), sp.pi / 4), (sp.sec(x), sp.pi / 3), (sp.sin(x) * sp.cos(x), sp.pi / 6), (x * sp.sin(x), sp.pi / 2), (sp.sin(x) ** 2, sp.pi / 4), (sp.csc(x), sp.pi / 6), (sp.cos(2 * x), sp.pi / 12)])
        k = rnd(r, 1, 4); f = k * fn
        val = sp.simplify(D(f, x).subs(x, at))
        q = 'If $f(x) = %s$, find $f\'\\left(%s\\right)$.' % (L(f), L(at))
        sol = '$f\'(x) = %s$. Plug in $x = %s$ using exact trig values: $$f\'\\left(%s\\right) = %s$$' % (L(tt(D(f, x))), L(at), L(at), ex(val))
        return P(2, 'trig-eval', q, NUM(val), sol)
    if fam == 'prodtrig':
        n = rnd(r, 1, 3); f = x ** n * r.choice([sp.sec(x), sp.tan(x), sp.cos(x)])
        d = tt(D(f, x))
        q = 'Differentiate $f(x) = %s$.' % L(f)
        sol = 'Product rule with $u = %s$ and $v = %s$: $$f\'(x) = %s$$' % (L(x ** n), L(f / x ** n), L(d))
        return P(2, 'trig-prod', q, EXPR(d), sol)
    if fam == 'quottrig':
        k = rnd(r, 1, 3)
        f = sp.sin(x) / (k + sp.cos(x)); d = sp.simplify(D(f, x))
        q = 'Differentiate $f(x) = \\dfrac{\\sin x}{%d + \\cos x}$ and simplify.' % k
        sol = 'Quotient rule: $$f\'(x) = \\frac{\\cos x(%d + \\cos x) - \\sin x(-\\sin x)}{(%d + \\cos x)^2} = \\frac{%d\\cos x + \\cos^2 x + \\sin^2 x}{(%d + \\cos x)^2} = \\frac{%d\\cos x + 1}{(%d + \\cos x)^2}$$' % (k, k, k, k, k, k)
        return P(2, 'trig-quot', q, EXPR(d, show='\\frac{%s\\cos x + 1}{(%d + \\cos x)^2}' % ('' if k == 1 else k, k)), sol)
    fn, at = r.choice([(sp.sin(x), sp.pi / 6), (sp.cos(x), sp.pi / 3), (sp.tan(x), sp.pi / 4), (sp.sin(x), sp.pi / 4), (sp.cos(x), sp.pi / 2)])
    k = rnd(r, 2, 5); f = k * fn
    m = sp.simplify(D(f, x).subs(x, at))
    q = 'Find the slope of the tangent line to $y = %s$ at $x = %s$.' % (L(f), L(at))
    sol = 'The slope of the tangent line is the derivative: $y\' = %s$. At $x = %s$: $%s$.' % (L(tt(D(f, x))), L(at), ex(m))
    return P(2, 'trig-slope', q, NUM(m), sol)


L_TRIGD = lesson(
    'The six trig functions have derivatives that cycle among themselves. Learn the first two from the special limits; the other four follow from the quotient rule.',
    [('The six derivatives', TRIGD + '\nPattern: the "co" functions ($\\cos$, $\\csc$, $\\cot$) all have a minus sign. And $\\tan \\leftrightarrow \\sec^2$, $\\cot \\leftrightarrow -\\csc^2$ come as a pair.'),
     ('Where they come from', '$\\frac{d}{dx}\\sin x = \\cos x$ comes from the limit definition and the special limits $\\frac{\\sin h}{h} \\to 1$, $\\frac{1 - \\cos h}{h} \\to 0$.\nThe rest come from writing them with sine and cosine. For example $\\tan x = \\frac{\\sin x}{\\cos x}$, and the quotient rule gives $\\frac{\\cos^2 x + \\sin^2 x}{\\cos^2 x} = \\sec^2 x$.'),
     ('Worked example', 'Differentiate $f(x) = 3\\sin x - 2\\sec x$ and find $f\'(0)$.\n$f\'(x) = 3\\cos x - 2\\sec x\\tan x$. At $0$: $3(1) - 2(1)(0) = 3$.\nWith an inside function, add the chain rule: $\\frac{d}{dx}\\cos(4x) = -4\\sin(4x)$.')],
    ['Missing the minus sign on the derivative of $\\cos x$.', 'Writing $\\frac{d}{dx}\\tan x = \\sec x$ (it\'s $\\sec^2 x$).', 'Using degrees. These formulas need radians.'],
    '$\\sin \\to \\cos$, $\\cos \\to -\\sin$.\n$\\tan \\to \\sec^2$, $\\sec \\to \\sec\\tan$.\n$\\cot \\to -\\csc^2$, $\\csc \\to -\\csc\\cot$.')


# ------------------------------------------------------------------ 9 exp & log
def g_explog(r, tier):
    if tier == 1:
        fam = r.choice(['basic', 'chainexp', 'chainlog', 'xexp'])
        a, b, k = rnd(r, -6, 6, (0,)), rnd(r, -6, 6, (0,)), rnd(r, 2, 6)
        if fam == 'basic':
            f = a * sp.exp(x) + b * sp.log(x)
            why = '$\\frac{d}{dx}e^x = e^x$ and $\\frac{d}{dx}\\ln x = \\frac1x$, term by term.'
        elif fam == 'chainexp':
            f = a * sp.exp(k * x); why = 'Chain rule: $\\frac{d}{dx}e^{kx} = ke^{kx}$.'
        elif fam == 'chainlog':
            f = sp.log(k * x + abs(b)) if r.random() < 0.5 else sp.log(x ** 2 + k)
            inner = f.args[0]; why = 'Chain rule: $\\frac{d}{dx}\\ln u = \\frac{u\'}{u}$ with $u = %s$, $u\' = %s$.' % (L(inner), L(D(inner, x)))
        else:
            f = x ** k * sp.exp(x) if r.random() < 0.5 else x * sp.log(x); why = 'Product rule, with $(e^x)\' = e^x$ and $(\\ln x)\' = \\frac1x$.'
        d = D(f, x)
        q = 'Differentiate $f(x) = %s$.' % L(f)
        return P(1, 'el-' + fam, q, EXPR(d), why + '\n$$f\'(x) = %s$$' % L(d))
    fam = r.choice(['logprop', 'quot', 'eval', 'lnabs', 'expchain'])
    a, b = rnd(r, 2, 5), rnd(r, 1, 5)
    if fam == 'logprop':
        f = sp.log(x ** a * sp.sqrt(x ** 2 + b))
        d = sp.simplify(D(f, x))
        q = 'Differentiate $f(x) = \\ln\\left(x^{%d}\\sqrt{x^2 + %d}\\right)$. (Use log properties first.)' % (a, b)
        sol = 'Split with log rules: $f(x) = %d\\ln x + \\tfrac12\\ln(x^2 + %d)$.\nNow it\'s easy: $$f\'(x) = \\frac{%d}{x} + \\frac12\\cdot\\frac{2x}{x^2 + %d} = \\frac{%d}{x} + \\frac{x}{x^2 + %d}$$' % (a, b, a, b, a, b)
        return P(2, 'el-logprop', q, EXPR(d, show='\\frac{%d}{x} + \\frac{x}{x^2 + %d}' % (a, b)), sol)
    if fam == 'quot':
        f = sp.exp(a * x) / (x ** 2 + b) if r.random() < 0.5 else sp.log(x) / x ** a
        d = sp.simplify(D(f, x))
        q = 'Differentiate $f(x) = %s$.' % L(f)
        sol = 'Quotient rule: $$f\'(x) = %s$$' % L(sp.factor(sp.together(D(f, x))))
        return P(2, 'el-quot', q, EXPR(d, show=L(sp.factor(sp.together(D(f, x))))), sol)
    if fam == 'lnabs':
        f = sp.log(sp.cos(x)) if r.random() < 0.5 else sp.log(sp.sin(x) + 2)
        d = sp.simplify(D(f, x))
        q = 'Differentiate $f(x) = %s$.' % L(f)
        sol = '$\\frac{d}{dx}\\ln u = \\frac{u\'}{u}$ with $u = %s$: $$f\'(x) = \\frac{%s}{%s} = %s$$' % (L(f.args[0]), L(D(f.args[0], x)), L(f.args[0]), L(d))
        return P(2, 'el-lntrig', q, EXPR(d), sol)
    if fam == 'expchain':
        f = sp.exp(sp.sqrt(x)) * a if r.random() < 0.5 else x * sp.exp(-x ** 2)
        d = D(f, x)
        q = 'Differentiate $f(x) = %s$.' % L(f)
        sol = 'Chain rule on the exponential (and product rule if there\'s a factor in front): $$f\'(x) = %s$$' % L(sp.factor(d))
        return P(2, 'el-expchain', q, EXPR(d, show=L(sp.factor(d))), sol)
    x0 = rnd(r, 1, 3)
    f = x ** 2 * sp.log(x) + sp.exp(x - x0); val = D(f, x).subs(x, x0)
    q = 'If $f(x) = %s$, find $f\'(%d)$.' % (L(f), x0)
    sol = '$f\'(x) = 2x\\ln x + x^2\\cdot\\frac1x + e^{x - %d} = 2x\\ln x + x + e^{x - %d}$.\nAt $x = %d$: $%s$.' % (x0, x0, x0, ex(val))
    return P(2, 'el-eval', q, NUM(val), sol)


L_EXPLOG = lesson(
    '$e^x$ is the one function that is its own derivative, and $\\ln x$ has the beautifully simple derivative $\\frac1x$. Together with the chain rule, they handle growth, decay and anything with logs.',
    [('The two rules', '$$\\frac{d}{dx}e^x = e^x \\qquad \\frac{d}{dx}\\ln x = \\frac{1}{x}$$ With the chain rule:\n$$\\frac{d}{dx}e^{u} = e^{u}\\,u\' \\qquad \\frac{d}{dx}\\ln u = \\frac{u\'}{u}$$'),
     ('Worked examples', '- $\\frac{d}{dx}e^{5x} = 5e^{5x}$.\n- $\\frac{d}{dx}e^{x^2} = 2xe^{x^2}$.\n- $\\frac{d}{dx}\\ln(x^2 + 1) = \\frac{2x}{x^2 + 1}$.\n- $\\frac{d}{dx}x\\ln x = \\ln x + x\\cdot\\frac1x = \\ln x + 1$ (product rule).'),
     ('Simplify logs first', 'Log properties turn messy logs into easy sums **before** you differentiate:\n$\\ln\\left(x^3\\sqrt{x + 1}\\right) = 3\\ln x + \\frac12\\ln(x + 1)$, so the derivative is $\\frac3x + \\frac{1}{2(x + 1)}$.\nAlso: $\\frac{d}{dx}\\ln|x| = \\frac1x$ for all $x \\ne 0$.')],
    ['Writing $\\frac{d}{dx}e^{3x} = e^{3x}$ (forgot the chain rule factor 3).', 'Using the power rule on $e^x$ ($xe^{x-1}$ is wrong).', 'Writing $\\frac{d}{dx}\\ln(x^2 + 1) = \\frac{1}{x^2 + 1}$ (forgot the $2x$).'],
    '$(e^u)\' = e^u u\'$.\n$(\\ln u)\' = \\frac{u\'}{u}$.\nUse log rules to simplify before differentiating.')


# ------------------------------------------------------------------ 10 implicit
def implicit_slope(F, p, q):
    Fx, Fy = D(F, x), D(F, y)
    fy = Fy.subs({x: p, y: q})
    if fy == 0:
        return None, Fx, Fy
    return sp.simplify(-Fx.subs({x: p, y: q}) / fy), Fx, Fy


def g_implicit(r, tier):
    p, q0 = rnd(r, -3, 3, (0,)), rnd(r, -3, 3, (0,))
    if tier == 1:
        fam = r.choice(['circle', 'ellipse', 'xy', 'mixed'])
        a, b = rnd(r, 1, 4), rnd(r, 1, 4)
        lhs = {'circle': x ** 2 + y ** 2, 'ellipse': a * x ** 2 + b * y ** 2, 'xy': x * y + a * x, 'mixed': x ** 2 + a * x * y + y ** 2}[fam]
    else:
        fam = r.choice(['cubic', 'x2y', 'exp', 'trig'])
        a, b = rnd(r, 1, 3), rnd(r, 1, 3)
        if fam == 'exp':
            p, q0 = rnd(r, -2, 2, (0,)), 0
        if fam == 'trig':
            p, q0 = 0, rnd(r, -3, 3, (0,))
        lhs = {'cubic': x ** 3 + y ** 3 - a * x * y, 'x2y': x ** 2 * y + b * y ** 3, 'exp': sp.exp(y) + a * x * y + x ** 2, 'trig': sp.sin(x * y) + y ** 2 + a * x}[fam]
    C = lhs.subs({x: p, y: q0})
    F = lhs - C
    m, Fx, Fy = implicit_slope(F, p, q0)
    if m is None:
        return None
    # cross-check with sympy idiff
    assert sp.simplify(sp.idiff(F, y, x).subs({x: p, y: q0}) - m) == 0
    eq = '%s = %s' % (L(lhs), L(C))
    dlhs_terms = []
    q = 'Find $\\dfrac{dy}{dx}$ at the point $(%d, %d)$ on the curve $%s$.' % (p, q0, eq)
    sol = ('Differentiate both sides with respect to $x$, treating $y$ as a function of $x$ (so every $y$-term picks up a factor $\\frac{dy}{dx}$ by the chain rule):\n'
           '$$%s + \\left(%s\\right)\\frac{dy}{dx} = 0$$\n'
           'Solve: $\\frac{dy}{dx} = -\\frac{%s}{%s}$.\n'
           'Plug in $x = %d$, $y = %d$: $$\\frac{dy}{dx} = -\\frac{%s}{%s} = %s$$') % (L(Fx), L(Fy), L(Fx), L(Fy), p, q0, L(Fx.subs({x: p, y: q0})), L(Fy.subs({x: p, y: q0})), ex(m))
    return P(tier, 'imp-' + fam, q, NUM(m), sol)


L_IMPLICIT = lesson(
    'Some curves, like $x^2 + y^2 = 25$, aren\'t written as $y = f(x)$. Implicit differentiation finds $\\frac{dy}{dx}$ anyway: differentiate both sides and solve for $\\frac{dy}{dx}$.',
    [('The key idea', 'Treat $y$ as an unknown function of $x$. When you differentiate a $y$-term, use the chain rule, which tacks on a $\\frac{dy}{dx}$:\n- $\\frac{d}{dx}y^2 = 2y\\frac{dy}{dx}$\n- $\\frac{d}{dx}\\sin y = \\cos y\\,\\frac{dy}{dx}$\n- $\\frac{d}{dx}(xy) = y + x\\frac{dy}{dx}$ (product rule!)'),
     ('The steps', '1. Differentiate both sides with respect to $x$.\n2. Move all $\\frac{dy}{dx}$ terms to one side, everything else to the other.\n3. Factor out $\\frac{dy}{dx}$ and divide.\n4. To get a number, plug in the point\'s $x$ and $y$.'),
     ('Worked example', 'Find the slope of $x^2 + xy + y^2 = 7$ at $(1, 2)$.\nDifferentiate: $2x + y + x\\frac{dy}{dx} + 2y\\frac{dy}{dx} = 0$.\nSolve: $\\frac{dy}{dx} = -\\frac{2x + y}{x + 2y}$.\nAt $(1, 2)$: $-\\frac{2 + 2}{1 + 4} = -\\frac45$.\nShortcut you may see: if the curve is $F(x, y) = 0$, then $\\frac{dy}{dx} = -\\frac{F_x}{F_y}$ (partial derivatives), which is the same computation.')],
    ['Forgetting the $\\frac{dy}{dx}$ on $y$-terms.', 'Treating $xy$ as if only $y$ gets differentiated (it needs the product rule).', 'Forgetting that the derivative of the constant on the right side is $0$.'],
    'Differentiate both sides in $x$.\nEvery $y$-term gets a $\\frac{dy}{dx}$.\nCollect, factor, solve, then plug in the point.')


# ------------------------------------------------------------------ 11 higher-order
def g_higher(r, tier):
    if tier == 1:
        fam = r.choice(['poly', 'exp', 'trig', 'rootish'])
        a, b, k = rnd(r, -5, 5, (0,)), rnd(r, -6, 6, (0,)), rnd(r, 2, 5)
        if fam == 'poly':
            f = a * x ** 4 + b * x ** 3 + rnd(r, -9, 9) * x
        elif fam == 'exp':
            f = a * sp.exp(k * x)
        elif fam == 'trig':
            f = a * sp.sin(k * x) + b * x ** 2
        else:
            f = a * sp.sqrt(x) + b / x
        d1, d2 = sp.expand(D(f, x)), sp.expand(D(f, x, 2))
        q = 'Find $f\'\'(x)$ for $f(x) = %s$.' % L(f)
        sol = 'Differentiate twice.\n$f\'(x) = %s$\n$f\'\'(x) = %s$' % (L(d1), L(d2))
        return P(1, 'hi-' + fam, q, EXPR(d2), sol)
    fam = r.choice(['nth', 'motion', 'eval2', 'third'])
    if fam == 'nth':
        k = rnd(r, 2, 3); n = rnd(r, 4, 8)
        g = r.choice([sp.exp(k * x), sp.sin(k * x), sp.cos(k * x)])
        val = D(g, x, n).subs(x, 0)
        q = 'Let $f(x) = %s$. Find $f^{(%d)}(0)$, the $%d$th derivative at $0$.' % (L(g), n, n)
        if g.func == sp.exp:
            sol = 'Each derivative multiplies by $%d$: $f^{(n)}(x) = %d^n e^{%dx}$. So $f^{(%d)}(0) = %d^{%d} = %d$.' % (k, k, k, n, k, n, val)
        else:
            sol = 'Trig derivatives cycle every 4 steps, and each one brings out a factor of $%d$. $$f^{(%d)}(x) = %s$$ At $x = 0$: $%s$.' % (k, n, L(D(g, x, n)), L(val))
        return P(2, 'hi-nth', q, NUM(val), sol)
    if fam == 'motion':
        a, b, c = rnd(r, 1, 3), rnd(r, -9, 9), rnd(r, -9, 9)
        t0 = rnd(r, 1, 5)
        s = a * x ** 3 + b * x ** 2 + c * x
        acc = D(s, x, 2).subs(x, t0)
        s_t = L(s).replace('x', 't')
        q = 'A particle moves along a line with position $s(t) = %s$ meters after $t$ seconds. Find its acceleration (in m/s$^2$) at $t = %d$.' % (s_t, t0)
        sol = 'Velocity is the first derivative and acceleration is the second.\n$v(t) = s\'(t) = %s$\n$a(t) = v\'(t) = %s$\n$a(%d) = %s$ m/s$^2$.' % (L(D(s, x)).replace('x', 't'), L(D(s, x, 2)).replace('x', 't'), t0, L(acc))
        return P(2, 'hi-motion', q, NUM(acc), sol)
    if fam == 'third':
        f = x ** 2 * sp.log(x) if r.random() < 0.5 else x * sp.exp(rnd(r, 1, 3) * x)
        d3 = sp.simplify(D(f, x, 3))
        q = 'Find $f\'\'\'(x)$ for $f(x) = %s$.' % L(f)
        sol = '$f\'(x) = %s$\n$f\'\'(x) = %s$\n$f\'\'\'(x) = %s$' % (L(sp.expand(D(f, x))), L(sp.expand(D(f, x, 2))), L(sp.expand(d3)))
        return P(2, 'hi-third', q, EXPR(d3, show=L(sp.expand(d3))), sol)
    x0 = rnd(r, 1, 3)
    f = r.choice([x * sp.exp(x), sp.log(x ** 2 + 1), x ** 3 / (x + 1), sp.sqrt(x ** 2 + 3)])
    val = sp.simplify(D(f, x, 2).subs(x, x0))
    q = 'If $f(x) = %s$, find $f\'\'(%d)$.' % (L(f), x0)
    sol = '$f\'(x) = %s$\n$f\'\'(x) = %s$\nAt $x = %d$: $f\'\'(%d) = %s$.' % (L(sp.simplify(D(f, x))), L(sp.simplify(D(f, x, 2))), x0, x0, ex(val))
    return P(2, 'hi-eval', q, NUM(val), sol)


L_HIGHER = lesson(
    'The derivative of the derivative is the **second derivative**, $f\'\'$. It measures how the slope itself is changing: concavity for graphs, acceleration for motion.',
    [('Notation and computing', 'Just differentiate again: $f\'\'(x) = \\frac{d}{dx}f\'(x)$, also written $\\frac{d^2y}{dx^2}$. Third derivative: $f\'\'\'$ or $f^{(3)}$, and so on.\nExample: $f(x) = x^4 - 3x^2$. $f\'(x) = 4x^3 - 6x$, $f\'\'(x) = 12x^2 - 6$, $f\'\'\'(x) = 24x$.'),
     ('Motion', 'If $s(t)$ is position, then $v(t) = s\'(t)$ is velocity and $a(t) = s\'\'(t)$ is acceleration.\nExample: $s(t) = t^3 - 6t^2$. $v = 3t^2 - 12t$, $a = 6t - 12$. At $t = 3$: $a = 6$ m/s$^2$.'),
     ('Patterns for the n-th derivative', '- $e^{kx}$: each derivative multiplies by $k$, so $\\frac{d^n}{dx^n}e^{kx} = k^n e^{kx}$.\n- $\\sin x$ cycles: $\\sin \\to \\cos \\to -\\sin \\to -\\cos \\to \\sin$, every 4 steps. With $\\sin(kx)$, each step also brings out a $k$.\n- A polynomial of degree $n$ has $(n + 1)$-th derivative $0$.')],
    ['Plugging a number in before taking the second derivative.', 'Losing track of the chain-rule factor on each round, like with $e^{3x}$.', 'Mixing up velocity and acceleration.'],
    '$f\'\'$ = derivative of $f\'$.\nPosition $\\to$ velocity $\\to$ acceleration.\n$e^{kx}$: $k^n e^{kx}$. Trig: cycles every 4.')


# ------------------------------------------------------------------ 12 tangent and normal lines
def g_tangent(r, tier):
    if tier == 1:
        fam = r.choice(['tan-poly', 'tan-poly', 'normal', 'tan-other'])
        x0 = rnd(r, -2, 3)
        if fam == 'tan-other':
            x0 = r.choice([0, 1])
            f = r.choice([sp.exp(x) * rnd(r, 1, 3), sp.sqrt(x + 3) if x0 == 1 else sp.exp(2 * x), sp.sin(x) + x])
        else:
            f = rnd(r, -2, 3, (0,)) * x ** 2 + rnd(r, -5, 5) * x + rnd(r, -5, 5)
        y0, m = f.subs(x, x0), D(f, x).subs(x, x0)
        if fam == 'normal':
            if m == 0:
                return None
            mn = -1 / m; line = sp.expand(y0 + mn * (x - x0))
            q = 'Find the equation of the **normal** line to $y = %s$ at $x = %d$. Give it as $y = \\dots$' % (L(f), x0)
            sol = 'Point: $(%d, %s)$. Tangent slope: $y\' = %s$, so $m = %s$ at $x = %d$.\nThe normal line is perpendicular to the tangent, so its slope is $-\\frac{1}{m} = %s$.\n$$y = %s \\quad\\Rightarrow\\quad y = %s$$' % (x0, L(y0), L(D(f, x)), L(m), x0, L(mn), pslope(y0, mn, x0), L(line))
            return P(1, 'tl-normal', q, EXPR(line, show='y = ' + L(line)), sol)
        line = sp.expand(y0 + m * (x - x0))
        q = 'Find the equation of the tangent line to $y = %s$ at $x = %d$. Give it as $y = \\dots$' % (L(f), x0)
        sol = 'Point: $y(%d) = %s$. Slope: $y\' = %s$, so $m = %s$.\nPoint-slope form: $$y = %s \\quad\\Rightarrow\\quad y = %s$$' % (x0, L(y0), L(D(f, x)), L(m), pslope(y0, m, x0), L(line))
        return P(1, 'tl-tangent', q, EXPR(line, show='y = ' + L(line)), sol)
    fam = r.choice(['horiz', 'parallel', 'through', 'tan-hard'])
    if fam == 'horiz':
        r1, r2 = sorted(r.sample(range(-4, 5), 2))
        a = r.choice([1, 2, 3])
        f = a * (x ** 3 / 3 - (r1 + r2) * x ** 2 / 2 + r1 * r2 * x) + rnd(r, -5, 5)
        crit = sorted(sp.solve(D(f, x), x))
        assert crit == [r1, r2]
        which = r.choice(['larger', 'smaller'])
        val = r2 if which == 'larger' else r1
        q = 'The curve $y = %s$ has two horizontal tangent lines. Find the %s $x$-value where the tangent is horizontal.' % (L(f), which)
        sol = 'Horizontal tangent means slope $0$: $y\' = %s = 0$. Factor: $%s(%s)(%s) = 0$, so $x = %d$ or $x = %d$. The %s is $%d$.' % (L(sp.expand(D(f, x))), '' if a == 1 else a, L(x - r1), L(x - r2), r1, r2, which, val)
        return P(2, 'tl-horiz', q, NUM(val), sol)
    if fam == 'parallel':
        a, b = rnd(r, 1, 3), rnd(r, -5, 5); m = rnd(r, -6, 6)
        f = a * x ** 2 + b * x
        xs = sp.solve(sp.Eq(D(f, x), m), x)[0]
        line = sp.expand(f.subs(x, xs) + m * (x - xs))
        q = 'Find the tangent line to $y = %s$ that is parallel to the line $y = %dx + 7$. Give it as $y = \\dots$' % (L(f), m)
        sol = 'Parallel means the same slope, $%d$. Solve $y\' = %s = %d$: $x = %s$.\nThen $y = %s$. Tangent line: $$y = %s = %s$$' % (m, L(D(f, x)), m, L(xs), L(f.subs(x, xs)), pslope(f.subs(x, xs), m, xs), L(line))
        return P(2, 'tl-parallel', q, EXPR(line, show='y = ' + L(line)), sol)
    if fam == 'through':
        c = rnd(r, 1, 9)
        f = x ** 2 + c
        q = 'Find the slope of the positive-slope tangent line to $y = x^2 + %d$ that passes through the origin.' % c
        # tangent at a: y = a^2 + c + 2a(x - a); through origin: 0 = a^2 + c - 2a^2 -> a^2 = c
        a = sp.sqrt(c); m = 2 * a
        sol = 'Tangent at $x = a$: $y = (a^2 + %d) + 2a(x - a)$. For it to pass through $(0, 0)$: $0 = a^2 + %d - 2a^2$, so $a^2 = %d$ and $a = \\pm%s$.\nThe positive slope is $2a = %s$.' % (c, c, c, L(a), ex(m))
        return P(2, 'tl-through', q, NUM(m), sol)
    x0 = r.choice([0, 1])
    f = r.choice([x * sp.exp(x), sp.log(x + 1) * 2, (x + 1) / (x + 2), sp.sqrt(x ** 2 + 8) if x0 == 1 else sp.cos(x) + 2 * x])
    y0, m = f.subs(x, x0), sp.simplify(D(f, x).subs(x, x0))
    line = sp.expand(y0 + m * (x - x0))
    q = 'Find the equation of the tangent line to $y = %s$ at $x = %d$. Give it as $y = \\dots$' % (L(f), x0)
    sol = 'Point: $(%d, %s)$. Derivative: $y\' = %s$, so $m = %s$.\n$$y = %s = %s$$' % (x0, L(y0), L(sp.simplify(D(f, x))), L(m), pslope(y0, m, x0), L(line))
    return P(2, 'tl-tangent2', q, EXPR(line, show='y = ' + L(line)), sol)


L_TANGENT = lesson(
    'The tangent line at a point is the line that just touches the curve there and has the same slope. The derivative gives you that slope, so finding tangent lines is just derivative + point-slope form.',
    [('The recipe', '1. Find the point: $y_0 = f(x_0)$.\n2. Find the slope: $m = f\'(x_0)$.\n3. Point-slope form: $y - y_0 = m(x - x_0)$, then solve for $y$.'),
     ('Worked example', 'Tangent to $y = x^2 - 3x$ at $x = 4$.\n- Point: $16 - 12 = 4$, so $(4, 4)$.\n- Slope: $y\' = 2x - 3 = 5$.\n- Line: $y = 4 + 5(x - 4) = 5x - 16$.' + GRAPH((-1, 6), (-4, 10), curves=[(x ** 2 - 3 * x, -1, 6), (5 * x - 16, 1, 6)], dots=[(4, 4)], alt='y = x^2 - 3x and its tangent line at x = 4')),
     ('Normal lines', 'The **normal** line is perpendicular to the tangent. Its slope is the negative reciprocal, $-\\frac{1}{m}$. In the example: normal slope $-\\frac15$, so $y = 4 - \\frac15(x - 4)$.'),
     ('Working backward', '- **Horizontal** tangents: solve $f\'(x) = 0$.\n- Tangent **parallel** to a given line: solve $f\'(x) =$ that line\'s slope.\n- Tangent **through a point** not on the curve: write the tangent at a general $x = a$, plug in the point, solve for $a$.')],
    ['Using $f\'(x)$ (a function) as the slope instead of the number $f\'(x_0)$.', 'Forgetting to find $y_0$, or using $f\'(x_0)$ as the $y$-value.', 'Using $m$ instead of $-1/m$ for the normal line.'],
    'Point $(x_0, f(x_0))$, slope $f\'(x_0)$.\n$y = f(x_0) + f\'(x_0)(x - x_0)$.\nNormal slope: $-1/f\'(x_0)$.')


# ------------------------------------------------------------------ 13 tables and graphs
def g_tables(r, tier):
    if tier == 1 and r.random() < 0.5:
        # graph slope
        xs = [-4, -2, 0, 2, 4]
        ys = [rnd(r, -4, 4) for _ in xs]
        pts = list(zip(xs, ys))
        i = rnd(r, 0, 3)
        x0 = r.choice([xs[i] + 1, xs[i] + sp.Rational(1, 2)])
        m = sp.Rational(ys[i + 1] - ys[i], xs[i + 1] - xs[i])
        g = GRAPH((-5, 5), (-5, 5), curves=[pts], dots=pts, alt='Piecewise linear graph of f')
        q = 'The graph of $f$ is made of line segments (corners at the dots).' + g + 'Find $f\'(%s)$.' % L(x0)
        sol = 'At $x = %s$ the graph is the segment from $(%d, %d)$ to $(%d, %d)$. The derivative there is that segment\'s slope: $$\\frac{%d - (%d)}{%d - (%d)} = %s$$' % (L(x0), xs[i], ys[i], xs[i + 1], ys[i + 1], ys[i + 1], ys[i], xs[i + 1], xs[i], L(m))
        return P(1, 'tg-graph', q, NUM(m), sol)
    xs = [1, 2, 3, 4]
    F = {k: rnd(r, 1, 4) for k in xs}; Fp = {k: rnd(r, -4, 5) for k in xs}
    G = {k: rnd(r, 1, 4) for k in xs}; Gp = {k: rnd(r, -4, 5) for k in xs}
    tbl = '| $x$ | ' + ' | '.join('$%d$' % k for k in xs) + ' |\n|---|---|---|---|---|\n' + '\n'.join('| $%s$ | ' % nm + ' | '.join('$%d$' % d[k] for k in xs) + ' |' for nm, d in [('f(x)', F), ("f'(x)", Fp), ('g(x)', G), ("g'(x)", Gp)])
    a = r.choice(xs)
    if tier == 1:
        kind = r.choice(['sum', 'prod', 'const'])
        if kind == 'sum':
            c = rnd(r, 2, 5); val = Fp[a] - c * Gp[a]
            q = 'Use the table to find $h\'(%d)$ for $h(x) = f(x) - %d\\,g(x)$.\n%s' % (a, c, tbl)
            sol = '$h\'(x) = f\'(x) - %d\\,g\'(x)$, so $h\'(%d) = %d - %d(%d) = %d$.' % (c, a, Fp[a], c, Gp[a], val)
        elif kind == 'prod':
            val = Fp[a] * G[a] + F[a] * Gp[a]
            q = 'Use the table to find $h\'(%d)$ for $h(x) = f(x)\\,g(x)$.\n%s' % (a, tbl)
            sol = 'Product rule: $h\'(%d) = f\'(%d)g(%d) + f(%d)g\'(%d) = (%d)(%d) + (%d)(%d) = %d$.' % (a, a, a, a, a, Fp[a], G[a], F[a], Gp[a], val)
        else:
            val = 2 * a * F[a] + a * a * Fp[a]
            q = 'Use the table to find $h\'(%d)$ for $h(x) = x^2 f(x)$.\n%s' % (a, tbl)
            sol = 'Product rule: $h\'(x) = 2x\\,f(x) + x^2 f\'(x)$, so $h\'(%d) = 2(%d)(%d) + %d(%d) = %d$.' % (a, a, F[a], a * a, Fp[a], val)
        return P(1, 'tg-table', q, NUM(val), sol)
    kind = r.choice(['fog', 'gof', 'quot', 'sq', 'inv'])
    if kind == 'fog':
        val = Fp[G[a]] * Gp[a]
        q = 'Use the table to find $h\'(%d)$ for $h(x) = f(g(x))$.\n%s' % (a, tbl)
        sol = 'Chain rule: $h\'(%d) = f\'(g(%d))\\,g\'(%d)$. From the table $g(%d) = %d$, so this is $f\'(%d)\\,g\'(%d) = (%d)(%d) = %d$.' % (a, a, a, a, G[a], G[a], a, Fp[G[a]], Gp[a], val)
    elif kind == 'gof':
        val = Gp[F[a]] * Fp[a]
        q = 'Use the table to find $h\'(%d)$ for $h(x) = g(f(x))$.\n%s' % (a, tbl)
        sol = 'Chain rule: $h\'(%d) = g\'(f(%d))\\,f\'(%d)$. $f(%d) = %d$, so this is $g\'(%d)\\,f\'(%d) = (%d)(%d) = %d$.' % (a, a, a, a, F[a], F[a], a, Gp[F[a]], Fp[a], val)
    elif kind == 'quot':
        val = sp.Rational(Fp[a] * G[a] - F[a] * Gp[a], G[a] ** 2)
        q = 'Use the table to find $h\'(%d)$ for $h(x) = \\dfrac{f(x)}{g(x)}$.\n%s' % (a, tbl)
        sol = 'Quotient rule: $$h\'(%d) = \\frac{f\'(%d)g(%d) - f(%d)g\'(%d)}{g(%d)^2} = \\frac{(%d)(%d) - (%d)(%d)}{%d^2} = %s$$' % (a, a, a, a, a, a, Fp[a], G[a], F[a], Gp[a], G[a], L(val))
    elif kind == 'sq':
        val = 2 * F[a] * Fp[a] * 1 + 0
        q = 'Use the table to find $h\'(%d)$ for $h(x) = \\left[f(x)\\right]^2$.\n%s' % (a, tbl)
        sol = 'Chain rule: $h\'(x) = 2f(x)\\,f\'(x)$, so $h\'(%d) = 2(%d)(%d) = %d$.' % (a, F[a], Fp[a], val)
    else:
        if F[a] <= 0:
            return None
        val = sp.Rational(Fp[a], 2) / sp.sqrt(F[a])
        q = 'Use the table to find $h\'(%d)$ for $h(x) = \\sqrt{f(x)}$.\n%s' % (a, tbl)
        sol = 'Chain rule: $h\'(x) = \\frac{f\'(x)}{2\\sqrt{f(x)}}$, so $h\'(%d) = \\frac{%d}{2\\sqrt{%d}} = %s$.' % (a, Fp[a], F[a], ex(val))
    return P(2, 'tg-' + kind, q, NUM(val), sol)


L_TABLES = lesson(
    'You don\'t always get a formula. Often you get a table of values of $f$ and $f\'$, or just a graph. The derivative rules still work: you plug in numbers instead of expressions.',
    [('From a graph', 'The derivative at a point is the slope of the graph there. For a graph made of straight segments, $f\'(x)$ is just the slope of the segment you\'re on (rise over run). At a corner, $f\'$ doesn\'t exist.'),
     ('From a table', 'Write the rule in general, then substitute the table values at the right $x$.\n| $x$ | $1$ | $2$ | $3$ |\n|---|---|---|---|\n| $f(x)$ | $3$ | $1$ | $2$ |\n| $f\'(x)$ | $-1$ | $4$ | $2$ |\n| $g(x)$ | $2$ | $3$ | $1$ |\n| $g\'(x)$ | $5$ | $-2$ | $3$ |\n- $(fg)\'(1) = f\'(1)g(1) + f(1)g\'(1) = (-1)(2) + (3)(5) = 13$.\n- $(f\\circ g)\'(1) = f\'(g(1))\\,g\'(1) = f\'(2)\\cdot 5 = 4\\cdot 5 = 20$.'),
     ('The composition trap', 'For $f(g(a))$, $f\'$ is evaluated at $g(a)$, **not** at $a$. Look up $g(a)$ first, then find $f\'$ at that new input.')],
    ['Evaluating $f\'$ at $a$ instead of at $g(a)$ in a chain rule problem.', 'Using $f(a)$ where $f\'(a)$ is needed, or reading the wrong row.', 'Reading the slope of the wrong segment on a graph.'],
    'Write the rule, then plug in table values.\nChain rule: $f\'(g(a))\\,g\'(a)$, look up $g(a)$ first.\nGraphs: derivative = slope.')


# ------------------------------------------------------------------ 14 linear approximation
def g_linapprox(r, tier):
    if tier == 1:
        fam = r.choice(['sqrt', 'cbrt', 'pow', 'recip'])
        if fam == 'sqrt':
            a = r.choice([4, 9, 16, 25, 36, 49, 64, 81, 100]); dx = r.choice([sp.Rational(1, 10), sp.Rational(-1, 10), sp.Rational(2, 10), sp.Rational(-2, 10), sp.Rational(3, 10)])
            f = sp.sqrt(x); ftxt = '\\sqrt{%s}' % num_str(float(a + dx), 2)
        elif fam == 'cbrt':
            a = r.choice([8, 27, 64, 125]); dx = r.choice([sp.Rational(1, 10), sp.Rational(-1, 10), sp.Rational(1, 2), sp.Rational(-1, 2)])
            f = sp.cbrt(x); ftxt = '\\sqrt[3]{%s}' % num_str(float(a + dx), 2)
        elif fam == 'pow':
            a = 1; dx = r.choice([sp.Rational(1, 100), sp.Rational(2, 100), sp.Rational(-1, 100), sp.Rational(3, 100)]); n = rnd(r, 3, 10)
            f = x ** n; ftxt = '(%s)^{%d}' % (num_str(float(a + dx), 2), n)
        else:
            a = r.choice([2, 4, 5, 10]); dx = r.choice([sp.Rational(1, 10), sp.Rational(-1, 10), sp.Rational(1, 100)])
            f = 1 / x; ftxt = '\\frac{1}{%s}' % num_str(float(a + dx), 2)
        fa, fpa = f.subs(x, a), D(f, x).subs(x, a)
        Lval = fa + fpa * dx; true = f.subs(x, a + dx)
        tol = max(1e-6, min(abs(float(Lval)) * 1e-4, abs(float(Lval - true)) / 2))
        q = 'Use a linear approximation (tangent line) to estimate $%s$.' % ftxt
        sol = 'Use $f(x) = %s$ near the easy point $a = %d$, so $\\Delta x = %s$.\n$f(%d) = %s$ and $f\'(x) = %s$, so $f\'(%d) = %s$.\n$$L(x) = f(a) + f\'(a)(x - a) = %s %s %s\\cdot %s = %s$$ (The true value is about $%s$, so the estimate is very close.)' % (
            L(f), a, L(dx), a, L(fa), L(D(f, x)), a, L(fpa), L(fa), '-' if fpa * dx < 0 else '+', L(abs(fpa)) if not fpa.is_Add else L(fpa), L(abs(dx)), ex(Lval, 5), num_str(float(true), 6))
        return P(1, 'lin-' + fam, q, NUM(Lval, tol=tol, show='$' + ex(Lval, 5) + '$'), sol)
    fam = r.choice(['sphere', 'cube', 'linfunc', 'trig'])
    if fam in ('sphere', 'cube'):
        rr = rnd(r, 2, 12); dr = r.choice([sp.Rational(1, 10), sp.Rational(1, 20), sp.Rational(1, 100), sp.Rational(2, 10)])
        if fam == 'sphere':
            V = sp.Rational(4, 3) * sp.pi * x ** 3; what = 'the radius of a sphere is measured as $%d$ cm with a possible error of $\\pm %s$ cm. Use differentials to estimate the maximum error in the computed volume (in cm$^3$).' % (rr, num_str(float(dr), 2))
            nm = 'V = \\frac43\\pi r^3'; dV = '4\\pi r^2\\,dr'
        else:
            V = x ** 3; what = 'the side of a cube is measured as $%d$ cm with a possible error of $\\pm %s$ cm. Use differentials to estimate the maximum error in the computed volume (in cm$^3$).' % (rr, num_str(float(dr), 2))
            nm = 'V = s^3'; dV = '3s^2\\,ds'
        val = D(V, x).subs(x, rr) * dr
        q = 'Suppose ' + what
        sub = ('4\\pi(%d)^2(%s)' if fam == 'sphere' else '3(%d)^2(%s)') % (rr, num_str(float(dr), 2))
        sol = '$%s$, so $dV = %s$. With the measured value $%d$ and error $%s$: $$dV = %s = %s \\approx %s \\text{ cm}^3$$' % (nm, dV, rr, num_str(float(dr), 2), sub, L(val), num_str(float(val), 3))
        return P(2, 'lin-error', q, NUM(val, tol=abs(float(val)) * 2e-3), sol)
    if fam == 'linfunc':
        a = r.choice([1, 2, 3]); f = sp.log(x) if r.random() < 0.5 else sp.exp(x - a) * x
        fa, fpa = f.subs(x, a), D(f, x).subs(x, a)
        line = sp.expand(fa + fpa * (x - a))
        q = 'Find the linearization $L(x)$ of $f(x) = %s$ at $a = %d$. Give it as $L(x) = \\dots$' % (L(f), a)
        sol = '$L(x) = f(a) + f\'(a)(x - a)$. $f(%d) = %s$, $f\'(x) = %s$, $f\'(%d) = %s$.\n$$L(x) = %s = %s$$' % (a, L(fa), L(D(f, x)), a, L(fpa), pslope(fa, fpa, a), L(line))
        return P(2, 'lin-func', q, EXPR(line, show='L(x) = ' + L(line)), sol)
    deg = r.choice([1, 2, 3, 4]); fn = r.choice(['sin', 'cos', 'tan'])
    f = {'sin': sp.sin, 'cos': sp.cos, 'tan': sp.tan}[fn](x)
    a = r.choice([0, sp.pi / 6, sp.pi / 4]) if fn != 'tan' else r.choice([0, sp.pi / 4])
    dx = sp.pi / 180 * deg
    fa, fpa = f.subs(x, a), D(f, x).subs(x, a)
    Lval = fa + fpa * dx; true = f.subs(x, a + dx)
    tol = max(1e-6, min(abs(float(Lval)) * 1e-4, abs(float(Lval - true)) / 2)) if Lval != true else 1e-5
    adeg = {0: 0, sp.pi / 6: 30, sp.pi / 4: 45}[a]
    q = 'Use a linear approximation to estimate $\\%s(%d^\\circ)$. (Work in radians: $1^\\circ = \\frac{\\pi}{180}$.)' % (fn, adeg + deg)
    sol = 'Base point $a = %s$ (that\'s $%d^\\circ$), and $\\Delta x = %d^\\circ = %s$ radians.\n$f(a) = %s$, $f\'(a) = %s$.\n$$L = %s + \\left(%s\\right)\\cdot %s \\approx %s$$ (True value $\\approx %s$.)' % (L(a), adeg, deg, L(dx), L(fa), L(fpa), L(fa), L(fpa), L(dx), num_str(float(Lval), 5), num_str(float(true), 5))
    return P(2, 'lin-trig', q, NUM(Lval, tol=tol, show='$' + num_str(float(Lval), 5) + '$'), sol)


L_LINAPPROX = lesson(
    'Zoom in on a smooth curve and it looks like its tangent line. Linear approximation uses that tangent line to estimate values that are hard to compute by hand.',
    [('The linearization', 'Near $x = a$, $$f(x) \\approx L(x) = f(a) + f\'(a)(x - a)$$ This is just the tangent line at $a$. Pick $a$ close to where you want the value and where $f(a)$ and $f\'(a)$ are easy.'),
     ('Worked example', 'Estimate $\\sqrt{26}$.\n- Use $f(x) = \\sqrt x$ and the nearby perfect square $a = 25$.\n- $f(25) = 5$, $f\'(x) = \\frac{1}{2\\sqrt x}$, so $f\'(25) = \\frac{1}{10}$.\n- $L(26) = 5 + \\frac{1}{10}(26 - 25) = 5.1$.\nThe true value is $5.0990\\dots$, very close. (The tangent line lies above $\\sqrt x$, which is concave down, so this slightly overestimates.)'),
     ('Differentials', 'Same idea in different notation: $dy = f\'(x)\\,dx$. If $x$ changes by a small $dx$, then $y$ changes by about $dy$.\nError estimates: a sphere\'s radius is $10$ cm $\\pm 0.1$. $V = \\frac43\\pi r^3$, so $dV = 4\\pi r^2\\,dr = 4\\pi(100)(0.1) = 40\\pi \\approx 125.7$ cm$^3$ of possible error in the volume.'),
     ('Angles', 'For trig, the change must be in **radians**: $1^\\circ = \\frac{\\pi}{180}$. To estimate $\\sin 31^\\circ$, use $a = \\frac\\pi6$ and $\\Delta x = \\frac{\\pi}{180}$.')],
    ['Choosing an $a$ where $f(a)$ isn\'t easy to compute.', 'Using degrees for $\\Delta x$ in a trig approximation.', 'Using the exact calculator value instead of the linear estimate when asked to approximate.'],
    '$f(x) \\approx f(a) + f\'(a)(x - a)$.\n$dy = f\'(x)\\,dx$.\nPick an easy nearby $a$. Trig: radians.')


SKILLS = {
    'derivative-as-a-limit-of-difference-quotients': (L_DEF, g_def),
    'differentiability-vs-continuity': (L_DIFFCONT, g_diffcont),
    'power-rule': (L_POWER, g_power),
    'sum-and-constant-multiple-rules': (L_SUM, g_sum),
    'product-rule': (L_PRODUCT, g_product),
    'quotient-rule': (L_QUOTIENT, g_quotient),
    'chain-rule': (L_CHAIN, g_chain),
    'derivatives-of-trig-functions': (L_TRIGD, g_trigd),
    'derivatives-of-exponential-and-log-functions': (L_EXPLOG, g_explog),
    'implicit-differentiation': (L_IMPLICIT, g_implicit),
    'higher-order-derivatives': (L_HIGHER, g_higher),
    'tangent-and-normal-lines': (L_TANGENT, g_tangent),
    'derivatives-from-tables-and-graphs': (L_TABLES, g_tables),
    'linear-approximation-and-differentials': (L_LINAPPROX, g_linapprox),
}
