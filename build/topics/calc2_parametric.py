"""Calculus 2 · Calculus of parametric & polar curves."""
import sympy as sp
from framework import *

TOPIC = 'parametric-polar-calc'
t = sp.Symbol('t', real=True)
th = sp.Symbol('theta', real=True)
pi = sp.pi
SAMPLE = [sp.Rational(3, 10), sp.Rational(7, 10), sp.Rational(11, 10)]


def pretty(v):
    """Turn a numerical result back into a closed form when one is obvious."""
    v = sp.sympify(v)
    if not isinstance(v, sp.Float):
        return v
    for consts in ([], [sp.pi], [sp.sqrt(2)], [sp.sqrt(3)], [sp.sqrt(5)], [sp.E]):
        c = sp.nsimplify(v, consts, tolerance=1e-12)
        if abs(float(c) - float(v)) < 1e-10 * (1 + abs(float(v))) and len(L(c)) < 30:
            return c
    return v


def sq(v):
    v = sp.sympify(v)
    if (v.is_Integer and v >= 0) or v.is_Symbol:
        return L(v) + '^2'
    return r'\left(%s\right)^2' % L(v)


def ex(v, d=4):
    v = pretty(v)
    if isinstance(v, sp.Float):
        return num_str(float(v), d)
    if v.is_Rational:
        return L(v)
    s = L(v)
    if len(s) > 60:
        return r'\approx ' + num_str(float(v), d)
    return s + r' \approx ' + num_str(float(v), d)


def close(a, b):
    return abs(complex(sp.N(a, 30)) - complex(sp.N(b, 30))) < 1e-9 * (1 + abs(complex(sp.N(b, 30))))


def num_integral(f, var, a, b):
    """High-precision quadrature, split at multiples of pi/4 so |sin| kinks don't hurt accuracy."""
    import mpmath
    mpmath.mp.dps = 30
    fa, fb = float(a), float(b)
    pts = {fa, fb} | {k * math.pi / 4 for k in range(int(fa // (math.pi / 4)) - 1, int(fb // (math.pi / 4)) + 2) if fa < k * math.pi / 4 < fb}
    pts = sorted(pts)
    fine = []
    for i in range(len(pts) - 1):
        fine += [pts[i] + (pts[i + 1] - pts[i]) * j / 4 for j in range(4)]
    fine.append(pts[-1])
    fn = sp.lambdify(var, f, 'mpmath')
    v = mpmath.quad(fn, [mpmath.mpf(sp.N(a, 35)) if p == fa else (mpmath.mpf(sp.N(b, 35)) if p == fb else mpmath.mpf(p)) for p in fine])
    return sp.Float(str(v), 25)


def exact_integral(f, var, a, b):
    """Integrate symbolically and cross-check against numerical quadrature."""
    v = sp.simplify(sp.integrate(f, (var, a, b)))
    assert close(v, num_integral(f, var, a, b)), (f, a, b, v)
    return v


def check_speed(X, Y, speed, var, pts):
    for p in pts:
        s2 = (sp.diff(X, var) ** 2 + sp.diff(Y, var) ** 2).subs(var, p)
        assert close(sp.sqrt(s2), speed.subs(var, p)), (X, Y, speed, p)


def pair(X, Y):
    return '$x = %s$, $y = %s$' % (L(X), L(Y))


def vec(a, b):
    return r'\left\langle %s,\ %s\right\rangle' % (L(a) if not isinstance(a, str) else a, L(b) if not isinstance(b, str) else b)


_NUM = NUM


def NUM(v, **kw):
    v = pretty(v)
    if isinstance(v, sp.Float):
        v = float(v)
    return _NUM(v, **kw)


ANGLES = [pi / 6, pi / 4, pi / 3, 2 * pi / 3, 3 * pi / 4, 5 * pi / 6]


# ------------------------------------------------------------------ 1. dy/dx
def g_dydx(r, tier):
    if tier == 1:
        if r.random() < 0.6:
            a, b, c, d = rnd(r, 1, 3), rnd(r, -4, 4), rnd(r, 1, 3), rnd(r, -5, 5)
            X, Y = a * t ** 2 + b * t, r.choice([c * t ** 3 + d * t, c * t ** 2 + d * t + rnd(r, -3, 3)])
            t0 = rnd(r, -2, 3)
            typ = 'dydx-poly'
        else:
            a, b = rnd(r, 1, 5), rnd(r, 1, 5)
            X, Y = r.choice([(a * sp.cos(t), b * sp.sin(t)), (a * sp.sin(t), b * sp.cos(t)), (a * sp.cos(t), b * sp.sin(t) ** 2)])
            t0 = r.choice(ANGLES)
            typ = 'dydx-trig'
        dx, dy = sp.diff(X, t), sp.diff(Y, t)
        if dx.subs(t, t0) == 0:
            return None
        m = sp.simplify(dy.subs(t, t0) / dx.subs(t, t0))
        assert close(m, sp.limit(sp.diff(Y, t) / sp.diff(X, t), t, t0))
        q = 'A curve is given by %s. Find $\\dfrac{dy}{dx}$ at $t = %s$.' % (pair(X, Y), L(t0))
        sol = ('For a parametric curve, $\\dfrac{dy}{dx} = \\dfrac{dy/dt}{dx/dt}$.\n'
               '$\\dfrac{dx}{dt} = %s$ and $\\dfrac{dy}{dt} = %s$.\n'
               'At $t = %s$: $\\dfrac{dx}{dt} = %s$ and $\\dfrac{dy}{dt} = %s$, so $$\\frac{dy}{dx} = \\frac{%s}{%s} = %s$$') % (
            L(dx), L(dy), L(t0), L(sp.simplify(dx.subs(t, t0))), L(sp.simplify(dy.subs(t, t0))), L(sp.simplify(dy.subs(t, t0))), L(sp.simplify(dx.subs(t, t0))), ex(m))
        return P(1, typ, q, NUM(m), sol)
    kind = r.choice(['point', 'tanline'])
    if kind == 'point':
        p, c, d = rnd(r, 1, 4), rnd(r, 1, 3), rnd(r, -4, 4)
        X, Y = t ** 3 + p * t, c * t ** 2 + d * t
        t0 = rnd(r, -2, 2, (0,))
        x0, y0 = X.subs(t, t0), Y.subs(t, t0)
        sols = [s for s in sp.solve(sp.Eq(X, x0), t) if s.is_real]
        assert sols == [t0]
        dx, dy = sp.diff(X, t), sp.diff(Y, t)
        m = sp.Rational(dy.subs(t, t0), dx.subs(t, t0))
        q = 'A curve is given by %s. Find the slope of the tangent line at the point $(%s, %s)$.' % (pair(X, Y), L(x0), L(y0))
        sol = ('First find the $t$ that gives this point. Solve $%s = %s$: since $\\frac{dx}{dt} = %s > 0$, $x$ is always increasing, so there is exactly one solution, $t = %d$ (check: $y(%d) = %s$).\n'
               'Then $$\\frac{dy}{dx} = \\frac{dy/dt}{dx/dt} = \\frac{%s}{%s}\\Big|_{t=%d} = \\frac{%s}{%s} = %s$$') % (
            L(X), L(x0), L(dx), t0, t0, L(y0), L(dy), L(dx), t0, L(dy.subs(t, t0)), L(dx.subs(t, t0)), L(m))
        return P(2, 'dydx-point', q, NUM(m), sol)
    k = rnd(r, 1, 3)
    X, Y, t0 = r.choice([(sp.exp(t), t * sp.exp(t), 0), (sp.exp(k * t), t ** 2 + k * t, 0), (t + 1 / t, t - 1 / t, k + 1), (sp.sqrt(t), t ** 2 - k * t, sp.Integer(4)),
                         (sp.log(t), t ** 2 + k, sp.Integer(1)), (t * sp.cos(t), t * sp.sin(t), pi / 2), (sp.exp(t) + k, sp.exp(2 * t), sp.log(2)), (k * sp.sec(t), k * sp.tan(t), pi / 4)])
    dx, dy = sp.diff(X, t), sp.diff(Y, t)
    if sp.simplify(dx.subs(t, t0)) == 0:
        return None
    x0, y0 = sp.simplify(X.subs(t, t0)), sp.simplify(Y.subs(t, t0))
    m = sp.simplify(dy.subs(t, t0) / dx.subs(t, t0))
    b = sp.simplify(y0 - m * x0)
    q = 'A curve is given by %s. Find the $y$-intercept of the tangent line at $t = %s$.' % (pair(X, Y), L(t0))
    sol = ('Point: $x(%s) = %s$, $y(%s) = %s$.\n'
           'Slope: $\\dfrac{dx}{dt} = %s$, $\\dfrac{dy}{dt} = %s$, so at $t = %s$, $\\dfrac{dy}{dx} = %s$.\n'
           'Tangent line: $y - %s = %s\\left(x - %s\\right)$. Set $x = 0$: $$y = %s - %s\\cdot %s = %s$$') % (
        L(t0), L(x0), L(t0), L(y0), L(dx), L(dy), L(t0), L(m), L(y0), L(m), L(x0), L(y0), par(m), par(x0), ex(b))
    return P(2, 'dydx-tanline', q, NUM(b), sol)


L_DYDX = lesson(
    'A parametric curve gives $x$ and $y$ separately as functions of a third variable $t$ (think of $t$ as time and $(x(t), y(t))$ as where a moving dot is). You can still find slopes without ever solving for $y$ in terms of $x$.',
    [('The formula', 'By the chain rule, $\\frac{dy}{dt} = \\frac{dy}{dx}\\cdot\\frac{dx}{dt}$. Divide through: $$\\frac{dy}{dx} = \\frac{dy/dt}{dx/dt}\\qquad\\text{(as long as } dx/dt \\ne 0\\text{)}$$\nSo: differentiate each piece with respect to $t$, then divide.'),
     ('Worked example', 'Find the slope of $x = t^2 + 1$, $y = t^3 - 2t$ at $t = 2$.\n1. $\\frac{dx}{dt} = 2t$, $\\frac{dy}{dt} = 3t^2 - 2$.\n2. At $t = 2$: $\\frac{dx}{dt} = 4$ and $\\frac{dy}{dt} = 10$.\n3. $\\frac{dy}{dx} = \\frac{10}{4} = \\frac52$.'),
     ('Given a point instead of t', 'If they hand you a point $(x_0, y_0)$, first find which $t$ lands there by solving $x(t) = x_0$ (and checking $y(t) = y_0$). Then plug that $t$ into the slope formula.'),
     ('Tangent lines', 'Once you have the point $(x_0, y_0)$ and slope $m$, the tangent line is the usual $y - y_0 = m(x - x_0)$. Nothing parametric about that last step.')],
    ['Dividing the wrong way: it\'s $dy/dt$ over $dx/dt$, not the other way around.', 'Plugging the $x$-coordinate in for $t$. The point $(x_0, y_0)$ and the parameter value $t$ are different things.', 'Trying to eliminate $t$ first when you don\'t need to.'],
    '$\\frac{dy}{dx} = \\frac{dy/dt}{dx/dt}$.\nGiven a point, find its $t$ first.\nTangent line: $y - y_0 = m(x - x_0)$.')


# ------------------------------------------------------------------ 2. second derivative
def g_d2(r, tier):
    if tier == 2 and r.random() < 0.45:
        k = rnd(r, 1, 3)
        X, Y = r.choice([(t ** 2 + k, t ** 3 - 3 * k * t), (t ** 2 + k * t, t ** 3), (sp.exp(t), t ** 2), (t ** 3 + k * t, t ** 2 - k), (sp.log(t), t ** 3 + k * t ** 2), (t - sp.sin(t), 1 - sp.cos(t))])
        t0 = r.choice([1, 2, -1, sp.Rational(1, 2), pi / 2, pi]) if X != t - sp.sin(t) else r.choice([pi / 2, pi, 3 * pi / 2, 2 * pi / 3])
        if X == sp.log(t) and not (t0.is_number and t0 > 0):
            return None
        dx = sp.diff(X, t)
        if sp.simplify(dx.subs(t, t0)) == 0:
            return None
        d2 = sp.simplify(sp.diff(sp.diff(Y, t) / dx, t) / dx)
        v = sp.simplify(d2.subs(t, t0))
        if v == 0:
            return None
        opts = ['Concave up', 'Concave down']
        q = 'For the curve %s, is the curve concave up or concave down at $t = %s$?' % (pair(X, Y), L(t0))
        sol = ('Concavity comes from the sign of $\\dfrac{d^2y}{dx^2}$.\n$\\dfrac{dy}{dx} = %s$. Then $$\\frac{d^2y}{dx^2} = \\frac{\\frac{d}{dt}\\left(\\frac{dy}{dx}\\right)}{dx/dt} = %s$$\nAt $t = %s$ this is $%s$, which is %s, so the curve is **%s** there.') % (
            L(sp.simplify(sp.diff(Y, t) / dx)), L(d2), L(t0), ex(v), 'positive' if v > 0 else 'negative', opts[0 if v > 0 else 1].lower())
        return P(2, 'd2-concav', q, CHOICE(opts, 0 if v > 0 else 1), sol)
    if tier == 1:
        if r.random() < 0.6:
            a, b, c = rnd(r, 1, 3), rnd(r, -3, 3), rnd(r, 1, 3)
            X, Y = a * t ** 2 + b * t, r.choice([c * t ** 3, c * t ** 3 - rnd(r, 1, 4) * t, c * t ** 2 + rnd(r, -3, 3) * t])
            t0 = rnd(r, -2, 3)
            typ = 'd2-poly'
        else:
            a, b = rnd(r, 1, 4), rnd(r, 1, 4)
            X, Y = r.choice([(a * sp.cos(t), b * sp.sin(t)), (a * sp.sin(t), b * sp.cos(t))])
            t0 = r.choice(ANGLES)
            typ = 'd2-trig'
    else:
        k = rnd(r, 1, 3)
        X, Y, t0 = r.choice([(sp.exp(t), t * sp.exp(-t), 0), (t ** 3 + k * t, t ** 2, 1), (sp.sqrt(t), t ** 3 - k * t, 1), (t + sp.log(t), t ** 2, 1), (sp.exp(k * t), sp.exp(-t), 0),
                             (t - sp.sin(t), 1 - sp.cos(t), pi / 2), (sp.sec(t), sp.tan(t), pi / 4), (t ** 2 + 1, t * sp.exp(t), 1), (sp.cos(t) ** 3, sp.sin(t) ** 3, pi / 4)])
        typ = 'd2-hard'
    dx, dy = sp.diff(X, t), sp.diff(Y, t)
    if sp.simplify(dx.subs(t, t0)) == 0:
        return None
    yp = sp.simplify(dy / dx)
    d2 = sp.simplify(sp.diff(yp, t) / dx)
    v = sp.simplify(d2.subs(t, t0))
    # cross-check against eliminating via the quotient-rule formula
    alt = (sp.diff(Y, t, 2) * dx - dy * sp.diff(X, t, 2)) / dx ** 3
    assert close(v, alt.subs(t, t0))
    q = 'For the curve %s, find $\\dfrac{d^2y}{dx^2}$ at $t = %s$.' % (pair(X, Y), L(t0))
    sol = ('Step 1: $\\dfrac{dy}{dx} = \\dfrac{dy/dt}{dx/dt} = \\dfrac{%s}{%s} = %s$.\n'
           'Step 2: differentiate that with respect to $t$, then divide by $dx/dt$ again: $$\\frac{d^2y}{dx^2} = \\frac{\\frac{d}{dt}\\left(%s\\right)}{%s} = %s$$\n'
           'At $t = %s$: $$\\frac{d^2y}{dx^2} = %s$$') % (L(dy), L(dx), L(yp), L(yp), L(dx), L(d2), L(t0), ex(v))
    return P(tier, typ, q, NUM(v), sol)


L_D2 = lesson(
    'The second derivative tells you concavity, same as always. For a parametric curve there\'s one trap: you can\'t just differentiate $\\frac{dy}{dx}$ with respect to $t$ and stop.',
    [('The formula', 'Let $y\' = \\frac{dy}{dx}$ (which is some function of $t$). Then $$\\frac{d^2y}{dx^2} = \\frac{\\frac{d}{dt}\\left(\\frac{dy}{dx}\\right)}{dx/dt}$$\nIt\'s the same move as the first derivative: "derivative with respect to $t$, divided by $dx/dt$", just applied to $y\'$ instead of $y$.'),
     ('Worked example', 'Take $x = t^2$, $y = t^3$. Find $\\frac{d^2y}{dx^2}$ at $t = 1$.\n1. $\\frac{dy}{dx} = \\frac{3t^2}{2t} = \\frac32 t$.\n2. $\\frac{d}{dt}\\left(\\frac32 t\\right) = \\frac32$.\n3. Divide by $\\frac{dx}{dt} = 2t$: $\\frac{d^2y}{dx^2} = \\frac{3/2}{2t} = \\frac{3}{4t}$.\n4. At $t = 1$: $\\frac34$. Positive, so the curve is concave up there.'),
     ('Concavity', 'Positive second derivative: concave up. Negative: concave down. To decide concavity at a $t$-value you only need the sign, but you still need the full formula to get it.')],
    ['Stopping after $\\frac{d}{dt}\\left(\\frac{dy}{dx}\\right)$ and forgetting to divide by $\\frac{dx}{dt}$.', 'Computing $\\frac{d^2y/dt^2}{d^2x/dt^2}$. That\'s not the second derivative.', 'Simplifying $\\frac{dy}{dx}$ incorrectly before differentiating; simplify carefully, it makes step 2 much easier.'],
    '$\\frac{d^2y}{dx^2} = \\frac{d}{dt}\\left(\\frac{dy}{dx}\\right) \\div \\frac{dx}{dt}$.\nSign gives concavity.')


# ------------------------------------------------------------------ 3. horizontal / vertical tangents
def g_hv(r, tier):
    if tier == 1:
        a, b, c, d, e, f = rnd(r, 1, 3), rnd(r, -6, 6), rnd(r, -4, 4), rnd(r, 1, 3) * r.choice([1, -1]), rnd(r, -6, 6), rnd(r, -4, 4)
        X, Y = a * t ** 2 + b * t + c, d * t ** 2 + e * t + f
        dx, dy = sp.diff(X, t), sp.diff(Y, t)
        which = r.choice(['horiz', 'vert'])
        zero, other = (dy, dx) if which == 'horiz' else (dx, dy)
        s = sp.solve(zero, t)
        assert len(s) == 1
        t0 = s[0]
        if other.subs(t, t0) == 0:
            return None
        if r.random() < 0.5:
            q = 'For the curve %s, find the value of $t$ where the tangent line is %s.' % (pair(X, Y), 'horizontal' if which == 'horiz' else 'vertical')
            ans, tail = t0, 'So the tangent is %s at $t = %s$.' % ('horizontal' if which == 'horiz' else 'vertical', L(t0))
            typ = 'hv-t'
        else:
            pt = (X.subs(t, t0), Y.subs(t, t0))
            coord = r.choice([0, 1])
            q = 'For the curve %s, the tangent line is %s at exactly one point. Find the %s-coordinate of that point.' % (pair(X, Y), 'horizontal' if which == 'horiz' else 'vertical', 'xy'[coord])
            ans, tail = pt[coord], 'The point is $\\left(%s, %s\\right)$, so the %s-coordinate is $%s$.' % (L(pt[0]), L(pt[1]), 'xy'[coord], L(pt[coord]))
            typ = 'hv-pt'
        sol = ('$\\dfrac{dx}{dt} = %s$ and $\\dfrac{dy}{dt} = %s$.\n'
               '%s tangent: set $\\dfrac{d%s}{dt} = 0$ (while $\\dfrac{d%s}{dt} \\ne 0$). $%s = 0$ gives $t = %s$, and there $\\dfrac{d%s}{dt} = %s \\ne 0$.\n%s') % (
            L(dx), L(dy), 'Horizontal' if which == 'horiz' else 'Vertical', 'y' if which == 'horiz' else 'x', 'x' if which == 'horiz' else 'y',
            L(zero), L(t0), 'x' if which == 'horiz' else 'y', L(other.subs(t, t0)), tail)
        return P(1, typ, q, NUM(ans), sol)
    kind = r.choice(['cubic', 'cubic', 'count'])
    if kind == 'cubic':
        m, p = r.choice([1, 4, 9, 2, 3]), rnd(r, -3, 3)
        if r.random() < 0.5:
            X, Y, which = t ** 2 + p, t ** 3 - 3 * m * t, 'horiz'
        else:
            X, Y, which = t ** 3 - 3 * m * t, t ** 2 + p, 'vert'
        dx, dy = sp.diff(X, t), sp.diff(Y, t)
        zero, other = (dy, dx) if which == 'horiz' else (dx, dy)
        ts = sorted(sp.solve(zero, t))
        t0 = ts[-1]
        assert t0 > 0 and other.subs(t, t0) != 0
        coord = 1 if which == 'horiz' else 0
        val = sp.simplify((Y if coord else X).subs(t, t0))
        q = 'The curve %s has two points where the tangent line is %s. Find the %s-coordinate of the one with $t > 0$.' % (pair(X, Y), 'horizontal' if which == 'horiz' else 'vertical', 'xy'[coord])
        sol = ('$\\dfrac{dx}{dt} = %s$, $\\dfrac{dy}{dt} = %s$.\n%s tangents happen where $%s = 0$: $t = \\pm %s$. At these, $\\dfrac{d%s}{dt} = %s \\ne 0$, so both count.\n'
               'Take $t = %s$: $$%s = %s = %s$$') % (L(dx), L(dy), 'Horizontal' if which == 'horiz' else 'Vertical', L(zero), L(t0), 'x' if which == 'horiz' else 'y', L(sp.simplify(other.subs(t, t0))),
                                                    L(t0), 'xy'[coord], L((Y if coord else X).subs(t, sp.Symbol('t_0'))).replace('t_{0}', '\\left(' + L(t0) + '\\right)'), ex(val))
        return P(2, 'hv-cubic', q, NUM(val), sol)
    a, b = r.choice([-1, 0, 1, 4, 3]), rnd(r, -3, 3)
    X = t ** 3 - 3 * a * t
    Y = r.choice([t ** 2 - 2 * b * t, t ** 3 - 3 * (b * b + 1) * t])
    dx, dy = sp.diff(X, t), sp.diff(Y, t)
    hz = [s for s in sp.solve(dy, t) if s.is_real and dx.subs(t, s) != 0]
    vt = [s for s in sp.solve(dx, t) if s.is_real and dy.subs(t, s) != 0]
    both = [s for s in sp.solve(dx, t) if s.is_real and dy.subs(t, s) == 0]
    if both:
        return None
    pts = {(X.subs(t, s), Y.subs(t, s)) for s in hz + vt}
    if len(pts) != len(hz) + len(vt):
        return None
    n = len(hz) + len(vt)
    q = 'How many points on the curve %s have a horizontal or a vertical tangent line?' % pair(X, Y)
    sol = ('$\\dfrac{dx}{dt} = %s$ and $\\dfrac{dy}{dt} = %s$.\n'
           '- Horizontal: $\\dfrac{dy}{dt} = 0$ with $\\dfrac{dx}{dt} \\ne 0$: %s.\n'
           '- Vertical: $\\dfrac{dx}{dt} = 0$ with $\\dfrac{dy}{dt} \\ne 0$: %s.\nTotal: $%d$ point%s.') % (
        L(dx), L(dy), ('$t = ' + ',\\ '.join(L(s) for s in hz) + '$') if hz else 'none ($dy/dt$ is never zero)',
        ('$t = ' + ',\\ '.join(L(s) for s in vt) + '$') if vt else 'none (%s has no real zeros)' % ('$' + L(dx) + '$'), n, '' if n == 1 else 's')
    return P(2, 'hv-count', q, NUM(n), sol)


L_HV = lesson(
    'Since $\\frac{dy}{dx} = \\frac{dy/dt}{dx/dt}$, a flat tangent happens when the top is zero and a vertical tangent happens when the bottom is zero.',
    [('The rules', '- **Horizontal tangent**: $\\frac{dy}{dt} = 0$ and $\\frac{dx}{dt} \\ne 0$.\n- **Vertical tangent**: $\\frac{dx}{dt} = 0$ and $\\frac{dy}{dt} \\ne 0$.\n- If **both** are zero at the same $t$, the formula gives $\\frac00$ and you have to look closer (often a cusp). Don\'t count it automatically.'),
     ('Worked example', 'Curve: $x = t^2 - 4t$, $y = t^3 - 3t$.\n1. $\\frac{dx}{dt} = 2t - 4$, $\\frac{dy}{dt} = 3t^2 - 3$.\n2. Horizontal: $3t^2 - 3 = 0$ gives $t = \\pm 1$. There $\\frac{dx}{dt} = -2$ and $-6$, both nonzero. Points: $t = 1$ gives $(-3, -2)$; $t = -1$ gives $(5, 2)$.\n3. Vertical: $2t - 4 = 0$ gives $t = 2$, where $\\frac{dy}{dt} = 9 \\ne 0$. Point: $(-4, 2)$.'),
     ('Answering with points', 'Questions often want the point, not the $t$. Plug the $t$-value back into $x(t)$ and $y(t)$.')],
    ['Mixing them up: horizontal comes from $dy/dt = 0$, not $dx/dt = 0$.', 'Giving the $t$-value when the question asks for a coordinate.', 'Forgetting to check that the other derivative isn\'t also zero.'],
    'Horizontal: $dy/dt = 0$.\nVertical: $dx/dt = 0$.\nBoth zero: investigate, don\'t count it.\nPlug $t$ back in for the point.')


# ------------------------------------------------------------------ 4. arc length (parametric)
def arc_family(r, tier):
    k, a = rnd(r, 1, 3), rnd(r, 1, 5)
    if tier == 1:
        opts = [
            (a * sp.cos(t), a * sp.sin(t), a + 0 * t, 0, r.choice([pi / 2, pi, 2 * pi / 3, pi / 3])),
            (t ** 2 / 2, (2 * k * t + k ** 2) ** sp.Rational(3, 2) / (3 * k), t + k, 0, rnd(r, 1, 4)),
            (3 * t ** 2, 2 * t ** 3, 6 * t * sp.sqrt(1 + t ** 2), 0, r.choice([1, 2, sp.sqrt(3), sp.sqrt(8)])),
            (k * t ** 2, k * sp.Rational(2, 3) * t ** 3, 2 * k * t * sp.sqrt(1 + t ** 2), 0, r.choice([1, 2, sp.sqrt(3)])),
            (a * t + 1, k * t - 2, sp.sqrt(a ** 2 + k ** 2) + 0 * t, 0, rnd(r, 1, 4)),
        ]
    else:
        opts = [
            (a * (t - sp.sin(t)), a * (1 - sp.cos(t)), 2 * a * sp.sin(t / 2), 0, 2 * pi),
            (sp.exp(t) * sp.cos(t), sp.exp(t) * sp.sin(t), sp.sqrt(2) * sp.exp(t), 0, r.choice([1, 2, pi / 2, sp.log(2)])),
            (a * sp.cos(t) ** 3, a * sp.sin(t) ** 3, 3 * a * sp.sin(t) * sp.cos(t), 0, pi / 2),
            (sp.exp(t) + sp.exp(-t), 2 * t, sp.exp(t) + sp.exp(-t), 0, r.choice([1, 2, sp.log(2), sp.log(3)])),
            (t, t ** 2, sp.sqrt(1 + 4 * t ** 2), 0, rnd(r, 1, 2)),
            (sp.cos(t) + t * sp.sin(t), sp.sin(t) - t * sp.cos(t), t, 0, r.choice([pi, 2 * pi, pi / 2])),
            (2 * sp.sqrt(t), t ** 2 / 2 - 0 * t, sp.sqrt(1 / t + t ** 2), 1, 2),
        ]
    return r.choice(opts)


def g_arcp(r, tier):
    X, Y, speed, a, b = arc_family(r, tier)
    check_speed(X, Y, speed, t, [a + (b - a) * s for s in (sp.Rational(1, 7), sp.Rational(1, 2), sp.Rational(5, 6))])
    try:
        Lv = exact_integral(speed, t, a, b)
        nice = len(L(Lv)) < 60 and not Lv.has(sp.Integral)
    except AssertionError:
        nice = False
    if not nice:
        Lv = pretty(num_integral(speed, t, a, b))
        nice = not isinstance(Lv, sp.Float)
    dx, dy = sp.diff(X, t), sp.diff(Y, t)
    q = 'Find the length of the curve %s for $%s \\le t \\le %s$.' % (pair(X, Y), L(a), L(b))
    sol = ('Arc length: $L = \\displaystyle\\int_a^b \\sqrt{\\left(\\frac{dx}{dt}\\right)^2 + \\left(\\frac{dy}{dt}\\right)^2}\\,dt$.\n'
           '$\\dfrac{dx}{dt} = %s$, $\\dfrac{dy}{dt} = %s$. Square, add and simplify: $$\\sqrt{\\left(%s\\right)^2 + \\left(%s\\right)^2} = %s$$ on this interval.\n'
           '$$L = %s = %s$$%s') % (L(dx), L(dy), L(dx), L(dy), L(speed), integral(speed, L(a), L(b), 't'), ex(Lv) if nice else num_str(float(Lv), 4),
                                   '' if nice else '\n(This one has no tidy antiderivative, so evaluate it numerically.)')
    return P(tier, 'arc-p' if tier == 1 else 'arc-p2', q, NUM(Lv), sol)


L_ARCP = lesson(
    'To measure a curve, chop it into tiny straight pieces. Each piece has horizontal change $dx$ and vertical change $dy$, so by Pythagoras its length is $\\sqrt{dx^2 + dy^2}$. Add them up with an integral.',
    [('The formula', 'For $x = x(t)$, $y = y(t)$, $a \\le t \\le b$, traced once: $$L = \\int_a^b \\sqrt{\\left(\\frac{dx}{dt}\\right)^2 + \\left(\\frac{dy}{dt}\\right)^2}\\,dt$$\nThe thing under the integral is the **speed** of the moving point, so length = integral of speed.'),
     ('Worked example', 'Length of $x = 3t^2$, $y = 2t^3$ for $0 \\le t \\le 1$.\n1. $\\frac{dx}{dt} = 6t$, $\\frac{dy}{dt} = 6t^2$.\n2. $\\sqrt{36t^2 + 36t^4} = 6t\\sqrt{1 + t^2}$ (fine since $t \\ge 0$).\n3. $L = \\int_0^1 6t\\sqrt{1 + t^2}\\,dt$. With $u = 1 + t^2$: $= 2(1 + t^2)^{3/2}\\Big|_0^1 = 4\\sqrt2 - 2 \\approx 3.657$.'),
     ('Making the square root behave', 'Textbook curves are built so $\\left(\\frac{dx}{dt}\\right)^2 + \\left(\\frac{dy}{dt}\\right)^2$ simplifies, often to a perfect square or with $\\sin^2 + \\cos^2 = 1$. Expand, factor, and look for that. When nothing simplifies, the integral is meant to be done numerically.'),
     ('Watch the absolute value', '$\\sqrt{u^2} = |u|$. For the cycloid, $\\sqrt{2 - 2\\cos t} = 2\\left|\\sin\\frac t2\\right|$, which is just $2\\sin\\frac t2$ on $[0, 2\\pi]$. If the expression changes sign on your interval, split it.')],
    ['Forgetting to square the derivatives before adding.', 'Writing $\\sqrt{a^2 + b^2} = a + b$.', 'Using a $t$-interval that traces part of the curve twice, which double counts.'],
    '$L = \\int_a^b \\sqrt{x\'(t)^2 + y\'(t)^2}\\,dt$.\nSimplify under the root (perfect squares, $\\sin^2 + \\cos^2 = 1$).\n$\\sqrt{u^2} = |u|$.')


# ------------------------------------------------------------------ 5. area under a parametric curve
def g_areap(r, tier):
    if tier == 1:
        k, c, d = rnd(r, 1, 3), rnd(r, 0, 3), rnd(r, 1, 3)
        X, Y, a, b = r.choice([(t ** 2, c + d * t, 0, rnd(r, 1, 3)), (2 * t + k, t ** 2 + c, 0, rnd(r, 1, 3)), (t ** 3, d * t ** 2 + c, 0, rnd(r, 1, 2)),
                               (k * t + 1, d * t + c, 1, rnd(r, 2, 4)), (t ** 2 + k, d * t, 1, rnd(r, 2, 3)), (sp.exp(t), sp.exp(t) + c, 0, 1)])
        typ = 'area-poly'
    else:
        a_, b_ = rnd(r, 1, 5), rnd(r, 1, 5)
        X, Y, a, b = r.choice([(a_ * sp.cos(t), b_ * sp.sin(t), 0, pi), (a_ * (t - sp.sin(t)), a_ * (1 - sp.cos(t)), 0, 2 * pi), (a_ * sp.cos(t) ** 3, a_ * sp.sin(t) ** 3, 0, pi / 2),
                               (1 - t ** 2, t + a_, 0, 1), (a_ * sp.sin(t), b_ * sp.cos(t), 0, pi / 2), (sp.exp(-t), sp.exp(t), 0, sp.log(a_ + 1))])
        typ = 'area-curve'
    dx = sp.diff(X, t)
    integrand = sp.expand(Y * dx)
    raw = exact_integral(integrand, t, a, b)
    A = sp.Abs(raw)
    A = sp.simplify(A)
    # area check: y >= 0 and x monotone on (a, b)
    for s in (sp.Rational(1, 5), sp.Rational(1, 2), sp.Rational(4, 5)):
        tv = a + (b - a) * s
        assert float(Y.subs(t, tv)) >= 0
    rev = float(dx.subs(t, (a + b) / 2)) < 0
    xs = sorted([sp.simplify(X.subs(t, a)), sp.simplify(X.subs(t, b))], key=float)
    if tier == 2 and X.has(sp.cos) and Y.has(sp.sin) and not X.has(sp.Pow):
        what = 'the upper half of the ellipse %s for $0 \\le t \\le \\pi$' % pair(X, Y)
        q = 'Find the area of the region between the $x$-axis and %s.' % what
    else:
        q = 'Find the area of the region between the $x$-axis and the curve %s, $%s \\le t \\le %s$.' % (pair(X, Y), L(a), L(b))
    sol = ('Area under a parametric curve: $A = \\int y\\,dx = \\displaystyle\\int y(t)\\,x\'(t)\\,dt$. Here $x\'(t) = %s$.\n'
           '$$\\int_{%s}^{%s} %s\\,dt = %s$$\n%s') % (
        L(dx), L(a), L(b), par(integrand), L(raw),
        ('The answer came out negative because $x$ runs from $%s$ down to $%s$ as $t$ increases (right to left). Area is positive, so $A = %s$.' % (L(X.subs(t, a)), L(X.subs(t, b)), ex(A))) if rev else 'As $t$ goes from $%s$ to $%s$, $x$ runs left to right from $%s$ to $%s$ and $y \\ge 0$, so $A = %s$.' % (L(a), L(b), L(xs[0]), L(xs[1]), ex(A)))
    return P(tier, typ, q, NUM(A), sol)


L_AREAP = lesson(
    'The area under a curve is $\\int y\\,dx$. For a parametric curve, swap everything into $t$: $y$ becomes $y(t)$ and $dx$ becomes $x\'(t)\\,dt$.',
    [('The formula', '$$A = \\int_{t=a}^{t=b} y(t)\\,x\'(t)\\,dt$$\nThe limits are $t$-values, not $x$-values.'),
     ('Worked example', 'Area under $x = t^2$, $y = 1 + 2t$ for $0 \\le t \\le 2$.\n1. $x\'(t) = 2t$, so the integrand is $(1 + 2t)(2t) = 2t + 4t^2$.\n2. $\\int_0^2 (2t + 4t^2)\\,dt = \\left[t^2 + \\frac43 t^3\\right]_0^2 = 4 + \\frac{32}{3} = \\frac{44}{3}$.\nAs $t$ runs $0 \\to 2$, $x$ runs $0 \\to 4$, so that\'s the area over $[0, 4]$.'),
     ('Direction matters', 'If $x$ decreases as $t$ increases, the curve is traced right to left and the integral comes out negative. Take the absolute value (or swap the limits). For an ellipse $x = a\\cos t$, $y = b\\sin t$ on $[0, \\pi]$, the integral gives $-\\frac{\\pi ab}{2}$: the upper half has area $\\frac{\\pi ab}{2}$.'),
     ('Classic results', '- Ellipse: total area $\\pi ab$.\n- One arch of the cycloid $x = r(t - \\sin t)$, $y = r(1 - \\cos t)$: $3\\pi r^2$.')],
    ['Using $x$-values as the limits.', 'Forgetting the $x\'(t)$ factor (integrating $y(t)\\,dt$).', 'Reporting a negative area when the curve runs right to left.'],
    '$A = \\int y(t)\\,x\'(t)\\,dt$ with $t$-limits.\nNegative result: the curve runs right to left; take $|\\cdot|$.')


# ------------------------------------------------------------------ 6. surface area
def g_surfp(r, tier):
    k, a_ = rnd(r, 1, 3), rnd(r, 1, 4)
    if tier == 1:
        fams = [(k * t, a_ * t, sp.sqrt(k ** 2 + a_ ** 2) + 0 * t, 0, rnd(r, 1, 3), 'x'),
                (t ** 2, 2 * t, 2 * sp.sqrt(t ** 2 + 1), 0, r.choice([1, sp.sqrt(3), sp.sqrt(8)]), 'x'),
                (a_ * sp.cos(t), a_ * sp.sin(t), a_ + 0 * t, 0, pi, 'x'),
                (k * t, t + a_, sp.sqrt(k ** 2 + 1) + 0 * t, 0, rnd(r, 1, 3), 'x')]
    else:
        t1, t2 = r.choice([(0, pi / 3), (pi / 6, pi / 2), (0, pi / 2), (pi / 3, 2 * pi / 3), (pi / 4, 3 * pi / 4)])
        fams = [(a_ * sp.cos(t), a_ * sp.sin(t), a_ + 0 * t, t1, t2, 'x'),
                (a_ * sp.cos(t) ** 3, a_ * sp.sin(t) ** 3, 3 * a_ * sp.sin(t) * sp.cos(t), 0, pi / 2, 'x'),
                (2 * t, t ** 2, 2 * sp.sqrt(1 + t ** 2), 0, r.choice([1, sp.sqrt(3), sp.sqrt(8)]), 'y'),
                (t ** 3, t ** 2, t * sp.sqrt(9 * t ** 2 + 4), 0, 1, 'x'),
                (sp.exp(t) * sp.cos(t), sp.exp(t) * sp.sin(t), sp.sqrt(2) * sp.exp(t), 0, pi / 2, 'x'),
                (a_ * (t - sp.sin(t)), a_ * (1 - sp.cos(t)), 2 * a_ * sp.sin(t / 2), 0, 2 * pi, 'x')]
    X, Y, speed, a, b, axis = r.choice(fams)
    check_speed(X, Y, speed, t, [a + (b - a) * s for s in (sp.Rational(1, 7), sp.Rational(1, 2), sp.Rational(5, 6))])
    rad = Y if axis == 'x' else X
    S = exact_integral(2 * pi * rad * speed, t, a, b)
    q = 'The curve %s, $%s \\le t \\le %s$, is rotated about the $%s$-axis. Find the area of the resulting surface.' % (pair(X, Y), L(a), L(b), axis)
    sol = ('Surface area about the $%s$-axis: $S = \\displaystyle\\int 2\\pi\\,(\\text{radius})\\,ds$, with radius $= %s = %s$ and $ds = \\sqrt{x\'(t)^2 + y\'(t)^2}\\,dt$.\n'
           '$x\'(t) = %s$, $y\'(t) = %s$, and $\\sqrt{x\'(t)^2 + y\'(t)^2} = %s$ here.\n$$S = \\int_{%s}^{%s} 2\\pi \\left(%s\\right)\\left(%s\\right)dt = %s$$') % (
        axis, 'y' if axis == 'x' else 'x', L(rad), L(sp.diff(X, t)), L(sp.diff(Y, t)), L(speed), L(a), L(b), L(rad), L(speed), ex(S))
    return P(tier, 'surf-' + axis + str(tier), q, NUM(S), sol)


L_SURFP = lesson(
    'Spin a curve around an axis and it sweeps out a surface (not a solid, just the skin). Each little piece of curve, length $ds$, traces a thin band of circumference $2\\pi \\times$ radius.',
    [('The formulas', 'With $ds = \\sqrt{\\left(\\frac{dx}{dt}\\right)^2 + \\left(\\frac{dy}{dt}\\right)^2}\\,dt$:\n- About the $x$-axis (radius is $y$): $$S = \\int_a^b 2\\pi\\,y(t)\\,ds$$\n- About the $y$-axis (radius is $x$): $$S = \\int_a^b 2\\pi\\,x(t)\\,ds$$\nThe curve shouldn\'t cross the axis, so the radius stays $\\ge 0$.'),
     ('Worked example: a sphere', 'Rotate the upper half circle $x = 3\\cos t$, $y = 3\\sin t$, $0 \\le t \\le \\pi$, about the $x$-axis.\n1. $x\' = -3\\sin t$, $y\' = 3\\cos t$, so $ds = \\sqrt{9\\sin^2 t + 9\\cos^2 t}\\,dt = 3\\,dt$.\n2. $S = \\int_0^\\pi 2\\pi (3\\sin t)(3)\\,dt = 18\\pi\\left[-\\cos t\\right]_0^\\pi = 36\\pi$.\nThat\'s $4\\pi r^2$ with $r = 3$, as it should be.'),
     ('The usual work', 'Most of the effort is simplifying $ds$, same as arc length. After that it\'s often a $u$-substitution.')],
    ['Leaving out the $2\\pi$ or the radius (that\'s just arc length).', 'Using $x$ as the radius when rotating about the $x$-axis. The radius is the distance **to** the axis, which is $y$.', 'Confusing surface area with volume ($\\pi y^2$ has no business here).'],
    'About $x$-axis: $\\int 2\\pi y\\,ds$.\nAbout $y$-axis: $\\int 2\\pi x\\,ds$.\n$ds = \\sqrt{x\'^2 + y\'^2}\\,dt$.')


# ------------------------------------------------------------------ 7. vector-valued functions
POOL = lambda k: [t ** 2, t ** 3, k * t ** 2 - t, sp.exp(k * t), sp.sin(k * t), sp.cos(k * t), sp.log(t + 1), sp.sqrt(t + k), t * sp.exp(t), k * t + 1]


def g_vecf(r, tier):
    k = rnd(r, 1, 3)
    f, g = r.sample(POOL(k), 2)
    if tier == 1:
        if r.random() < 0.5:
            t0 = r.choice([0, 1, 2]) if not (f.has(sp.sin) or g.has(sp.sin) or f.has(sp.cos) or g.has(sp.cos)) else r.choice([0, pi / 2, pi / (2 * k) * 0 + pi / 4, pi])
            comp = r.choice([0, 1])
            fp, gp = sp.diff(f, t), sp.diff(g, t)
            v = sp.simplify([fp, gp][comp].subs(t, t0))
            q = 'Let $\\mathbf r(t) = %s$. Find $\\mathbf r\'(t)$, then give its %s component at $t = %s$.' % (vec(f, g), ['first ($x$)', 'second ($y$)'][comp], L(t0))
            sol = 'Differentiate each component separately: $$\\mathbf r\'(t) = %s$$ At $t = %s$: $\\mathbf r\'(%s) = %s$, so the %s component is $%s$.' % (
                vec(fp, gp), L(t0), L(t0), vec(sp.simplify(fp.subs(t, t0)), sp.simplify(gp.subs(t, t0))), ['first', 'second'][comp], ex(v))
            return P(1, 'vec-deriv', q, NUM(v), sol)
        b = r.choice([1, 2]) if not (f.has(sp.sin) or g.has(sp.sin) or f.has(sp.cos) or g.has(sp.cos)) else r.choice([pi / 2, pi])
        comp = r.choice([0, 1])
        h = [f, g][comp]
        F, G = sp.integrate(f, t), sp.integrate(g, t)
        Iv = exact_integral(h, t, 0, b)
        q = 'Let $\\mathbf r(t) = %s$. Evaluate $\\displaystyle\\int_0^{%s} \\mathbf r(t)\\,dt$ and give its %s component.' % (vec(f, g), L(b), ['first ($x$)', 'second ($y$)'][comp])
        sol = 'Integrate each component separately. The %s component is $$%s = %s$$ (The full answer is $%s$.)' % (
            ['first', 'second'][comp], integral(h, 0, L(b), 't'), ex(Iv), vec(exact_integral(f, t, 0, b), exact_integral(g, t, 0, b)))
        return P(1, 'vec-int', q, NUM(Iv), sol)
    if r.random() < 0.5:
        a0, b0 = rnd(r, -3, 3), rnd(r, -3, 3)
        fp, gp = r.sample([2 * t, 3 * t ** 2, sp.exp(t), sp.cos(t), sp.sin(t), 1 / (t + 1), k * t - 1, sp.exp(-t)], 2)
        t1 = r.choice([1, 2]) if not (fp.has(sp.sin) or fp.has(sp.cos) or gp.has(sp.sin) or gp.has(sp.cos)) else r.choice([pi / 2, pi])
        comp = r.choice([0, 1])
        h, c0 = [(fp, a0), (gp, b0)][comp]
        Hgen = sp.integrate(h, t)
        C = c0 - Hgen.subs(t, 0)
        val = sp.simplify(Hgen.subs(t, t1) + C)
        assert close(val, c0 + num_integral(h, t, 0, t1))
        q = 'Find $\\mathbf r(%s)$ if $\\mathbf r\'(t) = %s$ and $\\mathbf r(0) = \\left\\langle %d,\\ %d\\right\\rangle$. Enter its %s component.' % (L(t1), vec(fp, gp), a0, b0, ['first ($x$)', 'second ($y$)'][comp])
        sol = ('Integrate each component and use the initial condition for that component.\n%s component: $\\int %s\\,dt = %s + C$. At $t = 0$ this must equal $%d$, so $C = %s$.\n'
               'So the component is $%s + %s$, and at $t = %s$ it equals $%s$.') % (['First', 'Second'][comp], par(h), L(Hgen), c0, L(C), L(Hgen), par(C), L(t1), ex(val))
        return P(2, 'vec-ivp', q, NUM(val), sol)
    t0 = r.choice([0, 1, 2]) if not (f.has(sp.sin) or g.has(sp.sin) or f.has(sp.cos) or g.has(sp.cos)) else r.choice([0, pi / 2, pi / 4])
    fp, gp = sp.diff(f, t), sp.diff(g, t)
    v = (sp.simplify(fp.subs(t, t0)), sp.simplify(gp.subs(t, t0)))
    mag = sp.sqrt(v[0] ** 2 + v[1] ** 2)
    if mag == 0:
        return None
    comp = r.choice([0, 1])
    T = sp.simplify(v[comp] / mag)
    q = 'Let $\\mathbf r(t) = %s$. Find the unit tangent vector $\\mathbf T(%s) = \\dfrac{\\mathbf r\'(%s)}{|\\mathbf r\'(%s)|}$ and give its %s component.' % (vec(f, g), L(t0), L(t0), L(t0), ['first ($x$)', 'second ($y$)'][comp])
    sol = ('$\\mathbf r\'(t) = %s$, so $\\mathbf r\'(%s) = %s$.\nIts length is $\\sqrt{%s + %s} = %s$.\nDivide: $\\mathbf T(%s) = \\dfrac{1}{%s}%s$, and the %s component is $%s$.') % (
        vec(fp, gp), L(t0), vec(*v), sq(v[0]), sq(v[1]), L(sp.simplify(mag)), L(t0), L(sp.simplify(mag)), vec(*v), ['first', 'second'][comp], ex(T))
    return P(2, 'vec-unit', q, NUM(T), sol)


L_VECF = lesson(
    'A vector-valued function $\\mathbf r(t) = \\langle f(t), g(t)\\rangle$ is just a parametric curve written as a vector. The good news: calculus on it is done one component at a time.',
    [('Derivatives and integrals', '$$\\mathbf r\'(t) = \\langle f\'(t),\\ g\'(t)\\rangle \\qquad \\int_a^b \\mathbf r(t)\\,dt = \\left\\langle \\int_a^b f(t)\\,dt,\\ \\int_a^b g(t)\\,dt\\right\\rangle$$\n$\\mathbf r\'(t)$ points along the curve (it\'s the tangent vector), in the direction of motion.'),
     ('Worked example', 'Let $\\mathbf r(t) = \\langle t^3,\\ e^{2t}\\rangle$.\n- $\\mathbf r\'(t) = \\langle 3t^2,\\ 2e^{2t}\\rangle$, so $\\mathbf r\'(0) = \\langle 0, 2\\rangle$.\n- $\\int_0^1 \\mathbf r(t)\\,dt = \\left\\langle \\frac14,\\ \\frac{e^2 - 1}{2}\\right\\rangle$.'),
     ('Initial value problems', 'If you know $\\mathbf r\'(t)$ and $\\mathbf r(0)$, integrate each component and pick each constant so that component matches at $t = 0$. Two components, two constants.'),
     ('Unit tangent vector', '$\\mathbf T(t) = \\dfrac{\\mathbf r\'(t)}{|\\mathbf r\'(t)|}$, where $|\\langle a, b\\rangle| = \\sqrt{a^2 + b^2}$. Same direction as $\\mathbf r\'$, length 1. Example: $\\mathbf r\'(1) = \\langle 3, 4\\rangle$ has length 5, so $\\mathbf T(1) = \\left\\langle \\frac35, \\frac45\\right\\rangle$.')],
    ['Using one $+C$ for both components. Each component gets its own constant (really a constant vector).', 'Forgetting to divide by the length for the unit tangent.', 'Differentiating only one component.'],
    'Do calculus componentwise.\n$\\mathbf r\'$ is tangent to the curve.\n$\\mathbf T = \\mathbf r\' / |\\mathbf r\'|$.\nIVP: one constant per component.')


# ------------------------------------------------------------------ 8. planar motion
def g_motion(r, tier):
    k = rnd(r, 1, 3)
    if tier == 1:
        f, g = r.sample([t ** 3 - k * t, t ** 2 + k * t, k * sp.sin(t), k * sp.cos(t), sp.exp(k * t), t ** 3, 4 * t - t ** 2, sp.exp(-t)], 2)
        trig = f.has(sp.sin, sp.cos) or g.has(sp.sin, sp.cos)
        t0 = r.choice([pi / 2, pi, pi / 3]) if trig else r.choice([0, 1, 2])
        what = r.choice(['vel', 'acc', 'accmag', 'accmag'])
        v = (sp.diff(f, t), sp.diff(g, t))
        a = (sp.diff(f, t, 2), sp.diff(g, t, 2))
        a0 = [sp.simplify(c.subs(t, t0)) for c in a]
        v0 = [sp.simplify(c.subs(t, t0)) for c in v]
        if what == 'accmag':
            ans = sp.sqrt(a0[0] ** 2 + a0[1] ** 2)
            q = 'A particle moves in the plane with position $\\mathbf r(t) = %s$. Find the magnitude of its acceleration at $t = %s$.' % (vec(f, g), L(t0))
            sol = '$\\mathbf v(t) = \\mathbf r\'(t) = %s$ and $\\mathbf a(t) = \\mathbf v\'(t) = %s$.\nAt $t = %s$: $\\mathbf a = %s$, so $|\\mathbf a| = \\sqrt{%s + %s} = %s$.' % (
                vec(*v), vec(*a), L(t0), vec(*a0), sq(a0[0]), sq(a0[1]), ex(sp.simplify(ans)))
            return P(1, 'mo-acc', q, NUM(ans), sol)
        comp = r.choice([0, 1])
        src = v0 if what == 'vel' else a0
        nm = 'velocity' if what == 'vel' else 'acceleration'
        q = 'A particle moves in the plane with position $\\mathbf r(t) = %s$. Find the %s component of its %s at $t = %s$.' % (vec(f, g), ['horizontal ($x$)', 'vertical ($y$)'][comp], nm, L(t0))
        sol = ('Velocity is the first derivative and acceleration the second, component by component:\n$\\mathbf v(t) = %s$, $\\mathbf a(t) = %s$.\nAt $t = %s$: $\\mathbf %s = %s$, so the %s component is $%s$.') % (
            vec(*v), vec(*a), L(t0), 'v' if what == 'vel' else 'a', vec(*src), ['horizontal', 'vertical'][comp], ex(src[comp]))
        return P(1, 'mo-' + what, q, NUM(src[comp]), sol)
    if r.random() < 0.5:
        vx, vy, h = rnd(r, 10, 60), r.choice([16, 32, 48, 64, 24, 40]), r.choice([0, 0, 16, 32, 48, 80])
        Tland = max(s for s in sp.solve(-16 * t ** 2 + vy * t + h, t) if s.is_real)
        ask = r.choice(['range', 'height'])
        if ask == 'range':
            ans = vx * Tland
            q = 'A ball is launched from height $%d$ ft with initial velocity $\\mathbf v(0) = \\langle %d,\\ %d\\rangle$ ft/s. Gravity gives $\\mathbf a(t) = \\langle 0,\\ -32\\rangle$ ft/s$^2$. How far horizontally does it travel before it hits the ground?' % (h, vx, vy)
            sol = ('Integrate twice, using the initial conditions: $\\mathbf v(t) = \\langle %d,\\ -32t + %d\\rangle$ and $\\mathbf r(t) = \\langle %dt,\\ -16t^2 + %dt + %d\\rangle$.\n'
                   'It lands when $y = 0$: $-16t^2 + %dt + %d = 0$. The positive root is $t = %s$.\nHorizontal distance: $x(%s) = %d\\cdot %s = %s$ ft.') % (vx, vy, vx, vy, h, vy, h, ex(Tland), L(Tland), vx, par(Tland), ex(ans))
        else:
            tm = sp.Rational(vy, 32)
            ans = -16 * tm ** 2 + vy * tm + h
            q = 'A ball is launched from height $%d$ ft with initial velocity $\\mathbf v(0) = \\langle %d,\\ %d\\rangle$ ft/s, and $\\mathbf a(t) = \\langle 0,\\ -32\\rangle$ ft/s$^2$. Find its maximum height.' % (h, vx, vy)
            sol = ('Vertical part: $v_y(t) = -32t + %d$ and $y(t) = -16t^2 + %dt + %d$.\nThe top is where $v_y = 0$: $t = %s$ s.\n$$y\\left(%s\\right) = %s \\text{ ft}$$ (The horizontal motion doesn\'t affect the height.)') % (vy, vy, h, L(tm), L(tm), ex(ans))
        return P(2, 'mo-projectile', q, NUM(ans), sol)
    ax, ay = r.sample([6 * t, sp.Integer(2), -sp.sin(t), sp.cos(t), sp.exp(t), 12 * t ** 2, -sp.Integer(4)], 2)
    vx0, vy0, x0, y0 = rnd(r, -3, 3), rnd(r, -3, 3), rnd(r, -2, 2), rnd(r, -2, 2)
    trig = ax.has(sp.sin, sp.cos) or ay.has(sp.sin, sp.cos)
    t1 = r.choice([pi / 2, pi]) if trig else r.choice([1, 2])
    comp = r.choice([0, 1])
    a, v0c, p0c = [(ax, vx0, x0), (ay, vy0, y0)][comp]
    V = sp.integrate(a, t); V = V - V.subs(t, 0) + v0c
    Pp = sp.integrate(V, t); Pp = Pp - Pp.subs(t, 0) + p0c
    val = sp.simplify(Pp.subs(t, t1))
    assert sp.simplify(sp.diff(Pp, t, 2) - a) == 0 and Pp.subs(t, 0) == p0c and sp.simplify(sp.diff(Pp, t).subs(t, 0) - v0c) == 0
    q = 'A particle has acceleration $\\mathbf a(t) = %s$, initial velocity $\\mathbf v(0) = \\langle %d,\\ %d\\rangle$ and initial position $\\mathbf r(0) = \\langle %d,\\ %d\\rangle$. Find the %s coordinate of its position at $t = %s$.' % (
        vec(ax, ay), vx0, vy0, x0, y0, '$x$' if comp == 0 else '$y$', L(t1))
    sol = ('Work with the %s component only.\nVelocity: integrate $%s$ and match $%d$ at $t = 0$: $v(t) = %s$.\nPosition: integrate again and match $%d$ at $t = 0$: $%s(t) = %s$.\nAt $t = %s$: $%s$.') % (
        'x' if comp == 0 else 'y', L(a), v0c, L(sp.expand(V)), p0c, 'x' if comp == 0 else 'y', L(sp.expand(Pp)), L(t1), ex(val))
    return P(2, 'mo-ivp', q, NUM(val), sol)


L_MOTION = lesson(
    'If $\\mathbf r(t)$ is the position of something moving in the plane, its derivatives describe the motion: how fast and in what direction it\'s going, and how that\'s changing.',
    [('The chain', '- Position: $\\mathbf r(t) = \\langle x(t), y(t)\\rangle$\n- Velocity: $\\mathbf v(t) = \\mathbf r\'(t)$ (points the way it\'s moving)\n- Acceleration: $\\mathbf a(t) = \\mathbf v\'(t) = \\mathbf r\'\'(t)$\n- Speed: $|\\mathbf v(t)| = \\sqrt{x\'(t)^2 + y\'(t)^2}$ (a number, never negative)\nGoing backwards, integrate and use the initial velocity and position to fix the constants.'),
     ('Worked example', '$\\mathbf r(t) = \\langle t^2,\\ t^3 - 3t\\rangle$.\n- $\\mathbf v(t) = \\langle 2t,\\ 3t^2 - 3\\rangle$, so $\\mathbf v(2) = \\langle 4, 9\\rangle$ and the speed is $\\sqrt{16 + 81} = \\sqrt{97}$.\n- $\\mathbf a(t) = \\langle 2,\\ 6t\\rangle$, so $\\mathbf a(2) = \\langle 2, 12\\rangle$ and $|\\mathbf a(2)| = \\sqrt{148} = 2\\sqrt{37}$.'),
     ('Projectiles', 'With gravity only, $\\mathbf a = \\langle 0, -32\\rangle$ ft/s$^2$ (or $-9.8$ m/s$^2$). Integrating with $\\mathbf v(0) = \\langle v_x, v_y\\rangle$ and starting height $h$:\n$$\\mathbf r(t) = \\langle v_x t,\\ -16t^2 + v_y t + h\\rangle$$\n- It lands when $y(t) = 0$ (take the positive root). The range is $x$ at that time.\n- Max height is where the vertical velocity $-32t + v_y$ is $0$.')],
    ['Mixing up velocity (a vector) with speed (its length).', 'Using the same integration constant for both components.', 'For max height, setting the whole velocity to zero. Only the vertical part is zero at the top.'],
    '$\\mathbf v = \\mathbf r\'$, $\\mathbf a = \\mathbf r\'\'$.\nSpeed $= |\\mathbf v|$.\nGoing back: integrate, match $\\mathbf v(0)$, then $\\mathbf r(0)$.\nProjectile top: $v_y = 0$. Landing: $y = 0$.')


# ------------------------------------------------------------------ 9. speed and total distance
def g_speed(r, tier):
    k, a_ = rnd(r, 1, 3), rnd(r, 1, 4)
    if tier == 1:
        if r.random() < 0.5:
            f, g = r.sample([t ** 2, t ** 3, k * t, sp.exp(t), sp.sin(t), sp.cos(t), 4 * t - t ** 2, sp.log(t)], 2)
            trig = f.has(sp.sin, sp.cos) or g.has(sp.sin, sp.cos)
            t0 = r.choice([pi / 2, pi, pi / 3]) if trig else r.choice([1, 2, 3])
            v = [sp.simplify(sp.diff(c, t).subs(t, t0)) for c in (f, g)]
            sp_ = sp.sqrt(v[0] ** 2 + v[1] ** 2)
            q = 'A particle moves with position $\\mathbf r(t) = %s$. Find its speed at $t = %s$.' % (vec(f, g), L(t0))
            sol = 'Velocity: $\\mathbf v(t) = %s$, so $\\mathbf v(%s) = %s$.\nSpeed is the length of the velocity vector: $$\\sqrt{%s + %s} = %s$$' % (
                vec(sp.diff(f, t), sp.diff(g, t)), L(t0), vec(*v), sq(v[0]), sq(v[1]), ex(sp.simplify(sp_)))
            return P(1, 'sp-speed', q, NUM(sp_), sol)
        X, Y, speed, a, b = r.choice([(t ** 2 / 2, (2 * k * t + k ** 2) ** sp.Rational(3, 2) / (3 * k), t + k, 0, rnd(r, 1, 4)),
                                      (a_ * sp.cos(t), a_ * sp.sin(t), a_ + 0 * t, 0, r.choice([pi, 2 * pi, 3 * pi])),
                                      (3 * t ** 2, 2 * t ** 3, 6 * t * sp.sqrt(1 + t ** 2), 0, r.choice([1, sp.sqrt(3)])),
                                      (a_ * t, k * t, sp.sqrt(a_ ** 2 + k ** 2) + 0 * t, 0, rnd(r, 2, 5))])
        typ = 'sp-dist'
    else:
        kind = r.choice(['retrace', 'retrace', 'num'])
        if kind == 'retrace':
            n = rnd(r, 1, 4)
            X, Y, speed, a, b, Dx = r.choice([(a_ * sp.cos(t) ** 2, a_ * sp.sin(t) ** 2, sp.sqrt(2) * a_ * sp.Abs(sp.sin(2 * t)), 0, n * pi / 2, sp.sqrt(2) * a_ * n),
                                              (a_ * sp.cos(t), a_ * sp.cos(t), sp.sqrt(2) * a_ * sp.Abs(sp.sin(t)), 0, n * pi, 2 * sp.sqrt(2) * a_ * n),
                                              (a_ * sp.cos(t), a_ * sp.sin(t), a_ + 0 * t, 0, n * pi, a_ * n * pi)])
            typ = 'sp-retrace'
        else:
            X, Y, speed, a, b = r.choice([(t, t ** 2, sp.sqrt(1 + 4 * t ** 2), 0, rnd(r, 1, 2)), (t ** 2, t ** 3, t * sp.sqrt(4 + 9 * t ** 2), 0, rnd(r, 1, 2)),
                                          (sp.cos(t), 2 * sp.sin(t), sp.sqrt(sp.sin(t) ** 2 + 4 * sp.cos(t) ** 2), 0, r.choice([pi / 2, pi])),
                                          (t - sp.sin(t), 1 - sp.cos(t), 2 * sp.sin(t / 2), 0, r.choice([pi, 2 * pi, 4 * pi])),
                                          (sp.exp(t), sp.exp(-t), sp.sqrt(sp.exp(2 * t) + sp.exp(-2 * t)), 0, 1)])
            if X == t - sp.sin(t):
                speed = 2 * sp.Abs(sp.sin(t / 2))
            typ = 'sp-num'
    check_speed(X, Y, speed, t, [a + (b - a) * s for s in (sp.Rational(1, 7), sp.Rational(1, 2), sp.Rational(5, 6))])
    D = pretty(num_integral(speed, t, a, b))
    if typ == 'sp-retrace':
        assert abs(float(D) - float(Dx)) < 1e-6
        D = Dx
    try:
        De = exact_integral(speed, t, a, b)
        if len(L(De)) < 60 and not De.has(sp.Integral):
            D = De
    except (AssertionError, Exception):
        pass
    disp = sp.sqrt(sp.simplify((X.subs(t, b) - X.subs(t, a)) ** 2 + (Y.subs(t, b) - Y.subs(t, a)) ** 2))
    q = 'A particle moves with position $\\mathbf r(t) = %s$. Find the total distance it travels for $%s \\le t \\le %s$.' % (vec(X, Y), L(a), L(b))
    extra = ''
    if typ == 'sp-retrace':
        extra = '\nNotice this is **not** the displacement. The particle ends $%s$ units from where it started, but it went back and forth (or around) along the way, and distance counts every bit of that.' % L(sp.simplify(disp))
    sol = ('Total distance is the integral of speed: $D = \\displaystyle\\int_a^b |\\mathbf v(t)|\\,dt$.\n$\\mathbf v(t) = %s$ and the speed simplifies to $|\\mathbf v(t)| = %s$.\n$$D = %s = %s$$%s') % (
        vec(sp.diff(X, t), sp.diff(Y, t)), L(speed), integral(speed, L(a), L(b), 't'), ex(D), extra)
    return P(tier, typ, q, NUM(D), sol)


L_SPEED = lesson(
    'Speed is how fast you\'re going, no direction attached. Integrate speed over time and you get total distance traveled, which counts every bit of motion, even doubling back.',
    [('Speed', 'For $\\mathbf r(t) = \\langle x(t), y(t)\\rangle$: $$\\text{speed} = |\\mathbf v(t)| = \\sqrt{x\'(t)^2 + y\'(t)^2}$$\nExample: $\\mathbf r(t) = \\langle t^2, t^3\\rangle$ has $\\mathbf v(1) = \\langle 2, 3\\rangle$, so the speed at $t = 1$ is $\\sqrt{13}$.'),
     ('Total distance', '$$D = \\int_a^b |\\mathbf v(t)|\\,dt = \\int_a^b \\sqrt{x\'(t)^2 + y\'(t)^2}\\,dt$$\nIt\'s the same integral as arc length, but if the particle retraces part of its path, distance counts it again.\nExample: $\\mathbf r(t) = \\langle 2\\cos t, 2\\sin t\\rangle$ for $0 \\le t \\le 4\\pi$ goes around a circle of radius 2 twice. Speed $= 2$, so $D = 2 \\cdot 4\\pi = 8\\pi$, double the circumference.'),
     ('Distance vs displacement', 'Displacement is $\\mathbf r(b) - \\mathbf r(a)$: just start to finish. In the circle example the displacement is $\\mathbf 0$ but the distance is $8\\pi$.\nWatch for absolute values: $\\sqrt{\\sin^2 t} = |\\sin t|$. Where the inside changes sign, split the integral or use symmetry.')],
    ['Integrating velocity components instead of speed (that gives displacement).', 'Dropping the absolute value in $\\sqrt{u^2} = |u|$, so back-and-forth pieces cancel.', 'Reporting speed as a vector.'],
    'Speed $= \\sqrt{x\'^2 + y\'^2}$.\nDistance $= \\int$ speed $dt$.\nDisplacement $= \\mathbf r(b) - \\mathbf r(a)$, usually different.')


# ------------------------------------------------------------------ 10. polar derivatives
def polar_slope(R, t0):
    Rp = sp.diff(R, th)
    num = Rp * sp.sin(th) + R * sp.cos(th)
    den = Rp * sp.cos(th) - R * sp.sin(th)
    return Rp, num, den, sp.simplify(num.subs(th, t0)), sp.simplify(den.subs(th, t0))


def g_polard(r, tier):
    a, b = rnd(r, 1, 4), rnd(r, 1, 3)
    if tier == 1 or r.random() < 0.5:
        R = r.choice([a + b * sp.cos(th), a + b * sp.sin(th), a * sp.sin(th), a * sp.cos(th), a * th, a * sp.cos(2 * th), a * (1 - sp.cos(th)), a * sp.sin(2 * th)])
        t0 = r.choice(ANGLES + [pi / 2])
        Rp, num, den, nv, dv = polar_slope(R, t0)
        if dv == 0 or sp.simplify(R.subs(th, t0)) == 0:
            return None
        m = sp.simplify(nv / dv)
        x_ = R * sp.cos(th); y_ = R * sp.sin(th)
        assert close(m, (sp.diff(y_, th) / sp.diff(x_, th)).subs(th, t0))
        if tier == 1:
            q = 'Find the slope of the tangent line to the polar curve $r = %s$ at $\\theta = %s$.' % (L(R), L(t0))
            sol = ('Write $x = r\\cos\\theta$, $y = r\\sin\\theta$ and use $\\frac{dy}{dx} = \\frac{dy/d\\theta}{dx/d\\theta}$: $$\\frac{dy}{dx} = \\frac{r\'\\sin\\theta + r\\cos\\theta}{r\'\\cos\\theta - r\\sin\\theta}$$\n'
                   'Here $r\' = %s$. At $\\theta = %s$: $r = %s$, $r\' = %s$.\nNumerator: $%s$. Denominator: $%s$.\n$$\\frac{dy}{dx} = %s$$') % (
                L(Rp), L(t0), L(sp.simplify(R.subs(th, t0))), L(sp.simplify(Rp.subs(th, t0))), L(nv), L(dv), ex(m))
            return P(1, 'pd-slope', q, NUM(m), sol)
        x0, y0 = sp.simplify(x_.subs(th, t0)), sp.simplify(y_.subs(th, t0))
        bi = sp.simplify(y0 - m * x0)
        q = 'Find the $y$-intercept of the tangent line to $r = %s$ at $\\theta = %s$.' % (L(R), L(t0))
        sol = ('Point: $r = %s$, so $x = r\\cos\\theta = %s$ and $y = r\\sin\\theta = %s$.\n'
               'Slope: $r\' = %s$ and $\\dfrac{dy}{dx} = \\dfrac{r\'\\sin\\theta + r\\cos\\theta}{r\'\\cos\\theta - r\\sin\\theta} = \\dfrac{%s}{%s} = %s$.\n'
               'Line: $y - %s = %s\\left(x - %s\\right)$. At $x = 0$: $$y = %s$$') % (
            L(sp.simplify(R.subs(th, t0))), L(x0), L(y0), L(sp.simplify(Rp.subs(th, t0))), L(nv), L(dv), L(m), par(y0), par(m), par(x0), ex(bi))
        return P(2, 'pd-line', q, NUM(bi), sol)
    R, which = r.choice([(a * (1 + sp.cos(th)), 'h'), (a * (1 - sp.cos(th)), 'h'), (2 * a * sp.cos(th), 'h'), (2 * a * sp.sin(th), 'v'), (a * (1 + sp.sin(th)), 'v')])
    x_ = R * sp.cos(th); y_ = R * sp.sin(th)
    dx, dy = sp.diff(x_, th), sp.diff(y_, th)
    zero, other = (dy, dx) if which == 'h' else (dx, dy)
    cands = [s for s in sp.solveset(sp.simplify(zero), th, sp.Interval.open(0, pi / 2) if which == 'h' else sp.Interval.open(-pi / 2, 0)) if sp.simplify(other.subs(th, s)) != 0]
    if which == 'v':
        cands = [s for s in sp.solveset(sp.simplify(zero), th, sp.Interval.open(0, pi / 2)) if sp.simplify(other.subs(th, s)) != 0]
    if len(cands) != 1:
        return None
    s0 = cands[0]
    coord = (y_ if which == 'h' else x_)
    val = sp.simplify(coord.subs(th, s0))
    q = 'The polar curve $r = %s$ has exactly one point with $0 < \\theta < \\frac{\\pi}{2}$ where the tangent line is %s. Find the %s-coordinate of that point.' % (L(R), 'horizontal' if which == 'h' else 'vertical', 'y' if which == 'h' else 'x')
    sol = ('Use $x = r\\cos\\theta = %s$ and $y = r\\sin\\theta = %s$.\n%s tangent: $\\dfrac{d%s}{d\\theta} = 0$ with $\\dfrac{d%s}{d\\theta} \\ne 0$.\n'
           '$\\dfrac{d%s}{d\\theta} = %s$, which is zero in $\\left(0, \\frac{\\pi}{2}\\right)$ at $\\theta = %s$ (and $\\dfrac{d%s}{d\\theta} = %s$ there).\n'
           'The point: $r = %s$, so the %s-coordinate is $$%s$$') % (
        L(sp.expand(x_)), L(sp.expand(y_)), 'Horizontal' if which == 'h' else 'Vertical', 'y' if which == 'h' else 'x', 'x' if which == 'h' else 'y',
        'y' if which == 'h' else 'x', L(sp.simplify(zero)), L(s0), 'x' if which == 'h' else 'y', L(sp.simplify(other.subs(th, s0))), L(sp.simplify(R.subs(th, s0))), 'y' if which == 'h' else 'x', ex(val))
    return P(2, 'pd-hv', q, NUM(val), sol)


L_POLARD = lesson(
    'A polar curve $r = f(\\theta)$ is secretly a parametric curve with $\\theta$ as the parameter: $x = r\\cos\\theta$, $y = r\\sin\\theta$. So slopes work exactly like parametric slopes.',
    [('The formula', 'With $r\' = \\frac{dr}{d\\theta}$, the product rule gives $\\frac{dx}{d\\theta} = r\'\\cos\\theta - r\\sin\\theta$ and $\\frac{dy}{d\\theta} = r\'\\sin\\theta + r\\cos\\theta$, so $$\\frac{dy}{dx} = \\frac{r\'\\sin\\theta + r\\cos\\theta}{r\'\\cos\\theta - r\\sin\\theta}$$\nNote: $\\frac{dr}{d\\theta}$ is **not** the slope. It\'s how fast the distance from the origin changes.'),
     ('Worked example', 'Slope of $r = 1 + \\sin\\theta$ at $\\theta = \\frac{\\pi}{6}$.\n1. $r\' = \\cos\\theta$. At $\\frac\\pi6$: $r = \\frac32$, $r\' = \\frac{\\sqrt3}{2}$.\n2. Top: $\\frac{\\sqrt3}{2}\\cdot\\frac12 + \\frac32\\cdot\\frac{\\sqrt3}{2} = \\sqrt3$.\n3. Bottom: $\\frac{\\sqrt3}{2}\\cdot\\frac{\\sqrt3}{2} - \\frac32\\cdot\\frac12 = 0$.\nBottom is zero and top isn\'t, so the tangent is **vertical** there.'),
     ('Tangent lines and flat spots', 'For the tangent line, get the point from $x = r\\cos\\theta$, $y = r\\sin\\theta$ and use $y - y_0 = m(x - x_0)$.\nHorizontal tangent: $\\frac{dy}{d\\theta} = 0$ (with $\\frac{dx}{d\\theta} \\ne 0$). Vertical tangent: $\\frac{dx}{d\\theta} = 0$ (with $\\frac{dy}{d\\theta} \\ne 0$). It\'s often easiest to write $x$ and $y$ in terms of $\\theta$ first, then differentiate.')],
    ['Using $\\frac{dr}{d\\theta}$ as the slope.', 'Sign slip in the denominator: it\'s $r\'\\cos\\theta - r\\sin\\theta$.', 'Forgetting to convert the point to $(x, y)$ before writing the tangent line.'],
    '$x = r\\cos\\theta$, $y = r\\sin\\theta$.\n$\\frac{dy}{dx} = \\frac{r\'\\sin\\theta + r\\cos\\theta}{r\'\\cos\\theta - r\\sin\\theta}$.\nFlat: top $= 0$. Vertical: bottom $= 0$.')


# ------------------------------------------------------------------ 11. area of a polar region
def g_parea(r, tier):
    a = rnd(r, 1, 5)
    if tier == 1:
        n = r.choice([2, 3, 4, 5])
        R, lo, hi, desc = r.choice([
            (a * sp.sin(th), 0, pi, 'the region enclosed by the circle $r = %s$' % L(a * sp.sin(th))),
            (a * sp.cos(th), -pi / 2, pi / 2, 'the region enclosed by the circle $r = %s$' % L(a * sp.cos(th))),
            (a * (1 + sp.cos(th)), 0, 2 * pi, 'the region enclosed by the cardioid $r = %s$' % L(a * (1 + sp.cos(th)))),
            (a * (1 - sp.sin(th)), 0, 2 * pi, 'the region enclosed by the cardioid $r = %s$' % L(a * (1 - sp.sin(th)))),
            (a * th, 0, r.choice([pi / 2, pi]), None),
            (a * sp.cos(n * th), -pi / (2 * n), pi / (2 * n), 'one petal of the rose $r = %s$' % L(a * sp.cos(n * th)))])
        typ = 'pa-basic'
        if desc is None:
            desc = 'the region bounded by $r = %s$ for $0 \\le \\theta \\le %s$' % (L(R), L(hi))
    else:
        b = rnd(r, 1, 3)
        kind = r.choice(['inner', 'rose', 'exp', 'limacon'])
        if kind == 'inner':
            c = r.choice([2, 3, 4])
            R = 1 + c * sp.cos(th)
            th0 = sp.acos(-sp.Rational(1, c))
            lo, hi = th0, 2 * pi - th0
            desc = 'the inner loop of the limacon $r = %s$' % L(R)
        elif kind == 'rose':
            n = r.choice([2, 3, 4])
            R = a * sp.sin(n * th)
            lo, hi = 0, pi / n
            mult = 2 * n if n % 2 == 0 else n
            I = exact_integral(R ** 2 / 2, th, lo, hi) * mult
            q = 'Find the total area enclosed by the rose $r = %s$ (all petals).' % L(R)
            sol = ('One petal runs from $\\theta = 0$ to $\\theta = %s$ (between consecutive zeros of $%s$). Its area is $$\\frac12\\int_0^{%s} %s\\,d\\theta = %s$$\n'
                   'The rose $r = a\\sin(n\\theta)$ has $%s$ petals when $n = %d$ is %s, so the total is $%d \\times %s = %s$.') % (
                L(hi), L(R), L(hi), L(R ** 2), L(I / mult), mult, n, 'even (2n petals)' if n % 2 == 0 else 'odd (n petals)', mult, par(I / mult), ex(I))
            return P(2, 'pa-hard', q, NUM(I), sol)
        elif kind == 'exp':
            R = sp.exp(b * th / 2) if b != 2 else sp.exp(th)
            lo, hi = 0, r.choice([pi / 2, pi])
            desc = 'the region swept out by $r = %s$ for $0 \\le \\theta \\le %s$' % (L(R), L(hi))
        else:
            c = r.choice([2, 3, 4, 5])
            R = c + b * sp.cos(th) if b < c else c + sp.cos(th)
            lo, hi = 0, 2 * pi
            desc = 'the region enclosed by the limacon $r = %s$' % L(R)
        typ = 'pa-hard'
    I = exact_integral(R ** 2 / 2, th, lo, hi)
    q = 'Find the area of %s.' % desc
    sol = ('Polar area: $A = \\dfrac12\\displaystyle\\int_\\alpha^\\beta r^2\\,d\\theta$.\nThe region is traced once for $%s \\le \\theta \\le %s$%s.\n$$A = \\frac12\\int_{%s}^{%s} %s\\,d\\theta = %s$$%s') % (
        L(lo), L(hi), ' (these are where $r = 0$, the ends of the inner loop: $\\cos\\theta = %s$)' % L(sp.cos(lo)) if typ == 'pa-hard' and R.has(sp.cos) and lo != 0 else '',
        L(lo), L(hi), par(sp.expand(R ** 2)), ex(I),
        '\nUse $\\cos^2 u = \\frac{1 + \\cos 2u}{2}$ (or $\\sin^2 u = \\frac{1 - \\cos 2u}{2}$) to integrate the squared trig terms.' if R.has(sp.sin, sp.cos) else '')
    return P(tier, typ, q, NUM(I), sol)


L_PAREA = lesson(
    'Polar regions are built from thin pie slices, not rectangles. A slice with radius $r$ and angle $d\\theta$ has area $\\frac12 r^2\\,d\\theta$ (it\'s a sliver of a circle).',
    [('The formula', 'The region swept out by $r = f(\\theta)$ from $\\theta = \\alpha$ to $\\theta = \\beta$: $$A = \\frac12\\int_\\alpha^\\beta r^2\\,d\\theta$$\nThe hard part is the limits: pick an interval that traces the region **exactly once**.'),
     ('Worked example', 'Area inside the cardioid $r = 2 + 2\\cos\\theta$.\n1. One trip around is $0 \\le \\theta \\le 2\\pi$.\n2. $r^2 = 4 + 8\\cos\\theta + 4\\cos^2\\theta = 6 + 8\\cos\\theta + 2\\cos 2\\theta$.\n3. $A = \\frac12\\int_0^{2\\pi}(6 + 8\\cos\\theta + 2\\cos 2\\theta)\\,d\\theta = \\frac12(12\\pi) = 6\\pi$.'),
     ('Finding the limits', '- Circle $r = a\\sin\\theta$: traced once on $[0, \\pi]$, not $[0, 2\\pi]$.\n- Rose petal: runs between consecutive zeros of $r$. For $r = \\cos 3\\theta$ that\'s $-\\frac{\\pi}{6}$ to $\\frac{\\pi}{6}$. A rose $r = a\\cos(n\\theta)$ has $n$ petals if $n$ is odd and $2n$ if $n$ is even.\n- Inner loop of a limacon $r = 1 + 2\\cos\\theta$: between the angles where $r = 0$, here $\\frac{2\\pi}{3}$ to $\\frac{4\\pi}{3}$.'),
     ('Integrating trig squares', 'Almost every problem needs $\\cos^2 u = \\frac{1 + \\cos 2u}{2}$ or $\\sin^2 u = \\frac{1 - \\cos 2u}{2}$.')],
    ['Forgetting the $\\frac12$.', 'Using $[0, 2\\pi]$ for $r = a\\sin\\theta$, which traces the circle twice and doubles the area.', 'Integrating $r$ instead of $r^2$.'],
    '$A = \\frac12\\int_\\alpha^\\beta r^2\\,d\\theta$.\nTrace the region once.\nPetals and loops: limits are zeros of $r$.')


# ------------------------------------------------------------------ 12. area between polar curves
def g_pbetween(r, tier):
    c = rnd(r, 1, 4)
    if tier == 1:
        kind = r.choice(['sin-c', 'c-card', 'card-c', 'lens'])
    else:
        kind = r.choice(['cos-card', 'sin-card', 'circ-circ', 'c-limacon'])
    if kind == 'sin-c':
        A_ = c * r.choice([2, 4]) if r.random() < 0.6 else 2 * c
        a1 = sp.asin(sp.Rational(c, A_))
        outer, inner, lo, hi = A_ * sp.sin(th), sp.Integer(c), a1, pi - a1
        desc = 'inside $r = %s$ and outside $r = %d$' % (L(outer), c)
        meet = '$%s = %d$ gives $\\sin\\theta = %s$, so $\\theta = %s$ and $\\theta = %s$' % (L(outer), c, L(sp.Rational(c, A_)), L(lo), L(hi))
    elif kind == 'c-card':
        outer, inner, lo, hi = sp.Integer(c), c * (1 - sp.cos(th)), -pi / 2, pi / 2
        desc = 'inside $r = %d$ and outside $r = %s$' % (c, L(inner))
        meet = '$%s = %d$ gives $\\cos\\theta = 0$, so $\\theta = \\pm\\frac{\\pi}{2}$' % (L(inner), c)
    elif kind == 'card-c':
        outer, inner, lo, hi = c * (1 + sp.cos(th)), sp.Integer(c), -pi / 2, pi / 2
        desc = 'inside $r = %s$ and outside $r = %d$' % (L(outer), c)
        meet = '$%s = %d$ gives $\\cos\\theta = 0$, so $\\theta = \\pm\\frac{\\pi}{2}$' % (L(outer), c)
    elif kind == 'lens':
        I = 2 * exact_integral((c * sp.sin(th)) ** 2 / 2, th, 0, pi / 4)
        q = 'Find the area of the region inside both $r = %s$ and $r = %s$.' % (L(c * sp.sin(th)), L(c * sp.cos(th)))
        sol = ('The circles meet where $%s = %s$, i.e. $\\tan\\theta = 1$, $\\theta = \\frac{\\pi}{4}$ (and at the origin).\n'
               'For $0 \\le \\theta \\le \\frac\\pi4$ the boundary of the shared region is $r = %s$; for $\\frac\\pi4 \\le \\theta \\le \\frac\\pi2$ it\'s $r = %s$. By symmetry the two pieces are equal:\n'
               '$$A = 2\\cdot\\frac12\\int_0^{\\pi/4} %s\\,d\\theta = %s$$') % (L(c * sp.sin(th)), L(c * sp.cos(th)), L(c * sp.sin(th)), L(c * sp.cos(th)), L((c * sp.sin(th)) ** 2), ex(I))
        return P(1, 'pb-lens', q, NUM(I), sol)
    elif kind == 'cos-card':
        outer, inner, lo, hi = 3 * c * sp.cos(th), c * (1 + sp.cos(th)), -pi / 3, pi / 3
        desc = 'inside $r = %s$ and outside $r = %s$' % (L(outer), L(inner))
        meet = '$%s = %s$ gives $\\cos\\theta = \\frac12$, so $\\theta = \\pm\\frac{\\pi}{3}$' % (L(outer), L(inner))
    elif kind == 'sin-card':
        outer, inner, lo, hi = 3 * c * sp.sin(th), c * (1 + sp.sin(th)), pi / 6, 5 * pi / 6
        desc = 'inside $r = %s$ and outside $r = %s$' % (L(outer), L(inner))
        meet = '$%s = %s$ gives $\\sin\\theta = \\frac12$, so $\\theta = \\frac{\\pi}{6}$ and $\\frac{5\\pi}{6}$' % (L(outer), L(inner))
    elif kind == 'circ-circ':
        outer, inner = 2 * c * sp.cos(th), sp.Integer(c)
        lo, hi = -pi / 3, pi / 3
        desc = 'inside $r = %s$ and outside $r = %d$' % (L(outer), c)
        meet = '$%s = %d$ gives $\\cos\\theta = \\frac12$, so $\\theta = \\pm\\frac{\\pi}{3}$' % (L(outer), c)
    else:
        k = r.choice([2, 3])
        outer, inner = c * (k + 2 * sp.cos(th)) / k * 0 + c * (1 + 2 * sp.cos(th)), sp.Integer(c * 2)
        a1 = sp.acos(sp.Rational(1, 2))
        lo, hi = -a1, a1
        desc = 'inside $r = %s$ and outside $r = %d$' % (L(outer), 2 * c)
        meet = '$%s = %d$ gives $\\cos\\theta = \\frac12$, so $\\theta = \\pm\\frac{\\pi}{3}$' % (L(outer), 2 * c)
    # verify the intersection and that outer >= inner in between
    for e in (lo, hi):
        assert close(outer.subs(th, e), inner.subs(th, e))
    for s in (sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(3, 4)):
        assert float((outer - inner).subs(th, lo + (hi - lo) * s)) > 0
    I = exact_integral((outer ** 2 - inner ** 2) / 2, th, lo, hi)
    q = 'Find the area of the region %s.' % desc
    sol = ('Where do they meet? %s.\nBetween those angles $r = %s$ is the outer curve, so $$A = \\frac12\\int_{%s}^{%s}\\left(r_{\\text{out}}^2 - r_{\\text{in}}^2\\right)d\\theta = \\frac12\\int_{%s}^{%s}\\left(%s\\right)d\\theta = %s$$') % (
        meet, L(outer), L(lo), L(hi), L(lo), L(hi), L(sp.expand(outer ** 2 - inner ** 2)), ex(I))
    return P(tier, 'pb-' + ('1' if tier == 1 else '2'), q, NUM(I), sol)


L_PBETWEEN = lesson(
    'For the region between two polar curves, take the big pie slice and cut out the small one: outer radius squared minus inner radius squared.',
    [('The formula', 'If $r_{\\text{out}} \\ge r_{\\text{in}} \\ge 0$ for $\\alpha \\le \\theta \\le \\beta$: $$A = \\frac12\\int_\\alpha^\\beta \\left(r_{\\text{out}}^2 - r_{\\text{in}}^2\\right)d\\theta$$\nIt\'s $r_{\\text{out}}^2 - r_{\\text{in}}^2$, **not** $(r_{\\text{out}} - r_{\\text{in}})^2$.'),
     ('The method', '1. Sketch both curves.\n2. Find where they meet: set the $r$\'s equal and solve for $\\theta$.\n3. Decide which one is outside in the region you want.\n4. Integrate.'),
     ('Worked example', 'Inside $r = 3\\sin\\theta$, outside $r = 1 + \\sin\\theta$.\n1. Meet: $3\\sin\\theta = 1 + \\sin\\theta$, so $\\sin\\theta = \\frac12$: $\\theta = \\frac\\pi6, \\frac{5\\pi}{6}$.\n2. $A = \\frac12\\int_{\\pi/6}^{5\\pi/6}\\left(9\\sin^2\\theta - (1 + \\sin\\theta)^2\\right)d\\theta = \\frac12\\int_{\\pi/6}^{5\\pi/6}\\left(8\\sin^2\\theta - 2\\sin\\theta - 1\\right)d\\theta = \\pi$.'),
     ('Regions inside both', 'For the overlap of two curves, the boundary switches curves at the intersection. Split the integral there and use whichever curve is **inner** on each piece. Symmetry often lets you compute one piece and double it.')],
    ['Squaring the difference instead of taking the difference of squares.', 'Missing an intersection (the origin can be one that the equation doesn\'t show, because the curves pass through it at different angles).', 'Using the outer curve for the "inside both" region; there you need the inner one on each piece.'],
    '$A = \\frac12\\int (r_{\\text{out}}^2 - r_{\\text{in}}^2)\\,d\\theta$.\nLimits: solve $r_1 = r_2$.\n"Inside both": split and use the inner curve.')


# ------------------------------------------------------------------ 13. polar arc length
def g_parc(r, tier):
    a = rnd(r, 1, 4)
    if tier == 1:
        R, spd, lo, hi, desc = r.choice([
            (a * (1 + sp.cos(th)), 2 * a * sp.Abs(sp.cos(th / 2)), 0, 2 * pi, 'the entire cardioid $r = %s$'),
            (2 * a * sp.cos(th), 2 * a + 0 * th, 0, pi, 'the circle $r = %s$'),
            (sp.exp(th), sp.sqrt(2) * sp.exp(th), 0, r.choice([1, 2, pi / 2, pi]), None),
            (th ** 2, th * sp.sqrt(th ** 2 + 4), 0, r.choice([1, 2, sp.sqrt(5), 2 * sp.sqrt(3)]), None),
            (2 * a * sp.sin(th), 2 * a + 0 * th, 0, pi, 'the circle $r = %s$')])
        typ = 'pl-1'
    else:
        R, spd, lo, hi, desc = r.choice([
            (a * (1 - sp.cos(th)), 2 * a * sp.Abs(sp.sin(th / 2)), 0, r.choice([pi, pi / 2, 2 * pi]), None),
            (a * th, a * sp.sqrt(1 + th ** 2), 0, r.choice([1, 2, pi, 2 * pi]), None),
            (a * sp.sin(th / 2) ** 2, a * sp.Abs(sp.sin(th / 2)), 0, r.choice([pi, 2 * pi]), None),
            (sp.exp(2 * th), sp.sqrt(5) * sp.exp(2 * th), 0, r.choice([1, sp.log(2)]), None),
            (1 + sp.sin(th) * 0 + 2 * sp.cos(th), sp.sqrt(5 + 4 * sp.cos(th)), 0, pi, None),
            (a * sp.cos(th / 3) ** 3, a * sp.cos(th / 3) ** 2, 0, r.choice([3 * pi / 2, 3 * pi / 4]), None)])
        typ = 'pl-2'
    if desc is None:
        desc = 'the curve $r = %%s$ for $%s \\le \\theta \\le %s$' % (L(lo), L(hi))
    desc = desc % L(R)
    pts = [lo + (hi - lo) * s for s in (sp.Rational(1, 7), sp.Rational(1, 2), sp.Rational(5, 6))]
    for p in pts:
        assert close(sp.sqrt((R ** 2 + sp.diff(R, th) ** 2).subs(th, p)), spd.subs(th, p)), (R, spd, p)
    num = num_integral(spd, th, lo, hi)
    val = pretty(num)
    try:
        ev = sp.simplify(sp.integrate(spd, (th, lo, hi)))
        if close(ev, num) and len(L(ev)) < 60:
            val = ev
    except Exception:
        pass
    q = 'Find the length of %s.' % desc
    sol = ('Polar arc length: $L = \\displaystyle\\int_\\alpha^\\beta \\sqrt{r^2 + \\left(\\frac{dr}{d\\theta}\\right)^2}\\,d\\theta$.\n'
           '$r = %s$, $\\dfrac{dr}{d\\theta} = %s$, and $$\\sqrt{r^2 + (r\')^2} = \\sqrt{%s} = %s$$\n$$L = %s = %s$$') % (
        L(R), L(sp.diff(R, th)), L(sp.simplify(R ** 2 + sp.diff(R, th) ** 2)), L(spd), integral(spd, L(lo), L(hi), '\\theta'), ex(val))
    return P(tier, typ, q, NUM(val), sol)


L_PARC = lesson(
    'Treat the polar curve as parametric ($x = r\\cos\\theta$, $y = r\\sin\\theta$), plug into the parametric arc length formula, and a lot cancels.',
    [('The formula', '$$L = \\int_\\alpha^\\beta \\sqrt{r^2 + \\left(\\frac{dr}{d\\theta}\\right)^2}\\,d\\theta$$\n(Expanding $\\left(\\frac{dx}{d\\theta}\\right)^2 + \\left(\\frac{dy}{d\\theta}\\right)^2$ gives exactly $r^2 + (r\')^2$, thanks to $\\sin^2 + \\cos^2 = 1$.)'),
     ('Worked example', 'Length of the cardioid $r = 1 + \\cos\\theta$.\n1. $r\' = -\\sin\\theta$, so $r^2 + r\'^2 = 1 + 2\\cos\\theta + \\cos^2\\theta + \\sin^2\\theta = 2 + 2\\cos\\theta$.\n2. Half-angle identity: $2 + 2\\cos\\theta = 4\\cos^2\\frac\\theta2$, so $\\sqrt{\\cdot} = 2\\left|\\cos\\frac\\theta2\\right|$.\n3. $\\cos\\frac\\theta2 \\ge 0$ on $[0, \\pi]$, so use symmetry: $L = 2\\int_0^\\pi 2\\cos\\frac\\theta2\\,d\\theta = 8$.'),
     ('Tricks that come up', '- $1 \\pm \\cos\\theta = 2\\cos^2\\frac\\theta2$ or $2\\sin^2\\frac\\theta2$.\n- For $r = e^{k\\theta}$: $r^2 + r\'^2 = (1 + k^2)e^{2k\\theta}$, so the root is $\\sqrt{1 + k^2}\\,e^{k\\theta}$.\n- Watch absolute values after taking square roots, and make sure the interval traces the curve once.')],
    ['Forgetting the $r^2$ term (using only $(dr/d\\theta)^2$).', 'Dropping the absolute value after a half-angle identity, so pieces cancel and you get $0$.', 'Using an interval that traces the curve twice.'],
    '$L = \\int \\sqrt{r^2 + (dr/d\\theta)^2}\\,d\\theta$.\nHalf-angle identities tame cardioids.\nWatch $|\\cdot|$ and tracing once.')


# ------------------------------------------------------------------ 14. conics in polar form
CONIC = ['Ellipse', 'Parabola', 'Hyperbola']


def conic_eq(r):
    num = rnd(r, 2, 12)
    c = rnd(r, 1, 5)
    b = r.choice([c, rnd(r, 1, 6, (c,))])
    sign = r.choice(['+', '-'])
    trig = r.choice(['cos', 'sin'])
    e = sp.Rational(b, c)
    d = sp.Rational(num, b)
    return num, c, b, sign, trig, e, d


def conic_tex(num, c, b, sign, trig):
    return 'r = \\dfrac{%d}{%d %s %s\\%s\\theta}' % (num, c, sign, '' if b == 1 else b, trig)


def g_conic(r, tier):
    num, c, b, sign, trig, e, d = conic_eq(r)
    eq = conic_tex(num, c, b, sign, trig)
    if math.gcd(math.gcd(num, c), b) > 1:
        return None
    Rexpr = num / (c + (1 if sign == '+' else -1) * b * (sp.cos(th) if trig == 'cos' else sp.sin(th)))
    norm = 'This is already in the standard form $r = \\dfrac{ed}{1 %s e\\%s\\theta}$' % (sign, trig) if c == 1 else ''
    norm = (norm + '.' if c == 1 else 'Divide top and bottom by $%d$ to get the standard form $r = \\dfrac{ed}{1 %s e\\%s\\theta}$: $$r = \\dfrac{%s}{1 %s %s\\%s\\theta}$$ So $e = %s$%s.' % (
        c, sign, trig, L(sp.Rational(num, c)), sign, L(e) if e != 1 else '', trig, L(e), ' and $ed = %s$, giving $d = %s$' % (L(sp.Rational(num, c)), L(d))))
    if c == 1:
        norm += ' So $e = %s$ and $ed = %d$, giving $d = %s$.' % (L(e), num, L(d))
    idx = 0 if e < 1 else 1 if e == 1 else 2
    if tier == 1:
        if r.random() < 0.5:
            q = 'What kind of conic is $%s$?' % eq
            sol = norm + '\nThe eccentricity decides it: $e < 1$ ellipse, $e = 1$ parabola, $e > 1$ hyperbola. Here $e = %s$, so it\'s a **%s**.' % (L(e), CONIC[idx].lower())
            return P(1, 'conic-type', q, CHOICE(CONIC, idx), sol)
        q = 'Find the eccentricity of the conic $%s$.' % eq
        sol = norm + '\nThe eccentricity is the coefficient of the trig term once the constant in the denominator is $1$: $e = %s$.' % L(e)
        return P(1, 'conic-e', q, NUM(e), sol)
    kind = r.choice(['directrix', 'vertices', 'axis'])
    if kind == 'directrix':
        sgn = 1 if sign == '+' else -1
        var = 'x' if trig == 'cos' else 'y'
        val = sgn * d
        q = 'The conic $%s$ has a focus at the pole. Its directrix is the line $%s = k$. Find $k$.' % (eq, var)
        sol = norm + '\nIn $r = \\dfrac{ed}{1 \\pm e\\%s\\theta}$, the directrix is $%s = \\pm d$: a $+$ sign puts it at $%s = d$ and a $-$ sign at $%s = -d$. Here the sign is $%s$, so the directrix is $%s = %s$.' % (
            trig, var, var, var, sign, var, L(val))
        return P(2, 'conic-dir', q, NUM(val), sol)
    if e >= 1 and kind == 'axis':
        return None
    angs = (0, pi) if trig == 'cos' else (pi / 2, 3 * pi / 2)
    rv = [sp.simplify(Rexpr.subs(th, a_)) for a_ in angs]
    if any(v.has(sp.zoo) or v == sp.zoo for v in rv):
        kind = 'parab'
    if e == 1:
        # parabola: one vertex, distance d/2 from the pole
        good = [v for v in rv if v.is_finite]
        assert len(good) == 1
        val = good[0]
        assert val == d / 2
        q = 'The parabola $%s$ has its focus at the pole. How far is its vertex from the focus?' % eq
        sol = norm + '\nIt\'s a parabola ($e = 1$). The vertex is on the axis, at the angle where the denominator is largest: there $r = %s$. (Equivalently, the vertex is halfway between the focus and the directrix, $\\frac d2 = %s$.)' % (L(val), L(d / 2))
        return P(2, 'conic-parab', q, NUM(val), sol)
    if kind == 'vertices' or kind == 'axis':
        if e > 1:
            dist = abs(abs(rv[0]) - abs(rv[1]))
            q = 'Find the distance between the two vertices of the hyperbola $%s$.' % eq
            sol = norm + '\nVertices lie on the axis: plug in $\\theta = %s$ and $\\theta = %s$ to get $r = %s$ and $r = %s$. One is negative, which means that vertex sits on the opposite side of the pole, so both vertices are on the same side. The distance between them is $$\\left|\\,|%s| - |%s|\\,\\right| = %s$$' % (
                L(angs[0]), L(angs[1]), L(rv[0]), L(rv[1]), L(rv[0]), L(rv[1]), L(dist))
            return P(2, 'conic-hyp', q, NUM(dist), sol)
        major = rv[0] + rv[1]
        assert major == 2 * e * d / (1 - e ** 2)
        q = 'Find the length of the major axis of the ellipse $%s$.' % eq
        sol = norm + '\nThe vertices are on the axis: $\\theta = %s$ gives $r = %s$ and $\\theta = %s$ gives $r = %s$. They are on opposite sides of the focus, so the major axis is $$2a = %s + %s = %s$$' % (
            L(angs[0]), L(rv[0]), L(angs[1]), L(rv[1]), L(rv[0]), L(rv[1]), L(major))
        return P(2, 'conic-axis', q, NUM(major), sol)
    return None


L_CONIC = lesson(
    'In polar coordinates with a focus at the origin, every conic (ellipse, parabola, hyperbola) has the same simple equation. One number, the eccentricity $e$, decides which one you get.',
    [('The standard forms', '$$r = \\frac{ed}{1 \\pm e\\cos\\theta} \\qquad \\text{or} \\qquad r = \\frac{ed}{1 \\pm e\\sin\\theta}$$\n- Focus at the pole, directrix at distance $d$.\n- $\\cos$: directrix vertical, $x = d$ for $+$ and $x = -d$ for $-$. $\\sin$: directrix horizontal, $y = \\pm d$ the same way.\n- $e < 1$: ellipse. $e = 1$: parabola. $e > 1$: hyperbola.'),
     ('Get the 1 first', 'The constant in the denominator has to be $1$ before you read off $e$. Example: $r = \\frac{12}{3 + 2\\cos\\theta}$. Divide top and bottom by 3: $r = \\frac{4}{1 + \\frac23\\cos\\theta}$. So $e = \\frac23$ (ellipse), $ed = 4$, $d = 6$, directrix $x = 6$.'),
     ('Vertices and axes', 'The vertices sit on the axis, so plug in $\\theta = 0$ and $\\pi$ (for $\\cos$) or $\\frac\\pi2$ and $\\frac{3\\pi}2$ (for $\\sin$).\nIn the example: $r(0) = \\frac{12}{5}$ and $r(\\pi) = 12$. Those vertices are on opposite sides of the focus, so the major axis is $2a = \\frac{12}{5} + 12 = \\frac{72}{5}$.\nFor a hyperbola one of these $r$ values comes out negative: that vertex is on the other side of the pole, so subtract absolute values instead.\nFor a parabola only one angle gives a vertex (the other makes the denominator $0$).')],
    ['Reading $e$ before making the constant term 1 (in $\\frac{12}{3 + 2\\cos\\theta}$, $e$ is $\\frac23$, not $2$).', 'Getting the directrix side wrong: $-$ in the denominator puts it on the negative side.', 'Adding the two vertex distances for a hyperbola.'],
    '$r = \\frac{ed}{1 \\pm e\\cos\\theta}$ (or $\\sin$).\nMake the constant 1, then read $e$.\n$e<1$ ellipse, $=1$ parabola, $>1$ hyperbola.\nVertices: plug in the axis angles.')


SKILLS = {
    'dy-dx-for-parametric-curves': (L_DYDX, g_dydx),
    'second-derivatives-of-parametric-curves': (L_D2, g_d2),
    'horizontal-and-vertical-tangents': (L_HV, g_hv),
    'arc-length-of-parametric-curves': (L_ARCP, g_arcp),
    'area-under-a-parametric-curve': (L_AREAP, g_areap),
    'surface-area-for-parametric-curves': (L_SURFP, g_surfp),
    'vector-valued-functions-derivatives-and-integral': (L_VECF, g_vecf),
    'planar-motion-with-vector-valued-functions': (L_MOTION, g_motion),
    'speed-and-total-distance': (L_SPEED, g_speed),
    'polar-derivatives-and-tangent-lines': (L_POLARD, g_polard),
    'area-of-a-polar-region': (L_PAREA, g_parea),
    'area-between-two-polar-curves': (L_PBETWEEN, g_pbetween),
    'arc-length-in-polar-coordinates': (L_PARC, g_parc),
    'conic-sections-in-polar-form': (L_CONIC, g_conic),
}
