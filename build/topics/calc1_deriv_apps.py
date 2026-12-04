"""Calculus 1 · Applications of derivatives."""
import sympy as sp
from framework import *

TOPIC = 'deriv-apps'
D = sp.diff
t = sp.Symbol('t', real=True)
MAXMIN = ['Local maximum', 'Local minimum', 'Neither']


def ex(v, d=4):
    v = sp.nsimplify(v) if isinstance(v, float) else sp.sympify(v)
    return L(v) + ('' if v.is_Rational else r' \approx ' + num_str(float(v), d))


def tL(e):
    return L(e).replace('x', 't')


def cubic_with_crit(r, lo=-4, hi=4, a=None):
    """f = a(x^3/3 - (p+q)x^2/2 + pqx) + c, critical points p < q (integers)."""
    p, q = sorted(r.sample(range(lo, hi + 1), 2))
    a = a or r.choice([1, 2, 3, -1, -2])
    c = rnd(r, -5, 5)
    f = a * (2 * x ** 3 - 3 * (p + q) * x ** 2 + 6 * p * q * x) + c
    return sp.expand(f), p, q, a


# ------------------------------------------------------------------ 1 related rates
def g_related(r, tier):
    if tier == 1:
        fam = r.choice(['circle', 'sphere', 'square', 'cube'])
        if fam == 'circle':
            rate, R = rnd(r, 2, 6), rnd(r, 3, 20)
            val = 2 * sp.pi * R * rate
            q = 'A ripple spreads out in a circle. Its radius grows at $%d$ cm/s. How fast is the area growing (in cm$^2$/s) when the radius is $%d$ cm?' % (rate, R)
            sol = 'Relate the quantities: $A = \\pi r^2$. Differentiate with respect to time: $\\frac{dA}{dt} = 2\\pi r\\frac{dr}{dt}$.\nPlug in $r = %d$, $\\frac{dr}{dt} = %d$: $$\\frac{dA}{dt} = 2\\pi(%d)(%d) = %s$$' % (R, rate, R, rate, ex(val))
        elif fam == 'sphere':
            dV, R = rnd(r, 10, 100), rnd(r, 2, 10)
            val = sp.Rational(dV, 4) / (sp.pi * R ** 2)
            q = 'Air is pumped into a spherical balloon at $%d$ cm$^3$/s. How fast is the radius increasing (in cm/s) when the radius is $%d$ cm?' % (dV, R)
            sol = '$V = \\frac43\\pi r^3$, so $\\frac{dV}{dt} = 4\\pi r^2\\frac{dr}{dt}$.\nSolve: $\\frac{dr}{dt} = \\frac{dV/dt}{4\\pi r^2} = \\frac{%d}{4\\pi(%d)} = %s$ cm/s.' % (dV, R * R, ex(val))
        elif fam == 'square':
            rate, s = rnd(r, 1, 5), rnd(r, 2, 15)
            val = 2 * s * rate
            q = 'The side of a square grows at $%d$ m/min. How fast is its area increasing (in m$^2$/min) when the side is $%d$ m?' % (rate, s)
            sol = '$A = s^2$, so $\\frac{dA}{dt} = 2s\\frac{ds}{dt} = 2(%d)(%d) = %d$.' % (s, rate, val)
        else:
            dV, s = rnd(r, 5, 60), rnd(r, 2, 8)
            val = sp.Rational(dV, 3 * s * s)
            q = 'An ice cube melts so that its volume decreases at $%d$ cm$^3$/min. How fast is the side length decreasing (in cm/min) when the side is $%d$ cm? Give a positive number.' % (dV, s)
            sol = '$V = s^3$, so $\\frac{dV}{dt} = 3s^2\\frac{ds}{dt}$. With $\\frac{dV}{dt} = -%d$: $\\frac{ds}{dt} = \\frac{-%d}{3(%d)} = -%s$, so the side shrinks at $%s$ cm/min.' % (dV, dV, s * s, L(val), ex(val))
        return P(1, 'rr-' + fam, q, NUM(val), sol)
    fam = r.choice(['ladder', 'cone', 'cars', 'shadow'])
    if fam == 'ladder':
        Lh, xb = r.choice([(5, 3), (5, 4), (10, 6), (10, 8), (13, 5), (13, 12), (17, 8), (25, 7)])
        v = rnd(r, 1, 4)
        yb = sp.sqrt(Lh ** 2 - xb ** 2)
        val = sp.Rational(xb * v, 1) / yb
        q = 'A $%d$ ft ladder leans against a wall. The bottom slides away from the wall at $%d$ ft/s. How fast is the top sliding down (in ft/s) when the bottom is $%d$ ft from the wall? Give a positive number.' % (Lh, v, xb)
        sol = '$x^2 + y^2 = %d$. Differentiate: $2x\\frac{dx}{dt} + 2y\\frac{dy}{dt} = 0$.\nWhen $x = %d$, $y = \\sqrt{%d - %d} = %s$.\n$\\frac{dy}{dt} = -\\frac{x}{y}\\frac{dx}{dt} = -\\frac{%d}{%s}(%d) = -%s$. So the top slides down at $%s$ ft/s.' % (Lh * Lh, xb, Lh * Lh, xb * xb, L(yb), xb, L(yb), v, L(val), ex(val))
        return P(2, 'rr-ladder', q, NUM(val), sol)
    if fam == 'cone':
        Hc, Rc = r.choice([(10, 5), (12, 4), (9, 3), (8, 4), (6, 3)])
        dV, hh = rnd(r, 2, 12), rnd(r, 2, Hc - 1)
        k = sp.Rational(Rc, Hc)
        val = dV / (sp.pi * k ** 2 * hh ** 2)
        q = 'Water pours into an upside-down cone (point down) at $%d$ ft$^3$/min. The cone is $%d$ ft tall with top radius $%d$ ft. How fast is the water level rising (in ft/min) when the water is $%d$ ft deep?' % (dV, Hc, Rc, hh)
        sol = ('Similar triangles: $\\frac{r}{h} = \\frac{%d}{%d}$, so $r = %sh$. Then $V = \\frac13\\pi r^2h = \\frac13\\pi\\left(%s\\right)^2h^3$.\n'
               '$\\frac{dV}{dt} = \\pi\\left(%s\\right)^2h^2\\frac{dh}{dt}$. With $h = %d$: $$\\frac{dh}{dt} = \\frac{%d}{\\pi\\cdot %s\\cdot %d} = %s$$') % (Rc, Hc, L(k), L(k), L(k), hh, dV, L(k ** 2), hh * hh, ex(val))
        return P(2, 'rr-cone', q, NUM(val), sol)
    if fam == 'cars':
        a, b = r.choice([(3, 4), (6, 8), (5, 12), (8, 15), (9, 12)])
        va, vb = rnd(r, 30, 70), rnd(r, 30, 70)
        z = sp.sqrt(a * a + b * b)
        val = sp.Rational(a * va + b * vb, 1) / z
        q = 'Car A drives east from an intersection at $%d$ mph, and car B drives north from it at $%d$ mph. How fast is the distance between them growing when A is $%d$ miles and B is $%d$ miles from the intersection?' % (va, vb, a, b)
        sol = '$z^2 = x^2 + y^2$, so $z\\frac{dz}{dt} = x\\frac{dx}{dt} + y\\frac{dy}{dt}$. Here $z = \\sqrt{%d^2 + %d^2} = %s$.\n$$\\frac{dz}{dt} = \\frac{%d(%d) + %d(%d)}{%s} = %s \\text{ mph}$$' % (a, b, L(z), a, va, b, vb, L(z), ex(val))
        return P(2, 'rr-cars', q, NUM(val), sol)
    H, hp, v = r.choice([15, 12, 18, 20]), r.choice([5, 6]), rnd(r, 3, 6)
    val = sp.Rational(hp * v, H - hp)
    q = 'A person $%d$ ft tall walks away from a $%d$ ft streetlight at $%d$ ft/s. How fast is the length of their shadow growing (in ft/s)?' % (hp, H, v)
    sol = 'Let $x$ = distance from the pole, $s$ = shadow length. Similar triangles: $\\frac{%d}{x + s} = \\frac{%d}{s}$, so $%ds = %d(x + s)$, i.e. $%ds = %dx$.\nDifferentiate: $%d\\frac{ds}{dt} = %d\\frac{dx}{dt} = %d$, so $\\frac{ds}{dt} = %s$ ft/s.' % (H, hp, H, hp, H - hp, hp, H - hp, hp, hp * v, ex(val))
    return P(2, 'rr-shadow', q, NUM(val), sol)


L_RELATED = lesson(
    'In related rates problems, several quantities change over time and are tied together by an equation. Differentiating that equation with respect to time links their rates.',
    [('The method', '1. Draw a picture and name the variables. Write down which rates you know and which one you want.\n2. Find an equation relating the quantities (geometry: Pythagoras, area, volume, similar triangles).\n3. Differentiate both sides with respect to $t$ (chain rule: $\\frac{d}{dt}r^2 = 2r\\frac{dr}{dt}$).\n4. **Only now** plug in the numbers for the specific moment and solve.'),
     ('Worked example', 'A $10$ ft ladder slides down a wall. The bottom moves out at $2$ ft/s. How fast does the top drop when the bottom is $6$ ft out?\n- $x^2 + y^2 = 100$.\n- $2x\\frac{dx}{dt} + 2y\\frac{dy}{dt} = 0$.\n- At that moment $x = 6$, $y = 8$: $12(2) + 16\\frac{dy}{dt} = 0$, so $\\frac{dy}{dt} = -1.5$ ft/s. The top drops at $1.5$ ft/s.'),
     ('Cones and shadows', 'When an equation has an extra variable you don\'t have a rate for, use similar triangles to remove it **before** differentiating. In a cone with height $10$ and radius $5$, $r = \\frac h2$, so $V = \\frac13\\pi\\left(\\frac h2\\right)^2h = \\frac{\\pi h^3}{12}$.')],
    ['Plugging in numbers before differentiating (that turns variables into constants and kills their rates).', 'Sign errors: a decreasing quantity has a negative rate.', 'Forgetting the chain rule factor like $\\frac{dr}{dt}$.'],
    'Picture, variables, equation.\nDifferentiate with respect to $t$.\nThen plug in the moment\'s values.\nShrinking means a negative rate.')


# ------------------------------------------------------------------ 2 EVT
EVTO = ['Yes, both are guaranteed', 'No, the theorem does not guarantee them']


def g_evt(r, tier):
    if tier == 1 and r.random() < 0.5:
        a, b = rnd(r, -3, 0), rnd(r, 1, 4)
        kind = r.choice(['closed-cont', 'open', 'jump', 'asym', 'closed-cont'])
        if kind == 'closed-cont':
            q = '$f$ is continuous on $[%d, %d]$. Does the Extreme Value Theorem guarantee that $f$ has an absolute maximum and an absolute minimum on $[%d, %d]$?' % (a, b, a, b)
            sol = 'Both hypotheses hold: $f$ is continuous and the interval is closed and bounded. So yes, the EVT guarantees both.'
            return P(1, 'evt-hyp', q, CHOICE(EVTO, 0), sol)
        if kind == 'open':
            q = '$f$ is continuous on the open interval $(%d, %d)$. Does the Extreme Value Theorem guarantee an absolute maximum and minimum there?' % (a, b)
            sol = 'No. The EVT needs a **closed** interval. On an open interval the function can approach a value at an endpoint without ever reaching it (like $f(x) = x$ on $(0, 1)$).'
        elif kind == 'jump':
            q = '$f$ is defined on $[%d, %d]$ but has a jump discontinuity at $x = %d$. Does the Extreme Value Theorem guarantee an absolute maximum and minimum?' % (a, b, (a + b) // 2)
            sol = 'No. The EVT needs $f$ to be **continuous** on the whole closed interval. (It might still have extrema, but nothing is guaranteed.)'
        else:
            q = 'Does the Extreme Value Theorem guarantee that $f(x) = \\dfrac{1}{x}$ has an absolute maximum and minimum on $[%d, %d]$?' % (a if a < 0 else -1, b)
            sol = 'No. $\\frac1x$ is not continuous at $x = 0$, which is inside the interval. In fact it blows up there, so it has no maximum or minimum at all.'
        return P(1, 'evt-hyp', q, CHOICE(EVTO, 1), sol)
    f, p, q0, a = cubic_with_crit(r, -2, 2, r.choice([1, -1]))
    lo, hi = p - rnd(r, 1, 2), q0 + rnd(r, 1, 2)
    cands = [lo, p, q0, hi]
    vals = {c: f.subs(x, c) for c in cands}
    want = r.choice(['max', 'min'])
    best = max(vals.values()) if want == 'max' else min(vals.values())
    ys = [float(v) for v in vals.values()]
    ymin, ymax = min(ys), max(ys)
    pad = max(2, (ymax - ymin) * 0.15)
    g = GRAPH((lo - 1, hi + 1), (sp.floor(ymin - pad), sp.ceiling(ymax + pad)), curves=[(f, lo, hi)], dots=[(lo, vals[lo]), (hi, vals[hi])], grid=max(1, int((ymax - ymin) // 8) or 1), alt='Graph of f on a closed interval')
    q = 'Here is the graph of $f(x) = %s$ on $[%d, %d]$.%sWhat is the absolute %s value of $f$ on this interval?' % (L(f), lo, hi, g, 'maximum' if want == 'max' else 'minimum')
    sol = 'The EVT guarantees an absolute %s since $f$ is a polynomial on a closed interval. It occurs at a critical point or an endpoint.\n$f\'(x) = %s = 0$ at $x = %d, %d$. Compare values:\n' % (want, L(sp.factor(D(f, x))), p, q0) + '\n'.join('- $f(%d) = %s$' % (c, L(vals[c])) for c in cands) + '\nThe absolute %s is $%s$.' % ('maximum' if want == 'max' else 'minimum', L(best))
    return P(tier, 'evt-value', q, NUM(best), sol)


L_EVT = lesson(
    'The Extreme Value Theorem promises that, under the right conditions, a function actually reaches a highest and a lowest value. It\'s what makes "find the max on $[a, b]$" a sensible question.',
    [('The theorem', 'If $f$ is **continuous** on a **closed** interval $[a, b]$, then $f$ has an absolute maximum and an absolute minimum on $[a, b]$.\nBoth conditions matter:\n- $f(x) = x$ on the open interval $(0, 1)$ gets close to 1 but never reaches it: no max.\n- $f(x) = \\frac1x$ on $[-1, 1]$ blows up at $0$: no max or min.'),
     ('Where extremes hide', 'The theorem says they exist; to find them, note they can only occur at **critical points** (where $f\' = 0$ or $f\'$ doesn\'t exist) or at the **endpoints**. Check those few candidates and compare values.' + GRAPH((-2, 4), (-4, 6), curves=[(x ** 3 - 3 * x ** 2 + 2, -1, 3)], dots=[(-1, -2), (3, 2), (0, 2), (2, -2)], alt='A cubic on [-1, 3]: the max is reached at x = 0 and x = 3, the min at x = -1 and x = 2') + 'For $f(x) = x^3 - 3x^2 + 2$ on $[-1, 3]$: critical points $0$ and $2$. Values: $f(-1) = -2$, $f(0) = 2$, $f(2) = -2$, $f(3) = 2$. Max $2$, min $-2$.')],
    ['Applying the EVT on an open interval or across a discontinuity.', 'Thinking the EVT tells you **where** the extremes are (it only says they exist).', 'Forgetting to check the endpoints.'],
    'Continuous + closed interval $\\Rightarrow$ absolute max and min exist.\nThey occur at critical points or endpoints.')


# ------------------------------------------------------------------ 3 critical points
def g_crit(r, tier):
    if tier == 1:
        f, p, q0, a = cubic_with_crit(r)
        ask = r.choice(['larger', 'smaller', 'sum'])
        val = q0 if ask == 'larger' else p if ask == 'smaller' else p + q0
        q = 'Find the critical numbers of $f(x) = %s$. Enter the %s.' % (L(f), {'larger': 'larger one', 'smaller': 'smaller one', 'sum': 'sum of the critical numbers'}[ask])
        sol = 'Critical numbers are where $f\'(x) = 0$ or $f\'$ is undefined. $f\'(x) = %s = %s$, defined everywhere.\nIt\'s zero at $x = %d$ and $x = %d$. The %s is $%d$.' % (L(D(f, x)), L(sp.factor(D(f, x))), p, q0, {'larger': 'larger', 'smaller': 'smaller', 'sum': 'sum'}[ask], val)
        assert sorted(sp.solve(D(f, x), x)) == [p, q0]
        return P(1, 'cp-poly', q, NUM(val), sol)
    fam = r.choice(['root', 'rat', 'exp', 'count'])
    if fam == 'root':
        k = rnd(r, 1, 6)
        f = x ** sp.Rational(2, 3) * (x - 5 * k)
        cps = [0, 2 * k]
        ask = r.choice(['larger', 'count'])
        val = 2 * k if ask == 'larger' else 2
        q = 'Find the critical numbers of $f(x) = x^{2/3}(x - %d)$. %s' % (5 * k, 'Enter the larger one.' if ask == 'larger' else 'How many are there?')
        sol = 'Expand: $f = x^{5/3} - %dx^{2/3}$. $f\'(x) = \\frac53x^{2/3} - \\frac{%d}{3}x^{-1/3} = \\frac{5x - %d}{3x^{1/3}}$.\n- $f\'(x) = 0$ when $5x = %d$, i.e. $x = %d$.\n- $f\'$ is undefined at $x = 0$ (but $f(0)$ is defined), so $0$ is also critical.\nCritical numbers: $0$ and $%d$.' % (5 * k, 10 * k, 10 * k, 10 * k, 2 * k, 2 * k)
        assert sp.solve(D(f, x), x) == [2 * k]
        return P(2, 'cp-root', q, NUM(val), sol)
    if fam == 'rat':
        a = rnd(r, 1, 6)
        f = x / (x ** 2 + a * a)
        q = 'Find the critical numbers of $f(x) = %s$. Enter the positive one.' % L(f)
        sol = 'Quotient rule: $f\'(x) = \\frac{(x^2 + %d) - x(2x)}{(x^2 + %d)^2} = \\frac{%d - x^2}{(x^2 + %d)^2}$. The bottom is never $0$. The top is $0$ at $x = \\pm %d$. Positive one: $%d$.' % (a * a, a * a, a * a, a * a, a, a)
        return P(2, 'cp-rat', q, NUM(a), sol)
    if fam == 'exp':
        k = rnd(r, 1, 4); n = rnd(r, 1, 3)
        f = x ** n * sp.exp(-k * x) if n > 1 else x * sp.exp(-k * x)
        crit = [c for c in sp.solve(D(f, x), x) if c != 0]
        val = crit[0]
        q = 'Find the nonzero critical number of $f(x) = %s$.' % L(f)
        sol = '$f\'(x) = %s$. Since $e^{-%dx} > 0$, set the rest to $0$: $x = %s$%s.' % (L(sp.factor(D(f, x))), k, L(val), ' (and $x = 0$)' if n > 1 else '')
        return P(2, 'cp-exp', q, NUM(val), sol)
    f = x ** 4 - 2 * rnd(r, 1, 9) * x ** 2 if r.random() < 0.6 else x ** 3 + rnd(r, 1, 5) * x
    cps = sp.solve(D(f, x), x)
    real = [c for c in cps if c.is_real]
    q = 'How many critical numbers does $f(x) = %s$ have?' % L(f)
    sol = '$f\'(x) = %s = %s$. Real solutions: %s. So there %s.' % (L(D(f, x)), L(sp.factor(D(f, x))), ', '.join('$%s$' % L(c) for c in real) if real else 'none (it\'s always positive)', 'is 1' if len(real) == 1 else 'are %d' % len(real))
    return P(2, 'cp-count', q, NUM(len(real)), sol)


L_CRIT = lesson(
    'Critical points are the candidates for peaks and valleys. A smooth function can only turn around where its slope is zero or where the slope doesn\'t exist.',
    [('Definition', 'A **critical number** of $f$ is a number $c$ in the domain of $f$ where $f\'(c) = 0$ **or** $f\'(c)$ does not exist.\nFermat\'s theorem: if $f$ has a local max or min at $c$, then $c$ is a critical number. (The reverse is false: $x^3$ has $f\'(0) = 0$ but no max or min there.)'),
     ('How to find them', '1. Compute $f\'(x)$ and simplify into one fraction if needed.\n2. Solve $f\'(x) = 0$ (set the numerator to 0).\n3. Find where $f\'$ is undefined (denominator 0), keeping only points in the domain of $f$.\nExample: $f(x) = x^3 - 6x^2 + 9x$. $f\'(x) = 3x^2 - 12x + 9 = 3(x - 1)(x - 3)$, so $x = 1$ and $x = 3$.'),
     ('Roots and corners', '$f(x) = x^{2/3}(x - 5)$: $f\'(x) = \\frac{5x - 10}{3x^{1/3}}$. It\'s $0$ at $x = 2$ and undefined at $x = 0$. Both are critical numbers.')],
    ['Missing points where $f\'$ is undefined.', 'Including points outside the domain of $f$ (like $x = 0$ for $\\ln x$).', 'Assuming every critical point is a max or min.'],
    'Critical: $f\'(c) = 0$ or $f\'(c)$ undefined, with $c$ in the domain.\nExtremes only happen there (or at endpoints).')


# ------------------------------------------------------------------ 4 absolute extrema
def g_absext(r, tier):
    if tier == 1:
        f, p, q0, a = cubic_with_crit(r, -3, 3)
        lo, hi = p - rnd(r, 0, 2), q0 + rnd(r, 0, 2)
        if lo == p and hi == q0:
            hi += 1
        cands = sorted({lo, p, q0, hi})
        want = r.choice(['maximum', 'minimum'])
    else:
        fam = r.choice(['quartic', 'xexp', 'trig', 'rat'])
        if fam == 'quartic':
            m = rnd(r, 1, 3); f = x ** 4 - 2 * m * m * x ** 2 + rnd(r, -5, 5); lo, hi = -m - rnd(r, 0, 1), m + rnd(r, 1, 2)
        elif fam == 'xexp':
            k = rnd(r, 1, 3); f = x * sp.exp(-x / k) if r.random() < 0.5 else x ** 2 * sp.exp(-x); lo, hi = rnd(r, -1, 0), rnd(r, 3, 6)
        elif fam == 'trig':
            f = x - 2 * sp.sin(x) if r.random() < 0.5 else x + 2 * sp.cos(x); lo, hi = 0, sp.pi
        else:
            a = rnd(r, 1, 3); f = x / (x ** 2 + a * a); lo, hi = 0, 3 * a
        crit = [c for c in sp.solve(D(f, x), x) if c.is_real and lo <= c <= hi]
        cands = [lo] + crit + [hi]
        want = r.choice(['maximum', 'minimum'])
    vals = [(c, sp.simplify(f.subs(x, c))) for c in cands]
    best = (max if want == 'maximum' else min)(vals, key=lambda cv: float(cv[1]))
    q = 'Find the absolute %s value of $f(x) = %s$ on $\\left[%s, %s\\right]$.' % (want, L(f), L(lo), L(hi))
    crit_pts = [c for c in cands if c not in (lo, hi)]
    sol = 'Closed interval method:\n1. Critical points inside: $f\'(x) = %s = 0$ gives %s.\n2. Evaluate at critical points and endpoints:\n' % (L(sp.factor(D(f, x))), ', '.join('$x = %s$' % L(c) for c in crit_pts) or 'none inside the interval') + '\n'.join('- $f(%s) = %s$' % (L(c), ex(v)) for c, v in vals) + '\n3. The %s is $%s$ (at $x = %s$).' % ('largest' if want == 'maximum' else 'smallest', ex(best[1]), L(best[0]))
    return P(tier, 'ae-' + ('cubic' if tier == 1 else fam), q, NUM(best[1]), sol)


L_ABSEXT = lesson(
    'On a closed interval, finding the absolute max and min is a short checklist: the answer is always at a critical point or an endpoint, so compare those values.',
    [('The closed interval method', 'For continuous $f$ on $[a, b]$:\n1. Find the critical numbers of $f$ inside $(a, b)$.\n2. Evaluate $f$ at each critical number and at both endpoints.\n3. The largest value is the absolute max; the smallest is the absolute min.\nNo derivative tests needed: just compare numbers.'),
     ('Worked example', '$f(x) = x^3 - 3x$ on $[0, 3]$.\n1. $f\'(x) = 3x^2 - 3 = 0$ at $x = \\pm1$. Only $x = 1$ is inside.\n2. $f(0) = 0$, $f(1) = -2$, $f(3) = 18$.\n3. Absolute max $18$ (at $x = 3$), absolute min $-2$ (at $x = 1$).'),
     ('Things to watch', '- Critical points outside the interval don\'t count.\n- The question may ask for the value ($f$) or the location ($x$). Read carefully.\n- For trig or exponential functions, exact values like $f(\\pi/3) = \\frac\\pi3 - \\sqrt3$ are fine; compare them as decimals.')],
    ['Forgetting the endpoints.', 'Including critical points that lie outside the interval.', 'Giving the $x$-value when the question asks for the maximum value.'],
    'Candidates: critical points inside + endpoints.\nEvaluate all, compare.\nBiggest = max, smallest = min.')


# ------------------------------------------------------------------ 5 MVT and Rolle
def g_mvt(r, tier):
    if tier == 1:
        fam = r.choice(['quad', 'quad', 'rolle'])
        a, b = sorted(r.sample(range(-3, 7), 2))
        if fam == 'rolle':
            p, s = rnd(r, -4, 4), rnd(r, 1, 3)
            a, b = p - s, p + s
            f = (x - a) * (x - b) * r.choice([1, -1, 2])
            f = sp.expand(f)
            q = 'Verify that $f(x) = %s$ satisfies Rolle\'s theorem on $[%d, %d]$ and find the $c$ it guarantees.' % (L(f), a, b)
            sol = '$f$ is a polynomial (continuous and differentiable) and $f(%d) = f(%d) = 0$. So some $c$ in $(%d, %d)$ has $f\'(c) = 0$.\n$f\'(x) = %s = 0$ gives $c = %d$.' % (a, b, a, b, L(D(f, x)), p)
            return P(1, 'mvt-rolle', q, NUM(p), sol)
        A, B, C = rnd(r, -3, 3, (0,)), rnd(r, -5, 5), rnd(r, -5, 5)
        f = A * x ** 2 + B * x + C
        slope = (f.subs(x, b) - f.subs(x, a)) / (b - a)
        c = sp.solve(sp.Eq(D(f, x), slope), x)[0]
        q = 'Find the number $c$ guaranteed by the Mean Value Theorem for $f(x) = %s$ on $[%d, %d]$.' % (L(f), a, b)
        sol = 'Average slope: $\\frac{f(%d) - f(%d)}{%d - %d} = \\frac{%s - (%s)}{%d} = %s$.\nSet $f\'(c) = %s$ equal to it: $%s = %s$, so $c = %s$. (For a quadratic, $c$ is always the midpoint.)' % (b, a, b, a, L(f.subs(x, b)), L(f.subs(x, a)), b - a, L(slope), L(D(f, x).subs(x, sp.Symbol('c'))), L(D(f, x).subs(x, sp.Symbol('c'))), L(slope), L(c))
        return P(1, 'mvt-quad', q, NUM(c), sol)
    fam = r.choice(['cubic', 'sqrt', 'recip', 'applies'])
    if fam == 'cubic':
        a, b = 0, rnd(r, 1, 4)
        k = rnd(r, -3, 3)
        f = x ** 3 + k * x
        slope = (f.subs(x, b) - f.subs(x, a)) / (b - a)
        cs = [c for c in sp.solve(sp.Eq(D(f, x), slope), x) if a < c < b]
        c = cs[0]
        q = 'Find the value of $c$ in $(%d, %d)$ that satisfies the Mean Value Theorem for $f(x) = %s$.' % (a, b, L(f))
        sol = 'Average slope: $\\frac{f(%d) - f(%d)}{%d} = %s$. Solve $3c^2 %s = %s$: $c^2 = %s$, $c = \\pm%s$. Only $%s$ is in $(%d, %d)$.' % (b, a, b, L(slope), ('+ %d' % k) if k > 0 else ('- %d' % -k) if k else '', L(slope), L((slope - k) / 3), L(sp.sqrt((slope - k) / 3)), ex(c), a, b)
        return P(2, 'mvt-cubic', q, NUM(c), sol)
    if fam == 'sqrt':
        a, b = r.choice([(0, 4), (1, 4), (0, 9), (4, 9), (1, 9), (0, 16)])
        f = sp.sqrt(x)
        slope = (f.subs(x, b) - f.subs(x, a)) / (b - a)
        c = sp.solve(sp.Eq(D(f, x), slope), x)[0]
        q = 'Find the $c$ guaranteed by the Mean Value Theorem for $f(x) = \\sqrt{x}$ on $[%d, %d]$.' % (a, b)
        sol = 'Average slope: $\\frac{\\sqrt{%d} - \\sqrt{%d}}{%d} = %s$. Solve $\\frac{1}{2\\sqrt c} = %s$: $\\sqrt c = %s$, so $c = %s$.' % (b, a, b - a, L(slope), L(slope), L(1 / (2 * slope)), ex(c))
        return P(2, 'mvt-sqrt', q, NUM(c), sol)
    if fam == 'recip':
        a = rnd(r, 1, 3); b = a + rnd(r, 1, 4)
        f = 1 / x
        slope = (f.subs(x, b) - f.subs(x, a)) / (b - a)
        c = sp.sqrt(a * b)
        assert sp.simplify(D(f, x).subs(x, c) - slope) == 0
        q = 'Find the $c$ guaranteed by the Mean Value Theorem for $f(x) = \\dfrac1x$ on $[%d, %d]$.' % (a, b)
        sol = 'Average slope: $\\frac{\\frac1{%d} - \\frac1{%d}}{%d} = %s$. Solve $-\\frac{1}{c^2} = %s$: $c^2 = %d$, so $c = %s$ (positive, inside the interval).' % (b, a, b - a, L(slope), L(slope), a * b, ex(c))
        return P(2, 'mvt-recip', q, NUM(c), sol)
    opts = ['Yes, the MVT applies', 'No, the MVT does not apply']
    choice = r.choice([('|x|', -1, 2, 1, 'not differentiable at $x = 0$ (a corner)'), ('\\frac{1}{x}', -1, 1, 1, 'not continuous at $x = 0$'), ('x^{2/3}', -1, 8, 1, 'not differentiable at $x = 0$ (a cusp)'),
                       ('x^{2/3}', 1, 8, 0, 'continuous on $[1, 8]$ and differentiable on $(1, 8)$'), ('\\sqrt{x}', 0, 4, 0, 'continuous on $[0, 4]$ and differentiable on $(0, 4)$ (it only fails at the endpoint, which is allowed)'), ('\\tan x', 0, 3, 1, 'not continuous at $x = \\frac\\pi2$, inside $[0, 3]$'), ('\\ln x', 1, 5, 0, 'continuous and differentiable for $x > 0$')])
    ftx, a, b, idx, why = choice
    q = 'Does the Mean Value Theorem apply to $f(x) = %s$ on $[%d, %d]$?' % (ftx, a, b)
    sol = 'The MVT needs $f$ continuous on $[a, b]$ and differentiable on $(a, b)$. Here $f$ is %s, so %s.' % (why, 'it does not apply' if idx else 'it applies')
    return P(2, 'mvt-applies', q, CHOICE(opts, idx), sol)


L_MVT = lesson(
    'The Mean Value Theorem says that somewhere along a smooth curve, the instantaneous slope equals the average slope. If you averaged 60 mph on a trip, at some moment your speedometer read exactly 60.',
    [('The theorems', '**Mean Value Theorem**: if $f$ is continuous on $[a, b]$ and differentiable on $(a, b)$, then for some $c$ in $(a, b)$: $$f\'(c) = \\frac{f(b) - f(a)}{b - a}$$\n**Rolle\'s theorem** is the special case $f(a) = f(b)$: then some $c$ has $f\'(c) = 0$ (a flat tangent).' + GRAPH((-1, 4), (-1, 5), curves=[(x ** 2 / 2 + 0.5, -0.5, 3.5), (sp.Rational(3, 2) * x + 0.5, -0.5, 3.5), (sp.Rational(3, 2) * x - sp.Rational(5, 8), 0.2, 3)], dots=[(0, 0.5), (3, 5), (1.5, 1.625)], alt='The tangent at c is parallel to the secant line from a to b')),
     ('Finding c', 'Example: $f(x) = x^2$ on $[1, 3]$.\n1. Average slope: $\\frac{9 - 1}{3 - 1} = 4$.\n2. Solve $f\'(c) = 2c = 4$: $c = 2$.\n3. Check $c$ is inside $(1, 3)$. Yes.\nIf you get two solutions, keep the one(s) in the interval.'),
     ('Checking the hypotheses', 'Corners ($|x|$), cusps ($x^{2/3}$ at $0$) and breaks ($\\frac1x$ at $0$) inside the interval make the theorem fail. Problems at the endpoints alone are fine, since differentiability is only needed on the open interval.')],
    ['Forgetting to check $c$ is in the interval.', 'Using the MVT when $f$ has a corner or break inside $[a, b]$.', 'Mixing up the average slope with the average of the function values.'],
    'MVT: $f\'(c) = \\frac{f(b) - f(a)}{b - a}$ for some $c$ in $(a, b)$.\nRolle: equal endpoint values $\\Rightarrow$ $f\'(c) = 0$.\nNeeds continuity on $[a, b]$, differentiability on $(a, b)$.')


# ------------------------------------------------------------------ 6 first derivative test
def g_fdt(r, tier):
    if tier == 1:
        f, p, q0, a = cubic_with_crit(r)
        ask = r.choice(['max', 'min', 'classify'])
        mx, mn = (p, q0) if a > 0 else (q0, p)
        signs = ('positive, negative, positive' if a > 0 else 'negative, positive, negative')
        base = '$f\'(x) = %s$. Critical numbers: $%d$ and $%d$.\nSign of $f\'$ on $(-\\infty, %d)$, $(%d, %d)$, $(%d, \\infty)$: %s (test a point in each).\n' % (L(sp.factor(D(f, x))), p, q0, p, p, q0, q0, signs)
        if ask == 'classify':
            c = r.choice([p, q0])
            q = 'For $f(x) = %s$, what happens at the critical number $x = %d$?' % (L(f), c)
            idx = 0 if c == mx else 1
            sol = base + 'At $x = %d$, $f\'$ changes from %s, so it\'s a local %s.' % (c, '$+$ to $-$' if idx == 0 else '$-$ to $+$', 'maximum' if idx == 0 else 'minimum')
            return P(1, 'fdt-classify', q, CHOICE(MAXMIN, idx), sol)
        val = mx if ask == 'max' else mn
        q = 'Use the first derivative test: at what $x$ does $f(x) = %s$ have a local %s?' % (L(f), 'maximum' if ask == 'max' else 'minimum')
        sol = base + '$f\'$ goes $+ \\to -$ at $x = %d$ (local max) and $- \\to +$ at $x = %d$ (local min). Answer: $%d$.' % (mx, mn, val)
        return P(1, 'fdt-loc', q, NUM(val), sol)
    fam = r.choice(['given', 'interval', 'given', 'value'])
    if fam == 'given':
        roots = sorted(r.sample(range(-4, 5), 3))
        pw = [r.choice([1, 1, 2]) for _ in roots]
        fp = sp.Mul(*[(x - c) ** k for c, k in zip(roots, pw)])
        c = r.choice(roots)
        left, right = fp.subs(x, c - sp.Rational(1, 2)), fp.subs(x, c + sp.Rational(1, 2))
        idx = 0 if left > 0 > right else 1 if left < 0 < right else 2
        q = 'Suppose $f\'(x) = %s$. At $x = %d$, does $f$ have a local max, local min, or neither?' % (L(fp), c)
        sol = 'Check the sign of $f\'$ just left and right of $%d$ (other roots are farther away): $f\'(%s) %s 0$ and $f\'(%s) %s 0$.\n' % (c, L(c - sp.Rational(1, 2)), '>' if left > 0 else '<', L(c + sp.Rational(1, 2)), '>' if right > 0 else '<') + ['$+ \\to -$: local maximum.', '$- \\to +$: local minimum.', 'No sign change (a squared factor), so neither.'][idx]
        return P(2, 'fdt-given', q, CHOICE(MAXMIN, idx), sol)
    if fam == 'interval':
        f, p, q0, a = cubic_with_crit(r)
        dec = a > 0
        q = 'On what interval is $f(x) = %s$ %s? (Give the interval between its critical numbers.)' % (L(f), 'decreasing' if dec else 'increasing')
        sol = '$f\'(x) = %s$. Between the critical numbers $%d$ and $%d$, $f\'$ is %s, so $f$ is %s on $(%d, %d)$.' % (L(sp.factor(D(f, x))), p, q0, 'negative' if dec else 'positive', 'decreasing' if dec else 'increasing', p, q0)
        return P(2, 'fdt-interval', q, INTERVAL(p, q0, False, False), sol)
    m = rnd(r, 1, 3)
    f = x ** 4 - 2 * m * m * x ** 2 + rnd(r, -5, 5)
    ask = r.choice(['max', 'min'])
    val = f.subs(x, 0) if ask == 'max' else f.subs(x, m)
    q = 'Find the local %s **value** of $f(x) = %s$.' % ('maximum' if ask == 'max' else 'minimum', L(f))
    sol = '$f\'(x) = 4x^3 - %dx = 4x(x - %d)(x + %d)$. Signs on the four intervals: $-, +, -, +$.\nSo $x = 0$ is a local max and $x = \\pm %d$ are local mins.\nLocal %s value: $%s$.' % (4 * m * m, m, m, m, 'max' if ask == 'max' else 'min', L(val))
    return P(2, 'fdt-value', q, NUM(val), sol)


L_FDT = lesson(
    'The sign of $f\'$ tells you whether $f$ is going up or down. Where it switches, $f$ turns around. That\'s the first derivative test.',
    [('Increasing and decreasing', '$f\' > 0$ on an interval: $f$ is increasing there. $f\' < 0$: decreasing.\nTo find the intervals, find the critical numbers, cut the number line there, and test one point in each piece.'),
     ('The test', 'At a critical number $c$:\n- $f\'$ changes from $+$ to $-$: **local max** (up, then down).\n- $f\'$ changes from $-$ to $+$: **local min**.\n- No sign change: neither.'),
     ('Worked example', '$f(x) = x^3 - 3x^2 - 9x$. $f\'(x) = 3(x - 3)(x + 1)$.\n| interval | $(-\\infty, -1)$ | $(-1, 3)$ | $(3, \\infty)$ |\n|---|---|---|---|\n| test point | $-2$ | $0$ | $4$ |\n| sign of $f\'$ | $+$ | $-$ | $+$ |\nSo $f$ has a local max at $x = -1$ and a local min at $x = 3$. A squared factor like $(x - 2)^2$ in $f\'$ never changes sign, so it gives neither.')],
    ['Classifying from the sign of $f$ instead of $f\'$.', 'Testing at the critical number itself (where $f\' = 0$) instead of on each side.', 'Reporting the $x$-value when the question asks for the max **value** $f(c)$.'],
    'Sign chart of $f\'$.\n$+ \\to -$: max. $- \\to +$: min. No change: neither.\nValue = $f(c)$, location = $c$.')


# ------------------------------------------------------------------ 7 concavity & inflection
def g_concav(r, tier):
    if tier == 1:
        f, p, q0, a = cubic_with_crit(r)
        ip = sp.Rational(p + q0, 2)
        ask = r.choice(['ip', 'up'])
        f2 = D(f, x, 2)
        if ask == 'ip':
            q = 'Find the $x$-coordinate of the inflection point of $f(x) = %s$.' % L(f)
            sol = '$f\'\'(x) = %s$. It\'s $0$ at $x = %s$ and changes sign there (it\'s linear), so the inflection point is at $x = %s$.' % (L(f2), L(ip), L(ip))
            return P(1, 'cc-ip', q, NUM(ip), sol)
        up_right = a > 0
        q = 'On what interval is $f(x) = %s$ concave up?' % L(f)
        sol = '$f\'\'(x) = %s$, which is positive when $x %s %s$. So $f$ is concave up on $%s$.' % (L(f2), '>' if up_right else '<', L(ip), '\\left(%s, \\infty\\right)' % L(ip) if up_right else '\\left(-\\infty, %s\\right)' % L(ip))
        return P(1, 'cc-up', q, INTERVAL(ip, None, False, False) if up_right else INTERVAL(None, ip, False, False), sol)
    fam = r.choice(['quartic', 'xexp', 'ln', 'downint'])
    if fam in ('quartic', 'downint'):
        m = rnd(r, 1, 3)
        f = x ** 4 - 6 * m * m * x ** 2 + rnd(r, -9, 9) * x
        f2 = D(f, x, 2)
        if fam == 'quartic':
            q = 'Find the larger $x$-coordinate of an inflection point of $f(x) = %s$.' % L(f)
            sol = '$f\'\'(x) = %s = 12(x - %d)(x + %d)$. It changes sign at $x = \\pm %d$, so both are inflection points. The larger is $%d$.' % (L(f2), m, m, m, m)
            return P(2, 'cc-quartic', q, NUM(m), sol)
        q = 'On what interval is $f(x) = %s$ concave down?' % L(f)
        sol = '$f\'\'(x) = %s = 12(x - %d)(x + %d)$, which is negative between its roots. Concave down on $(-%d, %d)$.' % (L(f2), m, m, m, m)
        return P(2, 'cc-down', q, INTERVAL(-m, m, False, False), sol)
    if fam == 'xexp':
        k = rnd(r, 1, 4)
        f = x * sp.exp(-x / k) if k > 1 else x * sp.exp(-x)
        f2 = sp.factor(D(f, x, 2))
        ip = [c for c in sp.solve(D(f, x, 2), x)][0]
        q = 'Find the inflection point of $f(x) = %s$ (its $x$-coordinate).' % L(f)
        sol = '$f\'\'(x) = %s$. The exponential is always positive, so the sign depends on the other factor, which is $0$ at $x = %s$ and changes sign there.' % (L(f2), L(ip))
        return P(2, 'cc-xexp', q, NUM(ip), sol)
    a = rnd(r, 1, 4)
    f = sp.log(x ** 2 + a * a)
    f2 = sp.factor(D(f, x, 2))
    q = 'Find the positive $x$-coordinate of an inflection point of $f(x) = %s$.' % L(f)
    sol = '$f\'(x) = \\frac{2x}{x^2 + %d}$ and $f\'\'(x) = %s$. The bottom is positive; the top is $0$ at $x = \\pm %d$ and changes sign there. Positive one: $%d$.' % (a * a, L(f2), a, a)
    return P(2, 'cc-ln', q, NUM(a), sol)


L_CONCAV = lesson(
    'Concavity describes how a graph bends. The second derivative measures it: where $f\'\' > 0$ the graph cups upward, where $f\'\' < 0$ it bends downward.',
    [('Concave up and down', '- $f\'\' > 0$: **concave up** (shaped like a cup; slopes are increasing).\n- $f\'\' < 0$: **concave down** (shaped like a cap; slopes are decreasing).\nAn **inflection point** is where the concavity changes.' + GRAPH((-3, 3), (-4, 4), curves=[(x ** 3 - 3 * x, -2.5, 2.5)], dots=[(0, 0)], alt='y = x^3 - 3x: concave down for x < 0, concave up for x > 0, inflection at the origin')),
     ('Finding them', '1. Compute $f\'\'(x)$.\n2. Solve $f\'\'(x) = 0$ (and note where it\'s undefined).\n3. Make a sign chart for $f\'\'$.\n4. Inflection points are where the sign actually changes.\nExample: $f(x) = x^3 - 3x$. $f\'\' = 6x$: negative for $x < 0$, positive for $x > 0$. Concave down on $(-\\infty, 0)$, up on $(0, \\infty)$, inflection at $x = 0$.'),
     ('Watch out', '$f\'\'(c) = 0$ is not enough. $f(x) = x^4$ has $f\'\'(0) = 0$ but is concave up on both sides, so $0$ is **not** an inflection point.')],
    ['Calling every zero of $f\'\'$ an inflection point without checking the sign change.', 'Confusing concavity (sign of $f\'\'$) with increasing/decreasing (sign of $f\'$).', 'Giving a point when an interval is asked (or the reverse).'],
    '$f\'\' > 0$: concave up. $f\'\' < 0$: concave down.\nInflection: $f\'\'$ changes sign.')


# ------------------------------------------------------------------ 8 second derivative test
def g_sdt(r, tier):
    if tier == 1:
        f, p, q0, a = cubic_with_crit(r)
        c = r.choice([p, q0])
        f2v = D(f, x, 2).subs(x, c)
        idx = 0 if f2v < 0 else 1
        q = 'The function $f(x) = %s$ has a critical number at $x = %d$. Use the second derivative test to classify it.' % (L(f), c)
        sol = '$f\'\'(x) = %s$, so $f\'\'(%d) = %s$. %s, so the graph is concave %s there: a local %s.' % (L(D(f, x, 2)), c, L(f2v), 'Negative' if idx == 0 else 'Positive', 'down' if idx == 0 else 'up', 'maximum' if idx == 0 else 'minimum')
        return P(1, 'sdt-cubic', q, CHOICE(MAXMIN, idx), sol)
    fam = r.choice(['fails', 'trig', 'exp', 'value'])
    opts = ['Local maximum', 'Local minimum', 'The test is inconclusive']
    if fam == 'fails':
        n = r.choice([3, 4, 5, 6]); c = rnd(r, -3, 3)
        f = (x - c) ** n + rnd(r, -5, 5)
        q = 'Apply the second derivative test to $f(x) = %s$ at its critical number $x = %d$. What does the test conclude?' % (L(f), c)
        sol = '$f\'(x) = %s$ and $f\'\'(x) = %s$. At $x = %d$ both are $0$. When $f\'\'(c) = 0$ the second derivative test is **inconclusive**. (The first derivative test shows it\'s actually %s.)' % (L(D(f, x)), L(D(f, x, 2)), c, 'a local minimum' if n % 2 == 0 else 'neither')
        return P(2, 'sdt-fails', q, CHOICE(opts, 2), sol)
    if fam == 'trig':
        k = rnd(r, 1, 3)
        f = k * (sp.sin(x) + sp.cos(x))
        c = sp.pi / 4 if r.random() < 0.5 else 5 * sp.pi / 4
        f2v = sp.simplify(D(f, x, 2).subs(x, c))
        idx = 0 if f2v < 0 else 1
        q = 'Classify the critical number $x = %s$ of $f(x) = %s$ using the second derivative test.' % (L(c), L(f))
        sol = '$f\'(x) = %s$, which is $0$ at $x = %s$. $f\'\'(x) = %s$, so $f\'\'\\left(%s\\right) = %s$: %s.' % (L(D(f, x)), L(c), L(D(f, x, 2)), L(c), L(f2v), 'negative, so a local maximum' if idx == 0 else 'positive, so a local minimum')
        assert sp.simplify(D(f, x).subs(x, c)) == 0
        return P(2, 'sdt-trig', q, CHOICE(opts, idx), sol)
    if fam == 'exp':
        k = rnd(r, 1, 3); s = r.choice([1, -1])
        f = s * x * sp.exp(-x / k) if k > 1 else s * x * sp.exp(-x)
        c = sp.solve(D(f, x), x)[0]
        f2v = sp.simplify(D(f, x, 2).subs(x, c))
        idx = 0 if f2v < 0 else 1
        q = 'Find the critical number of $f(x) = %s$ and classify it with the second derivative test.' % L(f)
        sol = '$f\'(x) = %s = 0$ at $x = %s$. $f\'\'(x) = %s$, and $f\'\'(%s) = %s$, which is %s: a local %s.' % (L(sp.factor(D(f, x))), L(c), L(sp.factor(D(f, x, 2))), L(c), L(f2v), 'negative' if idx == 0 else 'positive', 'maximum' if idx == 0 else 'minimum')
        return P(2, 'sdt-exp', q, CHOICE(opts, idx), sol)
    f, p, q0, a = cubic_with_crit(r)
    ask = r.choice(['max', 'min'])
    c = (p if a > 0 else q0) if ask == 'max' else (q0 if a > 0 else p)
    val = f.subs(x, c)
    q = 'Use the second derivative test to find the local %s **value** of $f(x) = %s$.' % ('maximum' if ask == 'max' else 'minimum', L(f))
    sol = '$f\'(x) = %s$, critical numbers $%d$ and $%d$. $f\'\'(x) = %s$: $f\'\'(%d) = %s$, $f\'\'(%d) = %s$.\nThe local %s is at $x = %d$, with value $f(%d) = %s$.' % (L(sp.factor(D(f, x))), p, q0, L(D(f, x, 2)), p, L(D(f, x, 2).subs(x, p)), q0, L(D(f, x, 2).subs(x, q0)), 'max (negative $f\'\'$)' if ask == 'max' else 'min (positive $f\'\'$)', c, c, L(val))
    return P(2, 'sdt-value', q, NUM(val), sol)


L_SDT = lesson(
    'Instead of a full sign chart, you can often classify a critical point with one number: the second derivative there. A cup shape means a minimum; a cap means a maximum.',
    [('The test', 'Suppose $f\'(c) = 0$.\n- $f\'\'(c) > 0$: concave up, so **local min**.\n- $f\'\'(c) < 0$: concave down, so **local max**.\n- $f\'\'(c) = 0$: the test is **inconclusive**. Use the first derivative test instead.'),
     ('Worked example', '$f(x) = x^3 - 12x$. $f\'(x) = 3x^2 - 12 = 0$ at $x = \\pm 2$. $f\'\'(x) = 6x$.\n- $f\'\'(2) = 12 > 0$: local min, value $f(2) = -16$.\n- $f\'\'(-2) = -12 < 0$: local max, value $f(-2) = 16$.'),
     ('When it fails', '$x^4$, $-x^4$ and $x^3$ all have $f\'(0) = f\'\'(0) = 0$, yet they have a min, a max, and neither. So $f\'\'(c) = 0$ tells you nothing; switch to the first derivative test.')],
    ['Getting the signs backward (positive $f\'\'$ is a **min**).', 'Concluding "neither" when $f\'\'(c) = 0$ (it\'s inconclusive, not neither).', 'Using it at points where $f\'(c) \\ne 0$.'],
    '$f\'(c) = 0$ and $f\'\'(c) > 0$: min. $f\'\'(c) < 0$: max.\n$f\'\'(c) = 0$: inconclusive.')


# ------------------------------------------------------------------ 9 curve sketching
def g_sketch(r, tier):
    if tier == 1:
        # graph of f' shown; read features of f
        p, q0 = sorted(r.sample(range(-3, 4), 2))
        if q0 - p < 2:
            return None
        s = r.choice([1, -1])
        fp = s * (x - p) * (x - q0) / 2
        g = GRAPH((-5, 5), (-5, 5), curves=[(fp, -5, 5)], alt='Graph of the derivative f prime')
        ask = r.choice(['max', 'min', 'ip'])
        mx, mn = (p, q0) if s > 0 else (q0, p)
        if ask == 'ip':
            val = sp.Rational(p + q0, 2)
            q = 'The graph of the **derivative** $f\'$ is shown (not $f$ itself).' + g + 'At what $x$ does $f$ have an inflection point?'
            sol = 'Inflection points of $f$ are where $f\'\'$ changes sign, i.e. where the graph of $f\'$ switches between rising and falling. This parabola turns at its vertex, $x = %s$.' % L(val)
            return P(1, 'cs-fprime-ip', q, NUM(val), sol)
        val = mx if ask == 'max' else mn
        q = 'The graph of the **derivative** $f\'$ is shown (not $f$ itself).' + g + 'At what $x$ does $f$ have a local %s?' % ('maximum' if ask == 'max' else 'minimum')
        sol = '$f$ has a local max where $f\'$ crosses from positive to negative, and a local min where it crosses from negative to positive. Here $f\'$ crosses zero at $x = %d$ and $x = %d$: %s at $x = %d$ ($+ \\to -$), %s at $x = %d$ ($- \\to +$). Answer: $%d$.' % (p, q0, 'max', mx, 'min', mn, val)
        return P(1, 'cs-fprime', q, NUM(val), sol)
    fam = r.choice(['sketch', 'rat-ha', 'rat-ext', 'sketch'])
    if fam == 'sketch':
        f, p, q0, a = cubic_with_crit(r, -2, 2, r.choice([1, -1]))
        if q0 - p == 1 and abs(a) == 1:
            f = f
        ip = sp.Rational(p + q0, 2)
        ys = [float(f.subs(x, c)) for c in (p, q0, p - 1.5, q0 + 1.5)]
        lo, hi = min(ys), max(ys)
        pad = max(1, (hi - lo) * 0.15)
        g = GRAPH((p - 2, q0 + 2), (int(lo - pad) - 1, int(hi + pad) + 1), curves=[(f, p - 2, q0 + 2)], dots=[(p, f.subs(x, p)), (q0, f.subs(x, q0)), (ip, f.subs(x, ip))], grid=max(1, int((hi - lo) // 6)), alt='Sketch of the cubic')
        mx, mn = (p, q0) if a > 0 else (q0, p)
        q = 'Sketch the graph of $f(x) = %s$. Mark the local extrema and the inflection point, and say where $f$ is increasing, decreasing, concave up and concave down.' % L(f)
        show = ('- $f\'(x) = %s$: critical numbers $%d$, $%d$.\n- Local max at $(%d, %s)$, local min at $(%d, %s)$.\n- Increasing on %s; decreasing on %s.\n- $f\'\'(x) = %s$: inflection at $\\left(%s, %s\\right)$; concave %s on $\\left(-\\infty, %s\\right)$, concave %s on $\\left(%s, \\infty\\right)$.' % (
            L(sp.factor(D(f, x))), p, q0, mx, L(f.subs(x, mx)), mn, L(f.subs(x, mn)),
            '$(-\\infty, %d)$ and $(%d, \\infty)$' % (p, q0) if a > 0 else '$(%d, %d)$' % (p, q0), '$(%d, %d)$' % (p, q0) if a > 0 else '$(-\\infty, %d)$ and $(%d, \\infty)$' % (p, q0),
            L(D(f, x, 2)), L(ip), L(f.subs(x, ip)), 'down' if a > 0 else 'up', L(ip), 'up' if a > 0 else 'down', L(ip))) + g
        sol = 'Work through the checklist: domain (all reals), intercepts, $f\'$ sign chart for increasing/decreasing and extrema, $f\'\'$ sign chart for concavity, then end behavior (%s). Plot the key points and connect them with the right shape.\n' % ('falls to the left, rises to the right' if a > 0 else 'rises to the left, falls to the right') + show
        return P(2, 'cs-sketch', q, SELF(show), sol)
    a = rnd(r, 1, 4); b = rnd(r, 1, 4)
    if fam == 'rat-ha':
        c = rnd(r, 1, 5)
        f = (c * x ** 2) / (x ** 2 - a * a)
        q = 'For $f(x) = %s$, find the horizontal asymptote $y = L$. Enter $L$.' % L(f)
        sol = 'Degrees are equal, so $y$ approaches the ratio of leading coefficients: $L = %d$. (Vertical asymptotes are at $x = \\pm %d$.)' % (c, a)
        return P(2, 'cs-ha', q, NUM(c), sol)
    f = x / (x ** 2 + a * a) * b
    val = sp.Rational(b, 2 * a)
    q = 'Find the local maximum value of $f(x) = %s$.' % L(f)
    sol = '$f\'(x) = \\frac{%d(%d - x^2)}{(x^2 + %d)^2}$, zero at $x = \\pm %d$. Sign goes $+ \\to -$ at $x = %d$, so the max is $f(%d) = \\frac{%d\\cdot %d}{%d + %d} = %s$.' % (b, a * a, a * a, a, a, a, b, a, a * a, a * a, L(val))
    assert sp.simplify(f.subs(x, a) - val) == 0
    return P(2, 'cs-ratmax', q, NUM(val), sol)


_SK = GRAPH((-3, 4), (-6, 4), curves=[(x ** 3 - 3 * x ** 2 + 1, -1.5, 3.5)], dots=[(0, 1), (2, -3), (1, -1)], alt='y = x^3 - 3x^2 + 1 with local max at (0, 1), local min at (2, -3), inflection at (1, -1)')
L_SKETCH = lesson(
    'Curve sketching puts everything together: the first derivative gives the ups and downs, the second gives the bending, and limits give the ends and asymptotes.',
    [('The checklist', '1. **Domain** and any vertical asymptotes.\n2. **Intercepts** ($x = 0$ and $f(x) = 0$, if easy).\n3. **Asymptotes / end behavior**: limits as $x \\to \\pm\\infty$.\n4. **$f\'$**: critical numbers, increasing/decreasing, local max/min.\n5. **$f\'\'$**: concavity and inflection points.\n6. Plot the key points and join them with the right shapes.'),
     ('Worked example', '$f(x) = x^3 - 3x^2 + 1$.\n- $f\' = 3x(x - 2)$: increasing, then decreasing on $(0, 2)$, then increasing. Local max $(0, 1)$, local min $(2, -3)$.\n- $f\'\' = 6x - 6$: concave down for $x < 1$, up for $x > 1$; inflection at $(1, -1)$.\n- Ends: $-\\infty$ to the left, $+\\infty$ to the right.' + _SK),
     ('Reading the graph of f\'', 'Often you\'re shown $f\'$ and asked about $f$:\n- $f\'$ above the axis: $f$ increasing. Below: decreasing.\n- $f\'$ crosses zero going down: local max of $f$. Going up: local min.\n- $f\'$ has a peak or valley: $f$ has an inflection point there.')],
    ['Reading max/min of $f$ off the peaks of $f\'$ (those are inflection points of $f$).', 'Skipping the end behavior.', 'Drawing corners where the function is smooth.'],
    '$f\'$: up/down, extrema. $f\'\'$: bending, inflection.\nLimits: asymptotes and ends.\nOn a graph of $f\'$: zeros = extrema of $f$, turning points = inflections.')


# ------------------------------------------------------------------ 10 optimization
def g_opt(r, tier):
    if tier == 1:
        fam = r.choice(['river', 'product', 'rect', 'sum'])
        if fam == 'river':
            F = r.choice([100, 200, 240, 400, 600, 800, 1000])
            area = F * F / 8
            q = 'A farmer has $%d$ m of fence to enclose a rectangular field along a straight river. No fence is needed along the river. What is the largest possible area (m$^2$)?' % F
            sol = 'Let $x$ be each side perpendicular to the river and $y$ the side parallel: $2x + y = %d$, so $A = x(%d - 2x)$.\n$A\'(x) = %d - 4x = 0$ gives $x = %s$, $y = %s$.\n$A\'\' = -4 < 0$, so it\'s a max: $A = %s$ m$^2$.' % (F, F, F, L(sp.Rational(F, 4)), L(sp.Rational(F, 2)), L(sp.Rational(area)))
            return P(1, 'opt-river', q, NUM(sp.Rational(F * F, 8)), sol)
        if fam == 'product':
            S = rnd(r, 10, 60) * 2
            q = 'Two positive numbers add up to $%d$. What is the largest possible value of their product?' % S
            sol = 'Let the numbers be $x$ and $%d - x$. $P = x(%d - x)$, $P\' = %d - 2x = 0$ at $x = %d$. Both numbers are $%d$, and $P = %d$.' % (S, S, S, S // 2, S // 2, (S // 2) ** 2)
            return P(1, 'opt-product', q, NUM((S // 2) ** 2), sol)
        if fam == 'rect':
            Pm = rnd(r, 10, 50) * 4
            q = 'What is the largest area (in cm$^2$) of a rectangle with perimeter $%d$ cm?' % Pm
            sol = '$2x + 2y = %d$, so $y = %d - x$. $A = x(%d - x)$, $A\' = %d - 2x = 0$ at $x = %d$. It\'s a square: $A = %d$ cm$^2$.' % (Pm, Pm // 2, Pm // 2, Pm // 2, Pm // 4, (Pm // 4) ** 2)
            return P(1, 'opt-rect', q, NUM((Pm // 4) ** 2), sol)
        Pp = r.choice([16, 25, 36, 49, 64, 100, 144])
        val = 2 * sp.sqrt(Pp)
        q = 'Two positive numbers have product $%d$. What is the smallest possible value of their sum?' % Pp
        sol = 'Numbers $x$ and $\\frac{%d}{x}$. $S = x + \\frac{%d}{x}$, $S\' = 1 - \\frac{%d}{x^2} = 0$ at $x = %s$. $S\'\' = \\frac{%d}{x^3} > 0$, so it\'s a min: $S = %s$.' % (Pp, Pp, Pp, L(sp.sqrt(Pp)), 2 * Pp, L(val))
        return P(1, 'opt-sum', q, NUM(val), sol)
    fam = r.choice(['box', 'can', 'closest', 'fence3'])
    if fam == 'box':
        a, b = r.choice([(12, 12), (24, 24), (30, 30), (16, 10), (20, 12), (8, 15), (18, 18)])
        V = x * (a - 2 * x) * (b - 2 * x)
        cs = [c for c in sp.solve(D(V, x), x) if 0 < c < min(a, b) / 2]
        c = cs[0]; val = sp.simplify(V.subs(x, c))
        q = 'An open box is made from a $%d$ by $%d$ inch sheet of cardboard by cutting equal squares from the corners and folding up the sides. What is the largest possible volume (in$^3$)?' % (a, b)
        sol = 'Cut squares of side $x$: $V = x(%d - 2x)(%d - 2x)$ for $0 < x < %s$.\n$V\'(x) = %s = 0$. The root in range is $x = %s$.\nMax volume: $V = %s$ in$^3$.' % (a, b, L(sp.Rational(min(a, b), 2)), L(sp.expand(D(V, x))), ex(c), ex(val))
        return P(2, 'opt-box', q, NUM(val), sol)
    if fam == 'can':
        Vv = r.choice([250, 500, 1000, 2000, 330])
        rr = sp.Symbol('r', positive=True)
        A = 2 * sp.pi * rr ** 2 + 2 * Vv / rr
        c = sp.solve(D(A, rr), rr)[0]
        val = A.subs(rr, c)
        q = 'A closed cylindrical can must hold $%d$ cm$^3$. What radius (in cm) minimizes the amount of metal used (the surface area)?' % Vv
        sol = 'Volume: $\\pi r^2h = %d$, so $h = \\frac{%d}{\\pi r^2}$. Surface area: $A = 2\\pi r^2 + 2\\pi rh = 2\\pi r^2 + \\frac{%d}{r}$.\n$A\'(r) = 4\\pi r - \\frac{%d}{r^2} = 0$ gives $r^3 = \\frac{%d}{4\\pi}$, so $$r = \\sqrt[3]{\\frac{%d}{4\\pi}} \\approx %s \\text{ cm}$$ (and then $h = 2r$).' % (Vv, Vv, 2 * Vv, 2 * Vv, 2 * Vv, 2 * Vv, num_str(float(c), 4))
        return P(2, 'opt-can', q, NUM(c), sol)
    if fam == 'closest':
        k = rnd(r, 2, 9)
        dist2 = x ** 2 + (x ** 2 - k) ** 2
        cs = [c for c in sp.solve(D(dist2, x), x) if c > 0]
        c = cs[0]; val = sp.sqrt(dist2.subs(x, c))
        q = 'What is the shortest distance from the point $(0, %d)$ to the parabola $y = x^2$?' % k
        sol = 'A point on the parabola is $(x, x^2)$. Minimize the **squared** distance (same minimizer, easier algebra): $d^2 = x^2 + (x^2 - %d)^2$.\n$\\frac{d}{dx}d^2 = 2x + 4x(x^2 - %d) = 2x(2x^2 - %d) = 0$, so $x^2 = %s$.\nThen $d^2 = %s$, so $d = %s$.' % (k, k, 2 * k - 1, L(sp.Rational(2 * k - 1, 2)), L(dist2.subs(x, c)), ex(val))
        return P(2, 'opt-closest', q, NUM(val), sol)
    Ar = r.choice([600, 1200, 1500, 2400, 5400])
    # rectangle of area Ar split by a middle fence parallel to one side: 3x + 2y, y = Ar/x
    F = 3 * x + 2 * Ar / x
    c = sp.solve(D(F, x), x)
    c = [v for v in c if v > 0][0]
    val = F.subs(x, c)
    q = 'A rectangular pen of area $%d$ m$^2$ is divided in half by a fence parallel to one side. What is the least total length of fence needed (in m)?' % Ar
    sol = 'Let $x$ be the side parallel to the divider (3 such pieces) and $y$ the other side (2 pieces): $L = 3x + 2y$ with $xy = %d$.\n$L(x) = 3x + \\frac{%d}{x}$, $L\'(x) = 3 - \\frac{%d}{x^2} = 0$ at $x = %s$.\nMinimum: $L = %s$ m.' % (Ar, 2 * Ar, 2 * Ar, ex(c), ex(val))
    return P(2, 'opt-fence3', q, NUM(val), sol)


L_OPT = lesson(
    'Optimization means finding the best: the biggest area, the cheapest design, the shortest path. Calculus turns "best" into "where the derivative is zero."',
    [('The method', '1. Draw a picture; name variables.\n2. Write the quantity to optimize (the **objective**).\n3. Use the given condition (the **constraint**) to write the objective in one variable.\n4. Find the domain (what values make physical sense).\n5. Find critical points; check they give a max or min (second derivative, sign chart, or compare endpoints).\n6. Answer the question that was asked (a value? dimensions?).'),
     ('Worked example', 'Fence a rectangle along a river with $200$ m of fence (no fence on the river side). Max area?\n- Sides $x$, $x$ (perpendicular) and $y$ (parallel): $2x + y = 200$.\n- $A = xy = x(200 - 2x) = 200x - 2x^2$, for $0 < x < 100$.\n- $A\' = 200 - 4x = 0$ at $x = 50$; $A\'\' = -4 < 0$, so a max.\n- $y = 100$, $A = 5000$ m$^2$.'),
     ('Tricks', '- Distances: minimize $d^2$ instead of $d$ to avoid square roots. Same answer.\n- If the domain is a closed interval, also check the endpoints.\n- Sanity check: does the answer make sense (positive lengths, fits the picture)?')],
    ['Optimizing before eliminating the second variable.', 'Forgetting to check that the critical point really is a max (or min).', 'Answering with $x$ when the question asks for the area.'],
    'Objective + constraint $\\Rightarrow$ one-variable function.\nSet the derivative to 0, verify max/min.\nAnswer the actual question.')


# ------------------------------------------------------------------ 11 L'Hopital
def g_lhop(r, tier):
    a, b = rnd(r, 2, 6), rnd(r, 2, 6)
    if tier == 1:
        fam = r.choice(['exp', 'sin', 'ln1', 'poly'])
        if fam == 'exp':
            e = (sp.exp(a * x) - 1) / (b * x); pt = 0; top, bot = sp.exp(a * x) - 1, b * x
        elif fam == 'sin':
            e = sp.sin(a * x) / (sp.exp(b * x) - 1); pt = 0; top, bot = sp.sin(a * x), sp.exp(b * x) - 1
        elif fam == 'ln1':
            top, bot = sp.log(a * x - a + 1), x - 1; e = top / bot; pt = 1
        else:
            c = rnd(r, 1, 3)
            top, bot = x ** a - c ** a, x - c; e = top / bot; pt = c
        val = sp.limit(e, x, pt)
        q = 'Use L\'Hôpital\'s rule to find $\\displaystyle\\lim_{x\\to %s} %s$.' % (L(pt), L(e) if fam != 'poly' else '\\frac{%s}{%s}' % (L(top), L(bot)))
        sol = 'Plugging in gives $\\frac00$, so L\'Hôpital\'s rule applies: differentiate top and bottom separately.\n$$\\lim_{x\\to %s}\\frac{%s}{%s} = %s$$' % (L(pt), L(D(top, x)), L(D(bot, x)), ex(val))
        assert top.subs(x, pt) == 0 and bot.subs(x, pt) == 0
        assert sp.simplify(sp.limit(D(top, x) / D(bot, x), x, pt) - val) == 0
        return P(1, 'lh-00', q, NUM(val), sol)
    fam = r.choice(['twice', 'inf', 'twice-trig', 'inf2'])
    if fam == 'twice':
        top, bot = sp.exp(a * x) - 1 - a * x, x ** 2; pt = 0
        steps = '$$\\frac{%s}{%s} \\;\\to\\; \\frac{%s}{%s}$$ (still $\\frac00$, so apply it again).' % (L(D(top, x)), L(D(bot, x)), L(D(top, x, 2)), L(D(bot, x, 2)))
    elif fam == 'twice-trig':
        top, bot = 1 - sp.cos(a * x), b * x ** 2; pt = 0
        steps = '$$\\frac{%s}{%s} \\;\\to\\; \\frac{%s}{%s}$$ (the first step is still $\\frac00$).' % (L(D(top, x)), L(D(bot, x)), L(D(top, x, 2)), L(D(bot, x, 2)))
    elif fam == 'inf':
        pt = sp.oo
        top, bot = r.choice([(a * x ** 2 + rnd(r, 1, 9), sp.exp(x)), (sp.log(x), a * x), (a * x + sp.log(x), b * x + 1)])
        steps = 'It\'s $\\frac{\\infty}{\\infty}$. Differentiate top and bottom (repeat while it stays $\\frac{\\infty}{\\infty}$): $\\frac{%s}{%s}$%s.' % (L(D(top, x)), L(D(bot, x)), (', then $\\frac{%s}{%s}$' % (L(D(top, x, 2)), L(D(bot, x, 2)))) if bot == sp.exp(x) else '')
    else:
        top, bot = a * x ** 2 + 3 * x, b * x ** 2 - 5; pt = sp.oo
        steps = '$\\frac{\\infty}{\\infty}$. Differentiate twice: $\\frac{%s}{%s} \\to \\frac{%s}{%s}$.' % (L(D(top, x)), L(D(bot, x)), L(D(top, x, 2)), L(D(bot, x, 2)))
    e = top / bot
    val = sp.limit(e, x, pt)
    q = 'Find $\\displaystyle\\lim_{x\\to %s} \\frac{%s}{%s}$.' % (L(pt), L(top), L(bot))
    sol = steps + '\nThe limit is $%s$.' % ex(val)
    return P(2, 'lh-' + fam, q, NUM(val), sol)


L_LHOP = lesson(
    'L\'Hôpital\'s rule is a power tool for limits of the form $\\frac00$ or $\\frac\\infty\\infty$: replace the top and bottom by their derivatives.',
    [('The rule', 'If $\\lim\\frac{f(x)}{g(x)}$ is $\\frac00$ or $\\frac{\\pm\\infty}{\\pm\\infty}$, then $$\\lim\\frac{f(x)}{g(x)} = \\lim\\frac{f\'(x)}{g\'(x)}$$ (if the right side exists). Differentiate top and bottom **separately**. It is not the quotient rule.'),
     ('Worked examples', '- $\\lim_{x\\to 0}\\frac{e^{3x} - 1}{x}$: $\\frac00$. Becomes $\\frac{3e^{3x}}{1} \\to 3$.\n- $\\lim_{x\\to\\infty}\\frac{\\ln x}{x}$: $\\frac\\infty\\infty$. Becomes $\\frac{1/x}{1} \\to 0$.\n- $\\lim_{x\\to 0}\\frac{1 - \\cos x}{x^2}$: $\\frac00$, then $\\frac{\\sin x}{2x}$ (still $\\frac00$), then $\\frac{\\cos x}{2} \\to \\frac12$. You can apply the rule repeatedly.'),
     ('Check first', 'Always confirm the form before using the rule. $\\lim_{x\\to 0}\\frac{x + 1}{x + 2} = \\frac12$ by plugging in; using L\'Hôpital there would wrongly give $1$.')],
    ['Using the quotient rule instead of differentiating top and bottom separately.', 'Applying the rule when the form isn\'t $\\frac00$ or $\\frac\\infty\\infty$.', 'Stopping after one round when it\'s still indeterminate.'],
    '$\\frac00$ or $\\frac\\infty\\infty$: $\\lim\\frac fg = \\lim\\frac{f\'}{g\'}$.\nCheck the form every time.\nRepeat if needed.')


# ------------------------------------------------------------------ 12 other indeterminate forms
def g_otherind(r, tier):
    a, b = rnd(r, 1, 5), rnd(r, 1, 5)
    if tier == 1:
        fam = r.choice(['xlnx', 'xexp', 'onepow', 'xsin'])
        if fam == 'xlnx':
            e = x ** a * sp.log(x); pt = 0; side = '+'
            sol = 'Form $0\\cdot(-\\infty)$. Rewrite as a fraction: $\\frac{\\ln x}{x^{-%d}}$, which is $\\frac{-\\infty}{\\infty}$. L\'Hôpital: $\\frac{1/x}{-%dx^{-%d}} = -\\frac{x^{%d}}{%d} \\to 0$.' % (a, a, a + 1, a, a)
        elif fam == 'xexp':
            e = x ** a * sp.exp(-b * x); pt = sp.oo; side = '-'
            sol = 'Form $\\infty\\cdot 0$. Rewrite: $\\frac{x^{%d}}{e^{%dx}}$, which is $\\frac\\infty\\infty$. Apply L\'Hôpital %d time%s: the top becomes a constant while the bottom is still $e^{%dx}$, so the limit is $0$. (Exponentials beat powers.)' % (a, b, a, '' if a == 1 else 's', b)
        elif fam == 'onepow':
            e = (1 + sp.Rational(a, 1) / x) ** (b * x); pt = sp.oo; side = '-'
            sol = 'Form $1^\\infty$. Let $y = \\left(1 + \\frac{%d}{x}\\right)^{%dx}$, so $\\ln y = %dx\\ln\\left(1 + \\frac{%d}{x}\\right) = \\frac{%d\\ln(1 + %d/x)}{1/x}$, a $\\frac00$ form.\nL\'Hôpital gives $\\ln y \\to %d\\cdot %d = %d$, so $y \\to e^{%d}$.' % (a, b, b, a, b, a, b, a, a * b, a * b)
        else:
            e = x * sp.sin(sp.Rational(a, 1) / x); pt = sp.oo; side = '-'
            sol = 'Form $\\infty\\cdot 0$. Rewrite: $\\frac{\\sin(%d/x)}{1/x}$, which is $\\frac00$. With $u = \\frac1x \\to 0$: $\\frac{\\sin(%du)}{u} \\to %d$.' % (a, a, a)
        val = sp.limit(e, x, pt, side if pt == 0 else '-')
        q = 'Find $\\displaystyle\\lim_{x\\to %s} %s$.' % (L(pt) + ('^+' if pt == 0 else ''), L(e))
        return P(1, 'oi-' + fam, q, NUM(val), sol + '\nLimit: $%s$.' % ex(val))
    fam = r.choice(['xx', 'diff', 'onepow2', 'inf0'])
    if fam == 'xx':
        e = x ** (a * x) if r.random() < 0.5 else (sp.sin(x)) ** x; pt = 0
        val = sp.limit(e, x, 0, '+')
        q = 'Find $\\displaystyle\\lim_{x\\to 0^+} %s$.' % L(e)
        sol = 'Form $0^0$. Take logs: $\\ln y = %s$, a $0\\cdot(-\\infty)$ form. Rewrite as $\\frac{\\ln(\\dots)}{1/x}$ and use L\'Hôpital; $\\ln y \\to 0$. So $y \\to e^0 = 1$.' % L(sp.expand_log(sp.log(e), force=True))
    elif fam == 'diff':
        e = 1 / x - 1 / sp.sin(x) if r.random() < 0.5 else 1 / x - 1 / (sp.exp(x) - 1)
        val = sp.limit(e, x, 0, '+')
        q = 'Find $\\displaystyle\\lim_{x\\to 0^+} \\left(%s\\right)$.' % L(e)
        sol = 'Form $\\infty - \\infty$. Combine into one fraction, giving $\\frac00$, then apply L\'Hôpital (twice). The limit is $%s$.' % L(val)
        if e.has(sp.sin):
            sol = 'Form $\\infty - \\infty$. Combine: $\\frac{\\sin x - x}{x\\sin x}$, which is $\\frac00$.\nL\'Hôpital: $\\frac{\\cos x - 1}{\\sin x + x\\cos x}$, still $\\frac00$. Again: $\\frac{-\\sin x}{2\\cos x - x\\sin x} \\to \\frac{0}{2} = 0$.'
        else:
            sol = 'Form $\\infty - \\infty$. Combine: $\\frac{e^x - 1 - x}{x(e^x - 1)}$, which is $\\frac00$.\nL\'Hôpital: $\\frac{e^x - 1}{e^x - 1 + xe^x}$, still $\\frac00$. Again: $\\frac{e^x}{2e^x + xe^x} \\to \\frac12$.'
    elif fam == 'onepow2':
        e = (1 + a * x) ** (sp.Rational(1, b) / x); pt = 0
        val = sp.limit(e, x, 0)
        q = 'Find $\\displaystyle\\lim_{x\\to 0} %s$.' % L(e)
        sol = 'Form $1^\\infty$. $\\ln y = \\frac{\\ln(1 + %dx)}{%sx}$, a $\\frac00$ form. L\'Hôpital: $\\frac{%d/(1 + %dx)}{%d} \\to %s$. So $y \\to %s$.' % (a, '' if b == 1 else b, a, a, b, L(sp.Rational(a, b)), L(val))
    else:
        pt = sp.oo
        if r.random() < 0.5:
            e = (x + a) ** (sp.Integer(b) / x)
            sol = 'Form $\\infty^0$. $\\ln y = \\frac{%s\\ln(x + %d)}{x}$, which is $\\frac\\infty\\infty$. L\'Hôpital: $\\frac{%s}{x + %d} \\to 0$. So $y \\to e^0 = 1$.' % ('' if b == 1 else b, a, b, a)
        else:
            e = (sp.exp(x) + a) ** (1 / x)
            sol = 'Form $\\infty^0$. $\\ln y = \\frac{\\ln(e^x + %d)}{x}$, which is $\\frac\\infty\\infty$. L\'Hôpital: $\\frac{e^x}{e^x + %d} \\to 1$. So $y \\to e^1 = e$.' % (a, a)
        val = sp.limit(e, x, sp.oo)
        q = 'Find $\\displaystyle\\lim_{x\\to\\infty} %s$.' % L(e)
    q = q if fam != 'diff' else 'Find $\\displaystyle\\lim_{x\\to 0^+} \\left(%s\\right)$.' % L(e)
    return P(2, 'oi-' + fam, q, NUM(val), sol)


L_OTHERIND = lesson(
    'L\'Hôpital\'s rule only handles fractions, but other indeterminate forms can be rewritten into fractions: products like $0\\cdot\\infty$, differences like $\\infty - \\infty$, and powers like $1^\\infty$.',
    [('Products: 0 · ∞', 'Move one factor into the denominator: $fg = \\frac{f}{1/g}$. Pick the version that\'s easier to differentiate (usually keep the $\\ln$ on top).\nExample: $\\lim_{x\\to 0^+} x\\ln x = \\lim\\frac{\\ln x}{1/x} = \\lim\\frac{1/x}{-1/x^2} = \\lim(-x) = 0$.'),
     ('Differences: ∞ − ∞', 'Combine into a single fraction (common denominator or conjugate), which usually gives $\\frac00$.\nExample: $\\frac1x - \\frac{1}{e^x - 1} = \\frac{e^x - 1 - x}{x(e^x - 1)}$; two rounds of L\'Hôpital give $\\frac12$.'),
     ('Powers: 1^∞, 0^0, ∞^0', 'Take logs. If $y = f^g$, then $\\ln y = g\\ln f$, a product you can handle. Find $\\lim\\ln y = L$, then $\\lim y = e^L$.\nExample: $\\lim_{x\\to\\infty}\\left(1 + \\frac3x\\right)^x$. $\\ln y = \\frac{\\ln(1 + 3/x)}{1/x} \\to 3$, so $y \\to e^3$.')],
    ['Thinking $1^\\infty = 1$ or $0^0 = 1$ automatically (they\'re indeterminate).', 'Forgetting to exponentiate at the end ($e^L$, not $L$).', 'Applying L\'Hôpital directly to a product.'],
    '$0\\cdot\\infty$: rewrite as a fraction.\n$\\infty - \\infty$: combine into one fraction.\nPowers: take $\\ln$, find the limit $L$, answer $e^L$.')


# ------------------------------------------------------------------ 13 Newton
def g_newton(r, tier):
    if tier == 1:
        k = r.choice([2, 3, 5, 6, 7, 10, 11, 13])
        f = x ** 2 - k
        x0 = int(sp.floor(sp.sqrt(k))) + r.choice([0, 1])
        n = 1 if r.random() < 0.5 else 2
    else:
        fam = r.choice(['cubic', 'cos', 'exp'])
        if fam == 'cubic':
            c = rnd(r, 1, 4); d = rnd(r, 1, 9, (c + 1,))
            f = x ** 3 + c * x - d; x0 = 1
        elif fam == 'cos':
            f = sp.cos(x) - x; x0 = 1
        else:
            f = sp.exp(x) + x - rnd(r, 2, 4); x0 = 1
        n = 2
    fp = D(f, x)
    xs = [sp.Rational(x0)] if tier == 1 else [sp.Float(x0, 30)]
    lines = []
    for i in range(n):
        xi = xs[-1]
        nxt = xi - f.subs(x, xi) / fp.subs(x, xi)
        nxt = sp.nsimplify(nxt) if tier == 1 else sp.N(nxt, 30)
        lines.append('$x_{%d} = x_{%d} - \\frac{f(x_{%d})}{f\'(x_{%d})} = %s - \\frac{%s}{%s} = %s$' % (i + 1, i, i, i, num_str(float(xi), 6), num_str(float(f.subs(x, xi)), 6), num_str(float(fp.subs(x, xi)), 6), ex(nxt, 6) if tier == 1 else num_str(float(nxt), 6)))
        xs.append(nxt)
    val = xs[-1]
    q = 'Use Newton\'s method with $x_0 = %d$ to find $x_{%d}$ for the equation $%s = 0$.%s' % (x0, n, L(f), ' Give at least 4 decimal places.' if tier == 2 or not sp.sympify(val).is_Integer else '')
    sol = 'Newton\'s method: $x_{n+1} = x_n - \\frac{f(x_n)}{f\'(x_n)}$ with $f\'(x) = %s$.\n' % L(fp) + '\n'.join(lines)
    return P(tier, 'newton-' + ('sqrt' if tier == 1 else fam), q, NUM(val, tol=6e-5, show='$' + (ex(val, 6) if tier == 1 else num_str(float(val), 6)) + '$'), sol)


L_NEWTON = lesson(
    'Newton\'s method finds roots of equations you can\'t solve by algebra. Start with a guess, then repeatedly slide down the tangent line to where it hits the $x$-axis.',
    [('The formula', '$$x_{n+1} = x_n - \\frac{f(x_n)}{f\'(x_n)}$$\nWhy: the tangent line at $x_n$ is $y = f(x_n) + f\'(x_n)(x - x_n)$. Setting $y = 0$ and solving for $x$ gives exactly this formula.'),
     ('Worked example', 'Approximate $\\sqrt 2$ by solving $x^2 - 2 = 0$ with $x_0 = 1$. Here $f\'(x) = 2x$.\n- $x_1 = 1 - \\frac{-1}{2} = 1.5$\n- $x_2 = 1.5 - \\frac{0.25}{3} = 1.41667$\n- $x_3 \\approx 1.414216$ (true value $1.414214$)\nThe number of correct digits roughly doubles each step.'),
     ('When it goes wrong', '- If $f\'(x_n) = 0$, the tangent is flat and the method breaks.\n- A bad starting guess can jump to a different root or bounce around. Pick $x_0$ close to the root (a sign change from the IVT helps).\n- Keep plenty of decimals between steps; round only at the end.')],
    ['Writing $x_n + \\frac{f}{f\'}$ instead of minus.', 'Rounding too much between steps.', 'Using $f(x_{n+1})$ when computing $x_{n+1}$ (use the current point).'],
    '$x_{n+1} = x_n - \\frac{f(x_n)}{f\'(x_n)}$.\nGood start = fast convergence.\nRound only at the end.')


# ------------------------------------------------------------------ 14 motion
def g_motion(r, tier):
    a = r.choice([1, 1, 2]); p, q0 = sorted(r.sample(range(1, 7), 2))
    s = sp.expand(a * (2 * x ** 3 - 3 * (p + q0) * x ** 2 + 6 * p * q0 * x)) + rnd(r, -5, 5)
    v, acc = D(s, x), D(s, x, 2)
    st = tL(s)
    intro = 'A particle moves along a line with position $s(t) = %s$ (meters, $t$ in seconds, $t \\ge 0$). ' % st
    if tier == 1:
        ask = r.choice(['vel', 'acc', 'rest'])
        t0 = rnd(r, 0, 7)
        if ask == 'vel':
            q = intro + 'Find its velocity at $t = %d$.' % t0
            sol = '$v(t) = s\'(t) = %s$. So $v(%d) = %s$ m/s.' % (tL(v), t0, L(v.subs(x, t0)))
            return P(1, 'mo-vel', q, NUM(v.subs(x, t0)), sol)
        if ask == 'acc':
            q = intro + 'Find its acceleration at $t = %d$.' % t0
            sol = '$v(t) = %s$, $a(t) = v\'(t) = %s$. So $a(%d) = %s$ m/s$^2$.' % (tL(v), tL(acc), t0, L(acc.subs(x, t0)))
            return P(1, 'mo-acc', q, NUM(acc.subs(x, t0)), sol)
        which = r.choice(['first', 'second'])
        q = intro + 'At what time is the particle %s at rest?' % ('first' if which == 'first' else 'at rest for the second time, i.e. when is it')
        q = intro + ('When is the particle first at rest?' if which == 'first' else 'The particle is at rest at two times. Give the later one.')
        sol = 'At rest means $v(t) = 0$: $%s = %s = 0$, so $t = %d$ or $t = %d$. Answer: $%d$.' % (tL(v), tL(sp.factor(v)), p, q0, p if which == 'first' else q0)
        return P(1, 'mo-rest', q, NUM(p if which == 'first' else q0), sol)
    ask = r.choice(['dist', 'disp', 'speedup', 'avgv'])
    T = q0 + rnd(r, 1, 2)
    if ask == 'dist':
        pts = [0, p, q0, T]
        segs = [abs(s.subs(x, pts[i + 1]) - s.subs(x, pts[i])) for i in range(3)]
        val = sum(segs)
        q = intro + 'Find the total distance traveled from $t = 0$ to $t = %d$.' % T
        sol = 'The particle turns around where $v = 0$: $t = %d$ and $t = %d$. Add the distances of each leg:\n' % (p, q0) + '\n'.join('- $|s(%d) - s(%d)| = |%s - (%s)| = %s$' % (pts[i + 1], pts[i], L(s.subs(x, pts[i + 1])), L(s.subs(x, pts[i])), L(segs[i])) for i in range(3)) + '\nTotal distance: $%s$ m.' % L(val)
        return P(2, 'mo-dist', q, NUM(val), sol)
    if ask == 'disp':
        val = s.subs(x, T) - s.subs(x, 0)
        q = intro + 'Find the displacement from $t = 0$ to $t = %d$.' % T
        sol = 'Displacement is final position minus initial position (direction counts, turnarounds don\'t matter): $s(%d) - s(0) = %s - (%s) = %s$ m.' % (T, L(s.subs(x, T)), L(s.subs(x, 0)), L(val))
        return P(2, 'mo-disp', q, NUM(val), sol)
    if ask == 'avgv':
        val = sp.Rational(s.subs(x, T) - s.subs(x, 0), T)
        q = intro + 'Find the average velocity from $t = 0$ to $t = %d$.' % T
        sol = 'Average velocity $= \\frac{s(%d) - s(0)}{%d - 0} = \\frac{%s}{%d} = %s$ m/s.' % (T, T, L(s.subs(x, T) - s.subs(x, 0)), T, L(val))
        return P(2, 'mo-avgv', q, NUM(val), sol)
    tm = sp.Rational(p + q0, 2)
    t0 = r.choice([sp.Rational(p + tm, 2), sp.Rational(tm + q0, 2), q0 + 1, sp.Rational(p, 2)])
    vv, aa = v.subs(x, t0), acc.subs(x, t0)
    idx = 0 if vv * aa > 0 else 1
    q = intro + 'At $t = %s$, is the particle speeding up or slowing down?' % L(t0)
    sol = '$v(%s) = %s$ and $a(%s) = %s$. Speeding up when $v$ and $a$ have the **same** sign, slowing down when opposite. Here they are %s, so it is %s.' % (L(t0), L(vv), L(t0), L(aa), 'the same' if idx == 0 else 'opposite', 'speeding up' if idx == 0 else 'slowing down')
    return P(2, 'mo-speed', q, CHOICE(['Speeding up', 'Slowing down'], idx), sol)


L_MOTION = lesson(
    'For something moving along a line, derivatives describe its motion: position $s(t)$, velocity $v = s\'$, acceleration $a = v\' = s\'\'$.',
    [('The chain', '- **Velocity** $v(t) = s\'(t)$: positive means moving forward (right/up), negative means backward.\n- **Speed** $= |v(t)|$.\n- **Acceleration** $a(t) = v\'(t)$.\n- **At rest**: $v(t) = 0$. Changes direction where $v$ changes sign.'),
     ('Speeding up or slowing down', 'Speeding up when $v$ and $a$ have the **same** sign; slowing down when they have **opposite** signs. (Negative acceleration doesn\'t always mean slowing down: if you\'re already moving backward, it speeds you up.)'),
     ('Distance vs displacement', 'Example: $s(t) = t^3 - 6t^2 + 9t$ on $[0, 4]$. $v = 3(t - 1)(t - 3)$, so it turns at $t = 1$ and $t = 3$. Positions: $s(0) = 0$, $s(1) = 4$, $s(3) = 0$, $s(4) = 4$.\n- **Displacement** $= s(4) - s(0) = 4$.\n- **Total distance** $= 4 + 4 + 4 = 12$ (add each leg between turnarounds).')],
    ['Using displacement when total distance is asked (or the reverse).', 'Thinking negative acceleration always means slowing down.', 'Forgetting to split the interval at the turnaround times.'],
    '$v = s\'$, $a = s\'\'$.\nRest: $v = 0$. Same signs of $v$, $a$: speeding up.\nTotal distance: split at turnarounds, add $|\\Delta s|$.')


# ------------------------------------------------------------------ 15 antiderivatives & IVP
def g_ivp(r, tier):
    if tier == 1:
        fam = r.choice(['poly', 'trig', 'general'])
        if fam == 'general':
            a, b, c = rnd(r, 1, 6), rnd(r, -6, 6, (0,)), rnd(r, 1, 6)
            f = a * x ** 2 + b * x + c * sp.cos(x) if r.random() < 0.5 else a * sp.sqrt(x) + b * sp.exp(x)
            F = sp.integrate(f, x)
            q = 'Find the most general antiderivative of $f(x) = %s$.' % L(f)
            sol = 'Reverse each derivative rule: $\\int x^n\\,dx = \\frac{x^{n+1}}{n+1}$, $\\int\\cos x\\,dx = \\sin x$, $\\int e^x\\,dx = e^x$. Add one constant: $$F(x) = %s + C$$' % L(F)
            return P(1, 'ivp-general', q, ANTI(F, f), sol)
        x0 = 0 if fam == 'trig' else rnd(r, 0, 2)
        y0 = rnd(r, -6, 8)
        if fam == 'poly':
            fp = rnd(r, 1, 4) * 3 * x ** 2 + rnd(r, -6, 6) * x + rnd(r, -5, 5)
        else:
            fp = rnd(r, 1, 4) * sp.cos(x) + rnd(r, 1, 4) * sp.exp(x)
        F = sp.integrate(fp, x)
        Cv = y0 - F.subs(x, x0)
        f = F + Cv
        q = 'Find $f(x)$ if $f\'(x) = %s$ and $f(%d) = %d$.' % (L(fp), x0, y0)
        sol = 'Antidifferentiate: $f(x) = %s + C$.\nUse $f(%d) = %d$: $%s + C = %d$, so $C = %s$.\n$$f(x) = %s$$' % (L(F), x0, y0, L(F.subs(x, x0)), y0, L(Cv), L(f))
        return P(1, 'ivp-' + fam, q, EXPR(f), sol)
    fam = r.choice(['second', 'second', 'eval', 'motion'])
    if fam == 'second':
        f2 = rnd(r, 1, 4) * 6 * x + rnd(r, -6, 6) if r.random() < 0.5 else rnd(r, 1, 3) * 12 * x ** 2 - rnd(r, 1, 5) * sp.sin(x)
        a0, a1 = rnd(r, -5, 5), rnd(r, -5, 5)
        F1 = sp.integrate(f2, x); C1 = a1 - F1.subs(x, 0); fp = F1 + C1
        F0 = sp.integrate(fp, x); C0 = a0 - F0.subs(x, 0); f = F0 + C0
        q = 'Find $f(x)$ if $f\'\'(x) = %s$, $f\'(0) = %d$ and $f(0) = %d$.' % (L(f2), a1, a0)
        sol = 'Antidifferentiate once: $f\'(x) = %s + C_1$; $f\'(0) = %d$ gives $C_1 = %s$.\nAgain: $f(x) = %s + C_2$; $f(0) = %d$ gives $C_2 = %s$.\n$$f(x) = %s$$' % (L(F1), a1, L(C1), L(F0), a0, L(C0), L(f))
        return P(2, 'ivp-second', q, EXPR(f), sol)
    if fam == 'eval':
        a, x0, y0, x1 = rnd(r, 1, 4), 1, rnd(r, -5, 5), rnd(r, 2, 4)
        fp = a / x + 2 * x
        F = sp.integrate(fp, x); Cv = y0 - F.subs(x, x0); f = F + Cv
        val = f.subs(x, x1)
        q = 'If $f\'(x) = %s$ for $x > 0$ and $f(1) = %d$, find $f(%d)$.' % (L(fp), y0, x1)
        sol = '$f(x) = %s + C$ (using $\\int\\frac1x\\,dx = \\ln x$ for $x > 0$). $f(1) = 1 + C = %d$, so $C = %d$.\n$f(%d) = %s$.' % (L(F), y0, y0 - 1, x1, ex(val))
        return P(2, 'ivp-eval', q, NUM(val), sol)
    g = r.choice([32, sp.Rational(98, 10)])
    v0, h0 = rnd(r, 10, 60), rnd(r, 0, 100)
    unit = 'ft' if g == 32 else 'm'
    T = sp.Rational(v0, 1) / g
    hmax = h0 + v0 * T - g * T ** 2 / 2
    q = 'A ball is thrown straight up from a height of $%d$ %s with initial velocity $%d$ %s/s. Its acceleration is $a(t) = -%s$ %s/s$^2$. What is its maximum height (in %s)?' % (h0, unit, v0, unit, L(g) if g == 32 else '9.8', unit, unit)
    sol = 'Antidifferentiate: $v(t) = -%st + %d$ (using $v(0) = %d$), then $s(t) = -%st^2 + %dt + %d$ (using $s(0) = %d$).\nTop of the flight: $v = 0$ at $t = %s$.\nMax height $s\\left(%s\\right) = %s$ %s.' % (num_str(float(g), 1), v0, v0, num_str(float(g) / 2, 1), v0, h0, h0, ex(T), ex(T), ex(hmax), unit)
    return P(2, 'ivp-motion', q, NUM(hmax), sol)


L_IVP = lesson(
    'An antiderivative undoes differentiation. Since constants vanish when you differentiate, antiderivatives come with a $+C$, and an extra piece of information (an initial condition) pins it down.',
    [('Antiderivatives', '$F$ is an antiderivative of $f$ if $F\' = f$. The most general one is $F(x) + C$.\nReverse the rules:\n- $\\int x^n\\,dx = \\frac{x^{n+1}}{n+1} + C$ ($n \\ne -1$); $\\int\\frac1x\\,dx = \\ln|x| + C$\n- $\\int\\cos x\\,dx = \\sin x + C$; $\\int\\sin x\\,dx = -\\cos x + C$; $\\int e^x\\,dx = e^x + C$'),
     ('Initial value problems', 'Find $f$ if $f\'(x) = 6x^2 - 4$ and $f(1) = 5$.\n1. Antidifferentiate: $f(x) = 2x^3 - 4x + C$.\n2. Use the condition: $f(1) = 2 - 4 + C = 5$, so $C = 7$.\n3. $f(x) = 2x^3 - 4x + 7$.\nFor $f\'\'$, antidifferentiate twice, using one condition each time ($f\'(0)$ for $C_1$, $f(0)$ for $C_2$).'),
     ('Motion', 'From acceleration to position: $v(t) = \\int a(t)\\,dt$ (use $v(0)$), then $s(t) = \\int v(t)\\,dt$ (use $s(0)$). For a thrown ball with $a = -32$ ft/s$^2$: $v = -32t + v_0$ and $s = -16t^2 + v_0t + s_0$.')],
    ['Forgetting $+C$, or using the same $C$ for two separate integrations.', 'Writing $\\int\\sin x\\,dx = \\cos x$ (it\'s $-\\cos x$).', 'Plugging the initial condition into $f\'$ when it\'s about $f$.'],
    'Antiderivative + $C$.\nInitial condition finds $C$.\n$f\'\'$: integrate twice, two constants, two conditions.')


SKILLS = {
    'related-rates': (L_RELATED, g_related),
    'extreme-value-theorem': (L_EVT, g_evt),
    'critical-points': (L_CRIT, g_crit),
    'absolute-extrema-on-a-closed-interval': (L_ABSEXT, g_absext),
    'mean-value-theorem-and-rolle-s-theorem': (L_MVT, g_mvt),
    'first-derivative-test': (L_FDT, g_fdt),
    'concavity-and-inflection-points': (L_CONCAV, g_concav),
    'second-derivative-test': (L_SDT, g_sdt),
    'curve-sketching': (L_SKETCH, g_sketch),
    'optimization-problems': (L_OPT, g_opt),
    'l-hopital-s-rule': (L_LHOP, g_lhop),
    'other-indeterminate-forms-0-1-0-0-0': (L_OTHERIND, g_otherind),
    'newton-s-method': (L_NEWTON, g_newton),
    'motion-position-velocity-and-acceleration': (L_MOTION, g_motion),
    'antiderivatives-and-initial-value-problems': (L_IVP, g_ivp),
}
