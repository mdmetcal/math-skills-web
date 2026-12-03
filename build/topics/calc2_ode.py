"""Calculus 2 · Differential equations in calculus."""
import sympy as sp
from framework import *

TOPIC = 'ode-calc'
y, t, C = sp.symbols('y t C', real=True)
Y = sp.Function('y')


def lesson(intro, sections, mistakes, summary):
    return {'intro': intro, 'sections': [{'h': h, 'body': b} for h, b in sections], 'mistakes': mistakes, 'summary': summary}


def ex(v, d=4):
    v = sp.sympify(v)
    if v.is_Float:
        v = sp.nsimplify(v)
    return L(v) + ('' if v.is_Integer else r' \approx ' + num_str(float(v), d))


# 1. Verify solutions
def g_verify(r, tier):
    k = rnd(r, 2, 5)
    cands = [(sp.exp(k * x), 'y\' = %dy' % k, True), (sp.exp(k * x), 'y\' = %dy' % (k + 1), False), (sp.sin(k * x), "y'' + %dy = 0" % (k * k), True), (sp.cos(k * x), "y'' - %dy = 0" % (k * k), False),
             (x ** 2, "xy' = 2y", True), (x ** 3, "xy' = 2y", False), (1 / x, "x^2y' + 1 = 0", True), (sp.exp(-x) + x - 1, "y' + y = x", True), (sp.exp(x) + x, "y' - y = 1 - x", True), (k * sp.exp(x ** 2), "y' = 2xy", True), (x * sp.exp(x), "y'' - 2y' + y = 0", True), (sp.exp(2 * x), "y'' - 3y' + 2y = 0", True), (sp.exp(3 * x), "y'' - 3y' + 2y = 0", False)]
    if tier == 2:
        cands = [(C * sp.exp(k * x), "y' = %dy" % k, True), (C * x ** k, "xy' = %dy" % k, True), (sp.exp(2 * x) + C * sp.exp(x), "y' - y = e^{2x}", True), (C * sp.exp(-x ** 2), "y' = -2xy", True), (1 / (C - x), "y' = y^2", True), (1 / (C + x), "y' = y^2", False), (C * sp.cos(k * x), "y'' = -%dy" % (k * k), True), (x ** 2 + C / x, "xy' + y = 3x^2", True)]
    f, eq, ok = r.choice(cands)
    lhs, rhs = eq.split(' = ')
    d1, d2 = sp.diff(f, x), sp.diff(f, x, 2)
    q = 'Is $y = %s$ a solution of the differential equation $%s$%s?' % (L(f), eq, ' for every constant $C$' if f.has(C) else '')
    sol = 'Compute the derivatives and substitute: $y\' = %s$%s.\nPlugging into $%s$ %s, so it **%s** a solution.' % (
        L(sp.simplify(d1)), (', $y\'\' = %s$' % L(sp.simplify(d2))) if "''" in eq else '', eq, 'makes both sides equal for every $x$' if ok else 'gives two sides that are not equal for all $x$', 'is' if ok else 'is not')
    return P(tier, 'verify', q, CHOICE(['Yes, it is a solution', 'No, it is not'], 0 if ok else 1), sol)


L_VERIFY = lesson('A differential equation is an equation involving a function and its derivatives. A solution is a function that makes it true for every $x$. Checking a proposed solution is just differentiation and algebra.',
                  [('How to check', '1. Differentiate the proposed $y$ as many times as the equation needs.\n2. Substitute $y$, $y\'$, $y\'\'$ into the equation.\n3. Simplify both sides. It\'s a solution only if they agree for **every** $x$ (and every $C$, if a constant is involved).'),
                   ('General vs particular solutions', 'A **general** solution has arbitrary constants ($y = Ce^{2x}$) and describes a whole family. An **initial condition** like $y(0) = 3$ picks one member: a **particular** solution.')],
                  ['Checking at a single $x$ value instead of for all $x$.', 'Forgetting the chain rule when differentiating something like $e^{x^2}$.'],
                  'Differentiate, substitute, simplify.\nMust hold for every $x$.\nInitial conditions pick out one solution.')


# 2. Slope fields
def g_slope(r, tier):
    exprs = [(x + y, 'x + y'), (x - y, 'x - y'), (x * y, 'xy'), (y - x ** 2, 'y - x^2'), (x ** 2 - y, 'x^2 - y'), (2 * x - y, '2x - y'), (y * (1 - y), 'y(1 - y)'), (x / (y + 3), '\\frac{x}{y + 3}')]
    f, tx = r.choice(exprs)
    if tier == 1:
        px, py = rnd(r, -2, 3), rnd(r, -2, 3)
        if (y + 3).subs(y, py) == 0:
            return None
        v = f.subs({x: px, y: py})
        q = 'In the slope field for $\\dfrac{dy}{dx} = %s$, what is the slope of the segment drawn at the point $(%d, %d)$?' % (tx, px, py)
        sol = 'A slope field draws, at each point, a short segment with slope $\\frac{dy}{dx}$ evaluated there. Plug in $x = %d$, $y = %d$: $$%s = %s$$' % (px, py, tx.replace('x', '(%d)' % px).replace('y', '(%d)' % py) if '\\frac' not in tx else '\\frac{%d}{%d + 3}' % (px, py), L(v))
        return P(1, 'slope-value', q, NUM(v), sol)
    region = r.choice(['horizontal', 'positive'])
    if region == 'horizontal':
        cands = {'x + y': 'the line $y = -x$', 'x - y': 'the line $y = x$', 'xy': 'both axes ($x = 0$ or $y = 0$)', 'y - x^2': 'the parabola $y = x^2$', 'x^2 - y': 'the parabola $y = x^2$', '2x - y': 'the line $y = 2x$', 'y(1 - y)': 'the lines $y = 0$ and $y = 1$', '\\frac{x}{y + 3}': 'the $y$-axis ($x = 0$)'}
        opts = list(dict.fromkeys(cands.values()))
        right = cands[tx]
        wrong = [o for o in opts if o != right]
        r.shuffle(wrong); choices = [right] + wrong[:3]; r.shuffle(choices)
        q = 'In the slope field for $\\dfrac{dy}{dx} = %s$, where are the segments **horizontal**?' % tx
        sol = 'Segments are horizontal where the slope is zero: set $%s = 0$. That\'s %s.' % (tx, right)
        return P(2, 'slope-horizontal', q, CHOICE(choices, choices.index(right)), sol)
    pts = [(1, 1), (-1, 2), (2, -1), (-2, -2), (0, 3), (3, 0)]
    p = r.choice(pts)
    if (y + 3).subs(y, p[1]) == 0:
        return None
    v = f.subs({x: p[0], y: p[1]})
    q = 'For $\\dfrac{dy}{dx} = %s$, is a solution curve passing through $(%d, %d)$ increasing, decreasing, or flat there?' % (tx, p[0], p[1])
    ans = 0 if v > 0 else 1 if v < 0 else 2
    sol = 'The slope at $(%d, %d)$ is $%s$, which is %s, so the solution is %s there.' % (p[0], p[1], L(v), 'positive' if v > 0 else 'negative' if v < 0 else 'zero', ['increasing', 'decreasing', 'flat (horizontal tangent)'][ans])
    return P(2, 'slope-sign', q, CHOICE(['Increasing', 'Decreasing', 'Flat'], ans), sol)


L_SLOPE = lesson('A slope field is a picture of a differential equation $\\frac{dy}{dx} = f(x, y)$: at many points it draws a tiny segment with the slope the equation demands there. Solution curves follow the segments like a current.',
                 [('Reading and drawing', 'At the point $(a, b)$, the segment has slope $f(a, b)$. To sketch a solution through a starting point, follow the segments.'),
                  ('Patterns to spot', '- Horizontal segments where $f(x, y) = 0$.\n- If $f$ depends only on $x$, segments in each **vertical** column are parallel.\n- If $f$ depends only on $y$, segments in each **horizontal** row are parallel; horizontal rows of flat segments are equilibrium solutions.')],
                 ['Plugging $x$ and $y$ into the wrong slots.', 'Confusing where $y = 0$ with where the slope is 0.'],
                 'Slope at $(a, b)$ = $f(a, b)$.\nFlat segments where $f = 0$.\n$f$ only in $x$: columns match. Only in $y$: rows match.')


# 3. Euler's method
def g_euler(r, tier):
    f, tx = r.choice([(x + y, 'x + y'), (x - y, 'x - y'), (2 * x, '2x'), (y, 'y'), (x * y, 'xy'), (y - x, 'y - x'), (1 + y ** 2 / 10, '1 + \\frac{y^2}{10}')])
    x0, y0 = 0, rnd(r, 1, 3); h = r.choice([sp.Rational(1, 2), sp.Rational(1, 10), sp.Rational(1, 4)]) if tier == 2 else sp.Rational(1, 2)
    n = 2 if tier == 1 else r.choice([3, 4])
    xs, ys, lines = [x0], [sp.Integer(y0)], []
    for i in range(n):
        m = f.subs({x: xs[-1], y: ys[-1]})
        ny = ys[-1] + h * m
        lines.append('Step %d: slope $f(%s, %s) = %s$, so $y_{%d} = %s + %s\\cdot %s = %s$' % (i + 1, L(xs[-1]), L(ys[-1]), L(m), i + 1, L(ys[-1]), L(h), L(m), L(ny)))
        xs.append(xs[-1] + h); ys.append(ny)
    q = 'Use Euler\'s method with step size $h = %s$ to approximate $y(%s)$ for $\\dfrac{dy}{dx} = %s$, $y(0) = %d$.' % (L(h), L(xs[-1]), tx, y0)
    sol = 'Euler\'s method steps along tangent lines: $y_{n+1} = y_n + h\\,f(x_n, y_n)$.\n' + '\n'.join(lines) + '\nSo $y(%s) \\approx %s$.' % (L(xs[-1]), ex(ys[-1]))
    return P(tier, 'euler', q, NUM(ys[-1]), sol)


L_EULER = lesson('When you can\'t solve a differential equation exactly, Euler\'s method approximates the solution by taking small straight steps in the direction the slope field points.',
                 [('The recipe', 'Starting from $(x_0, y_0)$ with step size $h$: $$x_{n+1} = x_n + h, \\qquad y_{n+1} = y_n + h\\,f(x_n, y_n)$$\nEach step follows the tangent line for a distance $h$. Keep a small table of $x_n$, $y_n$, slope, and new $y$.'),
                  ('Accuracy', 'Smaller $h$ means more steps and a better approximation. If the true solution is concave up, Euler\'s method (following tangent lines) **underestimates**; if concave down, it overestimates.')],
                 ['Using the new $x$ with the old $y$ when computing the slope.', 'Forgetting to multiply the slope by $h$.', 'Taking the wrong number of steps to reach the target $x$.'],
                 '$y_{n+1} = y_n + h f(x_n, y_n)$.\nSteps needed = (target $x$ $-$ start)/$h$.')


# 4. Separable equations
def g_sep(r, tier):
    k = rnd(r, 1, 4); y0 = rnd(r, 1, 4)
    if tier == 1:
        fam = r.choice(['xy', 'x/y', 'y2', 'exp'])
        if fam == 'xy':
            eq = 'y\' = %sxy' % (k if k > 1 else ''); sol_y = y0 * sp.exp(k * x ** 2 / 2); steps = '$\\frac{dy}{y} = %sx\\,dx \\Rightarrow \\ln|y| = %s + C$, so $y = Ae^{%s}$.' % (k if k > 1 else '', L(k * x ** 2 / 2), L(k * x ** 2 / 2))
        elif fam == 'x/y':
            eq = 'y\' = \\frac{%sx}{y}' % (k if k > 1 else ''); sol_y = sp.sqrt(k * x ** 2 + y0 ** 2); steps = '$y\\,dy = %sx\\,dx \\Rightarrow \\frac{y^2}{2} = %s + C$, so $y = \\sqrt{%s + 2C}$ (positive root, since $y(0) > 0$).' % (k if k > 1 else '', L(k * x ** 2 / 2), L(k * x ** 2))
        elif fam == 'y2':
            y0 = min(y0, 3); eq = 'y\' = y^2'; sol_y = 1 / (sp.Rational(1, y0) - x); steps = '$\\frac{dy}{y^2} = dx \\Rightarrow -\\frac1y = x + C$, so $y = \\frac{-1}{x + C}$.'
        else:
            eq = 'y\' = %se^{x - y}' % ''; sol_y = sp.log(sp.exp(x) + sp.exp(y0) - 1); steps = '$e^y\\,dy = e^x\\,dx \\Rightarrow e^y = e^x + C$, so $y = \\ln(e^x + C)$.'
        q = 'Solve $%s$ with $y(0) = %d$. Give $y$ as a function of $x$.' % (eq, y0)
        sol = 'Separate the variables (all $y$ on one side, all $x$ on the other) and integrate both sides:\n%s\nUse $y(0) = %d$ to find the constant: $$y = %s$$' % (steps, y0, L(sol_y))
        return P(1, 'sep-' + fam, q, EXPR(sol_y, pts=[0.05, 0.1, 0.15, 0.2, 0.25]), sol)
    fam = r.choice(['ycos', 'x2y2', 'lin'])
    if fam == 'ycos':
        eq = 'y\' = y\\cos x'; sol_y = y0 * sp.exp(sp.sin(x)); steps = '$\\frac{dy}{y} = \\cos x\\,dx \\Rightarrow \\ln|y| = \\sin x + C$, so $y = Ae^{\\sin x}$.'
    elif fam == 'x2y2':
        eq = 'y\' = x^2y^2'; sol_y = 1 / (sp.Rational(1, y0) - x ** 3 / 3); steps = '$\\frac{dy}{y^2} = x^2dx \\Rightarrow -\\frac1y = \\frac{x^3}{3} + C$.'
    else:
        eq = 'y\' = %s - y' % (k * 2); sol_y = 2 * k + (y0 - 2 * k) * sp.exp(-x); steps = '$\\frac{dy}{%d - y} = dx \\Rightarrow -\\ln|%d - y| = x + C$, so $y = %d + Ae^{-x}$.' % (2 * k, 2 * k, 2 * k)
    xq = r.choice([1, sp.Rational(1, 2)])
    if fam == 'x2y2' and sp.Rational(1, y0) - sp.Rational(xq) ** 3 / 3 <= 0:
        return None
    val = sp.simplify(sol_y.subs(x, xq))
    if not val.is_finite or not val.is_real or abs(float(val)) > 1e6:
        return None
    q = 'Solve $%s$ with $y(0) = %d$, then find $y(%s)$.' % (eq, y0, L(xq))
    sol = 'Separate and integrate: %s\nThe initial condition gives $y = %s$, so $$y(%s) = %s$$' % (steps, L(sol_y), L(xq), ex(val))
    return P(2, 'sep2-' + fam, q, NUM(val), sol)


L_SEP = lesson('A differential equation is separable when you can move every $y$ to one side and every $x$ to the other. Then you just integrate each side.',
               [('The method', 'For $\\frac{dy}{dx} = g(x)h(y)$:\n1. Separate: $\\frac{dy}{h(y)} = g(x)\\,dx$.\n2. Integrate both sides (one $+C$ is enough).\n3. Solve for $y$ if you can.\n4. Use the initial condition to find $C$.'),
                ('Exponential constants', 'When you get $\\ln|y| = F(x) + C$, exponentiate: $|y| = e^{F(x)}e^C$, which you can write as $y = Ae^{F(x)}$ with a new constant $A$.')],
               ['Splitting $\\frac{dy}{dx} = x + y$ as if it were separable (it isn\'t).', 'Adding $+C$ to only one side and then mishandling it after exponentiating ($e^{x+C} \\ne e^x + C$).', 'Dividing by $h(y)$ and forgetting constant solutions where $h(y) = 0$.'],
               'Separate, integrate both sides, solve for $y$, apply the initial condition.\n$\\ln|y| = F + C \\Rightarrow y = Ae^F$.')


# 5. Exponential growth & decay
def g_expgrow(r, tier):
    if tier == 1:
        fam = r.choice(['pop', 'half'])
        if fam == 'pop':
            P0 = r.choice([100, 500, 1000, 2000]); T1, P1 = r.choice([(2, 2 * P0), (3, 3 * P0), (5, 2 * P0)]); T = T1 * 2 + 1
            k = sp.log(sp.Rational(P1, P0)) / T1; val = P0 * sp.exp(k * T)
            q = 'A bacteria culture grows at a rate proportional to its size. It starts with $%d$ bacteria and has $%d$ after $%d$ hours. How many are there after $%d$ hours?' % (P0, P1, T1, T)
            sol = 'Proportional growth means $P = P_0e^{kt}$. From $%d = %de^{%dk}$, $k = \\frac{\\ln %s}{%d}$.\n$$P(%d) = %d e^{%d k} = %s$$' % (P1, P0, T1, L(sp.Rational(P1, P0)), T1, T, P0, T, ex(val, 1))
            return P(1, 'grow-pop', q, NUM(val, tol=float(val) * 1e-3), sol)
        hl = r.choice([5, 10, 30, 1600]); m0 = r.choice([10, 50, 200]); T = hl * r.choice([2, 3]) + hl // 2
        val = m0 * sp.Rational(1, 2) ** sp.Rational(T, hl)
        q = 'A radioactive substance has a half-life of $%d$ years. Starting with $%d$ g, how much is left after $%d$ years?' % (hl, m0, T)
        sol = 'Decay: $m(t) = m_0\\left(\\tfrac12\\right)^{t/T_{1/2}}$ (equivalently $m_0e^{-kt}$ with $k = \\frac{\\ln 2}{%d}$).\n$$m(%d) = %d\\left(\\tfrac12\\right)^{%s} = %s \\text{ g}$$' % (hl, T, m0, L(sp.Rational(T, hl)), ex(val, 3))
        return P(1, 'grow-half', q, NUM(val, tol=float(val) * 1e-3), sol)
    hl = r.choice([5730, 10, 25]); frac = r.choice([sp.Rational(1, 3), sp.Rational(1, 5), sp.Rational(3, 5), sp.Rational(1, 10)])
    T = hl * sp.log(1 / frac) / sp.log(2)
    q = 'A substance has a half-life of $%d$ years. How long until only $%s$ of the original amount remains?' % (hl, L(frac))
    sol = 'Solve $\\left(\\tfrac12\\right)^{t/%d} = %s$: take logs, $\\frac{t}{%d}\\ln\\frac12 = \\ln %s$, so $$t = %d\\cdot\\frac{\\ln(%s)}{\\ln 2} \\approx %s \\text{ years}$$' % (hl, L(frac), hl, L(frac), hl, L(1 / frac), num_str(float(T), 2))
    return P(2, 'grow-time', q, NUM(T, tol=float(T) * 1e-3), sol)


L_EXPGROW = lesson('When something grows or shrinks at a rate proportional to its size, $\\frac{dy}{dt} = ky$, the solution is always an exponential.',
                   [('The model', '$$\\frac{dy}{dt} = ky \\quad\\Rightarrow\\quad y = y_0 e^{kt}$$\n$k > 0$: growth. $k < 0$: decay.'),
                    ('Finding k', 'Use a second data point: if $y(t_1) = y_1$, then $k = \\frac{\\ln(y_1/y_0)}{t_1}$.\nHalf-life $T$: $k = -\\frac{\\ln 2}{T}$, and $y = y_0\\left(\\frac12\\right)^{t/T}$. Doubling time works the same way with $+\\ln 2$.'),
                    ('Solving for time', 'To find when $y$ hits a target, divide by $y_0$, take $\\ln$ of both sides, and solve for $t$.')],
                   ['Using $\\log_{10}$ where you need $\\ln$ with $e^{kt}$.', 'Getting the sign of $k$ wrong for decay.', 'Plugging half-life in as $k$ directly.'],
                   '$y = y_0e^{kt}$, $k = \\frac{\\ln(y_1/y_0)}{t_1}$.\nHalf-life: $y = y_0(\\frac12)^{t/T}$.')


# 6. Newton's law of cooling
def g_cool(r, tier):
    Ta = r.choice([20, 22, 70, 72]); T0 = Ta + r.choice([60, 75, 130]); t1 = r.choice([5, 10]); T1 = Ta + (T0 - Ta) * r.choice([sp.Rational(1, 2), sp.Rational(3, 5), sp.Rational(4, 5)])
    k = sp.log(sp.Rational(T1 - Ta, T0 - Ta)) / t1
    if tier == 1:
        tq = t1 * 2
        val = Ta + (T0 - Ta) * sp.exp(k * tq)
        q = 'A cup of coffee at $%d^\\circ$ sits in a $%d^\\circ$ room. After $%d$ minutes it\'s $%s^\\circ$. What is its temperature after $%d$ minutes?' % (T0, Ta, t1, L(T1), tq)
        sol = 'Newton\'s law: $T(t) = T_a + (T_0 - T_a)e^{kt}$, so $T = %d + %de^{kt}$.\nFrom $T(%d) = %s$: $e^{%dk} = %s$.\n$$T(%d) = %d + %d\\left(%s\\right)^2 = %s^\\circ$$' % (Ta, T0 - Ta, t1, L(T1), t1, L(sp.Rational(T1 - Ta, T0 - Ta)), tq, Ta, T0 - Ta, L(sp.Rational(T1 - Ta, T0 - Ta)), ex(val, 2))
        return P(1, 'cool-temp', q, NUM(val, tol=0.05), sol)
    target = Ta + (T1 - Ta) / 2
    tt = sp.log(sp.Rational(target - Ta, T0 - Ta)) / k
    q = 'An object at $%d^\\circ$ is placed in a $%d^\\circ$ room and is $%s^\\circ$ after $%d$ minutes. When will it reach $%s^\\circ$?' % (T0, Ta, L(T1), t1, L(target))
    sol = '$T(t) = %d + %de^{kt}$ with $k = \\frac{1}{%d}\\ln\\frac{%s}{%d}$.\nSolve $%d + %de^{kt} = %s$: $$t = \\frac{\\ln(%s)}{k} \\approx %s \\text{ minutes}$$' % (Ta, T0 - Ta, t1, L(T1 - Ta), T0 - Ta, Ta, T0 - Ta, L(target), L(sp.Rational(target - Ta, T0 - Ta)), num_str(float(tt), 2))
    return P(2, 'cool-time', q, NUM(tt, tol=0.02), sol)


L_COOL = lesson('A hot object cools faster when it\'s much hotter than the room, and slower as it approaches room temperature. Newton\'s law of cooling turns that into a differential equation.',
                [('The model', '$$\\frac{dT}{dt} = k(T - T_a)$$ where $T_a$ is the surrounding (ambient) temperature. Its solution is $$T(t) = T_a + (T_0 - T_a)e^{kt}$$ with $k < 0$. The **difference** from room temperature decays exponentially.'),
                 ('Finding k', 'Plug in a second measurement $T(t_1) = T_1$: $e^{kt_1} = \\frac{T_1 - T_a}{T_0 - T_a}$, so $k = \\frac{1}{t_1}\\ln\\frac{T_1 - T_a}{T_0 - T_a}$.')],
                ['Forgetting to subtract the room temperature before taking logs.', 'Treating the temperature itself as decaying to 0.'],
                '$T = T_a + (T_0 - T_a)e^{kt}$.\nWork with differences from room temperature.')


# 7. Logistic growth
def g_logistic(r, tier):
    K = r.choice([100, 500, 1000, 5000]); k = r.choice([sp.Rational(1, 10), sp.Rational(1, 5), sp.Rational(1, 2)]); P0 = K // r.choice([10, 20, 5])
    if tier == 1:
        kind = r.choice(['limit', 'fastest', 'rate'])
        q0 = 'A population satisfies $\\dfrac{dP}{dt} = %sP\\left(1 - \\dfrac{P}{%d}\\right)$ with $P(0) = %d$. ' % (L(k), K, P0)
        if kind == 'limit':
            return P(1, 'logi-limit', q0 + 'What is $\\lim_{t\\to\\infty} P(t)$?', NUM(K), 'In the logistic model $\\frac{dP}{dt} = kP\\left(1 - \\frac PK\\right)$, any positive population approaches the carrying capacity $K$. Here $K = %d$.' % K)
        if kind == 'fastest':
            return P(1, 'logi-fast', q0 + 'At what population is it growing fastest?', NUM(K / 2), 'The rate $kP(1 - P/K)$ is a downward parabola in $P$, largest at half the carrying capacity: $P = \\frac{K}{2} = %s$.' % L(sp.Rational(K, 2)))
        Pv = K // 4; rate = k * Pv * (1 - sp.Rational(Pv, K))
        return P(1, 'logi-rate', q0 + 'How fast is it growing when $P = %d$?' % Pv, NUM(rate), 'Plug in: $\\frac{dP}{dt} = %s\\cdot %d\\left(1 - \\frac{%d}{%d}\\right) = %s$.' % (L(k), Pv, Pv, K, ex(rate)))
    T = r.choice([5, 10, 20]); A = sp.Rational(K - P0, P0); val = K / (1 + A * sp.exp(-k * T))
    q = 'A population follows $\\dfrac{dP}{dt} = %sP\\left(1 - \\dfrac{P}{%d}\\right)$ with $P(0) = %d$. Find $P(%d)$.' % (L(k), K, P0, T)
    sol = 'The logistic solution is $P(t) = \\dfrac{K}{1 + Ae^{-kt}}$ with $A = \\frac{K - P_0}{P_0} = %s$.\n$$P(%d) = \\frac{%d}{1 + %se^{-%s}} \\approx %s$$' % (L(A), T, K, L(A), L(k * T), num_str(float(val), 2))
    return P(2, 'logi-value', q, NUM(val, tol=float(val) * 1e-3), sol)


L_LOGISTIC = lesson('Real populations can\'t grow exponentially forever. The logistic model slows growth as the population approaches a limit, the carrying capacity.',
                    [('The model', '$$\\frac{dP}{dt} = kP\\left(1 - \\frac PK\\right)$$\nWhen $P$ is small, it grows almost exponentially. As $P \\to K$, growth slows to zero. $K$ is the **carrying capacity**.'),
                     ('Key facts', '- $\\lim_{t\\to\\infty}P(t) = K$ (for $P_0 > 0$).\n- Growth is fastest at $P = \\frac K2$ (the inflection point of the S-curve).\n- Solution: $$P(t) = \\frac{K}{1 + Ae^{-kt}}, \\qquad A = \\frac{K - P_0}{P_0}$$')],
                    ['Saying growth is fastest at $K$ (it\'s zero there).', 'Getting $A$ upside down.'],
                    '$P\' = kP(1 - P/K)$.\nLimit $K$. Fastest growth at $K/2$.\n$P = \\frac{K}{1 + Ae^{-kt}}$, $A = \\frac{K - P_0}{P_0}$.')


# 8. Mixing problems
def g_mix(r, tier):
    V = r.choice([100, 200, 500, 1000]); rate = r.choice([2, 5, 10]); cin = r.choice([0, sp.Rational(1, 10), sp.Rational(1, 2), 1]); S0 = r.choice([0, 10, 20, 50])
    if S0 == 0 and cin == 0:
        S0 = 30
    eq = S0  # amount of salt
    Seq = cin * V
    T = r.choice([10, 20, 30, 60])
    val = Seq + (S0 - Seq) * sp.exp(-sp.Rational(rate, V) * T)
    if tier == 1:
        q = 'A tank holds $%d$ L of brine with $%d$ kg of salt. Brine with $%s$ kg/L of salt flows in at $%d$ L/min, and the well-mixed solution drains at the same rate. How much salt (kg) is in the tank in the long run?' % (V, S0, L(cin), rate)
        sol = 'Rate in $= %s\\cdot %d = %s$ kg/min; rate out $= \\frac{S}{%d}\\cdot %d$. So $\\frac{dS}{dt} = %s - \\frac{%d}{%d}S$.\nIn the long run $\\frac{dS}{dt} \\to 0$, so $S \\to %s$ kg (the tank\'s concentration matches the incoming brine).' % (L(cin), rate, L(cin * rate), V, rate, L(cin * rate), rate, V, L(Seq))
        return P(1, 'mix-limit', q, NUM(Seq), sol)
    q = 'A tank holds $%d$ L of brine with $%d$ kg of salt. Brine with $%s$ kg/L flows in at $%d$ L/min and the mixture drains at the same rate. How much salt is in the tank after $%d$ minutes?' % (V, S0, L(cin), rate, T)
    sol = ('$\\frac{dS}{dt} = (\\text{rate in}) - (\\text{rate out}) = %s - \\frac{%d}{%d}S$. This is separable (or linear).\n'
           'Solution: $S(t) = %s + (%d - %s)e^{-%st}$.\n$$S(%d) \\approx %s \\text{ kg}$$') % (L(cin * rate), rate, V, L(Seq), S0, L(Seq), L(sp.Rational(rate, V)), T, num_str(float(val), 3))
    return P(2, 'mix-value', q, NUM(val, tol=max(0.005, float(val) * 1e-3)), sol)


L_MIX = lesson('Mixing problems track how much of a substance is in a tank as solution flows in and out. The equation is always rate in minus rate out.',
               [('Setting it up', 'Let $S(t)$ be the amount of salt. Then $$\\frac{dS}{dt} = (\\text{concentration in})(\\text{flow in}) - \\frac{S}{V}(\\text{flow out})$$ where $\\frac{S}{V}$ is the current concentration in a well-mixed tank of volume $V$.'),
                ('Solving and the long run', 'With equal in and out flows, the volume stays constant and the equation is $S\' = a - bS$, whose solution is $S(t) = \\frac ab + \\left(S_0 - \\frac ab\\right)e^{-bt}$. As $t\\to\\infty$, $S \\to \\frac ab$: the tank ends up at the incoming concentration.')],
               ['Using the incoming concentration for the outflow.', 'Forgetting the volume changes when inflow and outflow differ.'],
               '$S\' = c_{\\text{in}}r_{\\text{in}} - \\frac{S}{V}r_{\\text{out}}$.\nLong run: tank matches the incoming concentration.')


SKILLS = {
    'verify-solutions-of-differential-equations': (L_VERIFY, g_verify),
    'slope-fields': (L_SLOPE, g_slope),
    'euler-s-method': (L_EULER, g_euler),
    'separable-differential-equations': (L_SEP, g_sep),
    'exponential-growth-and-decay-models': (L_EXPGROW, g_expgrow),
    'newton-s-law-of-cooling': (L_COOL, g_cool),
    'logistic-growth': (L_LOGISTIC, g_logistic),
    'mixing-problems': (L_MIX, g_mix),
}
