"""Calculus 2 · Integrals & the Fundamental Theorem."""
import sympy as sp
from framework import *

TOPIC = 'integrals'
t = sp.Symbol('t', real=True)
POLYS = [lambda r: x ** 2, lambda r: x ** 2 + 1, lambda r: 3 * x - x ** 2 / 2, lambda r: x ** 3, lambda r: 4 - x ** 2, lambda r: sp.Rational(1, 2) * x ** 2 + x]


def table(xs, ys, name='f(x)'):
    head = '| $x$ | ' + ' | '.join('$%s$' % L(v) for v in xs) + ' |'
    sep = '|---' * (len(xs) + 1) + '|'
    row = '| $%s$ | ' % name + ' | '.join('$%s$' % L(v) for v in ys) + ' |'
    return head + '\n' + sep + '\n' + row


# ---------- 1. Riemann sums ----------
def g_riemann(r, tier):
    if tier == 1:
        f = r.choice(POLYS)(r); a = r.choice([0, 1]); n = 4; w = r.choice([sp.Rational(1, 2), 1]); b = a + n * w
    else:
        f = r.choice([1 / x, sp.sqrt(x), x ** 3 - 2 * x, 10 - x ** 2, x ** 2 + 2 * x]); a = r.choice([1, 2]); n = r.choice([4, 5, 6]); w = r.choice([sp.Rational(1, 2), 1]); b = a + n * w
    kind = r.choice(['left', 'right', 'midpoint'])
    pts = [a + (i + {'left': 0, 'right': 1, 'midpoint': sp.Rational(1, 2)}[kind]) * w for i in range(n)]
    vals = [f.subs(x, p) for p in pts]; S = sp.nsimplify(w * sum(vals))
    q = 'Approximate $$%s$$ using a **%s** Riemann sum with $n = %d$ equal subintervals.' % (integral(f, a, b), kind, n)
    sol = ('$\\Delta x = \\frac{%s - %s}{%d} = %s$. The %s sample points are $%s$.\n'
           'Function values: $%s$.\n'
           'Sum: $\\Delta x\\,[\\,%s\\,] = %s\\cdot %s = %s$') % (
        L(b), L(a), n, L(w), {'left': 'left-endpoint', 'right': 'right-endpoint', 'midpoint': 'midpoint'}[kind], ', '.join(L(p) for p in pts),
        ', '.join('f(%s) = %s' % (L(p), L(v)) for p, v in zip(pts, vals)), ' + '.join(L(v) for v in vals), L(w), L(sp.nsimplify(sum(vals))), L(S) + (r' \approx ' + num_str(float(S), 4) if not S.is_Integer else ''))
    if tier == 2 and r.random() < 0.4:
        inc = sp.diff(f, x).subs(x, (a + b) / 2) > 0
        if kind != 'midpoint' and all(sp.diff(f, x).subs(x, a + (b - a) * k / 10) * (1 if inc else -1) > 0 for k in range(11)):
            over = (kind == 'right') == bool(inc)
            q2 = q + ' Is it an overestimate or an underestimate of the exact value?'
            sol2 = sol + '\nOn $[%s, %s]$ the function is %s, so the %s endpoints are the %s values on each piece, and the sum is an **%s**.' % (
                L(a), L(b), 'increasing' if inc else 'decreasing', kind, 'highest' if over else 'lowest', 'overestimate' if over else 'underestimate')
            return P(2, 'riemann-overunder', q2, CHOICE(['Overestimate', 'Underestimate'], 0 if over else 1), sol2)
    if not S.is_Rational:
        sol = sol.rsplit('= ', 1)[0] + '\\approx %s$' % num_str(float(S), 4)
        return P(tier, 'riemann-' + kind, q, NUM(float(S)), sol)
    return P(tier, 'riemann-' + kind, q, NUM(S), sol)


L_RIEMANN = {
    'intro': 'A Riemann sum estimates the area under a curve by chopping it into thin rectangles and adding up their areas. It\'s the idea the definite integral is built on.',
    'sections': [
        {'h': 'The setup', 'body': 'Split $[a,b]$ into $n$ equal pieces of width $\\Delta x = \\frac{b-a}{n}$. On each piece, pick a sample point $x_i^*$ and build a rectangle of height $f(x_i^*)$:\n$$\\sum_{i=1}^{n} f(x_i^*)\\,\\Delta x$$'},
        {'h': 'Left, right, midpoint', 'body': '- **Left:** use the left end of each piece: $a, a+\\Delta x, \\ldots, b - \\Delta x$.\n- **Right:** use the right end: $a + \\Delta x, \\ldots, b$.\n- **Midpoint:** use the middle of each piece: $a + \\frac{\\Delta x}{2}, a + \\frac{3\\Delta x}{2}, \\ldots$\nAdd the heights first, then multiply once by $\\Delta x$.'},
        {'h': 'Over or under?', 'body': 'If $f$ is **increasing**, left sums underestimate and right sums overestimate (left endpoints are the low points of each piece). If $f$ is **decreasing**, it\'s the reverse. Midpoint sums are usually much closer than either.'},
    ],
    'mistakes': ['Using $n+1$ points instead of $n$: a left sum never uses $b$, and a right sum never uses $a$.',
                 'Forgetting to multiply by $\\Delta x$.',
                 'Mixing up which estimate is too big when the function is decreasing.'],
    'summary': '$\\Delta x = \\frac{b-a}{n}$.\nLeft: $a$ to $b-\\Delta x$. Right: $a+\\Delta x$ to $b$. Midpoint: halfway points.\nIncreasing $f$: left under, right over.',
}


# ---------- 2. Trapezoidal sums ----------
def g_trap(r, tier):
    if tier == 1:
        f = r.choice(POLYS)(r); a = 0; n = 4; w = r.choice([sp.Rational(1, 2), 1]); xs = [a + i * w for i in range(n + 1)]
        ys = [f.subs(x, v) for v in xs]
        q = 'Use a trapezoidal sum with $n = %d$ equal subintervals to approximate $$%s$$' % (n, integral(f, a, a + n * w))
    else:
        xs = [0]
        for _ in range(4):
            xs.append(xs[-1] + r.choice([1, 2, 3]))
        ys = [r.randint(2, 20) for _ in xs]
        q = 'A function is known only through this table. Use a trapezoidal sum with the subintervals shown to approximate $\\int_{%d}^{%d} f(x)\\,dx$.\n%s' % (xs[0], xs[-1], table(xs, ys))
    terms = [sp.Rational(xs[i + 1] - xs[i]) * (ys[i] + ys[i + 1]) / 2 for i in range(len(xs) - 1)]
    S = sp.nsimplify(sum(terms))
    sol = ('Each trapezoid has area $\\frac{\\text{width}}{2}\\,(\\text{left height} + \\text{right height})$.\n' +
           '\n'.join('On $[%s, %s]$: $\\frac{%s}{2}(%s + %s) = %s$' % (L(xs[i]), L(xs[i + 1]), L(xs[i + 1] - xs[i]), L(ys[i]), L(ys[i + 1]), L(terms[i])) for i in range(len(terms))) +
           '\nAdd them: $$%s$$' % (L(S) + (r' \approx ' + num_str(float(S), 4) if not S.is_Integer else '')))
    return P(tier, 'trap-' + ('func' if tier == 1 else 'table'), q, NUM(S), sol)


L_TRAP = {
    'intro': 'Trapezoids hug a curve better than rectangles. A trapezoidal sum connects consecutive points with straight lines and adds up the areas underneath.',
    'sections': [
        {'h': 'One trapezoid', 'body': 'Over an interval of width $h$ with heights $y_L$ and $y_R$ at the ends, the trapezoid\'s area is $$\\frac{h}{2}(y_L + y_R)$$ which is just the width times the average height.'},
        {'h': 'Equal widths', 'body': 'With equal widths $\\Delta x$, interior heights get counted twice:\n$$T = \\frac{\\Delta x}{2}\\left[f(x_0) + 2f(x_1) + \\cdots + 2f(x_{n-1}) + f(x_n)\\right]$$\nThe trapezoidal sum is also the average of the left and right Riemann sums.'},
        {'h': 'Unequal widths (tables)', 'body': 'Exam problems often give a table with uneven spacing. Then you can\'t use the shortcut formula: compute each trapezoid with its own width and add them.'},
    ],
    'mistakes': ['Using the equal-width formula when the table\'s spacing is uneven.', 'Forgetting the $\\frac12$.', 'Doubling the first or last height.'],
    'summary': 'One trapezoid: $\\frac{h}{2}(y_L + y_R)$.\nEqual widths: $\\frac{\\Delta x}{2}[f_0 + 2f_1 + \\cdots + 2f_{n-1} + f_n]$.\nUneven tables: do each piece separately.',
}


# ---------- 3. Definite integral as a limit of Riemann sums ----------
def g_limsum(r, tier):
    i, n = sp.symbols('i n', positive=True, integer=True)
    if tier == 1:
        a = r.choice([0, 1, 2]); w = r.choice([1, 2, 3]); fam = r.choice([lambda u: u ** 2, lambda u: u ** 3, lambda u: 3 * u + 1, lambda u: u ** 2 + u])
    else:
        a = r.choice([0, 1]); w = r.choice([2, 3, 4]); fam = r.choice([lambda u: sp.sqrt(u), lambda u: sp.exp(u), lambda u: 1 / u if a else 1 / (1 + u), lambda u: sp.sin(u)])
        if fam(x).has(sp.sin):
            a, w = 0, r.choice([1, 2]); w = sp.pi / w
    f = fam(x)
    if f.has(1 / x) and a == 0:
        a = 1
    xi = a + w * i / n
    summand = fam(xi) * w / n
    q = 'Evaluate the limit by writing it as a definite integral: $$\\lim_{n\\to\\infty}\\sum_{i=1}^{n} %s$$' % L(summand)
    val = sp.integrate(f, (x, a, a + w))
    sol = ('Match the pattern $\\sum f(x_i)\\,\\Delta x$ with right endpoints $x_i = a + i\\,\\Delta x$.\n'
           'Here $\\Delta x = \\frac{%s}{n}$ and $x_i = %s$, so $a = %s$, $b = a + %s = %s$, and $f(x) = %s$.\n'
           'So the limit is $$%s = %s$$') % (L(w), L(xi), L(a), L(w), L(a + w), L(f), integral(f, L(a), L(a + w)), L(val) + (r' \approx ' + num_str(float(val), 4) if not val.is_Integer else ''))
    return P(tier, 'limsum', q, NUM(val), sol)


L_LIMSUM = {
    'intro': 'The definite integral is defined as the limit of Riemann sums as the rectangles get infinitely thin. Recognizing a sum as an integral lets you evaluate it with the Fundamental Theorem instead of algebra.',
    'sections': [
        {'h': 'The definition', 'body': '$$\\int_a^b f(x)\\,dx = \\lim_{n\\to\\infty}\\sum_{i=1}^n f(x_i)\\,\\Delta x, \\qquad \\Delta x = \\frac{b-a}{n},\\quad x_i = a + i\\,\\Delta x$$'},
        {'h': 'Reading a sum backwards', 'body': '1. Find the factor that\'s $\\frac{\\text{something}}{n}$: that\'s $\\Delta x$, and the something is $b - a$.\n2. Find the expression playing the role of $x_i$, usually $a + \\frac{(b-a)i}{n}$. The constant part is $a$.\n3. Whatever is done to $x_i$ is $f$.\n4. Write $\\int_a^b f(x)\\,dx$ and evaluate.\nExample: $\\sum \\left(1 + \\frac{2i}{n}\\right)^2\\frac{2}{n}$ has $\\Delta x = \\frac2n$, $x_i = 1 + \\frac{2i}{n}$, so it\'s $\\int_1^3 x^2\\,dx = \\frac{26}{3}$.'},
        {'h': 'Ambiguity', 'body': 'The same sum can match more than one integral. $\\sum\\left(1+\\frac{2i}{n}\\right)^2\\frac2n$ is also $\\int_0^2(1+x)^2dx$. Both give the same value, so either reading works.'},
    ],
    'mistakes': ['Taking $\\Delta x = \\frac1n$ when the sum actually has $\\frac3n$.', 'Getting $b$ wrong: $b = a + (b-a)$, not just the numerator of $\\Delta x$.', 'Trying to compute the limit by brute-force summation when the integral is quicker.'],
    'summary': '$\\int_a^b f = \\lim\\sum f(a + i\\Delta x)\\Delta x$, $\\Delta x = \\frac{b-a}{n}$.\nFind $\\Delta x$, then $a$, then $f$.',
}


# ---------- 4. Properties of definite integrals ----------
def g_props(r, tier):
    A, B, G = rnd(r, -6, 9, (0,)), rnd(r, -5, 8, (0,)), rnd(r, -4, 7, (0,))
    a, b, c = 1, r.choice([3, 4]), r.choice([6, 7])
    given = '$\\int_{%d}^{%d} f(x)\\,dx = %d$, $\\int_{%d}^{%d} f(x)\\,dx = %d$, and $\\int_{%d}^{%d} g(x)\\,dx = %d$.' % (a, b, A, b, c, B, a, b, G)
    if tier == 1:
        fam = r.choice(['split', 'reverse', 'linear'])
        if fam == 'split':
            q = 'Given %s Find $\\int_{%d}^{%d} f(x)\\,dx$.' % (given, a, c); val = A + B
            sol = 'Integrals over adjacent intervals add: $\\int_{%d}^{%d} f = \\int_{%d}^{%d} f + \\int_{%d}^{%d} f = %d + %d = %d$.' % (a, c, a, b, b, c, A, B, val)
        elif fam == 'reverse':
            q = 'Given %s Find $\\int_{%d}^{%d} f(x)\\,dx$.' % (given, c, b); val = -B
            sol = 'Swapping the limits flips the sign: $\\int_{%d}^{%d} f = -\\int_{%d}^{%d} f = -(%d) = %d$.' % (c, b, b, c, B, val)
        else:
            m, k = rnd(r, -3, 4, (0,)), rnd(r, -3, 4, (0,))
            q = 'Given %s Find $\\int_{%d}^{%d} \\big(%d f(x) %s %d g(x)\\big)\\,dx$.' % (given, a, b, m, '+' if k > 0 else '-', abs(k)); val = m * A + k * G
            sol = 'Integrals are linear: $%d\\int_{%d}^{%d} f + (%d)\\int_{%d}^{%d} g = %d(%d) + (%d)(%d) = %d$.' % (m, a, b, k, a, b, m, A, k, G, val)
        return P(1, 'props-' + fam, q, NUM(val), sol)
    fam = r.choice(['combo', 'odd', 'even', 'const'])
    if fam == 'combo':
        m = rnd(r, 2, 5); k = rnd(r, 1, 6)
        q = 'Given %s Find $\\int_{%d}^{%d} \\big(%d f(x) + %d\\big)\\,dx$.' % (given, c, a, m, k); val = -(m * (A + B) + k * (c - a))
        sol = ('Flip the limits (sign change), split $f$ across $[%d,%d]$ and $[%d,%d]$, and integrate the constant:\n'
               '$$\\int_{%d}^{%d}(%df + %d)\\,dx = -\\left[%d(%d + %d) + %d(%d - %d)\\right] = %d$$') % (a, b, b, c, c, a, m, k, m, A, B, k, c, a, val)
        return P(2, 'props-combo', q, NUM(val), sol)
    if fam == 'odd':
        k = r.choice([1, 2, 3, 4]); f = r.choice([x ** 3 - 4 * x, x ** 5, sp.sin(x) * x ** 2, x * sp.cos(x), x ** 3 * sp.exp(x ** 2)])
        q = 'Evaluate $$%s$$' % integral(f, -k, k)
        sol = '$f(-x) = %s = -f(x)$, so the integrand is **odd**. An odd function over a symmetric interval $[-a, a]$ integrates to $0$: the area on the left cancels the area on the right.' % L(sp.simplify(f.subs(x, -x)))
        return P(2, 'props-odd', q, NUM(0), sol)
    if fam == 'even':
        k = r.choice([1, 2, 3]); f = r.choice([x ** 2, x ** 4 + 1, 3 * x ** 2 - 1, A_abs(x)])
        val = 2 * sp.integrate(f.subs(sp.Abs(x), x), (x, 0, k))
        q = 'Evaluate $$%s$$' % integral(f, -k, k)
        sol = 'The integrand is **even** ($f(-x) = f(x)$), so $\\int_{-%d}^{%d} f = 2\\int_0^{%d} f = 2\\left(%s\\right) = %s$.' % (k, k, k, L(val / 2), L(val))
        return P(2, 'props-even', q, NUM(val), sol)
    lo, hi = r.choice([(1, 3), (0, 2), (0, 4)]); mval = r.choice([2, 3, 5])
    q = 'If $f(x) \\le %d$ for all $x$ in $[%d, %d]$, what is the largest possible value of $\\int_{%d}^{%d} f(x)\\,dx$?' % (mval, lo, hi, lo, hi)
    val = mval * (hi - lo)
    sol = 'Comparison property: if $f \\le M$ on $[a,b]$, then $\\int_a^b f \\le M(b-a) = %d(%d) = %d$.' % (mval, hi - lo, val)
    return P(2, 'props-bound', q, NUM(val), sol)


def A_abs(v):
    return sp.Abs(v)


L_PROPS = {
    'intro': 'A handful of algebraic rules let you evaluate integrals you can\'t compute directly, as long as you know some related values.',
    'sections': [
        {'h': 'The rules', 'body': '- **Constants and sums:** $\\int_a^b (cf + dg) = c\\int_a^b f + d\\int_a^b g$\n- **Adjacent intervals:** $\\int_a^b f + \\int_b^c f = \\int_a^c f$\n- **Reversed limits:** $\\int_b^a f = -\\int_a^b f$, and $\\int_a^a f = 0$\n- **Constant:** $\\int_a^b k\\,dx = k(b-a)$\n- **Comparison:** if $m \\le f \\le M$ on $[a,b]$, then $m(b-a) \\le \\int_a^b f \\le M(b-a)$'},
        {'h': 'Symmetry', 'body': 'On a symmetric interval $[-a, a]$:\n- If $f$ is **odd** ($f(-x) = -f(x)$, like $x^3$, $\\sin x$): $\\int_{-a}^a f = 0$.\n- If $f$ is **even** ($f(-x) = f(x)$, like $x^2$, $\\cos x$, $|x|$): $\\int_{-a}^a f = 2\\int_0^a f$.'},
    ],
    'mistakes': ['Forgetting to flip the sign when the limits are reversed.', 'Writing $\\int (f\\cdot g) = \\int f\\cdot\\int g$. There\'s no product rule like that.', 'Forgetting that a constant $k$ integrates to $k(b-a)$, not $k$.'],
    'summary': 'Linear: constants and sums split.\nAdjacent intervals add; reversed limits flip sign.\nOdd on $[-a,a]$: 0. Even: double the half.',
}


# ---------- 5. Accumulation functions ----------
def g_accum(r, tier):
    if tier == 1:
        f = r.choice([3 * t ** 2 - 2 * t, t ** 2 + 1, 4 - 2 * t, 6 * t - 1, t ** 3])
        a = r.choice([0, 1]); bb = r.choice([2, 3])
        if r.random() < 0.5:
            val = sp.integrate(f, (t, a, bb))
            q = 'Let $g(x) = \\int_{%d}^{x} (%s)\\,dt$. Find $g(%d)$.' % (a, L(f), bb)
            sol = '$g(%d) = \\int_{%d}^{%d} (%s)\\,dt = \\left[%s\\right]_{%d}^{%d} = %s$.' % (bb, a, bb, L(f), L(sp.integrate(f, t)), a, bb, L(val))
            return P(1, 'accum-value', q, NUM(val), sol)
        val = f.subs(t, bb)
        q = 'Let $g(x) = \\int_{%d}^{x} (%s)\\,dt$. Find $g\'(%d)$.' % (a, L(f), bb)
        sol = 'By the Fundamental Theorem (part 1), $g\'(x) = %s$, the integrand evaluated at $x$. So $g\'(%d) = %s$.' % (L(f.subs(t, x)), bb, L(val))
        return P(1, 'accum-deriv', q, NUM(val), sol)
    p, q_ = sorted(r.sample([1, 2, 3, 4, 5], 2))
    f = -(t - p) * (t - q_) if r.random() < 0.5 else (t - p) * (t - q_)
    maxim = f.subs(t, (p + q_) / sp.Integer(2)) > 0
    sign = 'positive' if maxim else 'negative'
    which = p if not maxim else q_
    # g' = f; between p and q f has constant sign. Local max of g where f goes + to -.
    if (t - p) * (t - q_) == f:
        locmax = p
    else:
        locmax = q_
    q = 'Let $g(x) = \\int_0^x %s\\,dt$ for $x \\ge 0$. At what value of $x$ does $g$ have a **local maximum**?' % L(f)
    sol = ('$g\'(x) = %s$, which is zero at $x = %d$ and $x = %d$.\n'
           'A local max of $g$ happens where $g\' = f$ changes from **positive to negative**. Checking signs, $f > 0$ just before $x = %d$ and $f < 0$ just after.\n'
           'So $g$ has a local maximum at $x = %d$.') % (L(f.subs(t, x)), p, q_, locmax, locmax)
    return P(2, 'accum-max', q, NUM(locmax), sol)


L_ACCUM = {
    'intro': 'An accumulation function $g(x) = \\int_a^x f(t)\\,dt$ keeps a running total of the area under $f$ from $a$ up to $x$. It turns an integral into a function you can graph and differentiate.',
    'sections': [
        {'h': 'What it measures', 'body': '$g(x)$ is the signed area under $f$ from $a$ to $x$: area above the axis counts positive, area below counts negative. Note that $g(a) = 0$.'},
        {'h': 'Its derivative is f', 'body': 'By the Fundamental Theorem, $g\'(x) = f(x)$. So the **graph of $f$ tells you about $g$**:\n- $f > 0$: $g$ increasing. $f < 0$: $g$ decreasing.\n- $f$ changes from $+$ to $-$: local **max** of $g$. From $-$ to $+$: local **min**.\n- $f$ increasing: $g$ concave up. $f$ decreasing: $g$ concave down.'},
    ],
    'mistakes': ['Thinking a zero of $f$ is a zero of $g$. Zeros of $f$ are where $g$ has horizontal tangents.', 'Forgetting $g(a) = 0$.', 'Mixing up the variables: inside the integral it\'s $t$; the answer is a function of $x$.'],
    'summary': '$g(x) = \\int_a^x f(t)\\,dt$: running signed area, $g(a) = 0$.\n$g\' = f$: signs of $f$ give where $g$ rises and falls.\n$f$ goes $+$ to $-$: $g$ has a max.',
}


# ---------- 6. FTC part 1 ----------
def g_ftc1(r, tier):
    f = r.choice([sp.sqrt(1 + t ** 3), sp.cos(t ** 2), sp.exp(-t ** 2), 1 / (1 + t ** 4), t * sp.sin(t), sp.log(1 + t ** 2)])
    a = r.choice([0, 1, 2])
    if tier == 1:
        u = r.choice([x, x ** 2, 3 * x, x ** 3, sp.sin(x)])
        D = f.subs(t, u) * sp.diff(u, x)
        q = 'Find $\\dfrac{d}{dx}$ of $$\\int_{%d}^{%s} %s\\,dt$$' % (a, L(u), L(f))
        sol = ('By the Fundamental Theorem with the chain rule: if $F(x) = \\int_a^{u(x)} f(t)\\,dt$, then $F\'(x) = f(u(x))\\cdot u\'(x)$.\n'
               'Here $u = %s$, so $u\' = %s$ and $$F\'(x) = %s$$') % (L(u), L(sp.diff(u, x)), L(D))
        return P(1, 'ftc1-upper', q, EXPR(D), sol)
    v = r.choice([x, 2 * x, x ** 2]); u = r.choice([x ** 2 + 1, 3 * x, x ** 3, sp.exp(x)])
    if v == u:
        return None
    D = f.subs(t, u) * sp.diff(u, x) - f.subs(t, v) * sp.diff(v, x)
    q = 'Find $\\dfrac{d}{dx}$ of $$\\int_{%s}^{%s} %s\\,dt$$' % (L(v), L(u), L(f))
    sol = ('Both limits depend on $x$. Split at any constant $c$: $\\int_{%s}^{%s} = \\int_c^{%s} - \\int_c^{%s}$.\n'
           'Differentiate each with the chain rule: $$F\'(x) = f(%s)\\cdot %s - f(%s)\\cdot %s = %s$$') % (L(v), L(u), L(u), L(v), L(u), L(sp.diff(u, x)), L(v), L(sp.diff(v, x)), L(D))
    return P(2, 'ftc1-both', q, EXPR(D), sol)


L_FTC1 = {
    'intro': 'The first half of the Fundamental Theorem of Calculus says differentiation undoes integration: the derivative of an accumulation function is the function you were accumulating.',
    'sections': [
        {'h': 'The theorem', 'body': 'If $f$ is continuous, then $$\\frac{d}{dx}\\int_a^x f(t)\\,dt = f(x)$$\nThe lower limit $a$ doesn\'t matter (it\'s a constant).'},
        {'h': 'With the chain rule', 'body': 'When the upper limit is a function $u(x)$: $$\\frac{d}{dx}\\int_a^{u(x)} f(t)\\,dt = f(u(x))\\,u\'(x)$$\nWhen $x$ appears in the **lower** limit, flip it first (which adds a minus sign). With both limits variable: $$\\frac{d}{dx}\\int_{v(x)}^{u(x)} f(t)\\,dt = f(u(x))u\'(x) - f(v(x))v\'(x)$$'},
    ],
    'mistakes': ['Forgetting the chain-rule factor $u\'(x)$.', 'Trying to find an antiderivative first. You never need one here, and often there isn\'t an elementary one.', 'Dropping the minus sign for a variable lower limit.'],
    'summary': '$\\frac{d}{dx}\\int_a^x f = f(x)$.\nUpper limit $u(x)$: multiply by $u\'(x)$.\nLower limit $v(x)$: subtract $f(v)v\'$.',
}


# ---------- 7. FTC part 2 ----------
def g_ftc2(r, tier):
    if tier == 1 and r.random() < 0.6:
        f = rnd(r, -3, 4, (0,)) * x ** 3 + rnd(r, -4, 6) * x ** 2 + rnd(r, -5, 5) * x + rnd(r, -4, 6); a = rnd(r, -2, 1); b = a + rnd(r, 1, 3)
    elif tier == 1:
        f, a, b = r.choice([(3 * x ** 2 - 2 * x + 1, 0, 2), (x ** 3 - x, 1, 3), (4 * x - 1, -1, 2), (6 * x ** 2, 1, 2), (x ** 2 + 2, 0, 3), (sp.sqrt(x), 0, 4), (1 / x ** 2, 1, 3)])
    else:
        f, a, b = r.choice([(1 / x, 1, sp.E), (sp.exp(x), 0, sp.log(3)), (sp.cos(x), 0, sp.pi / 2), (sp.sec(x) ** 2, 0, sp.pi / 4), (1 / (1 + x ** 2), 0, 1), (sp.sin(x), 0, sp.pi), (2 / x, 1, sp.E ** 2), (1 / sp.sqrt(1 - x ** 2), 0, sp.Rational(1, 2)), (sp.exp(2 * x), 0, 1), (x ** sp.Rational(-1, 2) + x, 1, 4)])
    F = sp.integrate(f, x); val = sp.simplify(F.subs(x, b) - F.subs(x, a))
    sol = 'An antiderivative is $F(x) = %s$. By the Fundamental Theorem, $$%s = F(%s) - F(%s) = %s$$' % (L(F), integral(f, L(a), L(b)), L(b), L(a), L(val) + (r' \approx ' + num_str(float(val), 4) if not val.is_Integer else ''))
    return P(tier, 'ftc2', ask_def(f, a, b), NUM(val), sol)


L_FTC2 = {
    'intro': 'The second half of the Fundamental Theorem is the shortcut you use constantly: to compute a definite integral, find any antiderivative and subtract.',
    'sections': [
        {'h': 'The theorem', 'body': 'If $F\' = f$ and $f$ is continuous on $[a,b]$: $$\\int_a^b f(x)\\,dx = F(b) - F(a) = \\Big[F(x)\\Big]_a^b$$\nAny antiderivative works; the $+C$ cancels.'},
        {'h': 'Antiderivatives you need', 'body': '| $f(x)$ | $F(x)$ |\n|---|---|\n| $x^n$ ($n\\ne-1$) | $\\frac{x^{n+1}}{n+1}$ |\n| $\\frac1x$ | $\\ln|x|$ |\n| $e^x$ | $e^x$ |\n| $\\sin x$ | $-\\cos x$ |\n| $\\cos x$ | $\\sin x$ |\n| $\\sec^2 x$ | $\\tan x$ |\n| $\\frac{1}{1+x^2}$ | $\\arctan x$ |\n| $\\frac{1}{\\sqrt{1-x^2}}$ | $\\arcsin x$ |'},
        {'h': 'Careful with the subtraction', 'body': 'Evaluate $F(b)$ and $F(a)$ completely, then subtract. Wrap $F(a)$ in parentheses so the minus sign hits every term.'},
    ],
    'mistakes': ['Subtracting in the wrong order ($F(a) - F(b)$).', 'Losing a sign: $-(\\,-\\cos 0\\,) = +1$.', 'Using the theorem across a point where $f$ blows up (that\'s an improper integral).'],
    'summary': '$\\int_a^b f = F(b) - F(a)$, any antiderivative $F$.\nParentheses around $F(a)$.\nCheck $f$ is continuous on $[a,b]$ first.',
}


# ---------- 8. Indefinite integrals and basic rules ----------
def g_basic(r, tier):
    if tier == 1:
        c = [rnd(r, -5, 6, (0,)) for _ in range(3)]
        f = r.choice([c[0] * x ** 3 + c[1] * x + c[2], c[0] * sp.sqrt(x) + c[1] / x ** 2, c[0] * sp.exp(x) + c[1] * sp.cos(x), c[0] / x + c[1] * sp.sin(x), c[0] * sp.sec(x) ** 2 + c[1] * x ** 2, c[0] * x ** sp.Rational(2, 3) - c[1] / x])
        F = sp.integrate(f, x)
        if F.has(sp.log):
            F = F.replace(sp.log, lambda a: sp.log(sp.Abs(a)))
        sol = 'Integrate term by term using the basic rules (power rule $\\int x^n dx = \\frac{x^{n+1}}{n+1}$, $\\int\\frac1x dx = \\ln|x|$, and the trig and exponential rules):\n$$%s = %s + C$$\nCheck by differentiating: you should get back $%s$.' % (integral(f), L(F), L(f))
        return P(1, 'basic', ask(f), ANTI(F, f), sol)
    pre = r.choice([((x ** 2 + 1) / sp.sqrt(x), 'Split the fraction: $x^{3/2} + x^{-1/2}$.'), ((1 + x) ** 2 / x, 'Expand the top and divide: $\\frac1x + 2 + x$.'),
                    ((x ** 3 - 8) / (x - 2), 'Factor the difference of cubes: $\\frac{(x-2)(x^2+2x+4)}{x-2} = x^2 + 2x + 4$.'), (sp.sin(x) / sp.cos(x) ** 2, 'Rewrite: $\\frac{\\sin x}{\\cos^2 x} = \\sec x\\tan x$.'),
                    ((2 + 3 * x ** 2) / (x ** 2 * (1 + x ** 2)) if False else (x ** 2 - 1) / (x ** 2 + 1), 'Rewrite: $\\frac{x^2-1}{x^2+1} = 1 - \\frac{2}{x^2+1}$.'), ((sp.sqrt(x) - 2) ** 2, 'Expand: $x - 4\\sqrt x + 4$.'),
                    (sp.exp(2 * x) / sp.exp(x) + 3 / sp.sqrt(1 - x ** 2), 'Simplify $\\frac{e^{2x}}{e^x} = e^x$; the second term is an arcsine.')])
    f, hint = pre; F = sp.integrate(sp.expand(f), x)
    if F.has(sp.log):
        F = F.replace(sp.log, lambda a: sp.log(sp.Abs(a)))
    sol = 'Rewrite before integrating. %s\nThen integrate term by term: $$%s + C$$' % (hint, L(F))
    return P(2, 'basic-rewrite', ask(f), ANTI(F, f), sol)


L_BASIC = {
    'intro': 'Every integration technique eventually reduces a problem to a short list of basic antiderivatives. Knowing them cold, and knowing how to rewrite an integrand into them, is the foundation.',
    'sections': [
        {'h': 'The rules', 'body': '$$\\int x^n\\,dx = \\frac{x^{n+1}}{n+1} + C \\;(n \\ne -1), \\qquad \\int \\frac{dx}{x} = \\ln|x| + C$$\n$$\\int e^x dx = e^x + C, \\quad \\int\\sin x\\,dx = -\\cos x + C, \\quad \\int\\cos x\\,dx = \\sin x + C$$\n$$\\int\\sec^2x\\,dx = \\tan x + C, \\quad \\int\\sec x\\tan x\\,dx = \\sec x + C$$\n$$\\int\\frac{dx}{1+x^2} = \\arctan x + C, \\quad \\int\\frac{dx}{\\sqrt{1-x^2}} = \\arcsin x + C$$\nConstants factor out, and sums split term by term.'},
        {'h': 'Rewrite first', 'body': 'Many integrals only look hard: rewrite roots as powers ($\\sqrt x = x^{1/2}$), split fractions with one term on the bottom, expand products, and use identities. There is **no** quotient or product rule for integrals, so you have to rewrite instead.'},
        {'h': 'Check by differentiating', 'body': 'You can always check an antiderivative: differentiate it and see whether you get the integrand back.'},
    ],
    'mistakes': ['Using the power rule on $x^{-1}$ (it would divide by zero). That\'s $\\ln|x|$.', 'Writing $\\int \\frac{f}{g} = \\frac{\\int f}{\\int g}$.', 'Forgetting $+C$ on indefinite integrals.'],
    'summary': 'Power rule except $n = -1$, which gives $\\ln|x|$.\nKnow the trig, exponential and inverse-trig antiderivatives.\nRewrite (powers, split, expand) before integrating.',
}


# ---------- 9. u-substitution (indefinite) ----------
def g_usub(r, tier):
    if tier == 1:
        k = rnd(r, 1, 5); n = r.choice([2, 3, 4, 5, sp.Rational(1, 2), -2]); c = r.choice([1, 2, 3])
        fam = r.choice(['poly', 'exp', 'trig', 'log', 'frac'])
        if fam == 'poly':
            g = x ** 2 + k; f = c * x * g ** n
        elif fam == 'exp':
            g = x ** 3; f = c * x ** 2 * sp.exp(g)
        elif fam == 'trig':
            g = sp.sin(x); f = sp.cos(x) * g ** r.choice([2, 3, 4])
        elif fam == 'log':
            g = sp.log(x); f = g ** r.choice([2, 3]) / x
        else:
            g = x ** 2 + k; f = c * x / g
        F = sp.integrate(f, x)
        if fam == 'frac':
            F = sp.Rational(c, 2) * sp.log(g)
        u = sp.Symbol('u')
        sol = ('Look for a function whose derivative is also in the integrand: let $u = %s$, so $du = %s\\,dx$.\n'
               'Rewrite the whole integral in $u$, adjusting constants as needed, integrate, then put $u = %s$ back:\n$$%s + C$$') % (L(g), L(sp.diff(g, x)), L(g), L(F))
        pts = None if fam != 'log' else [1.3, 1.7, 2.2, 2.9, 3.4]
        return P(1, 'usub-' + fam, ask(f), ANTI(F, f, pts=pts), sol)
    fam = r.choice(['shift', 'exp', 'tan', 'chain'])
    if fam == 'shift':
        k = rnd(r, 1, 5); f = x * sp.sqrt(x + k); F = sp.Rational(2, 5) * (x + k) ** sp.Rational(5, 2) - sp.Rational(2, 3) * k * (x + k) ** sp.Rational(3, 2)
        sol = ('Let $u = x + %d$. Then $du = dx$, and the leftover $x$ becomes $u - %d$:\n$$\\int (u - %d)\\sqrt u\\,du = \\int (u^{3/2} - %du^{1/2})\\,du = \\frac25u^{5/2} - \\frac{%d\\cdot 2}{3}u^{3/2}$$\nBack in $x$: $$%s + C$$') % (k, k, k, k, k, L(F))
        return P(2, 'usub2-shift', ask(f), ANTI(F, f), sol)
    if fam == 'exp':
        k = rnd(r, 1, 4); f = sp.exp(x) / (k + sp.exp(x)); F = sp.log(k + sp.exp(x))
        sol = 'Let $u = %d + e^x$, $du = e^x\\,dx$. The integral becomes $\\int\\frac{du}{u} = \\ln|u|$: $$%s + C$$' % (k, L(F))
        return P(2, 'usub2-exp', ask(f), ANTI(F, f), sol)
    if fam == 'tan':
        k = r.choice([1, 2, 3]); f = sp.tan(k * x); F = -sp.log(sp.Abs(sp.cos(k * x))) / k
        sol = 'Write $\\tan(%sx) = \\frac{\\sin(%sx)}{\\cos(%sx)}$ and let $u = \\cos(%sx)$, $du = -%s\\sin(%sx)\\,dx$:\n$$-\\frac1{%d}\\int\\frac{du}{u} = %s + C$$' % ((k if k > 1 else '',) * 4 + (k if k > 1 else '', k if k > 1 else '', k, L(F)))
        return P(2, 'usub2-tan', ask(f), ANTI(F, f, pts=[0.1, 0.2, 0.3, 0.4, 0.45]), sol.replace('\\frac1{1}', ''))
    a = r.choice([2, 3, 4]); f = sp.sin(sp.sqrt(x)) / sp.sqrt(x) if r.random() < 0.5 else sp.exp(a * x) * sp.cos(sp.exp(a * x))
    F = sp.integrate(f, x)
    g = sp.sqrt(x) if f.has(sp.sqrt(x)) else sp.exp(a * x)
    sol = 'The inner function is $u = %s$, and $du = %s\\,dx$ appears (up to a constant). Substituting and integrating: $$%s + C$$' % (L(g), L(sp.diff(g, x)), L(F))
    return P(2, 'usub2-chain', ask(f), ANTI(F, f), sol)


L_USUB = {
    'intro': 'Substitution is the chain rule backwards. It\'s the first thing to try on almost any integral, and the most common technique by far.',
    'sections': [
        {'h': 'The idea', 'body': 'The chain rule says $\\frac{d}{dx}F(g(x)) = F\'(g(x))\\,g\'(x)$. So if an integrand looks like $f(g(x))\\,g\'(x)$, setting $u = g(x)$ and $du = g\'(x)\\,dx$ turns it into $\\int f(u)\\,du$.'},
        {'h': 'The method', 'body': '1. Choose $u$: usually an "inside" function whose derivative also appears (possibly off by a constant).\n2. Compute $du = u\'(x)\\,dx$.\n3. Rewrite **everything** in terms of $u$, including any leftover $x$ (solve $u = g(x)$ for $x$ if needed).\n4. Integrate in $u$.\n5. Substitute back.'},
        {'h': 'Fixing constants', 'body': 'If $du = 2x\\,dx$ but the integrand only has $x\\,dx$, use $x\\,dx = \\frac12du$. Constants can be adjusted freely; **variables** can\'t. If a stray $x$ remains, solve for it in terms of $u$.'},
    ],
    'mistakes': ['Leaving some $x$\'s in the integral after substituting.', 'Forgetting to substitute back at the end.', 'Trying to "adjust" for a missing variable factor, like dividing by $x$ outside the integral.'],
    'summary': 'Pick $u$ = inside function whose derivative is present.\nReplace every $x$ and $dx$.\nConstants adjust freely; variables don\'t.\nSubstitute back.',
}


# ---------- 10. u-substitution with definite integrals ----------
def g_usubdef(r, tier):
    k = rnd(r, 1, 4)
    opts = [(x * (x ** 2 + k) ** 2, 0, 1, x ** 2 + k), (x * sp.sqrt(x ** 2 + k), 0, 2, x ** 2 + k), (2 * x * sp.exp(x ** 2), 0, 1, x ** 2), (sp.cos(x) * sp.sin(x) ** 2, 0, sp.pi / 2, sp.sin(x)),
            (sp.log(x) / x, 1, sp.E, sp.log(x)), (x / (x ** 2 + k), 0, 1, x ** 2 + k)]
    if tier == 2:
        opts = [(x * sp.sqrt(x + k), 0, 1 + 0 * k, x + k), (sp.exp(x) / (1 + sp.exp(x)) ** 2, 0, sp.log(2), 1 + sp.exp(x)), (sp.sin(x) / (1 + sp.cos(x)), 0, sp.pi / 2, 1 + sp.cos(x)),
                (x ** 2 / (x ** 3 + k) ** 2, 0, 1, x ** 3 + k), (sp.sec(x) ** 2 * sp.tan(x) ** 3, 0, sp.pi / 4, sp.tan(x)), (1 / (x * sp.log(x)), sp.E, sp.E ** 2, sp.log(x))]
    f, a, b, g = r.choice(opts)
    val = sp.simplify(sp.integrate(f, (x, a, b)))
    ua, ub = sp.simplify(g.subs(x, a)), sp.simplify(g.subs(x, b))
    sol = ('Let $u = %s$, $du = %s\\,dx$. Change the limits too:\n$x = %s \\Rightarrow u = %s$, and $x = %s \\Rightarrow u = %s$.\n'
           'Now the integral is entirely in $u$ with limits $%s$ to $%s$; integrate and evaluate there, with no need to go back to $x$:\n$$%s$$') % (
        L(g), L(sp.diff(g, x)), L(a), L(ua), L(b), L(ub), L(ua), L(ub), L(val) + (r' \approx ' + num_str(float(val), 4) if not val.is_Integer else ''))
    return P(tier, 'usubdef', ask_def(f, a, b), NUM(val), sol)


L_USUBDEF = {
    'intro': 'Substitution in a definite integral works the same way, with one extra step: change the limits so you never have to switch back to $x$.',
    'sections': [
        {'h': 'Change the limits', 'body': 'If $u = g(x)$, then $$\\int_a^b f(g(x))\\,g\'(x)\\,dx = \\int_{g(a)}^{g(b)} f(u)\\,du$$\nPlug each old limit into $u = g(x)$ to get the new ones.'},
        {'h': 'Two valid routes', 'body': '**Route 1 (better):** change the limits and finish in $u$.\n**Route 2:** find the antiderivative in $x$ first (substitute back), then use the original limits.\nNever mix them: $u$-expressions with $x$-limits give wrong answers.'},
        {'h': 'Limits can flip', 'body': 'Sometimes the new lower limit is bigger than the upper one (for example $u = \\cos x$). That\'s fine; just evaluate as written.'},
    ],
    'mistakes': ['Changing variables but keeping the old $x$-limits.', '"Fixing" reversed limits by swapping them without changing the sign.', 'Forgetting to convert both limits.'],
    'summary': 'New limits: $u(a)$ and $u(b)$.\nFinish entirely in $u$.\nDon\'t mix $u$-antiderivatives with $x$-limits.',
}


# ---------- 11. Net change theorem ----------
def g_netchange(r, tier):
    if tier == 1:
        fam = r.choice(['tank', 'particle', 'pop'])
        if fam == 'tank':
            c, k = r.choice([20, 30, 50]), r.choice([2, 3, 4]); rate = c - k * t; T = r.choice([3, 4, 5])
            val = sp.integrate(rate, (t, 0, T))
            q = 'Water flows into a tank at a rate of $r(t) = %s$ liters per minute. How many liters enter the tank between $t = 0$ and $t = %d$ minutes?' % (L(rate), T)
        elif fam == 'particle':
            v = r.choice([3 * t ** 2 - 12, t ** 2 - 4 * t + 3, 6 - 2 * t, 4 * t - t ** 2]); T = r.choice([3, 4, 5])
            rate = v; val = sp.integrate(v, (t, 0, T))
            q = 'A particle moves along a line with velocity $v(t) = %s$ m/s. What is its **displacement** (change in position) from $t = 0$ to $t = %d$?' % (L(v), T)
        else:
            c = r.choice([100, 200, 300]); k = r.choice([sp.Rational(1, 10), sp.Rational(1, 5)]); rate = c * sp.exp(k * t); T = r.choice([5, 10])
            val = sp.integrate(rate, (t, 0, T))
            q = 'A population grows at a rate of $P\'(t) = %s$ animals per year. By how much does the population grow from $t = 0$ to $t = %d$?' % (L(rate), T)
        sol = 'The net change in a quantity is the integral of its rate of change: $$\\int_0^{%d} %s\\,dt = %s$$' % (T, par(rate), L(val) + (r' \approx ' + num_str(float(val), 3) if not val.is_Integer else ''))
        return P(1, 'net-' + fam, q, NUM(val, tol=max(5e-3, abs(float(val)) * 1e-3)), sol)
    A0 = r.choice([100, 250, 500]); rate = r.choice([40 - 6 * t, 30 * sp.exp(-t / 5), 12 * sp.sin(sp.pi * t / 6) + 5]); T = r.choice([4, 6])
    val = A0 + sp.integrate(rate, (t, 0, T))
    q = 'A reservoir holds $%d$ thousand gallons at $t = 0$. Water enters at a net rate of $R(t) = %s$ thousand gallons per hour (negative means draining). How much water is in it at $t = %d$?' % (A0, L(rate), T)
    sol = 'Amount at time $T$ = starting amount + net change: $$%d + \\int_0^{%d} %s\\,dt = %s$$' % (A0, T, par(rate), L(sp.nsimplify(val)) + r' \approx ' + num_str(float(val), 3))
    return P(2, 'net-initial', q, NUM(val, tol=max(5e-3, abs(float(val)) * 1e-3)), sol)


L_NETCHANGE = {
    'intro': 'If you know how fast something is changing, integrating that rate tells you how much it changed in total. This is the Fundamental Theorem read as a statement about the real world.',
    'sections': [
        {'h': 'The theorem', 'body': '$$\\int_a^b F\'(t)\\,dt = F(b) - F(a)$$\nThe integral of a rate of change is the net change. Integrate a flow rate and you get the amount that flowed; integrate velocity and you get displacement.'},
        {'h': 'Finding an amount, not just a change', 'body': 'To get the actual amount at time $b$, add the net change to the starting amount: $$F(b) = F(a) + \\int_a^b F\'(t)\\,dt$$'},
        {'h': 'Net vs total', 'body': 'The integral counts negative rates as negative change. Integrating velocity gives **displacement**; for **total distance**, integrate $|v(t)|$ instead (covered in "Motion and total distance traveled").'},
    ],
    'mistakes': ['Forgetting to add the initial amount when the question asks "how much is there."', 'Reporting displacement when the question asks for distance.', 'Mixing units: if the rate is per minute, $t$ must be in minutes.'],
    'summary': 'Integral of a rate = net change.\nAmount at $b$ = amount at $a$ + $\\int_a^b$ rate.\nNegative rates subtract.',
}


# ---------- 12. Piecewise and absolute value ----------
def g_piecewise(r, tier):
    if tier == 1:
        c = rnd(r, 1, 3); a, b = -rnd(r, 1, 3), rnd(r, 4, 6)
        if r.random() < 0.5:
            f = sp.Abs(x - c); val = sp.Rational((c - a) ** 2 + (b - c) ** 2, 2)
            q = 'Evaluate $$%s$$' % integral(f, a, b)
            sol = ('$|x - %d|$ changes formula at $x = %d$: it\'s $%d - x$ to the left and $x - %d$ to the right. Split there:\n'
                   '$$\\int_{%d}^{%d}(%d - x)\\,dx + \\int_{%d}^{%d}(x - %d)\\,dx = %s + %s = %s$$\n(Or use geometry: two triangles.)') % (c, c, c, c, a, c, c, c, b, c, L(sp.Rational((c - a) ** 2, 2)), L(sp.Rational((b - c) ** 2, 2)), L(val))
            return P(1, 'pw-abs', q, NUM(val), sol)
        k = rnd(r, 1, 3); m = rnd(r, 2, 5)
        val = sp.integrate(x ** 2, (x, 0, k)) + m * (k + 2 - k)
        q = 'Let $f(x) = \\begin{cases} x^2 & x < %d \\\\ %d & x \\ge %d \\end{cases}$. Evaluate $\\int_0^{%d} f(x)\\,dx$.' % (k, m, k, k + 2)
        sol = 'Split at $x = %d$ and use the right formula on each piece: $$\\int_0^{%d} x^2\\,dx + \\int_{%d}^{%d} %d\\,dx = %s + %d = %s$$' % (k, k, k, k + 2, m, L(sp.Rational(k ** 3, 3)), 2 * m, L(val))
        return P(1, 'pw-def', q, NUM(val), sol)
    k = r.choice([1, 4, 9]); s = sp.sqrt(k); b = r.choice([2, 3, 4]) if k < 4 else r.choice([4, 5])
    if b <= s:
        b = int(s) + 1
    f = sp.Abs(x ** 2 - k); val = sp.integrate(k - x ** 2, (x, 0, s)) + sp.integrate(x ** 2 - k, (x, s, b))
    q = 'Evaluate $$%s$$' % integral(f, 0, b)
    sol = ('$x^2 - %d$ is negative on $[0, %s)$ and positive after, so $|x^2 - %d| = %d - x^2$ there and $x^2 - %d$ after. Split at $x = %s$:\n'
           '$$\\int_0^{%s}(%d - x^2)\\,dx + \\int_{%s}^{%d}(x^2 - %d)\\,dx = %s$$') % (k, L(s), k, k, k, L(s), L(s), k, L(s), b, k, L(val))
    return P(2, 'pw-abs2', q, NUM(val), sol)


L_PIECEWISE = {
    'intro': 'When a function changes formula partway through an interval, integrate each piece separately with its own formula, then add.',
    'sections': [
        {'h': 'Piecewise functions', 'body': 'If $f$ has one formula on $[a, c)$ and another on $[c, b]$: $$\\int_a^b f = \\int_a^c (\\text{first formula}) + \\int_c^b (\\text{second formula})$$'},
        {'h': 'Absolute values', 'body': '$|g(x)|$ is secretly piecewise: it equals $g(x)$ where $g \\ge 0$ and $-g(x)$ where $g < 0$.\n1. Find where $g(x) = 0$ inside the interval.\n2. Check the sign of $g$ on each piece.\n3. Integrate $g$ or $-g$ on each piece and add.\nFor simple cases like $|x - c|$, the area is just triangles.'},
    ],
    'mistakes': ['Integrating $|g|$ as if it were $g$, so negative parts cancel positive ones.', 'Splitting at the wrong point.', 'Using the wrong formula on a piece.'],
    'summary': 'Split at every point where the formula changes.\n$|g|$: split where $g = 0$, flip the sign where $g < 0$.\nAdd the pieces.',
}


SKILLS = {
    'riemann-sums-left-right-midpoint': (L_RIEMANN, g_riemann),
    'trapezoidal-sums': (L_TRAP, g_trap),
    'definite-integral-as-a-limit-of-riemann-sums': (L_LIMSUM, g_limsum),
    'properties-of-definite-integrals': (L_PROPS, g_props),
    'accumulation-functions': (L_ACCUM, g_accum),
    'ftc-part-1-derivative-of-an-integral': (L_FTC1, g_ftc1),
    'ftc-part-2-evaluate-definite-integrals': (L_FTC2, g_ftc2),
    'indefinite-integrals-and-basic-rules': (L_BASIC, g_basic),
    'u-substitution-indefinite': (L_USUB, g_usub),
    'u-substitution-with-definite-integrals': (L_USUBDEF, g_usubdef),
    'net-change-theorem': (L_NETCHANGE, g_netchange),
    'integrals-of-piecewise-and-absolute-value-functi': (L_PIECEWISE, g_piecewise),
}
