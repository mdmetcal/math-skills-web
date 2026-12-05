"""Graduate real analysis · Functional analysis."""
import sympy as sp
from framework import *
from precalc_polynomials import dpoly, kind_of as _kind_of

TOPIC = 'functional-analysis'
R = sp.Rational
oo = sp.oo
pi = sp.pi
y = sp.Symbol('y', real=True)
t = sp.Symbol('t', real=True)
kk = sp.Symbol('k', integer=True, positive=True)


import re as _re
_P = P


def P(tier, typ, q, ans, sol):
    """Drop redundant approximations like '4 \\approx 4'."""
    sol = _re.sub(r'(-?\d+) \\approx \1(?![\d.])', r'\1', sol)
    return _P(tier, typ, q, ans, sol)


def cf(c):
    """Coefficient text: '' for 1, '-' for -1."""
    c = sp.nsimplify(c)
    return '' if c == 1 else '-' if c == -1 else L(c)


def lincomb(cs, var):
    """LaTeX of sum c_i var_i, e.g. 5x_{1} + x_{2} - 2x_{3}."""
    out = ''
    for i, c in enumerate(cs):
        if c == 0:
            continue
        c = sp.nsimplify(c)
        body = '%s%s_{%d}' % (L(abs(c)) if abs(c) != 1 else '', var, i + 1)
        out += ((' - ' if c < 0 else ' + ') + body) if out else (('-' if c < 0 else '') + body)
    return out


def kind_of(tier, kinds, site):
    return _kind_of(tier, kinds, 'gf-' + str(site))


# ------------------------------------------------------------------ helpers
def ptex(p):
    return '\\infty' if p == oo else L(sp.nsimplify(p))


def conj(p):
    """Dual exponent."""
    p = sp.nsimplify(p) if p != oo else oo
    if p == 1:
        return oo
    if p == oo:
        return sp.Integer(1)
    return sp.nsimplify(p / (p - 1))


def pn(v, p):
    v = [sp.nsimplify(a) for a in v]
    if p == oo:
        return max((abs(a) for a in v), key=float)
    p = sp.nsimplify(p)
    return sp.nsimplify(sum(abs(a) ** p for a in v) ** (1 / p))


def vtex(v):
    return '(%s)' % ', '.join(L(sp.nsimplify(a)) for a in v)


def supabs(f):
    crit = [c for c in sp.solve(sp.diff(f, x), x) if c.is_real and 0 < c < 1] + [sp.Integer(0), sp.Integer(1)]
    return max((sp.nsimplify(abs(f.subs(x, c))) for c in crit), key=float)


def l1(f):
    rts = sorted([c for c in sp.solve(f, x) if c.is_real and 0 < c < 1], key=float)
    pts = [sp.Integer(0)] + rts + [sp.Integer(1)]
    return sp.nsimplify(sum(abs(sp.integrate(f, (x, a, b))) for a, b in zip(pts, pts[1:])))


def l2(f, a=0, b=1):
    return sp.sqrt(sp.integrate(f ** 2, (x, a, b)))


def numv(v):
    """NUM with an exact display plus a decimal when it isn't rational."""
    v = sp.nsimplify(v) if not isinstance(v, sp.Basic) else v
    if v.is_Rational:
        return NUM(v)
    return NUM(v, show='$%s \\approx %s$' % (L(v), num_str(float(v), 4)))


def TF(tier, typ, r, pool):
    s, truth, why = r.choice(pool)
    q = 'True or false: %s' % s
    return P(tier, typ, q, CHOICE(['True', 'False'], 0 if truth else 1), '**%s.** %s' % ('True' if truth else 'False', why))


def mtex(A):
    return L(A).replace('\\left[', '\\begin{pmatrix}').replace('\\right]', '\\end{pmatrix}').replace('\\begin{matrix}', '').replace('\\end{matrix}', '')


def rmat(r, n, lo=-5, hi=5):
    while True:
        A = sp.Matrix(n, n, lambda i, j: rnd(r, lo, hi))
        if A.det() != 0:
            return A


# ------------------------------------------------------------------ 1. normed and Banach spaces
TF_BANACH = [
    ('$C[0,1]$ with the sup norm $\\|f\\|_\\infty = \\max_{[0,1]} |f|$ is a Banach space.', True, 'A uniform limit of continuous functions is continuous, and a sequence that is Cauchy in the sup norm converges uniformly. So every Cauchy sequence has a limit in the space.'),
    ('$C[0,1]$ with the norm $\\|f\\|_1 = \\displaystyle\\int_0^1 |f|$ is a Banach space.', False, 'Continuous ramps that get steeper and steeper around a point are Cauchy in $\\|\\cdot\\|_1$, but their $L^1$ limit is a step function, which is not continuous. The completion of this space is $L^1[0,1]$.'),
    ('Every finite-dimensional normed space is complete.', True, 'All norms on a finite-dimensional space are equivalent, so the space is isomorphic to $\\mathbb{R}^n$ (or $\\mathbb{C}^n$) with the Euclidean norm, which is complete.'),
    ('All norms on $C[0,1]$ are equivalent.', False, '$\\|f\\|_1 \\le \\|f\\|_\\infty$, but no reverse inequality holds: the tent functions with height 1 and base width $\\frac{2}{n}$ have $\\|f\\|_\\infty = 1$ and $\\|f\\|_1 = \\frac1n$. Equivalence of all norms is a finite-dimensional phenomenon.'),
    ('The space $c_{00}$ of finitely supported sequences, with the $\\ell^2$ norm, is a Banach space.', False, '$x^{(n)} = (1, \\frac12, \\dots, \\frac1n, 0, 0, \\dots)$ is Cauchy in $\\ell^2$ but its limit $(\\frac1k)_k$ is not finitely supported.'),
    ('The space $c_0$ of sequences tending to $0$, with the sup norm, is a Banach space.', True, '$c_0$ is a closed subspace of the Banach space $\\ell^\\infty$: if $x^{(n)} \\to x$ uniformly and each $x^{(n)}$ tends to $0$, then $|x_k| \\le \\|x - x^{(n)}\\|_\\infty + |x^{(n)}_k|$ is eventually small. Closed subspaces of complete spaces are complete.'),
    ('The polynomials on $[0,1]$ with the sup norm form a Banach space.', False, 'By Weierstrass the polynomials are dense in $C[0,1]$, so the Taylor polynomials of $e^x$ are a Cauchy sequence whose limit $e^x$ is not a polynomial. A proper dense subspace is never closed, hence never complete.'),
    ('A closed subspace of a Banach space is itself a Banach space.', True, 'A Cauchy sequence in the subspace converges in the big space, and closedness puts the limit back in the subspace.'),
    ('$\\ell^p$ is a Banach space for every $1 \\le p \\le \\infty$.', True, 'This is the Riesz-Fischer type completeness of $\\ell^p$: take the coordinatewise limit of a Cauchy sequence, then use Fatou-style truncation to show it lies in $\\ell^p$ and is the norm limit.'),
    ('$\\|x\\| = \\left(\\sqrt{|x_1|} + \\sqrt{|x_2|}\\right)^2$ is a norm on $\\mathbb{R}^2$.', False, 'It fails the triangle inequality: $\\|(1, 0)\\| + \\|(0, 1)\\| = 2$ but $\\|(1, 1)\\| = 4$. For $p < 1$ the unit ball is not convex.'),
    ('In a normed space, $\\big|\\|x\\| - \\|y\\|\\big| \\le \\|x - y\\|$.', True, 'Write $x = (x - y) + y$, so $\\|x\\| \\le \\|x - y\\| + \\|y\\|$, and swap the roles of $x$ and $y$. In particular the norm is a continuous (even 1-Lipschitz) function.'),
]


def g_banach(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['pnorm', 'fnorm', 'tf', 'pnorm', 'fnorm'], 'nb1')
        if kind == 'pnorm':
            n = r.choice([3, 4])
            v = [rnd(r, -6, 6) for _ in range(n)]
            if sum(1 for a in v if a) < 2:
                return None
            p = r.choice([1, 2, oo, 3])
            val = pn(v, p)
            q = 'Find $\\|v\\|_{%s}$ for $v = %s \\in \\mathbb{R}^{%d}$.' % (ptex(p), vtex(v), n)
            if p == oo:
                sol = 'The sup norm is the largest absolute value of a coordinate: $$\\|v\\|_\\infty = \\max(%s) = %s$$' % (', '.join(str(abs(a)) for a in v), L(val))
            elif p == 1:
                sol = 'The 1-norm adds up absolute values: $$\\|v\\|_1 = %s = %s$$' % (' + '.join(str(abs(a)) for a in v), L(val))
            else:
                sol = '$\\|v\\|_{%d} = \\left(\\sum |v_i|^{%d}\\right)^{1/%d}$: $$\\left(%s\\right)^{1/%d} = %s^{1/%d} = %s$$' % (
                    p, p, p, ' + '.join('%d' % abs(a) ** p for a in v), p, sum(abs(a) ** p for a in v), p, L(val))
            return P(1, 'nb-pnorm', q, numv(val), sol)
        if kind == 'fnorm':
            form = r.choice(['pow', 'lin'])
            which = r.choice(['sup', '1', '2'])
            if form == 'pow':
                a = r.choice([1, 2, 3, -2, R(1, 2)])
                k = rnd(r, 1, 5)
                f = a * x ** k
            else:
                c = r.choice([R(1, 4), R(1, 3), R(1, 2), R(2, 3), R(3, 4), R(1, 5)])
                f = x - c
            val = {'sup': supabs(f), '1': l1(f), '2': l2(f)}[which]
            nm = {'sup': '\\infty', '1': '1', '2': '2'}[which]
            q = 'Let $f(x) = %s$ on $[0,1]$. Find $\\|f\\|_{%s}$.' % (L(f), nm)
            if which == 'sup':
                sol = '$\\|f\\|_\\infty = \\max_{[0,1]}|f(x)|$. Check the endpoints and critical points: the largest value of $|f|$ is $%s$.' % L(val)
                if form == 'lin':
                    sol = '$f(x) = %s$ is increasing, so $|f|$ is largest at an endpoint: $|f(0)| = %s$ and $|f(1)| = %s$. So $\\|f\\|_\\infty = %s$.' % (L(f), L(c), L(1 - c), L(val))
            elif which == '1':
                if form == 'lin':
                    sol = '$f$ changes sign at $x = %s$, so split the integral: $$\\int_0^{%s}(%s - x)\\,dx + \\int_{%s}^{1}(x - %s)\\,dx = \\frac{(%s)^2}{2} + \\frac{(%s)^2}{2} = %s$$' % (L(c), L(c), L(c), L(c), L(c), L(c), L(1 - c), L(val))
                else:
                    sol = '$$\\|f\\|_1 = \\int_0^1 |%s|\\,dx = %s\\int_0^1 x^{%d}\\,dx = \\frac{%s}{%d} = %s$$' % (L(f), L(abs(a)), k, L(abs(a)), k + 1, L(val))
            else:
                sol = '$$\\|f\\|_2 = \\left(\\int_0^1 \\left(%s\\right)^2 dx\\right)^{1/2} = \\sqrt{%s} = %s$$' % (L(f), L(sp.integrate(f ** 2, (x, 0, 1))), L(val))
            return P(1, 'nb-fnorm', q, numv(val), sol)
        return TF(1, 'nb-tf', r, TF_BANACH)
    kind = kind_of(tier, ['equiv', 'proof', 'equiv'], 'nb2')
    if kind == 'equiv':
        n = rnd(r, 2, 12)
        a, b = r.sample([1, 2, 3, oo], 2)
        ia = 0 if a == oo else R(1, a)
        ib = 0 if b == oo else R(1, b)
        C = sp.Integer(n) ** (ia - ib) if ia > ib else sp.Integer(1)
        q = 'Find the smallest constant $C$ such that $\\|x\\|_{%s} \\le C\\,\\|x\\|_{%s}$ for every $x \\in \\mathbb{R}^{%d}$.' % (ptex(a), ptex(b), n)
        if ia > ib:
            sol = 'Here the left norm has the smaller exponent, so it can be bigger. By Holder (or the power mean inequality), $\\|x\\|_{%s} \\le n^{1/%s - 1/%s}\\|x\\|_{%s}$, and the all-ones vector $x = (1, \\dots, 1)$ makes it an equality: $\\|x\\|_{%s} = %d^{%s}$ while $\\|x\\|_{%s} = %d^{%s}$. So $$C = %d^{%s} = %s$$' % (
                ptex(a), ptex(a), ptex(b), ptex(b), ptex(a), n, L(ia), ptex(b), n, L(ib), n, L(ia - ib), L(C))
            sol = sol.replace('1/\\infty', '0')
        else:
            sol = 'The left norm has the larger exponent, and $\\|x\\|_{%s} \\le \\|x\\|_{%s}$ always (normalize so $\\|x\\|_{%s} = 1$; then every $|x_i| \\le 1$, and raising numbers in $[0,1]$ to a bigger power makes them smaller). The vector $e_1 = (1, 0, \\dots, 0)$ gives equality, so $C = 1$.' % (ptex(a), ptex(b), ptex(b))
        return P(2, 'nb-equiv', q, numv(C), sol)
    form = r.choice(['L1', 'L1', 'ple1', 'c1', 'series'])
    if form == 'L1':
        c = r.choice([R(1, 2), R(1, 3), R(2, 3), R(1, 4), R(3, 4)])
        h = r.choice([1, 2, 3])
        q = 'Let $c = %s$. Show that $C[0,1]$ with the norm $\\|f\\|_1 = \\displaystyle\\int_0^1 |f|$ is not complete, using functions $f_n$ that are $0$ on $[0, c - \\frac1n]$, rise linearly to $%d$ at $x = c$, and equal $%d$ on $[c, 1]$.' % (L(c), h, h)
        show = ('For $n > 1/c$ the functions $f_n$ are continuous, take values in $[0, %d]$, and $f_n = f_m$ outside $[c - \\frac1{\\min(n,m)}, c]$. Hence $$\\|f_n - f_m\\|_1 \\le %d\\cdot\\frac{1}{\\min(n, m)} \\to 0,$$ so $(f_n)$ is Cauchy.\n'
                'Suppose $f_n \\to f$ in $\\|\\cdot\\|_1$ for some $f \\in C[0,1]$. Fix $\\delta \\in (0, c)$. For $n > 1/\\delta$, $f_n = 0$ on $[0, c - \\delta]$, so $$\\int_0^{c - \\delta} |f| = \\int_0^{c - \\delta}|f - f_n| \\le \\|f - f_n\\|_1 \\to 0.$$ Thus $f = 0$ on $[0, c - \\delta]$ (a continuous nonnegative function with zero integral vanishes), and since $\\delta$ is arbitrary, $f = 0$ on $[0, c)$. '
                'Likewise $f_n = %d$ on $[c, 1]$ for all $n$, so $\\int_c^1 |f - %d| \\le \\|f - f_n\\|_1 \\to 0$ and $f = %d$ on $[c, 1]$. Then $\\lim_{x \\to c^-} f(x) = 0 \\ne %d = f(c)$, contradicting continuity. So the Cauchy sequence has no limit in $C[0,1]$, and the space is not complete.') % (h, h, h, h, h, h)
        sol = 'Strategy: build a Cauchy sequence of continuous functions whose only possible limit has a jump. The $L^1$ norm can\'t see a thin ramp, so the ramps are Cauchy, but any limit is forced to be $0$ left of $c$ and $%d$ right of it.' % h
        return P(2, 'nb-proof', q, SELF(show), sol)
    if form == 'ple1':
        m = r.choice([2, 3, 4])
        a = r.choice([1, 2, 5])
        q = 'Let $p = \\frac{1}{%d}$. Show that $\\|x\\|_p = \\left(|x_1|^p + |x_2|^p\\right)^{1/p}$ is **not** a norm on $\\mathbb{R}^2$, using $x = (%d, 0)$ and $y = (0, %d)$.' % (m, a, a)
        show = 'Here $1/p = %d$. $\\|x\\|_p = (%d^{1/%d})^{%d} = %d$ and similarly $\\|y\\|_p = %d$, so $\\|x\\|_p + \\|y\\|_p = %d$. But $$\\|x + y\\|_p = \\left(2\\cdot %d^{1/%d}\\right)^{%d} = 2^{%d}\\cdot %d = %d > %d.$$ The triangle inequality fails, so $\\|\\cdot\\|_p$ is not a norm. (Positivity and homogeneity do hold; it is the convexity of the unit ball that breaks when $p < 1$.)' % (
            m, a, m, m, a, a, 2 * a, a, m, m, m, a, 2 ** m * a, 2 * a)
        sol = 'Strategy: a norm must satisfy $\\|x + y\\| \\le \\|x\\| + \\|y\\|$. Test it on two vectors along the axes: for $p < 1$ the sum is "too long."'
        return P(2, 'nb-proof', q, SELF(show), sol)
    if form == 'c1':
        a = r.choice([0, R(1, 2), 1, R(1, 3)])
        q = 'Show that $\\|f\\| = |f(%s)| + \\|f\'\\|_\\infty$ is a norm on $C^1[0,1]$.' % L(a)
        show = ('**Homogeneity:** $\\|\\lambda f\\| = |\\lambda f(%s)| + \\sup|\\lambda f\'| = |\\lambda|\\,\\|f\\|$.\n'
                '**Triangle inequality:** $|f(%s) + g(%s)| \\le |f(%s)| + |g(%s)|$ and $\\sup|f\' + g\'| \\le \\sup|f\'| + \\sup|g\'|$; add them.\n'
                '**Definiteness:** clearly $\\|f\\| \\ge 0$. If $\\|f\\| = 0$ then $f\' \\equiv 0$, so $f$ is constant by the mean value theorem, and $f(%s) = 0$ forces $f \\equiv 0$.\n'
                '(In fact $\\|f\\|_\\infty \\le \\|f\\|$ since $|f(x)| \\le |f(%s)| + |x - %s|\\,\\|f\'\\|_\\infty \\le \\|f\\|$, and $(C^1[0,1], \\|\\cdot\\|)$ is complete.)') % tuple([L(a)] * 8)
        sol = 'Strategy: check the three axioms. The only interesting one is definiteness: the derivative part alone vanishes on constants, and the point value $f(%s)$ is what kills the constants.' % L(a)
        return P(2, 'nb-proof', q, SELF(show), sol)
    direction = r.choice(['forward', 'backward'])
    if direction == 'forward':
        q = 'Let $X$ be a Banach space. Prove that every absolutely convergent series converges: if $\\sum \\|x_n\\| < \\infty$ then $\\sum x_n$ converges in $X$.'
        show = 'Let $s_N = \\sum_{n=1}^N x_n$. For $M > N$, $$\\|s_M - s_N\\| = \\Big\\|\\sum_{n=N+1}^M x_n\\Big\\| \\le \\sum_{n=N+1}^{M} \\|x_n\\| \\le \\sum_{n > N}\\|x_n\\|,$$ which tends to $0$ as $N \\to \\infty$ because $\\sum\\|x_n\\|$ converges. So $(s_N)$ is Cauchy, and by completeness it converges.'
        sol = 'Strategy: partial sums of the norms control the distance between partial sums (triangle inequality). Tail of a convergent real series goes to $0$, so the partial sums are Cauchy.'
    else:
        q = 'Let $X$ be a normed space in which every absolutely convergent series converges. Prove that $X$ is complete.'
        show = 'Let $(x_n)$ be Cauchy. Choose $n_1 < n_2 < \\cdots$ with $\\|x_m - x_n\\| < 2^{-k}$ for all $m, n \\ge n_k$. Then $\\sum_k \\|x_{n_{k+1}} - x_{n_k}\\| < \\sum 2^{-k} < \\infty$, so by hypothesis $\\sum_k (x_{n_{k+1}} - x_{n_k})$ converges. Its partial sums are $x_{n_{K+1}} - x_{n_1}$, so the subsequence $x_{n_k}$ converges to some $x$. A Cauchy sequence with a convergent subsequence converges to the same limit: $\\|x_m - x\\| \\le \\|x_m - x_{n_k}\\| + \\|x_{n_k} - x\\|$, and both terms are small for $m, k$ large. Hence $X$ is complete.'
        sol = 'Strategy: pass to a fast subsequence whose consecutive differences have summable norms, turn it into a telescoping absolutely convergent series, then upgrade subsequence convergence to convergence of the whole Cauchy sequence.'
    return P(2, 'nb-proof', q, SELF(show), sol)


L_BANACH = lesson(
    'A norm measures the size of vectors in a way that plays well with addition and scaling. A Banach space is a normed space with no holes: every Cauchy sequence converges. Almost every big theorem in functional analysis needs that completeness.',
    [('Definitions', 'A **norm** on a vector space $X$ is a function $\\|\\cdot\\|: X \\to [0, \\infty)$ with\n1. $\\|x\\| = 0 \\iff x = 0$,\n2. $\\|\\lambda x\\| = |\\lambda|\\,\\|x\\|$,\n3. $\\|x + y\\| \\le \\|x\\| + \\|y\\|$.\nIt gives a metric $d(x, y) = \\|x - y\\|$. $X$ is a **Banach space** if that metric is complete.\nStandard examples: $\\ell^p$ and $L^p$ for $1 \\le p \\le \\infty$, $C[0,1]$ with $\\|f\\|_\\infty = \\max|f|$, $c_0$.'),
     ('Worked example: p-norms', 'For $v = (3, -4, 12)$:\n- $\\|v\\|_1 = 3 + 4 + 12 = 19$,\n- $\\|v\\|_2 = \\sqrt{9 + 16 + 144} = 13$,\n- $\\|v\\|_\\infty = 12$.\nNotice $\\|v\\|_\\infty \\le \\|v\\|_2 \\le \\|v\\|_1$. In $\\mathbb{R}^n$ the sharp constants are $\\|x\\|_q \\le \\|x\\|_p \\le n^{1/p - 1/q}\\|x\\|_q$ for $p < q$. For $f(x) = x^2$ on $[0,1]$: $\\|f\\|_\\infty = 1$, $\\|f\\|_1 = \\frac13$, $\\|f\\|_2 = \\frac{1}{\\sqrt5}$.'),
     ('Complete or not?', '- Finite-dimensional normed spaces are always complete, and all norms on them are equivalent.\n- $C[0,1]$ is complete in $\\|\\cdot\\|_\\infty$ (uniform limits of continuous functions are continuous) but **not** in $\\|\\cdot\\|_1$: steeper and steeper ramps converge in $L^1$ to a step function.\n- $c_{00}$ (finitely supported sequences) and the polynomials are dense, non-closed subspaces, so they are not complete.\n- Closed subspaces of Banach spaces are Banach.'),
     ('A handy criterion', '$X$ is complete if and only if every absolutely convergent series $\\sum \\|x_n\\| < \\infty$ converges in $X$. This is often the fastest way to prove completeness of $L^p$.')],
    ['Forgetting that equivalence of all norms fails in infinite dimensions.', 'Thinking "Cauchy" depends only on the space and not on the norm. The same sequence can be Cauchy in $\\|\\cdot\\|_1$ and not in $\\|\\cdot\\|_\\infty$.', 'Using $p < 1$ as if it gave a norm. The triangle inequality fails.'],
    'Norm: definite, homogeneous, triangle inequality.\nBanach: complete normed space.\n$C[0,1]$: complete in sup norm, not in $L^1$ norm.\nComplete $\\iff$ absolutely convergent series converge.')


# ------------------------------------------------------------------ 2. bounded linear operators
TF_OPS = [
    ('A linear map between normed spaces is continuous if and only if it is bounded.', True, 'If $\\|Tx\\| \\le C\\|x\\|$ then $T$ is Lipschitz. Conversely, continuity at $0$ gives $\\delta$ with $\\|x\\| \\le \\delta \\Rightarrow \\|Tx\\| \\le 1$, and scaling gives $\\|Tx\\| \\le \\frac{1}{\\delta}\\|x\\|$.'),
    ('Differentiation $D f = f\'$ from $C^1[0,1]$ to $C[0,1]$, both with the sup norm, is a bounded operator.', False, '$f_n(x) = \\sin(n x)$ (or $x^n$) has $\\|f_n\\|_\\infty \\le 1$ but $\\|f_n\'\\|_\\infty$ grows like $n$. With the norm $\\|f\\|_\\infty + \\|f\'\\|_\\infty$ on $C^1$ it would be bounded.'),
    ('Every linear map from a finite-dimensional normed space to any normed space is bounded.', True, 'Pick a basis; by equivalence of norms $\\sum|c_i| \\le C\\|x\\|$, so $\\|Tx\\| \\le \\max\\|Te_i\\|\\sum|c_i| \\le C\\max\\|Te_i\\|\\,\\|x\\|$.'),
    ('If $Y$ is a Banach space, then $B(X, Y)$ with the operator norm is a Banach space, even if $X$ is not complete.', True, 'Completeness of the target is what matters: a Cauchy sequence of operators converges pointwise in $Y$, and the limit is linear and bounded with $\\|T_n - T\\| \\to 0$.'),
    ('The operator norm satisfies $\\|ST\\| \\le \\|S\\|\\,\\|T\\|$.', True, '$\\|STx\\| \\le \\|S\\|\\,\\|Tx\\| \\le \\|S\\|\\,\\|T\\|\\,\\|x\\|$.'),
    ('The right shift $(x_1, x_2, \\dots) \\mapsto (0, x_1, x_2, \\dots)$ on $\\ell^2$ is invertible.', False, 'It is an isometry, so it is injective with norm 1, but it is not onto: nothing maps to $e_1$.'),
    ('The kernel of a bounded linear operator is closed.', True, '$\\ker T = T^{-1}(\\{0\\})$ is the preimage of a closed set under a continuous map.'),
    ('The range of a bounded linear operator between Banach spaces is always closed.', False, '$T(x_n) = (x_n/n)$ on $\\ell^2$ has dense range containing $c_{00}$ but missing $(\\frac1n)$, so its range is not closed.'),
    ('On $C[0,1]$ with the sup norm, the functional $\\varphi(f) = f(\\frac12)$ is bounded with norm $1$.', True, '$|f(\\frac12)| \\le \\|f\\|_\\infty$, and $f \\equiv 1$ gives equality.'),
]


def g_ops(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['mat', 'mult', 'func', 'tf'], 'bo1')
        if kind == 'mat':
            n = r.choice([2, 3])
            A = rmat(r, n)
            p = r.choice([1, oo])
            if p == 1:
                sums = [sum(abs(A[i, j]) for i in range(n)) for j in range(n)]
                what = 'column'
            else:
                sums = [sum(abs(A[i, j]) for j in range(n)) for i in range(n)]
                what = 'row'
            val = max(sums)
            q = 'Find the operator norm of $A = %s$ acting on $(\\mathbb{R}^{%d}, \\|\\cdot\\|_{%s})$.' % (mtex(A), n, ptex(p))
            sol = 'For the %s-norm, $\\|A\\|$ is the largest absolute %s sum. The %s sums of $|a_{ij}|$ are $%s$, so $\\|A\\| = %d$. (Equality: %s.)' % (
                ptex(p), what, what, ', '.join(map(str, sums)), val,
                'put $x = e_j$ for the best column $j$' if p == 1 else 'put $x_j = \\operatorname{sign}(a_{ij})$ for the best row $i$, so every term in that row adds up with the same sign')
            sol = sol.replace('$\\infty$-norm', '$\\infty$-norm')
            return P(1, 'bo-mat', q, NUM(val), sol)
        if kind == 'mult':
            c = r.choice([R(1, 4), R(1, 2), R(3, 4), 1, R(1, 3), 2])
            form = r.choice(['quad', 'lin', 'cub'])
            m = {'quad': x ** 2 - x - c, 'lin': 3 * x - c * 2, 'cub': x ** 3 - c}[form]
            m = sp.expand(m)
            sp_ = r.choice(['C[0,1]', 'L^2[0,1]'])
            val = supabs(m)
            q = 'Let $M f(x) = \\left(%s\\right) f(x)$ on $%s$. Find $\\|M\\|$.' % (dpoly(m), sp_)
            sol = 'A multiplication operator by a continuous $m$ has norm $\\sup_{[0,1]}|m|$. The upper bound is immediate: $|m f| \\le \\|m\\|_\\infty |f|$ pointwise. For the lower bound, concentrate $f$ near a point where $|m|$ is largest (on $C[0,1]$, $f \\equiv 1$ already works). Check endpoints and critical points of $m$: the largest value of $|m|$ is $%s$. So $\\|M\\| = %s$.' % (L(val), L(val))
            return P(1, 'bo-mult', q, numv(val), sol)
        if kind == 'func':
            c = r.choice([R(1, 4), R(1, 2), R(1, 3), R(2, 3), R(3, 4)])
            k = rnd(r, 1, 3)
            g = r.choice([x - c, x ** k - c])
            val = l1(g)
            q = 'On $C[0,1]$ with the sup norm, let $\\varphi(f) = \\displaystyle\\int_0^1 \\left(%s\\right) f(x)\\,dx$. Find $\\|\\varphi\\|$.' % dpoly(g)
            sol = 'For $\\varphi(f) = \\int g f$ on $(C[0,1], \\|\\cdot\\|_\\infty)$, $\\|\\varphi\\| = \\int_0^1 |g|$. The bound $|\\varphi(f)| \\le \\|f\\|_\\infty\\int|g|$ is clear, and continuous approximations of $\\operatorname{sign}(g)$ show it\'s sharp. Here $g$ changes sign at $x = %s$, so $$\\int_0^1 |g| = %s$$' % (L([z for z in sp.solve(g, x) if z.is_real and z > 0][0]), L(val))
            return P(1, 'bo-func', q, numv(val), sol)
        return TF(1, 'bo-tf', r, TF_OPS)
    kind = kind_of(tier, ['two', 'kernel', 'proof'], 'bo2')
    if kind == 'two':
        A = rmat(r, 2, -4, 4)
        M = A.T * A
        ev = list(M.eigenvals())
        lam = max(ev, key=float)
        val = sp.sqrt(lam)
        assert abs(float(val) - float(max(A.singular_values(), key=float))) < 1e-9
        q = 'Find the operator norm of $A = %s$ on $(\\mathbb{R}^2, \\|\\cdot\\|_2)$.' % mtex(A)
        sol = 'For the Euclidean norm, $\\|A\\|_2 = \\sqrt{\\lambda_{\\max}(A^TA)}$, the largest singular value. $$A^TA = %s$$ with trace $%s$ and determinant $%s$, so its eigenvalues solve $\\lambda^2 - %s\\lambda + %s = 0$. The larger is $\\lambda = %s$, so $$\\|A\\|_2 = %s \\approx %s$$' % (
            mtex(M), L(M.trace()), L(M.det()), L(M.trace()), L(M.det()), L(lam), L(val), num_str(float(val), 4))
        return P(2, 'bo-2norm', q, numv(val), sol)
    if kind == 'kernel':
        form = r.choice(['lin', 'mono', 'diff'])
        if form == 'lin':
            a, b = rnd(r, 1, 5), rnd(r, 1, 5)
            k = a * x + b * y
            val = sp.Integer(a) + R(b, 2)
            why = '$k \\ge 0$, so $\\int_0^1 |k(x, y)|\\,dy = %dx + \\frac{%d}{2}$, which is largest at $x = 1$: $%s$. Equality comes from $f \\equiv 1$, since $Kf(1) = %s$.' % (a, b, L(val), L(val))
        elif form == 'mono':
            m, n = rnd(r, 1, 4), rnd(r, 0, 4)
            c = rnd(r, 1, 4)
            k = c * x ** m * y ** n
            val = R(c, n + 1)
            why = '$\\int_0^1 %s\\,dy = %s$, largest at $x = 1$: $%s$. Equality comes from $f \\equiv 1$ at $x = 1$.' % (L(k), L(c * x ** m / (n + 1)), L(val))
        else:
            c = rnd(r, 1, 4)
            k = c * (x - y)
            val = R(c, 2)
            why = '$\\int_0^1 %d|x - y|\\,dy = %d\\left(\\frac{x^2}{2} + \\frac{(1 - x)^2}{2}\\right)$, which is largest at the endpoints $x = 0, 1$: $\\frac{%d}{2}$. Equality: take $f \\equiv -1$; then $Kf(0) = %d\\int_0^1 y\\,dy = \\frac{%d}{2}$.' % (c, c, c, c, c)
        chk = sp.Max(*[sp.integrate(sp.Abs(k.subs(x, xv)), (y, 0, 1)) for xv in [0, R(1, 4), R(1, 2), R(3, 4), 1]])
        assert sp.simplify(chk - val) == 0
        q = 'Let $(Kf)(x) = \\displaystyle\\int_0^1 k(x, y) f(y)\\,dy$ with $k(x, y) = %s$, acting on $C[0,1]$ with the sup norm. Find $\\|K\\|$.' % L(k)
        sol = 'For an integral operator on $(C[0,1], \\|\\cdot\\|_\\infty)$ with continuous kernel, $$\\|K\\| = \\max_{x \\in [0,1]} \\int_0^1 |k(x, y)|\\,dy.$$ ($\\le$: $|Kf(x)| \\le \\|f\\|_\\infty \\int|k(x, y)|dy$. $\\ge$: test $f$ close to $\\operatorname{sign} k(x_0, \\cdot)$.)\n' + why
        return P(2, 'bo-kernel', q, numv(val), sol)
    form = r.choice(['diag', 'diag', 'shift'])
    if form == 'diag':
        c = r.choice([1, 2, 3, R(1, 2)])
        p = r.choice([1, 2, oo])
        q = 'Let $p = %s$. Define $T: \\ell^{%s} \\to \\ell^{%s}$ by $(Tx)_n = %s\\,x_n$. Prove that $T$ is bounded and that $\\|T\\| = %s$, and show the norm is not attained.' % (ptex(p), ptex(p), ptex(p), L(c * sp.Symbol('n') / (sp.Symbol('n') + 1)), L(c))
        if p == oo:
            show = ('Let $a_n = %s$, so $0 < a_n < %s$ and $a_n \\to %s$.\n'
                    '**Bound:** $|(Tx)_n| = a_n|x_n| \\le %s\\|x\\|_\\infty$ for every $n$, so $\\|T\\| \\le %s$.\n'
                    '**Sharpness:** $\\|Te_n\\|_\\infty = a_n \\to %s$, so $\\|T\\| = %s$.\n'
                    '**Attained?** Yes, in $\\ell^\\infty$ it is: $x = (1, 1, 1, \\dots)$ has $\\|x\\|_\\infty = 1$ and $\\|Tx\\|_\\infty = \\sup_n a_n = %s$. No single coordinate reaches $%s$, but the sup norm only needs the sup. (In $\\ell^p$ for $p < \\infty$ the norm is never attained, because every nonzero coordinate loses a strict amount.)') % (
                L(c * sp.Symbol('n') / (sp.Symbol('n') + 1)), L(c), L(c), L(c), L(c), L(c), L(c), L(c), L(c))
            q = q.replace(', and show the norm is not attained.', '. Is the norm attained?')
        else:
            cp = L(c) if sp.nsimplify(c).is_Integer else '\\left(%s\\right)' % L(c)
            show = ('Let $a_n = %s$, so $0 < a_n < %s$ and $a_n \\to %s$.\n'
                    '**Bound:** $|(Tx)_n| = a_n|x_n| \\le %s|x_n|$ for every $n$, so $\\|Tx\\|_{%s} \\le %s\\|x\\|_{%s}$ and $\\|T\\| \\le %s$.\n'
                    '**Sharpness:** $\\|Te_n\\|_{%s} = a_n \\to %s$, so $\\|T\\| \\ge %s$. Hence $\\|T\\| = %s$.\n'
                    '**Not attained:** if $x \\ne 0$, some $x_n \\ne 0$, and for that $n$, $a_n^{%s}|x_n|^{%s} < %s^{%s}|x_n|^{%s}$. Summing over all coordinates gives $\\|Tx\\|_{%s}^{%s} < %s^{%s}\\|x\\|_{%s}^{%s}$, a strict inequality.') % (
                L(c * sp.Symbol('n') / (sp.Symbol('n') + 1)), L(c), L(c), L(c), ptex(p), L(c), ptex(p), L(c), ptex(p), L(c), L(c), L(c),
                ptex(p), ptex(p), cp, ptex(p), ptex(p), ptex(p), ptex(p), cp, ptex(p), ptex(p), ptex(p))
        if p == 1:
            show = show.replace('^{1}', '')
        sol = 'Strategy: for a diagonal operator the norm is $\\sup_n |a_n|$. Get $\\le$ coordinatewise, and $\\ge$ by testing on the unit vectors $e_n$.'
        return P(2, 'bo-proof', q, SELF(show), sol)
    p = r.choice([1, 2, oo])
    which = r.choice(['right', 'left'])
    if which == 'right':
        q = 'Let $S$ be the right shift on $\\ell^{%s}$: $S(x_1, x_2, \\dots) = (0, x_1, x_2, \\dots)$. Prove that $S$ is an isometry, that $\\|S\\| = 1$, and that $S$ is not surjective.' % ptex(p)
        show = 'The coordinates of $Sx$ are those of $x$ plus one extra $0$, so %s. Hence $\\|Sx\\| = \\|x\\|$ for all $x$ (an isometry), and $\\|S\\| = \\sup_{\\|x\\| = 1}\\|Sx\\| = 1$. Every $Sx$ has first coordinate $0$, so $e_1 = (1, 0, 0, \\dots)$ is not in the range: $S$ is not surjective. (So $S$ is injective, bounded below, with closed range of codimension 1.)' % (
            '$\\|Sx\\|_{%s}^{%s} = \\sum_n |x_n|^{%s} = \\|x\\|_{%s}^{%s}$' % (ptex(p), ptex(p), ptex(p), ptex(p), ptex(p)) if p != oo else '$\\|Sx\\|_\\infty = \\max(0, \\sup|x_n|) = \\|x\\|_\\infty$')
        sol = 'Strategy: shifting coordinates doesn\'t change any $p$-norm. Surjectivity fails because the first slot is always empty.'
    else:
        q = 'Let $L$ be the left shift on $\\ell^{%s}$: $L(x_1, x_2, \\dots) = (x_2, x_3, \\dots)$. Prove that $\\|L\\| = 1$ and that $L$ is surjective but not injective.' % ptex(p)
        show = 'Dropping the first coordinate can only decrease the norm, so $\\|Lx\\| \\le \\|x\\|$ and $\\|L\\| \\le 1$. Also $Le_2 = e_1$ with $\\|e_2\\| = \\|e_1\\| = 1$, so $\\|L\\| = 1$. $Le_1 = 0$ with $e_1 \\ne 0$, so $L$ is not injective. Given $y \\in \\ell^{%s}$, the sequence $x = (0, y_1, y_2, \\dots)$ is in $\\ell^{%s}$ with $Lx = y$, so $L$ is surjective. (Note $LS = I$ but $SL \\ne I$, where $S$ is the right shift.)' % (ptex(p), ptex(p))
        sol = 'Strategy: the left shift throws away information (the first coordinate), so it has a kernel, but any sequence can be produced by padding it with a leading entry.'
    return P(2, 'bo-proof', q, SELF(show), sol)


L_OPS = lesson(
    'Linear maps between normed spaces are the morphisms of functional analysis. In infinite dimensions a linear map can be wildly discontinuous, so we restrict to bounded ones, and those are exactly the continuous ones.',
    [('Bounded means continuous', '$T: X \\to Y$ linear is **bounded** if $\\|Tx\\| \\le C\\|x\\|$ for some $C$. The smallest such $C$ is the operator norm $$\\|T\\| = \\sup_{\\|x\\| \\le 1}\\|Tx\\|.$$ For linear maps: bounded $\\iff$ continuous $\\iff$ continuous at $0$. Bounded operators $B(X, Y)$ form a normed space, and a Banach space whenever $Y$ is complete.'),
     ('Computing norms', '- Matrices: on $(\\mathbb{R}^n, \\|\\cdot\\|_1)$, $\\|A\\|$ is the max column sum of $|a_{ij}|$; on $\\|\\cdot\\|_\\infty$, the max row sum; on $\\|\\cdot\\|_2$, the largest singular value $\\sqrt{\\lambda_{\\max}(A^TA)}$.\n- Multiplication by continuous $m$ on $C[0,1]$ or $L^p$: norm $\\sup|m|$.\n- Integral operator on $(C[0,1], \\|\\cdot\\|_\\infty)$: $\\|K\\| = \\max_x \\int_0^1|k(x, y)|\\,dy$.\n- Functional $f \\mapsto \\int g f$ on $(C[0,1], \\|\\cdot\\|_\\infty)$: norm $\\int|g|$.'),
     ('Worked example', '$A = \\begin{pmatrix} 2 & -1 \\\\ 3 & 4 \\end{pmatrix}$. Column sums of $|a_{ij}|$: $5, 5$, so $\\|A\\|_1 = 5$. Row sums: $3, 7$, so $\\|A\\|_\\infty = 7$. For the 2-norm, $A^TA = \\begin{pmatrix} 13 & 10 \\\\ 10 & 17 \\end{pmatrix}$ has largest eigenvalue $15 + \\sqrt{104}$, so $\\|A\\|_2 = \\sqrt{15 + 2\\sqrt{26}} \\approx 5.10$.'),
     ('The standard unbounded example', 'Differentiation on $C^1[0,1]$ with the sup norm: $f_n(x) = x^n$ has $\\|f_n\\|_\\infty = 1$ but $\\|f_n\'\\|_\\infty = n$. So $\\|D\\| = \\infty$. Unbounded operators are real and important (they\'re everywhere in PDE), but they can\'t be defined on a whole Banach space and be "nice" at the same time.')],
    ['Mixing up rows and columns for the 1-norm and $\\infty$-norm.', 'Thinking the 2-norm of a matrix is its largest eigenvalue. It\'s the largest **singular** value (they agree only for normal matrices).', 'Proving $\\|T\\| \\le C$ and stopping. To compute a norm you also need test vectors showing it\'s sharp.'],
    'Bounded $\\iff$ continuous.\n$\\|T\\| = \\sup_{\\|x\\| \\le 1}\\|Tx\\|$.\nUpper bound by estimate, lower bound by test vectors.\nDifferentiation is the classic unbounded operator.')


# ------------------------------------------------------------------ 3. Hahn-Banach
TF_HB = [
    ('In a normed space $X \\ne \\{0\\}$, for every $x \\ne 0$ there is $f \\in X^*$ with $\\|f\\| = 1$ and $f(x) = \\|x\\|$.', True, 'Define $f(tx) = t\\|x\\|$ on $\\operatorname{span}\\{x\\}$ (norm 1) and extend by Hahn-Banach without increasing the norm.'),
    ('Norm-preserving Hahn-Banach extensions are always unique.', False, 'In $(\\mathbb{R}^2, \\|\\cdot\\|_\\infty)$, $f(t, t) = t$ on the diagonal has norm 1, and both $g(x, y) = x$ and $g(x, y) = y$ are norm-1 extensions. Uniqueness holds in Hilbert spaces (and more generally when the dual is strictly convex).'),
    ('The Hahn-Banach theorem requires the space to be complete.', False, 'Hahn-Banach works in any normed space (in fact any real vector space with a sublinear functional). Completeness is needed for Baire-category results like the uniform boundedness principle, not for Hahn-Banach.'),
    ('$X^*$ separates the points of a normed space $X$: if $x \\ne y$ there is $f \\in X^*$ with $f(x) \\ne f(y)$.', True, 'Apply the norming functional to $x - y \\ne 0$: $f(x - y) = \\|x - y\\| \\ne 0$.'),
    ('For every $x$ in a normed space, $\\|x\\| = \\sup\\{|f(x)| : f \\in X^*, \\|f\\| \\le 1\\}$.', True, '$\\le$ is attained by the norming functional from Hahn-Banach, and $|f(x)| \\le \\|f\\|\\,\\|x\\| \\le \\|x\\|$ gives $\\ge$. So $X$ embeds isometrically in $X^{**}$.'),
    ('A subspace $M$ of a normed space is dense if the only bounded functional vanishing on $M$ is $0$.', True, 'If $\\overline{M} \\ne X$, pick $x \\notin \\overline{M}$; Hahn-Banach gives $f$ with $f|_M = 0$ and $f(x) = \\operatorname{dist}(x, M) > 0$.'),
    ('If $M$ is a closed subspace and $x \\notin M$, there is $f \\in X^*$ with $f|_M = 0$, $\\|f\\| = 1$ and $f(x) = \\operatorname{dist}(x, M)$.', True, 'Define $f(m + tx) = t\\,d$ on $M \\oplus \\operatorname{span}\\{x\\}$; it has norm 1 because $\\|m + tx\\| \\ge |t| d$. Then extend.'),
]


def g_hb(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['fnorm', 'ext', 'tf'], 'hb1')
        if kind == 'fnorm':
            n = r.choice([2, 3])
            v = [rnd(r, -4, 4) for _ in range(n)]
            if sum(1 for a in v if a) < 2:
                return None
            c = rnd(r, -6, 6, (0,))
            p = r.choice([1, 2, oo])
            val = abs(c) / pn(v, p)
            q = 'In $(\\mathbb{R}^{%d}, \\|\\cdot\\|_{%s})$ let $M = \\operatorname{span}\\{v\\}$ with $v = %s$, and define $f(tv) = %d t$ on $M$. Any Hahn-Banach extension $g$ of $f$ to $\\mathbb{R}^{%d}$ with $\\|g\\| = \\|f\\|$ has what norm?' % (n, ptex(p), vtex(v), c, n)
            sol = 'On $M$, $|f(tv)| = %d|t|$ and $\\|tv\\|_{%s} = |t|\\,\\|v\\|_{%s} = |t|\\cdot %s$. So $$\\|f\\| = \\frac{%d}{%s} = %s,$$ and a norm-preserving extension has exactly this norm.' % (abs(c), ptex(p), ptex(p), L(pn(v, p)), abs(c), L(pn(v, p)), L(val))
            return P(1, 'hb-fnorm', q, numv(val), sol)
        if kind == 'ext':
            a, b = r.sample([1, 2, 3, 4, 5], 2)
            c = rnd(r, -6, 6, (0,))
            k = R(c, a + b)
            opts = ['$g(x, y) = %sx %s %sy$' % (cf(k), '+' if k > 0 else '-', cf(abs(k))), '$g(x, y) = %sx$' % cf(R(c, a)), '$g(x, y) = %sy$' % cf(R(c, b)), '$g(x, y) = %sx %s %sy$' % (cf(k), '-' if k > 0 else '+', cf(abs(k)))]
            opts = [o.replace('+ -', '- ') for o in opts]
            order = list(range(4)); r.shuffle(order)
            q = 'In $(\\mathbb{R}^2, \\|\\cdot\\|_1)$, let $M = \\operatorname{span}\\{(%d, %d)\\}$ and $f(t(%d, %d)) = %d t$. Which functional is a norm-preserving extension of $f$ to $\\mathbb{R}^2$?' % (a, b, a, b, c)
            sol = 'The dual of $\\|\\cdot\\|_1$ is $\\|\\cdot\\|_\\infty$: $g(x, y) = \\alpha x + \\beta y$ has $\\|g\\| = \\max(|\\alpha|, |\\beta|)$.\n- $\\|f\\| = \\frac{|%d|}{\\|(%d, %d)\\|_1} = %s$.\n- $g$ extends $f$ iff $%s\\alpha + %s\\beta = %d$.\n- Since $|%s\\alpha + %s\\beta| \\le %d\\max(|\\alpha|, |\\beta|)$ with equality only when $\\alpha = \\beta$, the only extension with norm $%s$ is $\\alpha = \\beta = %s$.\nThe options $%sx$ and $%sy$ extend $f$ but have bigger norm, and the last one doesn\'t even agree with $f$ on $M$.' % (
                c, a, b, L(abs(k)), cf(a), cf(b), c, cf(a), cf(b), a + b, L(abs(k)), L(k), cf(R(c, a)), cf(R(c, b)))
            return P(1, 'hb-ext', q, CHOICE([opts[i] for i in order], order.index(0)), sol)
        return TF(1, 'hb-tf', r, TF_HB)
    kind = kind_of(tier, ['dist', 'proof', 'dist'], 'hb2')
    if kind == 'dist':
        v = [rnd(r, -4, 4), rnd(r, -4, 4)]
        xx = [rnd(r, -6, 6), rnd(r, -6, 6)]
        if v[0] == 0 or v[1] == 0:
            return None
        det = v[1] * xx[0] - v[0] * xx[1]
        if det == 0:
            return None
        p = r.choice([1, 2, oo])
        qd = conj(p)
        val = sp.nsimplify(abs(det) / pn([v[1], -v[0]], qd))
        # direct minimization of ||x - t v||_p
        if p == 2:
            direct = sp.sqrt(sp.Rational(det ** 2, v[0] ** 2 + v[1] ** 2))
        else:
            cands = {R(xx[0], v[0]), R(xx[1], v[1])}
            for s in (1, -1):
                if v[0] - s * v[1] != 0:
                    cands.add(R(xx[0] - s * xx[1], v[0] - s * v[1]))
            direct = min((pn([xx[0] - tt * v[0], xx[1] - tt * v[1]], p) for tt in cands), key=float)
        assert sp.simplify(direct - val) == 0
        q = 'In $(\\mathbb{R}^2, \\|\\cdot\\|_{%s})$, find the distance from $x = %s$ to the line $M = \\operatorname{span}\\{%s\\}$.' % (ptex(p), vtex(xx), vtex(v))
        sol = 'Hahn-Banach duality: $\\operatorname{dist}(x, M) = \\max\\{|f(x)| : \\|f\\|_* \\le 1, f|_M = 0\\}$. The functionals vanishing on $M$ are multiples of $f(x_1, x_2) = %d x_1 %s %d x_2$, and the dual norm of $\\|\\cdot\\|_{%s}$ is $\\|\\cdot\\|_{%s}$, so $\\|f\\|_* = \\|(%d, %d)\\|_{%s} = %s$. Hence $$\\operatorname{dist}(x, M) = \\frac{|f(x)|}{\\|f\\|_*} = \\frac{%d}{%s} = %s$$ (You can check this by minimizing $\\|x - tv\\|_{%s}$ over $t$ directly.)' % (
            v[1], '-' if v[0] > 0 else '+', abs(v[0]), ptex(p), ptex(qd), v[1], -v[0], ptex(qd), L(pn([v[1], -v[0]], qd)), abs(det), L(pn([v[1], -v[0]], qd)), L(val), ptex(p))
        return P(2, 'hb-dist', q, numv(val), sol)
    form = r.choice(['inf', 'inf', 'sep', 'dense', 'norming'])
    if form == 'inf':
        a, b = r.sample([1, 2, 3, 4, 5, 6], 2)
        if a < b:
            a, b = b, a
        c = rnd(r, 1, 6)
        q = 'In $(\\mathbb{R}^2, \\|\\cdot\\|_\\infty)$ let $M = \\operatorname{span}\\{(%d, %d)\\}$ and $f(t(%d, %d)) = %d t$. Find all norm-preserving extensions of $f$ to $\\mathbb{R}^2$, and prove your answer.' % (a, b, a, b, c)
        show = ('The dual norm of $\\|\\cdot\\|_\\infty$ on $\\mathbb{R}^2$ is $\\|\\cdot\\|_1$: $g(x, y) = \\alpha x + \\beta y$ has $\\|g\\| = |\\alpha| + |\\beta|$.\n'
                'On $M$: $\\|t(%d, %d)\\|_\\infty = %d|t|$, so $\\|f\\| = \\frac{%d}{%d}$.\n'
                '$g$ extends $f$ iff $%d\\alpha + %d\\beta = %d$. Then $$%d = |%d\\alpha + %d\\beta| \\le %d|\\alpha| + %d|\\beta| \\le %d(|\\alpha| + |\\beta|),$$ so $\\|g\\| \\ge \\frac{%d}{%d}$, with equality only if $%d|\\beta| = %d|\\beta|$, i.e. $\\beta = 0$ (because $%d < %d$). Then $\\alpha = \\frac{%d}{%d}$.\n'
                'So there is exactly one norm-preserving extension: $g(x, y) = %s x$.') % (a, b, a, c, a, a, b, c, c, a, b, a, b, a, c, a, b, a, b, a, c, a, L(R(c, a)))
        sol = 'Strategy: identify the dual norm ($\\ell^\\infty$ and $\\ell^1$ are dual on $\\mathbb{R}^2$), write the extension condition as a linear equation, and see when the triangle-inequality estimate is tight. Uniqueness here comes from $%d \\ne %d$; on the diagonal ($a = b$) there would be infinitely many extensions.' % (a, b)
        return P(2, 'hb-proof', q, SELF(show), sol)
    if form == 'sep':
        q = 'Let $X$ be a normed space and $x \\ne y$ in $X$. Use the Hahn-Banach theorem to prove there is $f \\in X^*$ with $f(x) \\ne f(y)$ and $\\|f\\| = 1$.'
        show = 'Let $z = x - y \\ne 0$. On $M = \\operatorname{span}\\{z\\}$ define $f_0(tz) = t\\|z\\|$. Then $|f_0(tz)| = \\|tz\\|$, so $\\|f_0\\| = 1$. By Hahn-Banach there is $f \\in X^*$ extending $f_0$ with $\\|f\\| = \\|f_0\\| = 1$. Then $f(x) - f(y) = f(z) = \\|z\\| \\ne 0$.'
        sol = 'Strategy: reduce to a single nonzero vector, define the obvious functional on its span, and extend without increasing the norm.'
    elif form == 'dense':
        q = 'Let $M$ be a subspace of a normed space $X$. Prove: $M$ is dense in $X$ if and only if every $f \\in X^*$ that vanishes on $M$ is zero.'
        show = '($\\Rightarrow$) If $f|_M = 0$ and $f$ is continuous, then $f$ vanishes on $\\overline{M} = X$.\n($\\Leftarrow$) Suppose $\\overline{M} \\ne X$; pick $x_0 \\notin \\overline{M}$ and let $d = \\operatorname{dist}(x_0, \\overline{M}) > 0$. On $N = \\overline{M} + \\operatorname{span}\\{x_0\\}$ define $f_0(m + tx_0) = td$ (well defined since $x_0 \\notin \\overline{M}$). For $t \\ne 0$, $\\|m + tx_0\\| = |t|\\,\\|x_0 + m/t\\| \\ge |t|d$, so $|f_0(m + tx_0)| \\le \\|m + tx_0\\|$ and $\\|f_0\\| \\le 1$. Extend by Hahn-Banach to $f \\in X^*$. Then $f|_M = 0$ but $f(x_0) = d \\ne 0$, contradicting the hypothesis.'
        sol = 'Strategy: one direction is continuity. For the other, a point at positive distance from $\\overline{M}$ lets you build a functional killing $M$ but not that point, then Hahn-Banach extends it.'
    else:
        q = 'Prove that for every $x$ in a normed space $X$, $$\\|x\\| = \\sup\\{|f(x)| : f \\in X^*, \\|f\\| \\le 1\\},$$ and that the supremum is attained. Conclude that $J: X \\to X^{**}$, $J(x)(f) = f(x)$, is an isometry.'
        show = 'If $\\|f\\| \\le 1$ then $|f(x)| \\le \\|f\\|\\,\\|x\\| \\le \\|x\\|$, so the sup is at most $\\|x\\|$. For $x = 0$ it is $0$. For $x \\ne 0$, Hahn-Banach gives $f$ with $\\|f\\| = 1$ and $f(x) = \\|x\\|$ (extend $tx \\mapsto t\\|x\\|$ from the span of $x$), so the sup is attained and equals $\\|x\\|$.\nFor $J$: $J(x)$ is linear in $f$ with $|J(x)(f)| \\le \\|x\\|\\,\\|f\\|$, so $J(x) \\in X^{**}$ and $\\|J(x)\\| = \\sup_{\\|f\\| \\le 1}|f(x)| = \\|x\\|$. $J$ is clearly linear, so it is an isometric embedding.'
        sol = 'Strategy: the easy inequality is $|f(x)| \\le \\|f\\|\\,\\|x\\|$; the hard one needs a norming functional, which is exactly what Hahn-Banach produces.'
    return P(2, 'hb-proof', q, SELF(show), sol)


L_HB = lesson(
    'Hahn-Banach says bounded linear functionals can be extended from a subspace to the whole space without increasing their norm. Its real job is to guarantee the dual space $X^*$ is big enough to be useful.',
    [('The theorem', '**Hahn-Banach (normed version).** Let $M$ be a subspace of a normed space $X$ and $f: M \\to \\mathbb{R}$ (or $\\mathbb{C}$) a bounded linear functional. Then there is $g \\in X^*$ with $g|_M = f$ and $\\|g\\| = \\|f\\|$.\nThe general version dominates $f$ by a sublinear functional $p$; the proof extends one dimension at a time and uses Zorn\'s lemma. No completeness needed.'),
     ('Consequences', '- For $x \\ne 0$ there is $f$ with $\\|f\\| = 1$, $f(x) = \\|x\\|$.\n- $\\|x\\| = \\max_{\\|f\\| \\le 1}|f(x)|$, so $X \\hookrightarrow X^{**}$ isometrically.\n- $X^*$ separates points.\n- Distance formula: $\\operatorname{dist}(x, M) = \\max\\{|f(x)| : \\|f\\| \\le 1, f|_M = 0\\}$ for a closed subspace $M$.\n- $M$ is dense iff no nonzero functional vanishes on it.'),
     ('Worked example', 'In $(\\mathbb{R}^2, \\|\\cdot\\|_1)$, take $M = \\operatorname{span}\\{(1, 2)\\}$ and $f(t, 2t) = 6t$. Since $\\|(t, 2t)\\|_1 = 3|t|$, $\\|f\\| = 2$. The dual norm is $\\|(\\alpha, \\beta)\\|_\\infty$, and extensions satisfy $\\alpha + 2\\beta = 6$. Norm 2 forces $\\alpha = \\beta = 2$, so $g(x, y) = 2x + 2y$ is the unique norm-preserving extension.\nDistance from $x = (3, 1)$ to $\\operatorname{span}\\{(1, 1)\\}$ in $\\|\\cdot\\|_2$: functionals vanishing on the line are multiples of $f(x_1, x_2) = x_1 - x_2$, with $\\|f\\| = \\sqrt2$, so the distance is $\\frac{|3 - 1|}{\\sqrt 2} = \\sqrt2$.'),
     ('Non-uniqueness', 'Extensions are usually not unique. In $(\\mathbb{R}^2, \\|\\cdot\\|_\\infty)$, $f(t, t) = t$ has norm 1 on the diagonal, and $g = x$, $g = y$, and every convex combination of them are norm-1 extensions. In a Hilbert space the extension is unique: it\'s $\\langle \\cdot, y\\rangle$ with $y$ in $\\overline{M}$.')],
    ['Forgetting that the extension must keep the **same** norm; any linear extension exists trivially in finite dimensions, the point is the norm.', 'Using the wrong dual norm: $\\ell^1$ and $\\ell^\\infty$ are dual to each other, $\\ell^p$ pairs with $\\ell^q$, $\\frac1p + \\frac1q = 1$.', 'Thinking Hahn-Banach needs completeness.'],
    'Extend functionals, keep the norm.\nNorming functionals: $f(x) = \\|x\\|$, $\\|f\\| = 1$.\n$\\operatorname{dist}(x, M) = \\max\\{|f(x)| : \\|f\\| \\le 1, f \\perp M\\}$.\nExtensions need not be unique.')


# ------------------------------------------------------------------ 4. uniform boundedness
TF_UBP = [
    ('If $X$ is a Banach space and $\\{T_\\alpha\\} \\subset B(X, Y)$ satisfies $\\sup_\\alpha \\|T_\\alpha x\\| < \\infty$ for each $x$, then $\\sup_\\alpha \\|T_\\alpha\\| < \\infty$.', True, 'This is the uniform boundedness principle (Banach-Steinhaus). The proof uses the Baire category theorem on the closed sets $\\{x : \\sup_\\alpha\\|T_\\alpha x\\| \\le n\\}$.'),
    ('The uniform boundedness principle holds for families of operators on any normed space, complete or not.', False, 'On $c_{00}$ with the sup norm, $\\varphi_n(x) = n x_n$ is pointwise bounded (each $x$ has finitely many nonzero terms) but $\\|\\varphi_n\\| = n$. Completeness of the domain is essential.'),
    ('If $T_n \\in B(X, Y)$, $X$ is Banach, and $T_n x$ converges for every $x$, then $Tx = \\lim T_n x$ defines a bounded operator.', True, 'Convergent sequences are bounded, so UBP gives $\\sup\\|T_n\\| = C < \\infty$, and then $\\|Tx\\| \\le C\\|x\\|$.'),
    ('If $T_n x \\to Tx$ for every $x$, then $\\|T_n - T\\| \\to 0$.', False, 'Pointwise (strong) convergence is weaker than norm convergence. The projections $P_n$ onto the first $n$ coordinates of $\\ell^2$ converge to $I$ pointwise, but $\\|P_n - I\\| = 1$ for all $n$.'),
    ('A weakly convergent sequence in a normed space is bounded.', True, 'View $x_n$ as functionals on the Banach space $X^*$ via $f \\mapsto f(x_n)$; they are pointwise bounded, so UBP on $X^*$ (which is always complete) gives $\\sup\\|x_n\\| < \\infty$.'),
    ('The Baire category theorem says a complete metric space is not a countable union of nowhere dense sets.', True, 'That is exactly the version used to prove the uniform boundedness, open mapping and closed graph theorems.'),
]


def g_ubp(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['norm', 'tf', 'norm'], 'ub1')
        if kind == 'norm':
            N = rnd(r, 2, 30)
            p = r.choice([1, 2, 3, R(3, 2), oo, 4])
            qd = conj(p)
            val = sp.nsimplify(sp.Integer(N) ** (1 / qd)) if qd != oo else sp.Integer(1)
            sp_ = 'c_0' if p == oo and r.random() < 0.5 else '\\ell^{%s}' % ptex(p)
            q = 'Let $\\varphi_N(x) = x_1 + x_2 + \\cdots + x_N$ on $%s$. Find $\\|\\varphi_N\\|$ for $N = %d$.' % (sp_, N)
            sol = '$\\varphi_N(x) = \\sum_{k \\le N} a_k x_k$ with $a = (1, \\dots, 1, 0, \\dots)$ ($N$ ones). Its norm on $\\ell^p$ (or $c_0$, for $p = \\infty$) is $\\|a\\|_q$ with $\\frac1p + \\frac1q = 1$, here $q = %s$. $$\\|a\\|_{%s} = %s$$ %s' % (
                ptex(qd), ptex(qd), ('N^{1/%s} = %s' % (ptex(qd), L(val))) if qd != oo else '1',
                'These norms are bounded in $N$.' if qd == oo else 'These norms blow up as $N \\to \\infty$, so by uniform boundedness some $x$ has $\\sup_N|\\varphi_N(x)| = \\infty$: the series $\\sum x_k$ fails to converge for some $x$ in the space.')
            return P(1, 'ub-norm', q, numv(val), sol)
        return TF(1, 'ub-tf', r, TF_UBP)
    kind = kind_of(tier, ['sup', 'proof', 'sup'], 'ub2')
    if kind == 'sup':
        cname, cseq = r.choice([('\\frac1k', 1 / kk), ('\\frac{1}{k^2}', 1 / kk ** 2), ('2^{-k}', sp.Integer(2) ** (-kk)), ('3^{-k}', sp.Integer(3) ** (-kk)), ('\\frac{1}{\\sqrt k}', 1 / sp.sqrt(kk)), ('\\frac{1}{k^3}', 1 / kk ** 3)])
        p = r.choice([1, 2, oo])
        qd = conj(p)
        if qd == oo:
            val = cseq.subs(kk, 1)
        elif qd == 1:
            val = sp.summation(cseq, (kk, 1, oo))
        else:
            val = sp.sqrt(sp.summation(cseq ** 2, (kk, 1, oo)))
        val = sp.simplify(val)
        sp_ = '\\ell^{%s}' % ptex(p) if p != oo else 'c_0'
        q = 'On $%s$ let $\\varphi_N(x) = \\displaystyle\\sum_{k=1}^{N} %s\\, x_k$. Find $\\sup_N \\|\\varphi_N\\|$ (type infinity if it is unbounded).' % (sp_, cname)
        if val == oo or not val.is_finite:
            ans = NUMINF(None)
            tail = 'That sum diverges, so $\\sup_N\\|\\varphi_N\\| = \\infty$. Since $%s$ is a Banach space, uniform boundedness says the $\\varphi_N$ cannot be pointwise bounded: there is $x \\in %s$ for which $\\sum %s x_k$ diverges.' % (sp_, sp_, cname)
        else:
            ans = NUMINF(val, show='$%s$' % L(val) if val.is_Rational else '$%s \\approx %s$' % (L(val), num_str(float(val), 4)))
            tail = 'So the norms are uniformly bounded by $%s$, consistent with $\\sum %s x_k$ converging for every $x$.' % (L(val), cname)
        sol = 'On $%s$, the functional $x \\mapsto \\sum_{k \\le N} c_k x_k$ has norm $\\|(c_1, \\dots, c_N)\\|_{%s}$ (the dual exponent of $%s$ is $%s$). These increase with $N$ to $\\|c\\|_{%s}$, where $c_k = %s$.\n$$\\|c\\|_{%s} = %s$$ %s' % (
            sp_, ptex(qd), ptex(p), ptex(qd), ptex(qd), cname, ptex(qd),
            ('\\sup_k %s = %s' % (cname, L(val))) if qd == oo else ('\\sum_k %s = %s' % (cname, L(val))) if qd == 1 else ('\\Big(\\sum_k \\big(%s\\big)^2\\Big)^{1/2} = %s' % (cname, L(val))), tail)
        return P(2, 'ub-sup', q, ans, sol)
    form = r.choice(['dual', 'dual', 'c00', 'div'])
    if form == 'dual':
        p = r.choice([1, 2, 3, R(3, 2), 4])
        qd = conj(p)
        q = 'Let $p = %s$ and $\\frac1p + \\frac1q = 1$. Suppose $a = (a_k)$ is a sequence such that $\\sum_k a_k x_k$ converges for every $x \\in \\ell^{%s}$. Use the uniform boundedness principle to prove $a \\in \\ell^{%s}$.' % (ptex(p), ptex(p), ptex(qd))
        show = ('Define $\\varphi_N(x) = \\sum_{k=1}^N a_k x_k$ on $\\ell^{%s}$. Each $\\varphi_N$ is bounded with $\\|\\varphi_N\\| = \\|(a_1, \\dots, a_N)\\|_{%s}$ (Holder gives $\\le$; the vector $x_k = \\overline{\\operatorname{sign}(a_k)}%s$ for $k \\le N$ gives equality). '
                'For each fixed $x$, $\\varphi_N(x)$ converges, so $\\sup_N|\\varphi_N(x)| < \\infty$. Since $\\ell^{%s}$ is a Banach space, the uniform boundedness principle gives $C = \\sup_N\\|\\varphi_N\\| < \\infty$. '
                'So $\\|(a_1, \\dots, a_N)\\|_{%s} \\le C$ for every $N$, and letting $N \\to \\infty$, $\\|a\\|_{%s} \\le C < \\infty$.') % (
            ptex(p), ptex(qd), '' if qd == oo else ('|a_k|' if qd - 1 == 1 else '|a_k|^{%s}' % L(qd - 1)), ptex(p), ptex(qd), ptex(qd))
        if qd == oo:
            show = show.replace('the vector $x_k = \\overline{\\operatorname{sign}(a_k)}$ for $k \\le N$ gives equality', 'testing on $x = e_k$ for the $k \\le N$ maximizing $|a_k|$ gives equality')
        sol = 'Strategy: truncate the series to get a sequence of bounded functionals, observe pointwise boundedness from convergence, then let UBP turn that into a uniform bound on their norms, which are truncated $\\ell^q$ norms of $a$.'
        return P(2, 'ub-proof', q, SELF(show), sol)
    if form == 'c00':
        m = r.choice([1, 2, 3])
        q = 'Let $c_{00}$ be the finitely supported sequences with the sup norm, and $\\varphi_n(x) = n^{%d}x_n$. Show the family $\\{\\varphi_n\\}$ is pointwise bounded but not uniformly bounded, and explain why this does not contradict the uniform boundedness principle.' % m
        q = q.replace('n^{1}', 'n')
        show = ('**Pointwise bounded:** fix $x \\in c_{00}$; then $x_n = 0$ for $n > N_x$, so $\\sup_n|\\varphi_n(x)| = \\max_{n \\le N_x} n^{%d}|x_n| < \\infty$.\n'
                '**Norms:** $|\\varphi_n(x)| \\le n^{%d}\\|x\\|_\\infty$ and $\\varphi_n(e_n) = n^{%d}$ with $\\|e_n\\|_\\infty = 1$, so $\\|\\varphi_n\\| = n^{%d} \\to \\infty$.\n'
                '**No contradiction:** the uniform boundedness principle requires the domain to be a Banach space (it uses Baire category). $c_{00}$ is not complete: it is a countable union of the finite-dimensional, nowhere dense subspaces $\\operatorname{span}\\{e_1, \\dots, e_N\\}$.') % (m, m, m, m)
        show = show.replace('n^{1}', 'n')
        sol = 'Strategy: finitely supported sequences make every pointwise sup a finite max, while the unit vectors show the norms grow. The missing hypothesis is completeness.'
        return P(2, 'ub-proof', q, SELF(show), sol)
    s = r.choice([1, R(1, 2), R(1, 3), R(2, 3)])
    cname = '\\frac1k' if s == 1 else '\\frac{1}{k^{%s}}' % L(s)
    q = 'Use the uniform boundedness principle to prove there is a sequence $x \\in c_0$ (sup norm) such that $\\displaystyle\\sum_k %s\\, x_k$ diverges.' % cname
    show = ('Let $\\varphi_N(x) = \\sum_{k=1}^N %s x_k$ on the Banach space $c_0$. Then $\\|\\varphi_N\\| = \\sum_{k=1}^N %s$: $\\le$ is the triangle inequality, and $x = e_1 + \\cdots + e_N \\in c_0$ (norm 1) gives equality. '
            'Since $s = %s \\le 1$, $\\sum_k %s = \\infty$, so $\\sup_N\\|\\varphi_N\\| = \\infty$. If $\\sum_k %s x_k$ converged for every $x \\in c_0$, the family $\\{\\varphi_N\\}$ would be pointwise bounded, and UBP would force $\\sup_N\\|\\varphi_N\\| < \\infty$. Contradiction. So some $x \\in c_0$ makes the series diverge.') % (cname, cname, L(s), cname, cname)
    sol = 'Strategy: proof by contradiction. Partial-sum functionals on $c_0$ have norms equal to the partial sums of $\\sum %s$, which diverge; UBP turns "norms unbounded" into "some $x$ where the partial sums are unbounded."' % cname
    return P(2, 'ub-proof', q, SELF(show), sol)


L_UBP = lesson(
    'The uniform boundedness principle says that, on a Banach space, a family of operators that is bounded at each point separately is bounded uniformly. Pointwise control upgrades to norm control for free, thanks to completeness.',
    [('The theorem', '**Uniform boundedness (Banach-Steinhaus).** Let $X$ be a Banach space, $Y$ a normed space, and $\\{T_\\alpha\\} \\subset B(X, Y)$. If $\\sup_\\alpha\\|T_\\alpha x\\| < \\infty$ for every $x \\in X$, then $\\sup_\\alpha\\|T_\\alpha\\| < \\infty$.\n**Proof idea:** the sets $E_n = \\{x : \\sup_\\alpha\\|T_\\alpha x\\| \\le n\\}$ are closed and cover $X$. By Baire, some $E_n$ contains a ball $B(x_0, r)$, and then $\\|T_\\alpha z\\| \\le 2n/r$ for all $\\|z\\| \\le 1$.'),
     ('Typical uses', '- If $T_n x$ converges for every $x$, the limit operator is bounded.\n- Weakly convergent sequences are bounded.\n- Divergence results by contradiction: if the norms of partial-sum functionals blow up, some element makes the sums blow up. This is how one shows there is a continuous function whose Fourier series diverges at a point.'),
     ('Worked example', 'On $\\ell^2$, $\\varphi_N(x) = \\sum_{k \\le N} x_k$ has $\\|\\varphi_N\\| = \\|(1, \\dots, 1)\\|_2 = \\sqrt N \\to \\infty$. So there is $x \\in \\ell^2$ with $\\sup_N|\\sum_{k \\le N}x_k| = \\infty$ (for instance $x_k = \\frac1k$). On $\\ell^1$ the same functionals have norm $1$, and $\\sum x_k$ converges for every $x \\in \\ell^1$.'),
     ('Completeness matters', 'On $c_{00}$ with the sup norm, $\\varphi_n(x) = n x_n$ is pointwise bounded (finitely many nonzero terms) with $\\|\\varphi_n\\| = n$. No contradiction: $c_{00}$ isn\'t complete.')],
    ['Dropping the completeness of the domain.', 'Concluding norm convergence $\\|T_n - T\\| \\to 0$ from pointwise convergence. UBP gives boundedness, not norm convergence.', 'Using the wrong dual exponent when computing norms of functionals on $\\ell^p$.'],
    'Banach domain + pointwise bounded $\\Rightarrow$ uniformly bounded.\nProof: Baire category.\nUnbounded norms $\\Rightarrow$ some point where things blow up.')


# ------------------------------------------------------------------ 5. open mapping and closed graph
TF_OM = [
    ('A bounded linear bijection between Banach spaces has a bounded inverse.', True, 'This is the bounded inverse theorem, a corollary of the open mapping theorem: $T$ is open, so $T^{-1}$ is continuous.'),
    ('A bounded linear surjection between Banach spaces maps open sets to open sets.', True, 'That is the open mapping theorem. Its proof uses Baire category on the target to show $T(B_X)$ contains a ball around $0$.'),
    ('The identity map from $(C[0,1], \\|\\cdot\\|_\\infty)$ to $(C[0,1], \\|\\cdot\\|_1)$ has a bounded inverse.', False, 'The identity is bounded ($\\|f\\|_1 \\le \\|f\\|_\\infty$) and bijective, but its inverse is unbounded: tall thin tents have small $L^1$ norm and sup norm 1. No contradiction, since $(C[0,1], \\|\\cdot\\|_1)$ is not complete.'),
    ('If a linear map $T: X \\to Y$ between Banach spaces has a closed graph, then $T$ is bounded.', True, 'That is the closed graph theorem: apply the bounded inverse theorem to the projection from the (complete) graph onto $X$.'),
    ('Differentiation $D: C^1[0,1] \\to C[0,1]$ with sup norms on both has a closed graph, so it is bounded.', False, 'It does have a closed graph (if $f_n \\to f$ and $f_n\' \\to g$ uniformly then $f\' = g$), but $(C^1[0,1], \\|\\cdot\\|_\\infty)$ is not a Banach space, so the closed graph theorem doesn\'t apply. And $D$ is unbounded.'),
    ('If two norms on a vector space are both complete and $\\|x\\|_a \\le C\\|x\\|_b$, then they are equivalent.', True, 'The identity $(X, \\|\\cdot\\|_b) \\to (X, \\|\\cdot\\|_a)$ is a bounded bijection between Banach spaces, so its inverse is bounded.'),
    ('An injective bounded operator between Banach spaces always has a bounded inverse on its range.', False, '$T x = (x_n/n)$ on $\\ell^2$ is injective, but $\\|Te_n\\| = \\frac1n$ while $\\|e_n\\| = 1$, so $T^{-1}$ is unbounded on the range. The range isn\'t closed, so the range is not a Banach space.'),
]


def g_open(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['inv', 'diag', 'tf'], 'om1')
        if kind == 'inv':
            A = rmat(r, 2, -4, 4)
            Ai = A.inv()
            p = r.choice([1, oo])
            if p == 1:
                sums = [sum(abs(Ai[i, j]) for i in range(2)) for j in range(2)]
            else:
                sums = [sum(abs(Ai[i, j]) for j in range(2)) for i in range(2)]
            val = max(sums)
            q = 'Let $A = %s$ on $(\\mathbb{R}^2, \\|\\cdot\\|_{%s})$. Find the best constant $c$ in $\\|x\\|_{%s} \\le c\\,\\|Ax\\|_{%s}$, that is, $c = \\|A^{-1}\\|$.' % (mtex(A), ptex(p), ptex(p), ptex(p))
            sol = '$\\|x\\| = \\|A^{-1}Ax\\| \\le \\|A^{-1}\\|\\,\\|Ax\\|$, and equality is attained, so $c = \\|A^{-1}\\|$. $$A^{-1} = %s$$ Its absolute %s sums are $%s$, so $c = %s$.' % (mtex(Ai), 'column' if p == 1 else 'row', ', '.join(L(s) for s in sums), L(val))
            return P(1, 'om-inv', q, numv(val), sol)
        if kind == 'diag':
            a, b = r.sample(range(0, 7), 2)
            dn = (sp.Symbol('n') + a) / (sp.Symbol('n') + b)
            n_ = sp.Symbol('n')
            d1 = dn.subs(n_, 1)
            val = max(sp.Integer(1), 1 / d1, key=float)
            vals = [dn.subs(n_, m) for m in list(range(1, 50)) + [10 ** 6]]
            assert abs(float(max(1 / v for v in vals)) - float(val)) < 1e-4
            q = 'Let $T$ on $\\ell^2$ be the diagonal operator $(Tx)_n = \\dfrac{n + %d}{n + %d}x_n$. $T$ is invertible; find $\\|T^{-1}\\|$.' % (a, b)
            sol = '$T^{-1}$ is diagonal with entries $\\frac{n + %d}{n + %d}$, and the norm of a diagonal operator is the sup of the absolute entries. These %s in $n$, starting at $\\frac{%d}{%d}$ (at $n = 1$) and tending to $1$. So $$\\|T^{-1}\\| = %s$$' % (
                b, a, 'decrease' if b > a else 'increase', 1 + b, 1 + a, L(val))
            sol = sol.replace('\\frac{n + 0}', '\\frac{n}').replace('\\frac{%d}{1}' % (1 + b), str(1 + b))
            q = q.replace('n + 0', 'n')
            return P(1, 'om-diag', q, numv(val), sol)
        return TF(1, 'om-tf', r, TF_OM)
    kind = kind_of(tier, ['low', 'proof', 'proof'], 'om2')
    if kind == 'low':
        A = rmat(r, 2, -4, 4)
        lam = min(list((A.T * A).eigenvals()), key=float)
        val = sp.sqrt(lam)
        assert abs(float(val) - float(min(A.singular_values(), key=float))) < 1e-9
        q = 'Find the largest $c$ such that $\\|Ax\\|_2 \\ge c\\|x\\|_2$ for all $x \\in \\mathbb{R}^2$, where $A = %s$.' % mtex(A)
        sol = 'The best lower bound is the smallest singular value: $c = \\sqrt{\\lambda_{\\min}(A^TA)} = 1/\\|A^{-1}\\|_2$. $$A^TA = %s,$$ trace $%s$, determinant $%s$, so the smaller eigenvalue is $%s$ and $$c = %s \\approx %s$$' % (
            mtex(A.T * A), L((A.T * A).trace()), L((A.T * A).det()), L(lam), L(val), num_str(float(val), 4))
        return P(2, 'om-lower', q, numv(val), sol)
    form = r.choice(['diag', 'diag', 'ident', 'equiv', 'ht'])
    if form == 'diag':
        k = r.choice([1, 2, 3])
        p = r.choice([1, 2, oo])
        tx = 'x_n/n' if k == 1 else 'x_n/n^{%d}' % k
        q = 'Let $T: \\ell^{%s} \\to \\ell^{%s}$, $(Tx)_n = %s$. Show that $T$ is bounded and injective, that its range is %s, and that $T^{-1}$ (on the range) is unbounded. Why doesn\'t this contradict the bounded inverse theorem?' % (ptex(p), ptex(p), tx, 'dense but not closed' if p != oo else 'not closed')
        # clean, explicit version
        if p == oo:
            yex = 'y_n = n^{-%d/2}' % k if k > 1 else 'y_n = \\frac{1}{\\sqrt n}'
            yin = 'it is in $c_0 \\subset \\ell^\\infty$'
            rng = 'Its closure contains $c_0$ (finitely supported sequences are in the range), but the range sits inside $c_0$ and still misses $y$'
            xn = 'x_n = n^{%d}y_n = n^{%s}' % (k, L(R(k, 2)))
            why_out = 'it is unbounded'
        else:
            e_ = R(k, 2)
            yex = 'y_n = n^{-%s}' % L(e_ + 1)
            yin = 'it is in $\\ell^{%s}$ since $%s\\cdot %s > 1$' % (ptex(p), L(e_ + 1), ptex(p))
            rng = 'The range contains all finitely supported sequences, which are dense in $\\ell^{%s}$, but it misses $y$' % ptex(p)
            xn = 'x_n = n^{%d}y_n = n^{%s}' % (k, L(k - e_ - 1))
            ex_ = k - e_ - 1
            why_out = 'its terms do not tend to $0$' if ex_ >= 0 else '$\\sum_n n^{%s}$ diverges since $%s \\ge -1$' % (L(ex_ * p), L(ex_ * p))
            assert ex_ * p >= -1
        show = ('**Bounded, injective:** $|(Tx)_n| \\le |x_n|$, so $\\|T\\| \\le 1$; and $Tx = 0$ forces every $x_n = 0$.\n'
                '**Unbounded inverse:** $\\|Te_n\\| = n^{-%d} \\to 0$ while $\\|e_n\\| = 1$, so there is no $c$ with $\\|x\\| \\le c\\|Tx\\|$.\n'
                '**Range not closed:** take $%s$; %s. The only candidate preimage is $%s$, which is not in $\\ell^{%s}$ (%s). %s, so the range is dense but not closed.\n'
                '**No contradiction:** the bounded inverse theorem needs a bijection **between Banach spaces**. $T$ is not onto $\\ell^{%s}$, and its range with the $\\ell^{%s}$ norm is not complete (a non-closed subspace).') % (
            k, yex, yin, xn, ptex(p), why_out, rng, ptex(p), ptex(p))
        if p == oo:
            show = show.replace('dense but not closed', 'not closed (its closure is $c_0$)')
        sol = 'Strategy: test on unit vectors to kill any lower bound, then find an explicit $y$ whose would-be preimage $x_n = n^{%d}y_n$ is too big. The theorem\'s hypotheses (surjective, both spaces complete) are where it breaks.' % k
        return P(2, 'om-proof', q, SELF(show), sol)
    if form == 'ident':
        pp = r.choice([1, 2])
        if pp == 1:
            q = 'Show that the identity map $I: (C[0,1], \\|\\cdot\\|_\\infty) \\to (C[0,1], \\|\\cdot\\|_{1})$ is a bounded linear bijection whose inverse is unbounded, and explain which hypothesis of the open mapping theorem fails.'
            show = ('**Bounded:** $\\|f\\|_1 = \\int_0^1|f| \\le \\|f\\|_\\infty$, so $\\|I\\| \\le 1$. It is clearly a linear bijection.\n'
                    '**Inverse unbounded:** let $f_n$ be the tent with $f_n(0) = 1$, decreasing linearly to $0$ at $x = \\frac1n$, and $0$ after. Then $\\|f_n\\|_\\infty = 1$ but $\\|f_n\\|_1 = \\int_0^{1/n}(1 - nx)\\,dx = \\frac{1}{2n} \\to 0$. So $\\|I^{-1}g\\|_\\infty \\le c\\|g\\|_1$ fails for every $c$.\n'
                    '**Which hypothesis fails:** the open mapping (bounded inverse) theorem needs both spaces complete. $(C[0,1], \\|\\cdot\\|_1)$ is not complete; its completion is $L^1[0,1]$.')
            sol = 'Strategy: the easy inequality between norms gives boundedness; tall thin tents show the reverse inequality fails; then point at completeness.'
            return P(2, 'om-proof', q, SELF(show), sol)
        q = 'Show that the identity map $I: (C[0,1], \\|\\cdot\\|_\\infty) \\to (C[0,1], \\|\\cdot\\|_{%d})$ is a bounded linear bijection whose inverse is unbounded, and explain which hypothesis of the open mapping theorem fails.' % pp
        show = ('**Bounded:** $\\|f\\|_{%d} = \\left(\\int_0^1|f|^{%d}\\right)^{1/%d} \\le \\|f\\|_\\infty$, so $\\|I\\| \\le 1$. It is clearly a linear bijection.\n'
                '**Inverse unbounded:** let $f_n$ be the tent with $f_n(0) = 1$, decreasing linearly to $0$ at $x = \\frac1n$, and $0$ after. Then $\\|f_n\\|_\\infty = 1$ but $\\|f_n\\|_{%d}^{%d} = \\int_0^{1/n}(1 - nx)^{%d}dx = \\frac{1}{%d n} \\to 0$. So $\\|I^{-1}g\\|_\\infty \\le c\\|g\\|_{%d}$ fails for every $c$.\n'
                '**Which hypothesis fails:** the open mapping (bounded inverse) theorem needs both spaces complete. $(C[0,1], \\|\\cdot\\|_{%d})$ is not complete, its completion being $L^{%d}[0,1]$.') % (pp, pp, pp, pp, pp, pp, pp + 1, pp, pp, pp)
        sol = 'Strategy: the easy inequality between norms gives boundedness; tall thin tents show the reverse inequality fails; then point at completeness.'
        return P(2, 'om-proof', q, SELF(show), sol)
    if form == 'equiv':
        q = 'Let $\\|\\cdot\\|_a$ and $\\|\\cdot\\|_b$ be two norms on a vector space $X$, both making $X$ complete, with $\\|x\\|_a \\le C\\|x\\|_b$ for all $x$. Prove the norms are equivalent.'
        show = 'Consider $I: (X, \\|\\cdot\\|_b) \\to (X, \\|\\cdot\\|_a)$, the identity. It is linear, bijective, and bounded with $\\|I\\| \\le C$. Both spaces are Banach, so by the bounded inverse theorem (a corollary of open mapping) $I^{-1}$ is bounded: there is $D$ with $\\|x\\|_b \\le D\\|x\\|_a$. Together, $D^{-1}\\|x\\|_b \\le \\|x\\|_a \\le C\\|x\\|_b$.'
        sol = 'Strategy: phrase the comparison as boundedness of the identity map, then the bounded inverse theorem hands you the reverse inequality for free.'
        return P(2, 'om-proof', q, SELF(show), sol)
    q = 'Hellinger-Toeplitz: let $H$ be a Hilbert space and $T: H \\to H$ linear (defined everywhere) with $\\langle Tx, y\\rangle = \\langle x, Ty\\rangle$ for all $x, y$. Prove that $T$ is bounded.'
    show = 'By the closed graph theorem it suffices to show the graph is closed. Suppose $x_n \\to x$ and $Tx_n \\to z$. For every $y \\in H$, $$\\langle z, y\\rangle = \\lim\\langle Tx_n, y\\rangle = \\lim\\langle x_n, Ty\\rangle = \\langle x, Ty\\rangle = \\langle Tx, y\\rangle.$$ So $\\langle z - Tx, y\\rangle = 0$ for all $y$; take $y = z - Tx$ to get $z = Tx$. The graph is closed, $H$ is complete, so $T$ is bounded.'
    sol = 'Strategy: closed graph theorem. Symmetry lets you move $T$ onto the fixed vector $y$, where continuity of the inner product finishes the job. (Consequence: unbounded symmetric operators like $-\\frac{d^2}{dx^2}$ can only be defined on dense subspaces.)'
    return P(2, 'om-proof', q, SELF(show), sol)


L_OPEN = lesson(
    'The open mapping and closed graph theorems are two more Baire-category results. They say that, between Banach spaces, algebraic facts (onto, bijective, closed graph) force analytic ones (open, bounded inverse, bounded).',
    [('The theorems', '**Open mapping.** If $X, Y$ are Banach and $T \\in B(X, Y)$ is onto, then $T$ maps open sets to open sets.\n**Bounded inverse.** If $T \\in B(X, Y)$ is a bijection between Banach spaces, then $T^{-1}$ is bounded: $\\|x\\| \\le \\|T^{-1}\\|\\,\\|Tx\\|$.\n**Closed graph.** If $T: X \\to Y$ is linear between Banach spaces and its graph $\\{(x, Tx)\\}$ is closed in $X \\times Y$, then $T$ is bounded.\nTo check a closed graph: if $x_n \\to x$ and $Tx_n \\to y$, show $y = Tx$.'),
     ('Worked example', '$A = \\begin{pmatrix} 2 & 1 \\\\ 1 & 1 \\end{pmatrix}$ on $(\\mathbb{R}^2, \\|\\cdot\\|_\\infty)$: $A^{-1} = \\begin{pmatrix} 1 & -1 \\\\ -1 & 2 \\end{pmatrix}$ has max row sum $3$, so $\\|x\\|_\\infty \\le 3\\|Ax\\|_\\infty$ and $3$ is best. In infinite dimensions the theorem guarantees such a constant exists for any bounded bijection between Banach spaces, even when you can\'t compute it.'),
     ('Where it fails', '- $(Tx)_n = x_n/n$ on $\\ell^2$: injective and bounded, but $\\|Te_n\\| = \\frac1n$, so no bounded inverse. Not onto, and the range isn\'t closed.\n- The identity $(C[0,1], \\|\\cdot\\|_\\infty) \\to (C[0,1], \\|\\cdot\\|_1)$: bounded bijection, unbounded inverse. The target isn\'t complete.\n- Differentiation on $C^1[0,1]$ with the sup norm has a closed graph but is unbounded: the domain isn\'t complete.'),
     ('A useful corollary', 'Two complete norms on the same space, one dominating the other, are equivalent. And Hellinger-Toeplitz: an everywhere-defined symmetric operator on a Hilbert space is bounded.')],
    ['Applying the theorems without checking that both spaces are complete.', 'Confusing "closed graph" with "closed range" or "closed operator image of closed sets."', 'Thinking injective plus bounded implies bounded below.'],
    'Banach to Banach, onto $\\Rightarrow$ open.\nBijective $\\Rightarrow$ bounded inverse.\nClosed graph $\\Rightarrow$ bounded.\nCompleteness of both spaces is essential.')


# ------------------------------------------------------------------ 6. dual spaces and weak topologies
TF_DUAL = [
    ('In $\\ell^2$, the unit vectors $e_n$ converge weakly to $0$.', True, 'Every functional is $\\langle \\cdot, y\\rangle$ with $y \\in \\ell^2$, and $\\langle e_n, y\\rangle = y_n \\to 0$.'),
    ('In $\\ell^2$, the unit vectors $e_n$ converge in norm to $0$.', False, '$\\|e_n\\|_2 = 1$ for every $n$ (and $\\|e_n - e_m\\| = \\sqrt2$). Weak convergence does not imply norm convergence in infinite dimensions.'),
    ('The dual of $\\ell^1$ is isometrically $\\ell^\\infty$.', True, 'Each $y \\in \\ell^\\infty$ gives $x \\mapsto \\sum x_k y_k$ with norm $\\|y\\|_\\infty$, and every functional arises this way ($y_k = f(e_k)$).'),
    ('The dual of $\\ell^\\infty$ is $\\ell^1$.', False, '$\\ell^1$ embeds in $(\\ell^\\infty)^*$, but there are more functionals, such as Banach limits (Hahn-Banach extensions of $\\lim$ from the convergent sequences), which vanish on $c_0$.'),
    ('The dual of $c_0$ is $\\ell^1$.', True, 'For $f \\in c_0^*$, $y_k = f(e_k)$ gives $f(x) = \\sum x_k y_k$ and $\\|f\\| = \\|y\\|_1$ (test on $x = \\sum_{k \\le N}\\operatorname{sign}(y_k)e_k$).'),
    ('Weak limits are unique.', True, 'If $x_n \\rightharpoonup x$ and $x_n \\rightharpoonup x\'$ then $f(x) = f(x\')$ for all $f \\in X^*$, and $X^*$ separates points by Hahn-Banach.'),
    ('If $x_n \\rightharpoonup x$, then $\\|x\\| \\le \\liminf\\|x_n\\|$.', True, 'Pick $f$ with $\\|f\\| = 1$, $f(x) = \\|x\\|$. Then $\\|x\\| = \\lim f(x_n) \\le \\liminf\\|x_n\\|$. The norm is weakly lower semicontinuous.'),
    ('In $\\ell^1$, the unit vectors $e_n$ converge weakly to $0$.', False, 'Test against $y = (1, 1, 1, \\dots) \\in \\ell^\\infty = (\\ell^1)^*$: $\\langle e_n, y\\rangle = 1$ for all $n$. (In fact, in $\\ell^1$ weakly convergent sequences converge in norm: Schur\'s theorem.)'),
    ('For $1 < p < \\infty$, $(\\ell^p)^* \\cong \\ell^q$ with $\\frac1p + \\frac1q = 1$.', True, 'The pairing is $\\langle x, y\\rangle = \\sum x_k y_k$, Holder gives $|\\langle x, y\\rangle| \\le \\|x\\|_p\\|y\\|_q$, and $x_k = \\operatorname{sign}(y_k)|y_k|^{q-1}$ shows it is sharp.'),
]


def g_dual(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['conj', 'fnorm', 'tf', 'fnorm'], 'dw1')
        if kind == 'conj':
            p = sp.nsimplify(r.choice([1, R(3, 2), 2, 3, 4, R(5, 4), R(6, 5), 5, R(4, 3), 6, R(7, 3)]))
            qd = conj(p)
            q = 'What is the dual exponent $q$ of $p = %s$, so that $(L^{%s})^* \\cong L^q$ (on a $\\sigma$-finite measure space)? Type infinity if it is infinite.' % (L(p), L(p))
            if p == 1:
                sol = 'For $p = 1$ the dual exponent is $q = \\infty$: $\\frac11 + \\frac1\\infty = 1$, and $(L^1)^* \\cong L^\\infty$ on $\\sigma$-finite spaces.'
                return P(1, 'dw-conj', q, NUMINF(None), sol)
            sol = 'Solve $\\frac1p + \\frac1q = 1$: $\\frac1q = 1 - %s = %s$, so $q = \\frac{p}{p - 1} = %s$.' % (L(1 / p), L(1 - 1 / p), L(qd))
            return P(1, 'dw-conj', q, NUMINF(qd, show='$%s$' % L(qd)), sol)
        if r.random() < 0.5:
            n = r.choice([3, 4])
            a = [rnd(r, -5, 5) for _ in range(n)]
            if sum(1 for v in a if v) < 2:
                return None
            p = r.choice([1, 2, oo])
            qd = conj(p)
            val = pn(a, qd)
            q = 'Find the norm of the functional $\\varphi(x) = %s$ on $\\ell^{%s}$.' % (lincomb(a, 'x'), ptex(p))
            sol = 'A functional $x \\mapsto \\sum a_k x_k$ on $\\ell^{%s}$ has norm $\\|a\\|_{%s}$, the dual exponent norm. With $a = %s$: $$\\|a\\|_{%s} = %s$$' % (ptex(p), ptex(qd), vtex(a), ptex(qd), L(val))
            return P(1, 'dw-fnorm', q, numv(val), sol)
        k = rnd(r, 1, 5)
        p = r.choice([1, 2, oo])
        qd = conj(p)
        g = x ** k
        val = sp.Integer(1) if qd == oo else sp.nsimplify(sp.integrate(g ** qd, (x, 0, 1)) ** (1 / qd))
        q = 'Find the norm of $\\varphi(f) = \\displaystyle\\int_0^1 x^{%d} f(x)\\,dx$ as a functional on $L^{%s}[0,1]$.' % (k, ptex(p))
        sol = 'On $L^{%s}$ the functional $f \\mapsto \\int g f$ has norm $\\|g\\|_{%s}$. For $g = x^{%d}$: %s' % (ptex(p), ptex(qd), k,
            '$\\|g\\|_\\infty = \\sup_{[0,1]} x^{%d} = 1$.' % k if qd == oo else ('$\\|g\\|_1 = \\int_0^1 x^{%d}dx = %s$.' % (k, L(val)) if qd == 1 else '$\\|g\\|_2 = \\left(\\int_0^1 x^{%d}dx\\right)^{1/2} = %s$.' % (2 * k, L(val))))
        return P(1, 'dw-fnorm', q, numv(val), sol)
    kind = kind_of(tier, ['weak', 'proof', 'weak'], 'dw2')
    if kind == 'weak':
        m = rnd(r, 0, 3)
        a, b = rnd(r, 1, 4), rnd(r, -3, 3)
        g = a * x ** m + b
        hname, h, mean = r.choice([('\\sin^2(n\\pi x)', lambda nn: sp.sin(nn * pi * x) ** 2, R(1, 2)), ('1 + \\cos(2n\\pi x)', lambda nn: 1 + sp.cos(2 * nn * pi * x), sp.Integer(1)),
                                   ('2\\cos^2(n\\pi x)', lambda nn: 2 * sp.cos(nn * pi * x) ** 2, sp.Integer(1)), ('3\\sin^2(2n\\pi x)', lambda nn: 3 * sp.sin(2 * nn * pi * x) ** 2, R(3, 2))])
        val = mean * sp.integrate(g, (x, 0, 1))
        test = float(sp.integrate(sp.expand(g * h(40)), (x, 0, 1)))
        assert abs(test - float(val)) < 0.05
        q = 'Let $f_n(x) = %s$ in $L^2[0,1]$. The sequence converges weakly. Compute $\\displaystyle\\lim_{n \\to \\infty}\\int_0^1 f_n(x)\\left(%s\\right)dx$.' % (hname, dpoly(g))
        sol = '$f_n$ oscillates faster and faster around its average value $%s$ (the mean of the periodic profile over one period). By the Riemann-Lebesgue lemma the oscillating part integrates to $0$ against any fixed $L^2$ function, so $f_n \\rightharpoonup %s$ weakly. Therefore $$\\lim\\int_0^1 f_n g = %s\\int_0^1\\left(%s\\right)dx = %s\\cdot %s = %s$$ (Note $f_n$ does not converge in norm: $\\|f_n - %s\\|_2$ stays constant.)' % (
            L(mean), L(mean), L(mean), dpoly(g), L(mean), L(sp.integrate(g, (x, 0, 1))), L(val), L(mean))
        return P(2, 'dw-weak', q, numv(val), sol)
    form = r.choice(['shift', 'shift', 'bdd', 'lsc'])
    if form == 'shift':
        p = r.choice([2, 3, R(3, 2), 4])
        c, d = r.choice([(1, 1), (1, -1), (2, 1), (3, -2), (1, 2)])
        nrm = sp.nsimplify((abs(c) ** p + abs(d) ** p) ** (1 / p))
        q = 'In $\\ell^{%s}$, let $x^{(n)} = %se_n %s %se_{n+1}$. Prove that $x^{(n)} \\rightharpoonup 0$ weakly but $x^{(n)}$ does not converge in norm.' % (ptex(p), cf(c), '+' if d > 0 else '-', cf(abs(d)))
        qd = conj(p)
        show = ('Since $1 < %s < \\infty$, $(\\ell^{%s})^* \\cong \\ell^{%s}$: every functional is $f(x) = \\sum_k x_k y_k$ with $y \\in \\ell^{%s}$. Then $$f(x^{(n)}) = %sy_n %s %sy_{n+1} \\to 0,$$ because $y \\in \\ell^{%s}$ forces $y_k \\to 0$. So $x^{(n)} \\rightharpoonup 0$.\n'
                'But $\\|x^{(n)}\\|_{%s} = (|%d|^{%s} + |%d|^{%s})^{1/%s} = %s$ for every $n$, which does not tend to $0$. If $x^{(n)}$ converged in norm, the limit would have to equal the weak limit $0$; it doesn\'t, so there is no norm limit.') % (
            ptex(p), ptex(p), ptex(qd), ptex(qd), cf(c), '+' if d > 0 else '-', cf(abs(d)), ptex(qd), ptex(p), c, ptex(p), d, ptex(p), ptex(p), L(nrm))
        sol = 'Strategy: identify the dual concretely, so weak convergence is just "pairing with every $y$ in the dual goes to $0$." Coordinates of $y$ tend to $0$. The norm stays constant, and a norm limit would have to agree with the weak limit.'
        return P(2, 'dw-proof', q, SELF(show), sol)
    if form == 'bdd':
        q = 'Prove that every weakly convergent sequence in a normed space $X$ is bounded.'
        show = 'Let $x_n \\rightharpoonup x$. Define $\\Lambda_n = J(x_n) \\in X^{**}$, $\\Lambda_n(f) = f(x_n)$. Each $\\Lambda_n$ is a bounded functional on $X^*$ with $\\|\\Lambda_n\\| = \\|x_n\\|$ (Hahn-Banach). For each $f \\in X^*$, $f(x_n)$ converges, so $\\sup_n|\\Lambda_n(f)| < \\infty$. $X^*$ is a Banach space (duals are always complete), so the uniform boundedness principle gives $\\sup_n\\|\\Lambda_n\\| < \\infty$, i.e. $\\sup_n\\|x_n\\| < \\infty$.'
        sol = 'Strategy: turn the vectors into functionals on $X^*$ via the canonical embedding, which is an isometry, then apply uniform boundedness on the complete space $X^*$.'
    else:
        q = 'Prove that if $x_n \\rightharpoonup x$ in a normed space, then $\\|x\\| \\le \\liminf_n \\|x_n\\|$. Give an example where the inequality is strict.'
        show = 'If $x = 0$ there is nothing to prove. Otherwise Hahn-Banach gives $f \\in X^*$ with $\\|f\\| = 1$ and $f(x) = \\|x\\|$. Then $|f(x_n)| \\le \\|x_n\\|$, and $f(x_n) \\to f(x)$, so $$\\|x\\| = \\lim|f(x_n)| \\le \\liminf\\|x_n\\|.$$ Strict example: $e_n \\rightharpoonup 0$ in $\\ell^2$, with $\\|0\\| = 0 < 1 = \\liminf\\|e_n\\|$.'
        sol = 'Strategy: test the weak convergence against one well-chosen functional, the norming functional of the limit.'
    return P(2, 'dw-proof', q, SELF(show), sol)


L_DUAL = lesson(
    'The dual space $X^*$ is the set of bounded linear functionals on $X$. Pairing with functionals gives a new, weaker notion of convergence, and that weaker notion is what makes compactness possible in infinite dimensions.',
    [('Concrete duals', '$X^* = B(X, \\mathbb{R})$ with $\\|f\\| = \\sup_{\\|x\\| \\le 1}|f(x)|$; it is always a Banach space.\n- $(\\ell^p)^* \\cong \\ell^q$ and $(L^p)^* \\cong L^q$ for $1 \\le p < \\infty$, $\\frac1p + \\frac1q = 1$ ($\\sigma$-finite measure for $L^1$). The pairing is $\\langle x, y\\rangle = \\sum x_k y_k$ or $\\int fg$, and $\\|y\\|_q$ is the norm of the functional.\n- $c_0^* \\cong \\ell^1$, but $(\\ell^\\infty)^* \\supsetneq \\ell^1$.\n- $C[0,1]^*$ is the space of finite signed Borel measures (Riesz-Markov).\nExample: on $\\ell^3$, $\\varphi(x) = 2x_1 - x_2$ has norm $\\|(2, -1)\\|_{3/2} = (2^{3/2} + 1)^{2/3}$.'),
     ('Weak convergence', '$x_n \\rightharpoonup x$ (weakly) means $f(x_n) \\to f(x)$ for every $f \\in X^*$. Weak* convergence in $X^*$: $f_n \\to f$ pointwise on $X$.\nFacts: weak limits are unique; weakly convergent sequences are bounded (by UBP); $\\|x\\| \\le \\liminf\\|x_n\\|$; norm convergence implies weak, not conversely (except in finite dimensions, and in $\\ell^1$ by Schur\'s theorem).'),
     ('Worked example', 'In $L^2[0,1]$, $f_n(x) = \\sin^2(n\\pi x) = \\frac12 - \\frac12\\cos(2n\\pi x)$. Against any $g \\in L^2$, the cosine part integrates to $0$ in the limit (Riemann-Lebesgue), so $\\int f_n g \\to \\frac12\\int g$: $f_n \\rightharpoonup \\frac12$. With $g(x) = x$ the limit is $\\frac14$. But $\\|f_n - \\frac12\\|_2 = \\frac{1}{2\\sqrt2}$ for all $n$, so there is no norm convergence. Oscillation is the typical way weak limits lose information.'),
     ('Weak topologies', 'The weak topology on $X$ is the coarsest one making every $f \\in X^*$ continuous; the weak* topology on $X^*$ is the coarsest making every evaluation $f \\mapsto f(x)$ continuous. In infinite dimensions neither is metrizable on the whole space, and both are strictly weaker than the norm topology.')],
    ['Saying $(\\ell^\\infty)^* = \\ell^1$.', 'Assuming weak convergence plus bounded norms implies norm convergence.', 'Using the same exponent for the functional and the space: the norm of $\\sum a_k x_k$ on $\\ell^p$ is $\\|a\\|_q$, not $\\|a\\|_p$.'],
    '$(\\ell^p)^* = \\ell^q$, $c_0^* = \\ell^1$, $(\\ell^1)^* = \\ell^\\infty$.\nWeak: $f(x_n) \\to f(x)$ for all $f \\in X^*$.\nWeakly convergent $\\Rightarrow$ bounded, $\\|x\\| \\le \\liminf\\|x_n\\|$.\nOscillations converge weakly to their average.')


# ------------------------------------------------------------------ 7. Hilbert spaces and orthonormal bases
def gram_dist(f, basis, a=0, b=1):
    """L2[a,b] distance from f to span(basis), exact."""
    G = sp.Matrix(len(basis), len(basis), lambda i, j: sp.integrate(basis[i] * basis[j], (x, a, b)))
    rhs = sp.Matrix([sp.integrate(f * u, (x, a, b)) for u in basis])
    c = G.solve(rhs)
    proj = sum(c[i] * basis[i] for i in range(len(basis)))
    d2 = sp.simplify(sp.integrate((f - proj) ** 2, (x, a, b)))
    return sp.sqrt(d2), sp.expand(proj), d2


def g_hilbert(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['fourier', 'proj'], 'hs1')
        if kind == 'fourier':
            al, be = r.choice([(1, 0), (0, 1), (2, 0), (0, 3), (1, 1), (-1, 2), (3, -1), (2, 1)])
            f = al * x + be * x ** 2
            n = rnd(r, 1, 6)
            which = r.choice(['a', 'b']) if al and be else ('b' if al else 'a')
            if which == 'a':
                val = sp.simplify(sp.integrate(f * sp.cos(n * x), (x, -pi, pi)) / pi)
            else:
                val = sp.simplify(sp.integrate(f * sp.sin(n * x), (x, -pi, pi)) / pi)
            formula = {'a': 'a_n = \\frac1\\pi\\int_{-\\pi}^{\\pi} f(x)\\cos(nx)\\,dx', 'b': 'b_n = \\frac1\\pi\\int_{-\\pi}^{\\pi} f(x)\\sin(nx)\\,dx'}[which]
            q = 'Let $f(x) = %s$ on $[-\\pi, \\pi]$. Find the Fourier coefficient $%s_{%d}$, where $%s$.' % (L(f), which, n, formula)
            parts = []
            if al:
                parts.append('the odd part $%s$ contributes only to the $b_n$: $\\frac1\\pi\\int x\\sin(nx)\\,dx = \\frac{2(-1)^{n+1}}{n}$' % L(al * x))
            if be:
                parts.append('the even part $%s$ contributes only to the $a_n$: $\\frac1\\pi\\int x^2\\cos(nx)\\,dx = \\frac{4(-1)^n}{n^2}$' % L(be * x ** 2))
            sol = 'Use parity: %s (integrate by parts to get these). With $n = %d$: $$%s_{%d} = %s$$' % ('; '.join(parts), n, which, n, L(val))
            return P(1, 'hs-fourier', q, numv(val), sol)
        k = rnd(r, 2, 5)
        sub = r.choice([[sp.Integer(1)], [sp.Integer(1), x]])
        d, proj, d2 = gram_dist(x ** k, sub)
        q = 'In $L^2[0,1]$, find the distance from $f(x) = x^{%d}$ to the subspace %s.' % (k, 'of constant functions' if len(sub) == 1 else '$\\operatorname{span}\\{1, x\\}$')
        sol = 'The closest point is the orthogonal projection $Pf$; then $\\operatorname{dist} = \\|f - Pf\\|_2$. %s $$Pf = %s, \\qquad \\|f - Pf\\|_2^2 = \\|f\\|^2 - \\|Pf\\|^2 = %s$$ So the distance is $%s \\approx %s$.' % (
            'For constants, $Pf$ is the average $\\int_0^1 x^{%d} = \\frac{1}{%d}$.' % (k, k + 1) if len(sub) == 1 else 'Solve the normal equations $\\langle f - (a + bx), 1\\rangle = \\langle f - (a + bx), x\\rangle = 0$.',
            dpoly(proj) if proj.is_polynomial(x) else L(proj), L(d2), L(d), num_str(float(d), 4))
        return P(1, 'hs-proj', q, numv(d), sol)
    kind = kind_of(tier, ['parseval', 'best', 'proof'], 'hs2')
    if kind == 'parseval':
        al, be, ga = rnd(r, -3, 3), rnd(r, -2, 2), rnd(r, -3, 3)
        if al == 0 and be == 0:
            return None
        f = al * x + be * x ** 2 + ga
        a0 = sp.integrate(f, (x, -pi, pi)) / pi
        val = sp.simplify(sp.integrate(f ** 2, (x, -pi, pi)) / pi - a0 ** 2 / 2)
        n_ = sp.Symbol('n', integer=True, positive=True)
        series = sp.summation((4 * be * (-1) ** n_ / n_ ** 2) ** 2 + (2 * al * (-1) ** (n_ + 1) / n_) ** 2, (n_, 1, oo))
        assert sp.simplify(series - val) == 0
        q = 'Let $f(x) = %s$ on $[-\\pi, \\pi]$ with Fourier coefficients $a_n, b_n$ (as in $f \\sim \\frac{a_0}{2} + \\sum(a_n\\cos nx + b_n\\sin nx)$). Use Parseval\'s identity to find $\\displaystyle\\sum_{n=1}^\\infty (a_n^2 + b_n^2)$.' % L(f)
        sol = 'Parseval for the orthogonal basis $\\{1, \\cos nx, \\sin nx\\}$: $$\\frac1\\pi\\int_{-\\pi}^{\\pi} f^2\\,dx = \\frac{a_0^2}{2} + \\sum_{n \\ge 1}(a_n^2 + b_n^2).$$ Here $a_0 = \\frac1\\pi\\int f = %s$ and $\\frac1\\pi\\int f^2 = %s$. So $$\\sum_{n \\ge 1}(a_n^2 + b_n^2) = %s - \\frac{(%s)^2}{2} = %s \\approx %s$$ (Check: $b_n = \\frac{%d(-1)^{n+1}}{n}$ and $a_n = \\frac{%d(-1)^n}{n^2}$, and $\\sum\\frac1{n^2} = \\frac{\\pi^2}{6}$, $\\sum\\frac{1}{n^4} = \\frac{\\pi^4}{90}$ give the same number.)' % (
            L(sp.simplify(a0)), L(sp.simplify(sp.integrate(f ** 2, (x, -pi, pi)) / pi)), L(sp.simplify(sp.integrate(f ** 2, (x, -pi, pi)) / pi)), L(sp.simplify(a0)), L(val), num_str(float(val), 4), 2 * al, 4 * be)
        return P(2, 'hs-parseval', q, numv(val), sol)
    if kind == 'best':
        fname, f = r.choice([('x^3', x ** 3), ('x^4', x ** 4), ('e^x', sp.exp(x)), ('\\sqrt{x}', sp.sqrt(x)), ('x^5', x ** 5)])
        deg = r.choice([0, 1, 2])
        if fname == '\\sqrt{x}' and deg == 2:
            deg = 1
        basis = [x ** i for i in range(deg + 1)]
        d, proj, d2 = gram_dist(f, basis)
        q = 'In $L^2[0,1]$, find the distance from $f(x) = %s$ to the space of polynomials of degree at most $%d$.' % (fname, deg)
        sol = 'The best approximation is the orthogonal projection $p$ onto $\\operatorname{span}\\{%s\\}$. Its coefficients solve the normal equations $\\langle f - p, x^j\\rangle = 0$ for $j \\le %d$, using the Gram matrix $\\langle x^i, x^j\\rangle = \\frac{1}{i + j + 1}$ (a Hilbert matrix). That gives $$p(x) = %s$$ and $\\|f - p\\|_2^2 = \\|f\\|_2^2 - \\langle f, p\\rangle = %s$, so the distance is $%s \\approx %s$.' % (
            ', '.join(L(u) for u in basis), deg, L(proj), L(d2), L(d), num_str(float(d), 5))
        return P(2, 'hs-best', q, numv(d), sol)
    form = r.choice(['para', 'para', 'bessel', 'onweak'])
    if form == 'para':
        p = r.choice([1, 3, 4, oo])
        s = r.choice([1, 2, 3])
        lhs = 2 * (sp.Integer(2) * s ** 2) if False else None
        nx = sp.Integer(s)
        npl = s * sp.Integer(2) ** (0 if p == oo else R(1, p))
        lhs = 2 * npl ** 2
        rhs = 4 * nx ** 2
        assert lhs != rhs
        q = 'Show that $\\ell^{%s}$ (with $p = %s$) is not a Hilbert space: no inner product induces its norm. Use $x = %se_1$ and $y = %se_2$.' % (ptex(p), ptex(p), cf(s), cf(s))
        show = 'A norm comes from an inner product only if it satisfies the parallelogram law $\\|x + y\\|^2 + \\|x - y\\|^2 = 2\\|x\\|^2 + 2\\|y\\|^2$. Here $\\|x\\| = \\|y\\| = %d$, so the right side is $%s$. But $x \\pm y = %s(e_1 \\pm e_2)$ has norm $%s\\|(1, \\pm1)\\|_{%s} = %s$, so the left side is $2\\left(%s\\right)^2 = %s \\ne %s$. The law fails, so $\\|\\cdot\\|_{%s}$ is not induced by an inner product. (Only $p = 2$ passes this test.)' % (
            s, L(rhs), cf(s), cf(s), ptex(p), L(npl), L(npl), L(lhs), L(rhs), ptex(p))
        sol = 'Strategy: inner-product norms are characterized by the parallelogram law (Jordan-von Neumann). Two orthogonal unit-type vectors give a quick failure for every $p \\ne 2$.'
        return P(2, 'hs-proof', q, SELF(show), sol)
    if form == 'bessel':
        q = 'Let $(e_n)$ be an orthonormal sequence in a Hilbert space $H$. Prove Bessel\'s inequality $\\sum_n |\\langle x, e_n\\rangle|^2 \\le \\|x\\|^2$, and deduce that $\\langle x, e_n\\rangle \\to 0$ for every $x$.'
        show = 'Fix $N$ and let $s_N = \\sum_{n \\le N}\\langle x, e_n\\rangle e_n$. For $m \\le N$, $\\langle x - s_N, e_m\\rangle = \\langle x, e_m\\rangle - \\langle x, e_m\\rangle = 0$, so $x - s_N \\perp s_N$. By Pythagoras, $$\\|x\\|^2 = \\|x - s_N\\|^2 + \\|s_N\\|^2 \\ge \\|s_N\\|^2 = \\sum_{n \\le N}|\\langle x, e_n\\rangle|^2.$$ Let $N \\to \\infty$ to get Bessel. A convergent series has terms tending to $0$, so $\\langle x, e_n\\rangle \\to 0$. (By Riesz representation this says $e_n \\rightharpoonup 0$.)'
        sol = 'Strategy: the partial Fourier sum is the orthogonal projection onto $\\operatorname{span}\\{e_1, \\dots, e_N\\}$, so the remainder is orthogonal to it and Pythagoras does the rest.'
    else:
        q = 'Let $(e_n)$ be an orthonormal sequence in a Hilbert space. Show that $e_n \\rightharpoonup 0$ weakly, but $(e_n)$ has no norm-convergent subsequence.'
        show = 'By the Riesz representation theorem every functional is $\\langle \\cdot, y\\rangle$, and by Bessel $\\sum|\\langle e_n, y\\rangle|^2 \\le \\|y\\|^2 < \\infty$, so $\\langle e_n, y\\rangle \\to 0$: $e_n \\rightharpoonup 0$. For $n \\ne m$, $\\|e_n - e_m\\|^2 = \\|e_n\\|^2 + \\|e_m\\|^2 = 2$, so no subsequence is Cauchy, hence none converges in norm. (In particular the closed unit ball of an infinite-dimensional Hilbert space is not compact.)'
        sol = 'Strategy: weak convergence from Bessel plus Riesz; failure of norm convergence from the fixed distance $\\sqrt2$ between distinct orthonormal vectors.'
    return P(2, 'hs-proof', q, SELF(show), sol)


L_HILBERT = lesson(
    'A Hilbert space is a Banach space whose norm comes from an inner product. That one extra structure gives you angles, orthogonal projections, and orthonormal bases, so infinite-dimensional geometry starts to look like $\\mathbb{R}^n$.',
    [('Definitions and the projection theorem', 'An inner product $\\langle x, y\\rangle$ gives $\\|x\\| = \\sqrt{\\langle x, x\\rangle}$; a Hilbert space is complete in that norm. Examples: $\\ell^2$, $L^2(\\mu)$, $\\mathbb{C}^n$.\nKey tools: Cauchy-Schwarz $|\\langle x, y\\rangle| \\le \\|x\\|\\,\\|y\\|$ and the parallelogram law $\\|x + y\\|^2 + \\|x - y\\|^2 = 2\\|x\\|^2 + 2\\|y\\|^2$ (which characterizes inner-product norms).\n**Projection theorem:** if $M$ is a closed subspace, every $x$ has a unique closest point $Px \\in M$, characterized by $x - Px \\perp M$. So $H = M \\oplus M^\\perp$.'),
     ('Orthonormal bases', 'An orthonormal set $(e_n)$ is a **basis** if its span is dense. Then for every $x$: $$x = \\sum_n\\langle x, e_n\\rangle e_n, \\qquad \\|x\\|^2 = \\sum_n|\\langle x, e_n\\rangle|^2 \\text{ (Parseval).}$$ For any orthonormal set you still have Bessel: $\\sum|\\langle x, e_n\\rangle|^2 \\le \\|x\\|^2$. Every separable Hilbert space has a countable orthonormal basis (Gram-Schmidt), so it is isometric to $\\ell^2$.'),
     ('Worked example: Parseval', 'On $[-\\pi, \\pi]$, $f(x) = x$ has $b_n = \\frac{2(-1)^{n+1}}{n}$ and $a_n = 0$. Parseval in the form $\\frac1\\pi\\int f^2 = \\frac{a_0^2}{2} + \\sum(a_n^2 + b_n^2)$ gives $$\\frac1\\pi\\cdot\\frac{2\\pi^3}{3} = \\sum\\frac{4}{n^2}, \\quad\\text{so}\\quad \\sum_{n \\ge 1}\\frac{1}{n^2} = \\frac{\\pi^2}{6}.$$'),
     ('Worked example: best approximation', 'Distance from $x^2$ to $\\operatorname{span}\\{1, x\\}$ in $L^2[0,1]$: the projection $a + bx$ satisfies $\\int_0^1(x^2 - a - bx) = 0$ and $\\int_0^1(x^2 - a - bx)x = 0$, giving $a = -\\frac16$, $b = 1$. Then $\\|x^2 - x + \\frac16\\|_2^2 = \\frac{1}{180}$, so the distance is $\\frac{1}{6\\sqrt5}$.')],
    ['Using the projection formula $\\sum\\langle x, u_i\\rangle u_i$ with a basis that isn\'t orthonormal (use the Gram matrix instead).', 'Forgetting the $\\frac{a_0^2}{2}$ term in Parseval for real Fourier series.', 'Thinking an orthonormal set with Bessel equality for **some** $x$ must be a basis. You need it for all $x$.'],
    'Inner product $\\Rightarrow$ projections, orthogonality, Parseval.\n$x - Px \\perp M$ characterizes the closest point.\nBasis: $x = \\sum\\langle x, e_n\\rangle e_n$, $\\|x\\|^2 = \\sum|\\langle x, e_n\\rangle|^2$.')


# ------------------------------------------------------------------ 8. Riesz representation
def rep_poly(deg, a, kind='eval'):
    """Representer q in P_deg (L2[0,1] inner product) of p -> p(a) (or p'(a))."""
    basis = [x ** i for i in range(deg + 1)]
    G = sp.Matrix(deg + 1, deg + 1, lambda i, j: R(1, i + j + 1))
    if kind == 'eval':
        rhs = sp.Matrix([sp.nsimplify(a) ** i for i in range(deg + 1)])
    else:
        rhs = sp.Matrix([sp.diff(u, x).subs(x, a) for u in basis])
    c = G.solve(rhs)
    qq = sp.expand(sum(c[i] * basis[i] for i in range(deg + 1)))
    for i, u in enumerate(basis):
        val = sp.integrate(u * qq, (x, 0, 1))
        assert val == rhs[i]
    return qq


def g_riesz(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['vec', 'poly', 'vec', 'poly'], 'rr1')
        if kind == 'vec':
            w = [r.choice([1, 2, 3, 4]) for _ in range(3)]
            c = [rnd(r, -5, 5) for _ in range(3)]
            if sum(1 for v in c if v) < 2:
                return None
            yv = [R(ci, wi) for ci, wi in zip(c, w)]
            nrm = sp.sqrt(sum(wi * yi ** 2 for wi, yi in zip(w, yv)))
            ask = r.choice(['comp', 'norm'])
            phi = lincomb(c, 'x')
            q = 'On $\\mathbb{R}^3$ use the inner product $\\langle x, y\\rangle = %s$. Let $\\varphi(x) = %s$, and let $y$ be the vector with $\\varphi(x) = \\langle x, y\\rangle$ for all $x$. ' % (
                ' + '.join('%sx_%d y_%d' % ('' if wi == 1 else wi, i + 1, i + 1) for i, wi in enumerate(w)), phi)
            if ask == 'comp':
                j = r.randint(0, 2)
                q += 'Find $y_{%d}$.' % (j + 1)
                sol = 'Match coefficients: $\\langle x, y\\rangle = \\sum w_i x_i y_i$ must equal $\\sum c_i x_i$, so $y_i = \\frac{c_i}{w_i}$. Here $y_{%d} = \\frac{%d}{%d} = %s$. Note $y$ is **not** the coefficient vector $%s$; the weights change the representer.' % (j + 1, c[j], w[j], L(yv[j]), vtex(c))
                return P(1, 'rr-vec', q, numv(yv[j]), sol)
            q += 'Find $\\|\\varphi\\|$ (operator norm with respect to the norm from this inner product).'
            sol = 'By Riesz, $\\|\\varphi\\| = \\|y\\|$. Matching coefficients gives $y_i = \\frac{c_i}{w_i} = %s$. Then $$\\|y\\|^2 = \\sum w_i y_i^2 = \\sum\\frac{c_i^2}{w_i} = %s,$$ so $\\|\\varphi\\| = %s$.' % (vtex(yv), L(nrm ** 2), L(nrm))
            return P(1, 'rr-vec', q, numv(nrm), sol)
        a = r.choice([0, 1, R(1, 2), R(1, 3), R(2, 3), R(1, 4), R(3, 4)])
        kind2 = r.choice(['eval', 'eval', 'deriv'])
        qq = rep_poly(1, a, kind2)
        what = 'p(%s)' % L(a) if kind2 == 'eval' else "p'(%s)" % L(a)
        q = 'Let $P_1$ be the polynomials of degree at most 1 with $\\langle p, q\\rangle = \\displaystyle\\int_0^1 p(x)q(x)\\,dx$. Find the polynomial $q \\in P_1$ with $\\langle p, q\\rangle = %s$ for every $p \\in P_1$.' % what
        sol = 'Write $q = \\alpha + \\beta x$ and test on the basis $1, x$: $$\\langle 1, q\\rangle = \\alpha + \\frac{\\beta}{2} = %s, \\qquad \\langle x, q\\rangle = \\frac{\\alpha}{2} + \\frac{\\beta}{3} = %s.$$ Solving gives $q(x) = %s$.' % (
            '1' if kind2 == 'eval' else '0', L(a) if kind2 == 'eval' else '1', dpoly(qq))
        return P(1, 'rr-poly', q, EXPR(qq, show=dpoly(qq)), sol)
    kind = kind_of(tier, ['poly2', 'norm', 'proof'], 'rr2')
    if kind == 'poly2':
        a = r.choice([0, 1, R(1, 2), R(1, 3), R(2, 3), R(1, 4), R(3, 4), R(1, 5)])
        qq = rep_poly(2, a)
        q = 'On $P_2$ (polynomials of degree at most 2) with $\\langle p, q\\rangle = \\displaystyle\\int_0^1 pq\\,dx$, find the Riesz representer $q$ of the evaluation functional $p \\mapsto p(%s)$.' % L(a)
        sol = 'Write $q = c_0 + c_1x + c_2x^2$ and require $\\langle x^i, q\\rangle = (%s)^i$ for $i = 0, 1, 2$. With $\\langle x^i, x^j\\rangle = \\frac{1}{i + j + 1}$ this is the Hilbert-matrix system $$\\begin{pmatrix} 1 & \\frac12 & \\frac13 \\\\ \\frac12 & \\frac13 & \\frac14 \\\\ \\frac13 & \\frac14 & \\frac15\\end{pmatrix}\\begin{pmatrix}c_0 \\\\ c_1 \\\\ c_2\\end{pmatrix} = \\begin{pmatrix}1 \\\\ %s \\\\ %s\\end{pmatrix}.$$ Solving: $$q(x) = %s$$' % (
            L(a), L(a), L(sp.nsimplify(a) ** 2), dpoly(qq))
        return P(2, 'rr-poly2', q, EXPR(qq, show=dpoly(qq)), sol)
    if kind == 'norm':
        if r.random() < 0.5:
            deg = r.choice([1, 2])
            a = r.choice([0, 1, R(1, 2), R(1, 3), R(2, 3)])
            qq = rep_poly(deg, a)
            val = sp.sqrt(qq.subs(x, a))
            assert sp.simplify(val ** 2 - sp.integrate(qq ** 2, (x, 0, 1))) == 0
            q = 'On $P_{%d}$ with the $L^2[0,1]$ inner product, find the norm of the evaluation functional $p \\mapsto p(%s)$.' % (deg, L(a))
            sol = 'Its representer is $q(x) = %s$ (solve $\\langle x^i, q\\rangle = (%s)^i$). By Riesz, $\\|\\varphi\\| = \\|q\\|$, and $\\|q\\|^2 = \\langle q, q\\rangle = \\varphi(q) = q(%s) = %s$. So $\\|\\varphi\\| = %s \\approx %s$. (The largest possible $|p(%s)|$ among $p$ with $\\|p\\|_2 = 1$.)' % (dpoly(qq), L(a), L(a), L(qq.subs(x, a)), L(val), num_str(float(val), 4), L(a))
            return P(2, 'rr-norm', q, numv(val), sol)
        k = rnd(r, 0, 4)
        a = r.choice([1, R(1, 2), R(1, 3), R(1, 4), R(2, 3)])
        val = sp.sqrt(sp.integrate(x ** (2 * k), (x, 0, a)))
        q = 'Find the norm of $\\varphi(f) = \\displaystyle\\int_0^{%s} x^{%d} f(x)\\,dx$ on $L^2[0,1]$.' % (L(a), k)
        q = q.replace('x^{0} ', '')
        sol = '$\\varphi(f) = \\langle f, g\\rangle$ with $g = x^{%d}\\mathbf{1}_{[0, %s]}$, so by Riesz $\\|\\varphi\\| = \\|g\\|_2 = \\left(\\int_0^{%s}x^{%d}dx\\right)^{1/2} = %s \\approx %s$.' % (k, L(a), L(a), 2 * k, L(val), num_str(float(val), 4))
        sol = sol.replace('x^{0}', '1').replace('1\\mathbf', '\\mathbf')
        return P(2, 'rr-norm', q, numv(val), sol)
    form = r.choice(['mono', 'mono', 'unique', 'ptev'])
    if form == 'mono':
        k = rnd(r, 0, 6)
        q = 'Prove that $\\varphi(f) = \\displaystyle\\int_0^1 x^{%d} f(x)\\,dx$ is a bounded functional on $L^2[0,1]$ with $\\|\\varphi\\| = \\dfrac{1}{\\sqrt{%d}}$, and identify its Riesz representer.' % (k, 2 * k + 1)
        show = 'Let $g(x) = x^{%d} \\in L^2[0,1]$. Then $\\varphi(f) = \\langle f, g\\rangle$, so by Cauchy-Schwarz $|\\varphi(f)| \\le \\|g\\|_2\\|f\\|_2$, where $\\|g\\|_2^2 = \\int_0^1 x^{%d}dx = \\frac{1}{%d}$. Equality: $f = g$ gives $\\varphi(g) = \\|g\\|_2^2 = \\|g\\|_2\\cdot\\|g\\|_2$. So $\\|\\varphi\\| = \\|g\\|_2 = \\frac{1}{\\sqrt{%d}}$, and $g$ is the representer (unique, since if $\\langle f, g - g\'\\rangle = 0$ for all $f$, take $f = g - g\'$).' % (k, 2 * k, 2 * k + 1, 2 * k + 1)
        show = show.replace('x^{0}', '1')
        q = q.replace('x^{0} ', '')
        sol = 'Strategy: write the functional as an inner product, then Cauchy-Schwarz gives the upper bound and plugging in the representer itself gives equality.'
        return P(2, 'rr-proof', q, SELF(show), sol)
    if form == 'unique':
        q = 'State the Riesz representation theorem for a Hilbert space $H$ and prove it: for each $\\varphi \\in H^*$ there is a unique $y \\in H$ with $\\varphi(x) = \\langle x, y\\rangle$, and $\\|\\varphi\\| = \\|y\\|$.'
        show = 'If $\\varphi = 0$ take $y = 0$. Otherwise $N = \\ker\\varphi$ is a closed proper subspace, so by the projection theorem there is $z \\perp N$ with $\\|z\\| = 1$. For any $x$, the vector $\\varphi(x)z - \\varphi(z)x$ lies in $N$ (apply $\\varphi$), so it is orthogonal to $z$: $$0 = \\varphi(x)\\langle z, z\\rangle - \\varphi(z)\\langle x, z\\rangle \\Rightarrow \\varphi(x) = \\langle x, \\overline{\\varphi(z)}z\\rangle.$$ So $y = \\overline{\\varphi(z)}z$ works. **Uniqueness:** if $\\langle x, y - y\'\\rangle = 0$ for all $x$, take $x = y - y\'$. **Norm:** Cauchy-Schwarz gives $\\|\\varphi\\| \\le \\|y\\|$ and $\\varphi(y) = \\|y\\|^2$ gives equality.'
        sol = 'Strategy: the kernel of a nonzero functional has codimension one, so its orthogonal complement is a line. The representer must point along that line, and the scaling is fixed by evaluating at a unit vector there.'
        return P(2, 'rr-proof', q, SELF(show), sol)
    a = r.choice([0, R(1, 2), 1, R(1, 3)])
    q = 'Show that point evaluation $\\varphi(f) = f(%s)$ on $C[0,1]$ is **not** bounded with respect to the $L^2[0,1]$ norm, so it has no Riesz representer in $L^2$.' % L(a)
    show = 'Let $f_n$ be the continuous tent of height $\\sqrt n$ centered at $%s$ with half-width $\\frac1n$ (restricted to $[0,1]$), zero outside. Then $\\varphi(f_n) = \\sqrt n$, while $$\\|f_n\\|_2^2 \\le \\int (\\sqrt n)^2\\mathbf{1}_{|x - %s| < 1/n}\\,dx \\le n\\cdot\\frac{2}{n} = 2.$$ So $|\\varphi(f_n)|/\\|f_n\\|_2 \\ge \\sqrt{n/2} \\to \\infty$ and $\\varphi$ is unbounded. If $\\varphi(f) = \\langle f, g\\rangle$ for some $g \\in L^2$, Cauchy-Schwarz would make it bounded. (Contrast: on the finite-dimensional space $P_n$ every evaluation is bounded and has a representer.)' % (L(a), L(a))
    sol = 'Strategy: find continuous functions with small $L^2$ norm but a big value at the point: tall thin spikes. Riesz only represents **bounded** functionals.'
    return P(2, 'rr-proof', q, SELF(show), sol)


L_RIESZ = lesson(
    'In a Hilbert space every bounded linear functional is an inner product against a fixed vector. So the dual of a Hilbert space is the space itself, which is why Hilbert spaces are so much easier to work with than general Banach spaces.',
    [('The theorem', '**Riesz representation.** Let $H$ be a Hilbert space. For every $\\varphi \\in H^*$ there is a unique $y \\in H$ with $$\\varphi(x) = \\langle x, y\\rangle \\text{ for all } x, \\qquad \\|\\varphi\\| = \\|y\\|.$$ The map $\\varphi \\mapsto y$ is a (conjugate-linear) isometric bijection $H^* \\to H$.\nProof idea: $\\ker\\varphi$ is closed with codimension 1, so $(\\ker\\varphi)^\\perp$ is a line; $y$ lies on it.'),
     ('Finding representers', 'Pick a basis $u_1, \\dots, u_n$ (in finite dimensions) and solve $\\langle u_i, y\\rangle = \\varphi(u_i)$. With a non-orthonormal basis this means solving a Gram system.\nExample: on $\\mathbb{R}^2$ with $\\langle x, y\\rangle = 2x_1y_1 + x_2y_2$, the functional $\\varphi(x) = 4x_1 + 3x_2$ is represented by $y = (2, 3)$, not $(4, 3)$, and $\\|\\varphi\\| = \\sqrt{2\\cdot 4 + 9} = \\sqrt{17}$.'),
     ('Worked example: evaluation on polynomials', 'On $P_1$ with $\\langle p, q\\rangle = \\int_0^1 pq$, find $q$ with $\\langle p, q\\rangle = p(0)$. Write $q = \\alpha + \\beta x$:\n- $p = 1$: $\\alpha + \\frac\\beta2 = 1$.\n- $p = x$: $\\frac\\alpha2 + \\frac\\beta3 = 0$.\nSo $q(x) = 4 - 6x$. The norm of evaluation at $0$ is $\\|q\\| = \\sqrt{q(0)} = 2$.'),
     ('Where it doesn\'t apply', 'The functional must be bounded. Point evaluation $f \\mapsto f(\\frac12)$ is unbounded in the $L^2$ norm (tall thin spikes), so there is no $g \\in L^2$ with $f(\\frac12) = \\int fg$; the "representer" would be a delta function. In general Banach spaces $X^*$ can be very different from $X$.')],
    ['Taking the coefficient vector as the representer when the inner product is weighted.', 'Forgetting the representer must lie in the space itself (in $P_1$, it must be a polynomial of degree at most 1).', 'Applying Riesz to an unbounded functional.'],
    '$\\varphi(x) = \\langle x, y\\rangle$, unique $y$, $\\|\\varphi\\| = \\|y\\|$.\nFind $y$ by testing on a basis.\n$\\|\\varphi\\|^2 = \\varphi(y)$.\nOnly bounded functionals have representers.')


# ------------------------------------------------------------------ 9. compact operators
DIAGS = [('\\frac1n', True), ('\\frac{n}{n+1}', False), ('\\frac{1}{\\sqrt n}', True), ('(-1)^n', False), ('\\frac{\\sin n}{n}', True), ('2^{-n}', True), ('\\left(1 + \\frac1n\\right)^n', False), ('\\frac{1}{\\ln(n + 1)}', True), ('\\cos\\frac1n', False), ('\\frac{(-1)^n}{n^2}', True), ('1 + \\frac{1}{n}', False), ('\\frac{n}{n^2 + 1}', True)]
TF_COMPACT = [
    ('The identity operator on an infinite-dimensional Banach space is compact.', False, 'The closed unit ball of an infinite-dimensional normed space is never compact (Riesz\'s lemma). In $\\ell^2$, $(e_n)$ has no convergent subsequence since $\\|e_n - e_m\\| = \\sqrt2$.'),
    ('Every bounded finite-rank operator is compact.', True, 'It maps the unit ball to a bounded subset of a finite-dimensional space, which is relatively compact by Heine-Borel.'),
    ('A norm limit of compact operators (into a Banach space) is compact.', True, 'Compact operators form a closed subspace of $B(X, Y)$ when $Y$ is complete: use a diagonal / total boundedness argument.'),
    ('If $K$ is compact and $T$ is bounded, then $TK$ and $KT$ are compact.', True, 'Compact operators form a two-sided ideal: bounded maps send bounded sets to bounded sets and relatively compact sets to relatively compact sets.'),
    ('Multiplication by $x$ on $L^2[0,1]$ is a compact operator.', False, 'It is self-adjoint with no eigenvalues at all, yet nonzero; a nonzero compact self-adjoint operator must have a nonzero eigenvalue. (Its spectrum is the whole interval $[0,1]$.)'),
    ('The Volterra operator $Vf(x) = \\int_0^x f(t)\\,dt$ on $L^2[0,1]$ is compact.', True, 'It is an integral operator with square-integrable kernel $\\mathbf{1}_{t < x}$, hence Hilbert-Schmidt, hence compact.'),
    ('A compact operator on an infinite-dimensional space can be invertible (with bounded inverse).', False, 'If $K$ and $K^{-1}$ were both bounded with $K$ compact, then $I = K^{-1}K$ would be compact, impossible in infinite dimensions.'),
    ('An integral operator on $L^2[0,1]$ with kernel $k \\in L^2([0,1]^2)$ is compact.', True, 'Such operators are Hilbert-Schmidt: $\\sum\\|Ke_n\\|^2 = \\|k\\|_{L^2}^2 < \\infty$, and Hilbert-Schmidt operators are norm limits of finite-rank ones.'),
]


def g_compact(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['diag', 'trunc', 'tf'], 'co1')
        if kind == 'diag':
            name, comp = r.choice(DIAGS)
            q = 'Is the diagonal operator $(Dx)_n = %s\\, x_n$ on $\\ell^2$ compact?' % name
            sol = 'A diagonal operator on $\\ell^2$ with bounded entries $d_n$ is compact if and only if $d_n \\to 0$. (If $d_n \\to 0$, it is the norm limit of its finite truncations; if $|d_{n_k}| \\ge \\varepsilon$, then $De_{n_k}$ are $\\varepsilon\\sqrt2$ apart, with no convergent subsequence.) Here $d_n = %s$ %s.' % (
                name, 'tends to $0$, so **yes**, it is compact' if comp else 'does not tend to $0$, so **no**, it is not compact')
            return P(1, 'co-diag', q, CHOICE(['Yes, compact', 'No, not compact'], 0 if comp else 1), sol)
        if kind == 'trunc':
            c = r.choice([1, 2, 3])
            k = r.choice([1, 2, 3])
            a = r.choice([0, 1, 2])
            N = rnd(r, 2, 20)
            val = R(c, (N + 1 + a) ** k)
            dname = '\\frac{%d}{%s}' % (c, ('(n + %d)^{%d}' % (a, k) if a else 'n^{%d}' % k) if k > 1 else ('n + %d' % a if a else 'n'))
            q = 'Let $D$ on $\\ell^2$ be diagonal with entries $d_n = %s$, and let $D_N$ keep only the first $N$ entries (setting the rest to $0$). Find $\\|D - D_N\\|$ for $N = %d$.' % (dname, N)
            sol = '$D - D_N$ is diagonal with entries $0, \\dots, 0, d_{N+1}, d_{N+2}, \\dots$, so its norm is $\\sup_{n > N}|d_n| = d_{N+1}$ (the entries decrease). $$\\|D - D_N\\| = d_{%d} = %s$$ Since this tends to $0$, $D$ is a norm limit of finite-rank operators, so it is compact.' % (N + 1, L(val))
            return P(1, 'co-trunc', q, NUM(val), sol)
        return TF(1, 'co-tf', r, TF_COMPACT)
    kind = kind_of(tier, ['hs', 'proof', 'hs'], 'co2')
    if kind == 'hs':
        c = rnd(r, 1, 3)
        form = r.choice(['mono', 'sum', 'min', 'diff', 'volt'])
        if form == 'mono':
            m, n = rnd(r, 0, 3), rnd(r, 0, 3)
            k = c * x ** m * y ** n
            kt = L(k)
        elif form == 'sum':
            k = c * (x + y)
            kt = L(k)
        elif form == 'min':
            k = c * sp.Min(x, y)
            kt = '%s\\min(x, y)' % ('' if c == 1 else c)
        elif form == 'diff':
            k = c * (x - y)
            kt = L(k)
        else:
            k = None
            kt = '%s\\mathbf{1}_{y < x}' % ('' if c == 1 else c)
        if form == 'min':
            val2 = c ** 2 * (sp.integrate(sp.integrate(y ** 2, (y, 0, x)) + sp.integrate(x ** 2, (y, x, 1)), (x, 0, 1)))
        elif form == 'volt':
            val2 = c ** 2 * sp.integrate(sp.integrate(1, (y, 0, x)), (x, 0, 1))
        else:
            val2 = sp.integrate(sp.integrate(k ** 2, (y, 0, 1)), (x, 0, 1))
        val = sp.sqrt(val2)
        q = 'Find the Hilbert-Schmidt norm $\\|K\\|_{HS} = \\left(\\displaystyle\\int_0^1\\int_0^1 |k(x, y)|^2\\,dy\\,dx\\right)^{1/2}$ of the integral operator on $L^2[0,1]$ with kernel $k(x, y) = %s$.' % kt
        sol = 'Integrate $k^2$ over the unit square: $$\\int_0^1\\int_0^1 k(x, y)^2\\,dy\\,dx = %s,$$ so $\\|K\\|_{HS} = %s \\approx %s$. Since this is finite, $K$ is Hilbert-Schmidt and therefore compact, and $\\|K\\| \\le \\|K\\|_{HS}$.%s' % (
            L(val2), L(val), num_str(float(val), 4), ' (For $\\min(x, y)$, split the square along the diagonal: $\\min(x,y) = y$ when $y < x$.)' if form == 'min' else '')
        return P(2, 'co-hs', q, numv(val), sol)
    form = r.choice(['ident', 'diag', 'diag', 'weak', 'mult'])
    if form == 'ident':
        p = r.choice([1, 2, 3, 4])
        d = sp.Integer(2) ** R(1, p)
        q = 'Prove that the identity operator on $\\ell^{%d}$ is not compact, by showing that $\\|e_n - e_m\\|_{%d} = %s$ for $n \\ne m$.' % (p, p, L(d))
        show = 'For $n \\ne m$, $e_n - e_m$ has exactly two nonzero coordinates, $1$ and $-1$, so $$\\|e_n - e_m\\|_{%d} = (1^{%d} + 1^{%d})^{1/%d} = %s.$$ Hence no subsequence of $(e_n)$ is Cauchy, so none converges. But $(e_n)$ lies in the unit ball, and $I$ maps it to itself; if $I$ were compact, $(Ie_n)$ would have a convergent subsequence. So $I$ is not compact (equivalently, the closed unit ball of $\\ell^{%d}$ is not compact).' % (p, p, p, p, L(d), p)
        sol = 'Strategy: compactness of an operator means bounded sequences have images with convergent subsequences. The unit vectors are a bounded sequence whose points stay a fixed distance apart.'
        return P(2, 'co-proof', q, SELF(show), sol)
    if form == 'diag':
        name, comp = r.choice([d for d in DIAGS if d[1]])
        q = 'Let $D$ be the diagonal operator $(Dx)_n = d_n x_n$ on $\\ell^2$ with $d_n = %s$. Prove that $D$ is compact.' % name
        show = 'Let $D_N$ be the truncation $(D_Nx)_n = d_nx_n$ for $n \\le N$ and $0$ otherwise. Each $D_N$ has finite rank, hence is compact. $(D - D_N)$ is diagonal with entries $d_n$ for $n > N$, so $$\\|D - D_N\\| = \\sup_{n > N}|d_n| \\to 0 \\quad\\text{since } d_n = %s \\to 0.$$ Compact operators form a closed subspace of $B(\\ell^2)$, so the norm limit $D$ is compact.' % name
        sol = 'Strategy: approximate by finite-rank truncations; the error is the tail sup of the diagonal, which goes to $0$. Then use that compact operators are closed in operator norm.'
        return P(2, 'co-proof', q, SELF(show), sol)
    if form == 'weak':
        q = 'Let $K: H \\to H$ be a compact operator on a Hilbert space and $(e_n)$ an orthonormal sequence. Prove that $\\|Ke_n\\| \\to 0$.'
        show = 'Since $e_n \\rightharpoonup 0$ (Bessel), for any $y$, $\\langle Ke_n, y\\rangle = \\langle e_n, K^*y\\rangle \\to 0$, so $Ke_n \\rightharpoonup 0$. Suppose $\\|Ke_n\\| \\not\\to 0$: then some subsequence has $\\|Ke_{n_j}\\| \\ge \\varepsilon$. By compactness a further subsequence $Ke_{n_{j_i}}$ converges in norm to some $z$, and norm limits equal weak limits, so $z = 0$. That contradicts $\\|Ke_{n_{j_i}}\\| \\ge \\varepsilon$. Hence $\\|Ke_n\\| \\to 0$.'
        sol = 'Strategy: compact operators turn weakly convergent sequences into norm-convergent ones. Get weak convergence of $Ke_n$ to $0$ first, then use compactness plus uniqueness of limits on subsequences.'
        return P(2, 'co-proof', q, SELF(show), sol)
    q = 'Show that $M f(x) = x f(x)$ on $L^2[0,1]$ is bounded and self-adjoint but not compact.'
    show = '$|xf(x)| \\le |f(x)|$, so $\\|M\\| \\le 1$, and $\\langle Mf, g\\rangle = \\int x f\\bar g = \\langle f, Mg\\rangle$. Suppose $M$ were compact. Consider $f_n = \\sqrt2\\sin(n\\pi x)$, orthonormal in $L^2[0,1]$; compact operators send orthonormal sequences to norm-null ones, so $\\|Mf_n\\|_2 \\to 0$. But $\\|Mf_n\\|_2^2 = 2\\int_0^1 x^2\\sin^2(n\\pi x)\\,dx \\to 2\\cdot\\frac12\\int_0^1 x^2 = \\frac13$ (since $\\sin^2(n\\pi x) \\rightharpoonup \\frac12$). Contradiction, so $M$ is not compact. (Alternatively: $M$ has no eigenvalues, while a nonzero compact self-adjoint operator must have one.)'
    sol = 'Strategy: use the necessary condition $\\|Ke_n\\| \\to 0$ for an orthonormal sequence, and find one where $\\|Me_n\\|$ stays away from $0$.'
    return P(2, 'co-proof', q, SELF(show), sol)


L_COMPACT = lesson(
    'Compact operators are the infinite-dimensional operators that behave most like matrices. They squeeze bounded sets into nearly finite-dimensional ones, and that is what makes their spectral theory work.',
    [('Definition', '$K \\in B(X, Y)$ is **compact** if it maps bounded sets to relatively compact sets; equivalently, every bounded sequence $(x_n)$ has a subsequence with $(Kx_{n_k})$ convergent.\n- Finite-rank bounded operators are compact.\n- Norm limits of compact operators are compact (for $Y$ Banach).\n- In a Hilbert space, compact = norm limit of finite rank.\n- Compact operators form a two-sided ideal.\n- The identity on an infinite-dimensional space is **not** compact.'),
     ('Main examples', '- Diagonal $(Dx)_n = d_nx_n$ on $\\ell^2$ is compact iff $d_n \\to 0$.\n- Hilbert-Schmidt integral operators $Kf(x) = \\int_0^1 k(x, y)f(y)\\,dy$ with $\\|k\\|_{L^2([0,1]^2)} < \\infty$; then $\\|K\\| \\le \\|K\\|_{HS} = \\|k\\|_{L^2}$.\n- The Volterra operator $Vf(x) = \\int_0^x f$.\nNot compact: the identity, shifts, multiplication by $x$ on $L^2[0,1]$.'),
     ('Worked example', '$D = \\operatorname{diag}(\\frac{1}{n^2})$ on $\\ell^2$: truncating after $N$ terms gives $\\|D - D_N\\| = \\frac{1}{(N+1)^2}$, which goes to $0$, so $D$ is compact.\n$k(x, y) = xy$ on $[0,1]^2$: $\\int\\int x^2y^2 = \\frac19$, so $\\|K\\|_{HS} = \\frac13$. Here $K$ has rank one: $Kf = \\langle f, y\\rangle x$, so $\\|K\\| = \\|x\\|_2^2 = \\frac13$ too.'),
     ('A useful test', 'If $(e_n)$ is orthonormal, then $e_n \\rightharpoonup 0$, and a compact $K$ must have $\\|Ke_n\\| \\to 0$. Compact operators turn weak convergence into norm convergence. That kills compactness for $x \\cdot$ on $L^2[0,1]$: $\\|x\\sqrt2\\sin(n\\pi x)\\| \\to \\frac{1}{\\sqrt3}$.')],
    ['Thinking bounded entries are enough for a diagonal operator to be compact. They must tend to $0$.', 'Confusing $\\|K\\|$ with $\\|K\\|_{HS}$: the HS norm is only an upper bound in general.', 'Believing a compact operator can have a bounded inverse in infinite dimensions.'],
    'Compact: bounded sequences $\\to$ convergent subsequences.\nFinite rank and their limits are compact.\nDiagonal: compact iff $d_n \\to 0$.\n$L^2$ kernels give Hilbert-Schmidt, hence compact.')


# ------------------------------------------------------------------ 10. spectral theory
def min_kernel_apply(f):
    """(Kf)(x) for k = min(x, y) on [0,1]."""
    return sp.integrate((y * f.subs(x, y)), (y, 0, x)) + x * sp.integrate(f.subs(x, y), (y, x, 1))


def green_apply(f):
    """(Gf)(x) for k = min(x,y) - xy."""
    return min_kernel_apply(f) - x * sp.integrate(y * f.subs(x, y), (y, 0, 1))


def g_spectral(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['rank1', 'kernel', 'matrix'], 'sp1')
        if kind == 'rank1':
            gname, g = r.choice([('x', x), ('x^2', x ** 2), ('x^3', x ** 3), ('1 + x', 1 + x), ('2x - 1', 2 * x - 1), ('x + 2', x + 2), ('\\sqrt{x}', sp.sqrt(x)), ('1 - x^2', 1 - x ** 2)])
            c = r.choice([1, 2, 3])
            lam = c * sp.integrate(g ** 2, (x, 0, 1))
            kg = g.subs(x, y)
            Kg = c * g * sp.integrate(kg * kg, (y, 0, 1))
            assert sp.simplify(Kg - lam * g) == 0
            q = 'Let $(Kf)(x) = \\displaystyle\\int_0^1 %sg(x)g(y)f(y)\\,dy$ on $L^2[0,1]$ with $g(x) = %s$. $K$ is compact, self-adjoint and rank one. Find its nonzero eigenvalue.' % ('' if c == 1 else c, gname)
            sol = '$Kf = %s\\langle f, g\\rangle g$, so the range is spanned by $g$, and $Kg = %s\\|g\\|_2^2\\,g$. So the only nonzero eigenvalue is $$\\lambda = %s\\int_0^1 \\left(%s\\right)^2dx = %s$$ with eigenfunction $g$; everything orthogonal to $g$ is in the kernel (eigenvalue $0$).' % (
                '' if c == 1 else c, '' if c == 1 else c, '' if c == 1 else c, gname, L(lam))
            return P(1, 'sp-rank1', q, numv(lam), sol)
        if kind == 'kernel':
            n = rnd(r, 1, 6)
            which = r.choice(['min', 'green'])
            if which == 'min':
                ef = sp.sin((n - R(1, 2)) * pi * x)
                lam = 1 / ((n - R(1, 2)) ** 2 * pi ** 2)
                assert sp.simplify(min_kernel_apply(ef) - lam * ef) == 0
                q = 'The operator $(Kf)(x) = \\displaystyle\\int_0^1 \\min(x, y)f(y)\\,dy$ on $L^2[0,1]$ is compact, self-adjoint and positive. Its eigenvalues, listed in decreasing order, are $\\lambda_1 > \\lambda_2 > \\cdots$. Find $\\lambda_{%d}$.' % n
                sol = 'Differentiate $\\lambda u = Ku = \\int_0^x yu(y)dy + x\\int_x^1 u(y)dy$ twice: $\\lambda u\' = \\int_x^1 u$ and $\\lambda u\'\' = -u$, with $u(0) = 0$ and $u\'(1) = 0$. So $u = \\sin(\\omega x)$ with $\\cos\\omega = 0$: $\\omega = (n - \\frac12)\\pi$, and $\\lambda = \\frac{1}{\\omega^2}$. $$\\lambda_{%d} = \\frac{1}{\\left(%s\\right)^2\\pi^2} = %s \\approx %s$$' % (n, L(n - R(1, 2)), L(lam), num_str(float(lam), 5))
            else:
                ef = sp.sin(n * pi * x)
                lam = 1 / (n ** 2 * pi ** 2)
                assert sp.simplify(green_apply(ef) - lam * ef) == 0
                q = 'The operator $(Gf)(x) = \\displaystyle\\int_0^1 \\left(\\min(x, y) - xy\\right)f(y)\\,dy$ on $L^2[0,1]$ (the Green\'s operator of $-u\'\' = f$, $u(0) = u(1) = 0$) is compact and self-adjoint. Find its $%d$th largest eigenvalue $\\lambda_{%d}$.' % (n, n)
                sol = '$u = Gf$ solves $-u\'\' = f$ with $u(0) = u(1) = 0$. So $Gu = \\lambda u$ means $-\\lambda u\'\' = u$ with those boundary conditions: $u = \\sin(n\\pi x)$ and $\\lambda = \\frac{1}{n^2\\pi^2}$. $$\\lambda_{%d} = \\frac{1}{%d\\pi^2} = %s \\approx %s$$' % (n, n * n, L(lam), num_str(float(lam), 5))
                sol = sol.replace('\\frac{1}{1\\pi^2}', '\\frac{1}{\\pi^2}')
            return P(1, 'sp-kernel', q, numv(lam), sol)
        a, b, c = rnd(r, -4, 4), rnd(r, -4, 4), rnd(r, -4, 4)
        if b == 0:
            return None
        A = sp.Matrix([[a, b], [b, c]])
        ev = list(A.eigenvals())
        want = r.choice(['max', 'norm'])
        val = max(ev, key=float) if want == 'max' else max((abs(e) for e in ev), key=float)
        val = sp.simplify(val)
        q = 'For the self-adjoint matrix $A = %s$, find %s.' % (mtex(A), 'its largest eigenvalue' if want == 'max' else 'the operator norm $\\|A\\|_2$')
        sol = 'Eigenvalues solve $%s = 0$: $$\\lambda = %s$$ %s' % (
            dpoly([1, -A.trace(), A.det()], '\\lambda'), ', '.join(L(sp.simplify(e)) for e in ev),
            'The largest is $%s \\approx %s$.' % (L(val), num_str(float(val), 4)) if want == 'max' else 'For a self-adjoint operator, $\\|A\\| = \\max|\\lambda|$ (spectral theorem), so $\\|A\\|_2 = %s \\approx %s$.' % (L(val), num_str(float(val), 4)))
        return P(1, 'sp-matrix', q, numv(val), sol)
    kind = kind_of(tier, ['rank2', 'trace', 'proof'], 'sp2')
    if kind == 'rank2':
        m, n = r.sample([0, 1, 2, 3], 2)
        u, v = x ** m, x ** n
        G = sp.Matrix([[R(1, 2 * m + 1), R(1, m + n + 1)], [R(1, m + n + 1), R(1, 2 * n + 1)]])
        ev = list(G.eigenvals())
        lam = max(ev, key=float)
        # verify: K applied to a u + b v
        evecs = G.eigenvects()
        vec = [e for e in evecs if sp.simplify(e[0] - lam) == 0][0][2][0]
        fn = vec[0] * u + vec[1] * v
        Kf = u * sp.integrate((u * fn).subs(x, y), (y, 0, 1)) + v * sp.integrate((v * fn).subs(x, y), (y, 0, 1))
        assert sp.simplify(Kf - lam * fn) == 0
        kt = '%s + %s' % (L(u * u.subs(x, y)) if m else '1', L(v * v.subs(x, y)) if n else '1')
        q = 'Let $K$ on $L^2[0,1]$ have kernel $k(x, y) = %s$. Find the largest eigenvalue of $K$.' % kt
        sol = '$Kf = \\langle f, u\\rangle u + \\langle f, v\\rangle v$ with $u = %s$, $v = %s$, so eigenfunctions with $\\lambda \\ne 0$ lie in $\\operatorname{span}\\{u, v\\}$. On $f = \\alpha u + \\beta v$, $K$ acts by the Gram matrix $$\\begin{pmatrix}\\langle u, u\\rangle & \\langle u, v\\rangle \\\\ \\langle v, u\\rangle & \\langle v, v\\rangle\\end{pmatrix} = %s.$$ Its eigenvalues solve $\\lambda^2 - %s\\lambda + %s = 0$; the larger is $$\\lambda = %s \\approx %s$$' % (
            L(u), L(v), mtex(G), L(G.trace()), L(G.det()), L(lam), num_str(float(lam), 5))
        return P(2, 'sp-rank2', q, numv(lam), sol)
    if kind == 'trace':
        c = r.choice([1, 2, 3, 4])
        which = r.choice(['min', 'green'])
        what = r.choice(['sum', 'sq'])
        if which == 'min':
            kt = '%s\\min(x, y)' % ('' if c == 1 else c)
            diag = sp.integrate(x, (x, 0, 1))
            hs = sp.integrate(sp.integrate(y ** 2, (y, 0, x)) + sp.integrate(x ** 2, (y, x, 1)), (x, 0, 1))
            lams = lambda j: 1 / ((j - R(1, 2)) ** 2 * pi ** 2)
        else:
            kt = '%s\\left(\\min(x, y) - xy\\right)' % ('' if c == 1 else c)
            diag = sp.integrate(x - x ** 2, (x, 0, 1))
            hs = sp.integrate(sp.integrate((y - x * y) ** 2, (y, 0, x)) + sp.integrate((x - x * y) ** 2, (y, x, 1)), (x, 0, 1))
            lams = lambda j: 1 / (j ** 2 * pi ** 2)
        j = sp.Symbol('j', integer=True, positive=True)
        if what == 'sum':
            val = c * diag
            assert sp.simplify(sp.summation(c * lams(j), (j, 1, oo)) - val) == 0
            q = 'The compact positive operator with continuous kernel $k(x, y) = %s$ on $L^2[0,1]$ has eigenvalues $\\lambda_1 \\ge \\lambda_2 \\ge \\cdots > 0$. Find $\\displaystyle\\sum_n \\lambda_n$.' % kt
            sol = 'For a positive operator with continuous kernel, Mercer\'s theorem gives $k(x, y) = \\sum\\lambda_n\\phi_n(x)\\phi_n(y)$ uniformly, so the trace is $$\\sum_n\\lambda_n = \\int_0^1 k(x, x)\\,dx = %s$$ (Check: the eigenvalues are $%s\\cdot\\frac{1}{%s\\pi^2}$, and summing them gives the same number.)' % (
                L(val), '' if c == 1 else c, '(n - \\frac12)^2' if which == 'min' else 'n^2')
        else:
            val = c ** 2 * hs
            assert sp.simplify(sp.summation((c * lams(j)) ** 2, (j, 1, oo)) - val) == 0
            q = 'The compact self-adjoint operator with kernel $k(x, y) = %s$ on $L^2[0,1]$ has eigenvalues $\\lambda_n$ (with multiplicity). Find $\\displaystyle\\sum_n \\lambda_n^2$.' % kt
            sol = 'For a Hilbert-Schmidt self-adjoint operator, $\\sum\\lambda_n^2 = \\|K\\|_{HS}^2 = \\int_0^1\\int_0^1|k(x, y)|^2\\,dy\\,dx$ (expand $k$ in the eigenbasis and use Parseval). Splitting the square along the diagonal: $$\\sum_n\\lambda_n^2 = %s$$ %s' % (
                L(val), '(With $\\lambda_n = \\frac{%s}{n^2\\pi^2}$ this is a slick proof that $\\sum\\frac{1}{n^4} = \\frac{\\pi^4}{90}$.)' % c if which == 'green' else '')
        return P(2, 'sp-trace', q, numv(val), sol)
    form = r.choice(['minef', 'greenef', 'real', 'orth', 'norm'])
    if form in ('minef', 'greenef'):
        n = rnd(r, 1, 6)
        if form == 'minef':
            om = (n - R(1, 2)) * pi
            ef = sp.sin(om * x)
            assert sp.simplify(min_kernel_apply(ef) - ef / om ** 2) == 0
            q = 'Verify directly that $\\phi(x) = \\sin\\left(%s\\pi x\\right)$ is an eigenfunction of $(Kf)(x) = \\displaystyle\\int_0^1\\min(x, y)f(y)\\,dy$ on $L^2[0,1]$, and find its eigenvalue.' % L(n - R(1, 2))
            show = ('Let $\\omega = %s\\pi$, so $\\cos\\omega = 0$. Split at $y = x$: $$K\\phi(x) = \\int_0^x y\\sin(\\omega y)\\,dy + x\\int_x^1\\sin(\\omega y)\\,dy.$$ '
                    'First integral (by parts): $-\\frac{x\\cos\\omega x}{\\omega} + \\frac{\\sin\\omega x}{\\omega^2}$. Second: $x\\cdot\\frac{\\cos\\omega x - \\cos\\omega}{\\omega} = \\frac{x\\cos\\omega x}{\\omega}$ since $\\cos\\omega = 0$. '
                    'Adding, the $x\\cos\\omega x$ terms cancel and $$K\\phi = \\frac{1}{\\omega^2}\\sin\\omega x = \\frac{1}{%s\\pi^2}\\phi.$$ So $\\phi$ is an eigenfunction with eigenvalue $\\lambda = %s$.') % (L(n - R(1, 2)), L((n - R(1, 2)) ** 2), L(1 / om ** 2))
        else:
            om = n * pi
            ef = sp.sin(om * x)
            assert sp.simplify(green_apply(ef) - ef / om ** 2) == 0
            q = 'Verify that $\\phi(x) = \\sin(%s\\pi x)$ is an eigenfunction of $(Gf)(x) = \\displaystyle\\int_0^1 \\left(\\min(x, y) - xy\\right)f(y)\\,dy$, and find its eigenvalue.' % ('' if n == 1 else n)
            show = ('Let $u = G\\phi$. Writing $u(x) = (1 - x)\\int_0^x y\\phi(y)\\,dy + x\\int_x^1(1 - y)\\phi(y)\\,dy$ and differentiating, $$u\'(x) = -\\int_0^x y\\phi + \\int_x^1(1 - y)\\phi, \\qquad u\'\'(x) = -x\\phi(x) - (1 - x)\\phi(x) = -\\phi(x),$$ with $u(0) = u(1) = 0$. '
                    'The function $v = \\frac{\\phi}{%s\\pi^2}$ also satisfies $-v\'\' = \\phi$ and $v(0) = v(1) = 0$, and that boundary value problem has a unique solution (the difference is linear and vanishes at both ends). So $G\\phi = \\frac{1}{%s\\pi^2}\\phi$: eigenvalue $\\lambda = %s$.') % (n * n, n * n, L(1 / om ** 2))
            show = show.replace('{1\\pi^2}', '{\\pi^2}')
        sol = 'Strategy: either integrate directly, splitting the kernel at $y = x$, or differentiate $K\\phi$ twice to see it solves a simple boundary value problem that $\\phi$ (scaled) also solves.'
        return P(2, 'sp-proof', q, SELF(show), sol)
    if form == 'real':
        q = 'Let $T$ be a bounded self-adjoint operator on a Hilbert space. Prove that every eigenvalue of $T$ is real, and that eigenvectors for distinct eigenvalues are orthogonal.'
        show = 'If $Tx = \\lambda x$ with $x \\ne 0$, then $\\lambda\\|x\\|^2 = \\langle Tx, x\\rangle = \\langle x, Tx\\rangle = \\bar\\lambda\\|x\\|^2$, so $\\lambda = \\bar\\lambda$ is real. If $Tx = \\lambda x$, $Ty = \\mu y$ with $\\lambda \\ne \\mu$ (both real), then $$\\lambda\\langle x, y\\rangle = \\langle Tx, y\\rangle = \\langle x, Ty\\rangle = \\mu\\langle x, y\\rangle,$$ so $(\\lambda - \\mu)\\langle x, y\\rangle = 0$ and $\\langle x, y\\rangle = 0$.'
        sol = 'Strategy: move $T$ across the inner product and compare both sides; conjugate symmetry does the rest.'
    elif form == 'orth':
        q = 'Let $K$ be a compact operator on a Hilbert space and $\\lambda \\ne 0$. Prove that the eigenspace $\\ker(K - \\lambda I)$ is finite-dimensional.'
        show = 'Suppose not. Then there is an infinite orthonormal sequence $(e_n)$ in $\\ker(K - \\lambda I)$, so $Ke_n = \\lambda e_n$. Since $K$ is compact and $(e_n)$ is bounded, $(Ke_n) = (\\lambda e_n)$ has a convergent subsequence. But for $n \\ne m$, $\\|\\lambda e_n - \\lambda e_m\\| = |\\lambda|\\sqrt2 > 0$ is constant, so no subsequence is Cauchy. Contradiction.'
        sol = 'Strategy: on the eigenspace $K$ acts like $\\lambda I$, and $\\lambda I$ with $\\lambda \\ne 0$ is not compact on an infinite-dimensional space.'
    else:
        q = 'Let $K$ be a compact self-adjoint operator on a Hilbert space. Prove that $\\|K\\| = \\sup_{\\|x\\| = 1}|\\langle Kx, x\\rangle|$ is attained, and conclude that $\\|K\\|$ or $-\\|K\\|$ is an eigenvalue.'
        show = 'For self-adjoint $T$ one has $\\|T\\| = \\sup_{\\|x\\| = 1}|\\langle Tx, x\\rangle|$ (polarization). Assume $K \\ne 0$ and choose unit $x_n$ with $\\langle Kx_n, x_n\\rangle \\to \\lambda$, where $|\\lambda| = \\|K\\|$. By compactness pass to a subsequence with $Kx_n \\to y$. Then $$\\|Kx_n - \\lambda x_n\\|^2 = \\|Kx_n\\|^2 - 2\\lambda\\langle Kx_n, x_n\\rangle + \\lambda^2 \\le 2\\lambda^2 - 2\\lambda\\langle Kx_n, x_n\\rangle \\to 0.$$ So $\\lambda x_n = Kx_n - (Kx_n - \\lambda x_n) \\to y$, giving $x_n \\to y/\\lambda =: x$ with $\\|x\\| = 1$, and by continuity $Kx = \\lambda x$. So $\\lambda = \\pm\\|K\\|$ is an eigenvalue.'
        sol = 'Strategy: maximize the quadratic form; compactness gives a convergent image subsequence, and the "approximate eigenvector" estimate upgrades it to an actual eigenvector. Iterating on the orthogonal complement gives the full spectral theorem.'
    return P(2, 'sp-proof', q, SELF(show), sol)


L_SPECTRAL = lesson(
    'The spectral theorem for compact self-adjoint operators is the infinite-dimensional version of "a symmetric matrix can be diagonalized in an orthonormal basis." It is the engine behind Fourier series, Sturm-Liouville theory, and much of PDE.',
    [('The theorem', 'Let $K$ be a compact self-adjoint operator on a Hilbert space $H$. Then there is an orthonormal sequence $(\\phi_n)$ and real eigenvalues $\\lambda_n \\to 0$ (finitely many, or a sequence tending to $0$) with $$Kx = \\sum_n\\lambda_n\\langle x, \\phi_n\\rangle\\phi_n \\quad\\text{for all } x,$$ and $H = \\ker K \\oplus \\overline{\\operatorname{span}}\\{\\phi_n\\}$. Each nonzero eigenvalue has finite multiplicity, and $\\|K\\| = \\max|\\lambda_n|$.\nThe proof: $\\pm\\|K\\|$ is an eigenvalue (maximize $|\\langle Kx, x\\rangle|$ using compactness), then repeat on the orthogonal complement.'),
     ('Integral operators', 'For a real symmetric kernel $k(x, y) = k(y, x)$ in $L^2$, $Kf = \\int k(\\cdot, y)f(y)\\,dy$ is compact self-adjoint, and\n- $\\sum\\lambda_n^2 = \\iint|k|^2$ (Hilbert-Schmidt norm squared),\n- if $K \\ge 0$ and $k$ is continuous, $\\sum\\lambda_n = \\int k(x, x)\\,dx$ (Mercer).\nFinite-rank kernels $\\sum_i u_i(x)u_i(y)$ reduce to the Gram matrix of the $u_i$.'),
     ('Worked example', '$k(x, y) = \\min(x, y)$ on $[0,1]$. Solving $Ku = \\lambda u$ by differentiating twice gives $\\lambda u\'\' = -u$, $u(0) = 0$, $u\'(1) = 0$, so $$\\phi_n = \\sqrt2\\sin\\left((n - \\tfrac12)\\pi x\\right), \\qquad \\lambda_n = \\frac{1}{(n - \\frac12)^2\\pi^2}.$$ So $\\lambda_1 = \\frac{4}{\\pi^2}$, $\\|K\\| = \\frac{4}{\\pi^2}$. Mercer: $\\sum\\lambda_n = \\int_0^1 x\\,dx = \\frac12$, i.e. $\\sum\\frac{1}{(2n-1)^2} = \\frac{\\pi^2}{8}$.'),
     ('Self-adjoint basics', 'Eigenvalues of a self-adjoint operator are real, and eigenvectors for different eigenvalues are orthogonal. For a symmetric matrix $\\begin{pmatrix} 2 & 1 \\\\ 1 & 2 \\end{pmatrix}$ the eigenvalues are $3$ and $1$, eigenvectors $(1, 1)$ and $(1, -1)$, and $\\|A\\|_2 = 3$.')],
    ['Expecting a nonzero eigenvalue for a compact operator that isn\'t self-adjoint: the Volterra operator is compact with **no** eigenvalues.', 'Forgetting $\\ker K$ in the decomposition of $H$.', 'Using Mercer\'s trace formula for kernels that aren\'t positive or continuous.'],
    'Compact self-adjoint: $Kx = \\sum\\lambda_n\\langle x, \\phi_n\\rangle\\phi_n$.\n$\\lambda_n$ real, $\\to 0$, finite multiplicity.\n$\\|K\\| = \\max|\\lambda_n|$, $\\sum\\lambda_n^2 = \\|k\\|_{L^2}^2$.\nMercer: $\\sum\\lambda_n = \\int k(x, x)$ for positive continuous kernels.')


# ------------------------------------------------------------------ 11. Banach-Alaoglu
TF_BA = [
    ('The closed unit ball of $X^*$ is compact in the weak* topology, for every normed space $X$.', True, 'That is the Banach-Alaoglu theorem. The proof embeds the ball in the product $\\prod_{x \\in X}[-\\|x\\|, \\|x\\|]$, compact by Tychonoff, as a closed subset.'),
    ('The closed unit ball of $\\ell^2$ is compact in the norm topology.', False, '$(e_n)$ lies in the ball and has no norm-convergent subsequence ($\\|e_n - e_m\\| = \\sqrt2$). In infinite dimensions the unit ball is never norm compact.'),
    ('The closed unit ball of $\\ell^2$ is weakly compact.', True, '$\\ell^2$ is reflexive (it is its own dual by Riesz), so the weak and weak* topologies agree and Alaoglu applies.'),
    ('If $X$ is separable, every bounded sequence in $X^*$ has a weak* convergent subsequence.', True, 'For separable $X$ the weak* topology on bounded sets of $X^*$ is metrizable, so weak* compactness of balls gives sequential compactness. Directly: a diagonal argument over a countable dense set.'),
    ('The closed unit ball of $c_0$ is weakly compact.', False, '$c_0$ is not reflexive. The sequence $s_n = e_1 + \\cdots + e_n$ is in the ball, and any weak limit would have to be $(1, 1, 1, \\dots) \\notin c_0$.'),
    ('In a reflexive Banach space, every bounded sequence has a weakly convergent subsequence.', True, 'Reflexive means $J(X) = X^{**}$, so the unit ball is weak* compact in $X^{**}$, hence weakly compact; Eberlein-Smulian then gives sequential compactness.'),
    ('In $C[0,1]^*$, the point masses $\\delta_{1/n}$ converge to $\\delta_0$ in norm.', False, 'They converge weak* ($f(1/n) \\to f(0)$ for every continuous $f$), but $\\|\\delta_{1/n} - \\delta_0\\| = 2$: take $f$ with $f(1/n) = 1$, $f(0) = -1$, $\\|f\\|_\\infty = 1$.'),
    ('The unit vectors $e_n$, viewed in $\\ell^\\infty = (\\ell^1)^*$, converge weak* to $0$.', True, 'For $x \\in \\ell^1$, $\\langle e_n, x\\rangle = x_n \\to 0$.'),
]


def g_alaoglu(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['wstar', 'tf', 'wstar'], 'ba1')
        m = rnd(r, 1, 4)
        a, b, c = rnd(r, 1, 4), rnd(r, -3, 3), rnd(r, -3, 3)
        f = a * x ** m + b * x + c
        if kind == 'wstar':
            form = r.choice(['riemann', 'top', 'bottom', 'spike'])
            n = sp.Symbol('n', integer=True, positive=True)
            k = sp.Symbol('k', integer=True, positive=True)
            if form == 'riemann':
                expr = sp.summation(f.subs(x, k / n), (k, 1, n)) / n
                val = sp.integrate(f, (x, 0, 1))
                desc = '\\mu_n = \\frac1n\\sum_{k=1}^n \\delta_{k/n}'
                limtex = '\\frac1n\\sum_{k=1}^{n} f\\left(\\tfrac kn\\right)'
                why = 'These are Riemann sums, so $\\mu_n \\to$ Lebesgue measure on $[0,1]$ weak*: $\\int f\\,d\\mu_n \\to \\int_0^1 f\\,dx$ for every continuous $f$.'
            elif form == 'top':
                expr = sp.integrate(f * n * x ** (n - 1), (x, 0, 1))
                val = f.subs(x, 1)
                desc = 'd\\mu_n = n x^{n-1}\\,dx'
                limtex = '\\int_0^1 f(x)\\,n x^{n-1}\\,dx'
                why = 'Each $\\mu_n$ is a probability measure whose mass piles up near $x = 1$, so $\\mu_n \\to \\delta_1$ weak*: the limit is $f(1)$.'
            elif form == 'bottom':
                expr = sp.integrate(f * (n + 1) * (1 - x) ** n, (x, 0, 1))
                val = f.subs(x, 0)
                desc = 'd\\mu_n = (n + 1)(1 - x)^{n}\\,dx'
                limtex = '\\int_0^1 f(x)\\,(n + 1)(1 - x)^{n}\\,dx'
                why = 'Each $\\mu_n$ is a probability measure concentrating at $x = 0$, so $\\mu_n \\to \\delta_0$ weak*: the limit is $f(0)$.'
            else:
                expr = sp.integrate(f, (x, 0, 1 / n)) * n
                val = f.subs(x, 0)
                desc = 'd\\mu_n = n\\mathbf{1}_{[0, 1/n]}\\,dx'
                limtex = 'n\\int_0^{1/n} f(x)\\,dx'
                why = 'This is the average of $f$ over $[0, \\frac1n]$, which tends to $f(0)$ by continuity, so $\\mu_n \\to \\delta_0$ weak*.'
            lim = sp.limit(expr, n, oo)
            assert sp.simplify(lim - val) == 0
            q = 'In $C[0,1]^*$ (finite signed measures), let $%s$. With $f(x) = %s$, find $\\displaystyle\\lim_{n \\to \\infty} %s$.' % (desc, dpoly(f), limtex)
            sol = why + ' Here $$\\lim = %s$$' % L(val)
            return P(1, 'ba-wstar', q, NUM(val), sol)
        return TF(1, 'ba-tf', r, TF_BA)
    kind = kind_of(tier, ['combo', 'proof', 'combo', 'proof'], 'ba2')
    if kind == 'combo':
        m = rnd(r, 1, 3)
        a, b, c = rnd(r, 1, 4), rnd(r, -3, 3), rnd(r, -3, 3)
        f = a * x ** m + b * x + c
        n = sp.Symbol('n', integer=True, positive=True)
        s, w = rnd(r, 1, 3), rnd(r, 1, 3)
        form = r.choice(['ends', 'mix'])
        if form == 'ends':
            expr = s * sp.integrate(f * n * x ** (n - 1), (x, 0, 1)) + w * sp.integrate(f * (n + 1) * (1 - x) ** n, (x, 0, 1))
            val = s * f.subs(x, 1) + w * f.subs(x, 0)
            desc = 'd\\mu_n = \\left(%s n x^{n-1} + %s(n + 1)(1 - x)^{n}\\right)dx' % ('' if s == 1 else s, '' if w == 1 else w)
            why = 'The first piece tends weak* to $%s\\delta_1$ and the second to $%s\\delta_0$, so $\\mu_n \\to %s\\delta_1 + %s\\delta_0$ weak* and the limit is $%sf(1) + %sf(0)$.' % (
                '' if s == 1 else s, '' if w == 1 else w, '' if s == 1 else s, '' if w == 1 else w, '' if s == 1 else s, '' if w == 1 else w)
        else:
            expr = s * sp.integrate(f * n * x ** (n - 1), (x, 0, 1)) + w * sp.integrate(f, (x, 0, 1))
            val = s * f.subs(x, 1) + w * sp.integrate(f, (x, 0, 1))
            desc = 'd\\mu_n = \\left(%s n x^{n-1} + %s\\right)dx' % ('' if s == 1 else s, w)
            why = 'The first piece tends weak* to $%s\\delta_1$; the second is a fixed multiple of Lebesgue measure. So the limit is $%sf(1) + %s\\int_0^1 f$.' % ('' if s == 1 else s, '' if s == 1 else s, w)
        lim = sp.limit(expr, n, oo)
        assert sp.simplify(lim - val) == 0
        q = 'Let $%s$ on $[0,1]$. Note $\\|\\mu_n\\| = %d$ for every $n$, so by Banach-Alaoglu (and separability of $C[0,1]$) some subsequence converges weak*; here the whole sequence does. For $f(x) = %s$, find $\\displaystyle\\lim_{n \\to \\infty}\\int_0^1 f\\,d\\mu_n$.' % (desc, s + w, dpoly(f))
        sol = why + ' With $f(0) = %s$, $f(1) = %s$%s: $$\\lim\\int f\\,d\\mu_n = %s$$ Note the limit measure can have point masses even though every $\\mu_n$ has a density: weak* limits are allowed to concentrate.' % (
            L(f.subs(x, 0)), L(f.subs(x, 1)), ', $\\int_0^1 f = %s$' % L(sp.integrate(f, (x, 0, 1))) if form == 'mix' else '', L(val))
        return P(2, 'ba-combo', q, NUM(val), sol)
    form = r.choice(['delta', 'delta', 'diag', 'reflex', 'c0'])
    if form == 'delta':
        a = r.choice([0, R(1, 4), R(1, 3), R(1, 2), R(2, 3), R(3, 4)])
        an = '%s + %s' % (L(a), L((1 - a) / (sp.Symbol('n') + 1))) if a else '\\frac{1}{n + 1}'
        q = 'Let $a_n = %s$ and consider the point masses $\\delta_{a_n} \\in C[0,1]^*$, $\\delta_{a_n}(f) = f(a_n)$. Prove that $\\delta_{a_n} \\to \\delta_{%s}$ weak* but not in norm.' % (an, L(a))
        show = ('$a_n \\in [0,1]$ and $a_n \\to %s$. **Weak*:** for each $f \\in C[0,1]$, continuity gives $\\delta_{a_n}(f) = f(a_n) \\to f(%s) = \\delta_{%s}(f)$.\n'
                '**Not in norm:** for each $n$, $a_n \\ne %s$, so there is a continuous $f$ on $[0,1]$ with $\\|f\\|_\\infty = 1$, $f(a_n) = 1$ and $f(%s) = -1$ (piecewise linear between the two points, constant outside). Then $$\\|\\delta_{a_n} - \\delta_{%s}\\| \\ge |f(a_n) - f(%s)| = 2,$$ and $\\le 2$ is clear. So $\\|\\delta_{a_n} - \\delta_{%s}\\| = 2$ for all $n$.') % tuple([L(a)] * 8)
        sol = 'Strategy: weak* convergence in $C[0,1]^*$ is just pointwise convergence on continuous functions, which is continuity. Norm distance between distinct point masses is always $2$, witnessed by a function that is $+1$ at one point and $-1$ at the other.'
        return P(2, 'ba-proof', q, SELF(show), sol)
    if form == 'diag':
        q = 'Let $X$ be a separable normed space with dense sequence $(x_k)$. Prove directly (by a diagonal argument) that every bounded sequence $(f_n)$ in $X^*$ has a weak* convergent subsequence.'
        show = ('Let $\\|f_n\\| \\le M$. The scalars $f_n(x_1)$ are bounded by $M\\|x_1\\|$, so some subsequence $f_{n}^{(1)}$ has $f^{(1)}_n(x_1)$ convergent. Extract from it a subsequence $f^{(2)}_n$ with $f^{(2)}_n(x_2)$ convergent, and so on. The diagonal sequence $g_n = f^{(n)}_n$ is eventually a subsequence of each $f^{(k)}$, so $g_n(x_k)$ converges for every $k$.\n'
                'Now let $x \\in X$ and $\\varepsilon > 0$; pick $x_k$ with $\\|x - x_k\\| < \\varepsilon$. Then $$|g_n(x) - g_m(x)| \\le |g_n(x - x_k)| + |g_n(x_k) - g_m(x_k)| + |g_m(x_k - x)| \\le 2M\\varepsilon + |g_n(x_k) - g_m(x_k)|,$$ so $(g_n(x))$ is Cauchy and converges; call the limit $g(x)$. $g$ is linear, and $|g(x)| \\le M\\|x\\|$, so $g \\in X^*$ and $g_n \\to g$ weak*.')
        sol = 'Strategy: countably many points let you diagonalize; equicontinuity (the uniform bound $M$) spreads convergence from the dense set to all of $X$; the limit inherits linearity and the bound.'
        return P(2, 'ba-proof', q, SELF(show), sol)
    if form == 'reflex':
        p = r.choice([2, 3, R(3, 2), 4])
        q = 'Using Banach-Alaoglu, prove that every bounded sequence in $\\ell^{%s}$ has a weakly convergent subsequence.' % ptex(p)
        qd = conj(p)
        show = 'Since $1 < %s < \\infty$, $\\ell^{%s} = (\\ell^{%s})^*$ isometrically, and $\\ell^{%s}$ is separable. A bounded sequence in $\\ell^{%s}$ is a bounded sequence of functionals on the separable space $\\ell^{%s}$, so by (sequential) Banach-Alaoglu it has a weak* convergent subsequence $x^{(n_k)} \\to x$: $\\sum_j x^{(n_k)}_j y_j \\to \\sum_j x_j y_j$ for every $y \\in \\ell^{%s}$. But $(\\ell^{%s})^* = \\ell^{%s}$ as well (reflexivity), so testing against every $y \\in \\ell^{%s}$ is testing against every element of $(\\ell^{%s})^*$: weak* convergence here **is** weak convergence. So $x^{(n_k)} \\rightharpoonup x$.' % (
            ptex(p), ptex(p), ptex(qd), ptex(qd), ptex(p), ptex(qd), ptex(qd), ptex(p), ptex(qd), ptex(qd), ptex(p))
        sol = 'Strategy: realize $\\ell^p$ as a dual of a separable space so sequential Alaoglu applies, then use reflexivity to see that the weak* and weak topologies coincide.'
        return P(2, 'ba-proof', q, SELF(show), sol)
    q = 'Show that the closed unit ball of $c_0$ is not weakly compact, using $s_n = e_1 + e_2 + \\cdots + e_n$.'
    show = '$\\|s_n\\|_\\infty = 1$. Suppose some subsequence (or subnet) $s_{n_k} \\rightharpoonup s \\in c_0$. Coordinate functionals $x \\mapsto x_j$ are in $c_0^* = \\ell^1$, and $(s_{n_k})_j = 1$ once $n_k \\ge j$, so $s_j = 1$ for every $j$. Then $s = (1, 1, 1, \\dots) \\notin c_0$, a contradiction. So no subsequence of $(s_n)$ converges weakly in $c_0$, and by Eberlein-Smulian the ball is not weakly compact. (Its weak* closure in $c_0^{**} = \\ell^\\infty$ does contain $(1, 1, \\dots)$, as Alaoglu predicts: the ball of $X$ is weak* dense in the ball of $X^{**}$ by Goldstine.)'
    sol = 'Strategy: find a bounded sequence whose only possible weak limit, determined coordinate by coordinate, falls outside the space. That is exactly how non-reflexivity shows up.'
    return P(2, 'ba-proof', q, SELF(show), sol)


L_ALAOGLU = lesson(
    'In infinite dimensions bounded sets are never norm compact. Banach-Alaoglu rescues compactness by switching to the weak* topology: the closed unit ball of a dual space is always weak* compact. It is the functional-analytic version of Bolzano-Weierstrass.',
    [('The theorem', '**Banach-Alaoglu.** For any normed space $X$, the closed unit ball $B_{X^*} = \\{f : \\|f\\| \\le 1\\}$ is compact in the weak* topology.\nProof sketch: $f \\mapsto (f(x))_{x \\in X}$ embeds $B_{X^*}$ into $\\prod_x[-\\|x\\|, \\|x\\|]$, which is compact by Tychonoff; the image is closed because linearity and the bound are preserved under pointwise limits.\n**Sequential version:** if $X$ is separable, every bounded sequence in $X^*$ has a weak* convergent subsequence (a diagonal argument; no Tychonoff needed).'),
     ('Consequences', '- Reflexive spaces ($L^p$, $\\ell^p$ for $1 < p < \\infty$, Hilbert spaces): bounded sequences have weakly convergent subsequences. This is the existence tool behind the direct method in the calculus of variations.\n- Bounded sequences of probability measures on $[0,1]$ have weak* convergent subsequences (Helly\'s selection theorem).\n- Non-reflexive spaces like $c_0$, $L^1$, $C[0,1]$: their own unit balls are **not** weakly compact.'),
     ('Worked example', 'In $C[0,1]^* = M[0,1]$, the probability measures $d\\mu_n = nx^{n-1}dx$ all have norm 1. For $f(x) = x^2$: $\\int_0^1 x^2\\cdot nx^{n-1}dx = \\frac{n}{n+2} \\to 1 = f(1)$. In general $\\int f\\,d\\mu_n \\to f(1)$, so $\\mu_n \\to \\delta_1$ weak*. Densities can converge to a point mass, which is not in $L^1$: the weak* limit lives in the bigger dual space. Similarly the Riemann sums $\\frac1n\\sum_k \\delta_{k/n}$ converge weak* to Lebesgue measure.'),
     ('Weak* vs norm', '$\\delta_{1/n} \\to \\delta_0$ weak* in $C[0,1]^*$ (continuity), but $\\|\\delta_{1/n} - \\delta_0\\| = 2$ for every $n$. Weak* compactness is about pointwise convergence on $X$, which is much easier to get than norm convergence.')],
    ['Applying Alaoglu to the unit ball of $X$ itself instead of $X^*$ (it only works for $X$ when $X$ is reflexive).', 'Using sequential compactness without separability; in general the weak* topology isn\'t metrizable.', 'Assuming the weak* limit of densities must be a density.'],
    'Unit ball of $X^*$ is weak* compact.\nSeparable $X$: bounded sequences in $X^*$ have weak* convergent subsequences.\nReflexive $X$: bounded sequences have weakly convergent subsequences.\nWeak* limits of measures can concentrate into point masses.')


SKILLS = {
    'normed-and-banach-spaces': (L_BANACH, g_banach),
    'bounded-linear-operators': (L_OPS, g_ops),
    'hahn-banach-theorem': (L_HB, g_hb),
    'uniform-boundedness-principle': (L_UBP, g_ubp),
    'open-mapping-and-closed-graph-theorems': (L_OPEN, g_open),
    'dual-spaces-and-weak-topologies': (L_DUAL, g_dual),
    'hilbert-spaces-and-orthonormal-bases': (L_HILBERT, g_hilbert),
    'riesz-representation-theorem': (L_RIESZ, g_riesz),
    'compact-operators': (L_COMPACT, g_compact),
    'spectral-theory-of-compact-self-adjoint-operator': (L_SPECTRAL, g_spectral),
    'banach-alaoglu-theorem': (L_ALAOGLU, g_alaoglu),
}
