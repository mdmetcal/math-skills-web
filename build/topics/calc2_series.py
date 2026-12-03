"""Calculus 2 · Sequences and series convergence."""
import sympy as sp
from framework import *

TOPIC = 'series-convergence'
n = sp.Symbol('n', positive=True, integer=True)
oo = sp.oo
CD = ['Converges', 'Diverges']


def lesson(intro, sections, mistakes, summary):
    return {'intro': intro, 'sections': [{'h': h, 'body': b} for h, b in sections], 'mistakes': mistakes, 'summary': summary}


def ex(v, d=4):
    v = sp.nsimplify(v) if isinstance(v, float) else sp.sympify(v)
    return L(v) + ('' if v.is_Rational else r' \approx ' + num_str(float(v), d))


def S(tex, start=1):
    return '$\\displaystyle\\sum_{n=%d}^{\\infty} %s$' % (start, tex)


def SD(tex, start=1):
    return '$$\\sum_{n=%d}^{\\infty} %s$$' % (start, tex)


def Ln(e):
    return L(e)


def cd(ok):
    return CHOICE(CD, 0 if ok else 1)


# ---------------------------------------------------------------- 1 sequences
def g_seq(r, tier):
    a, b, c, d = rnd(r, 1, 6), rnd(r, -5, 6, (0,)), rnd(r, 1, 6), rnd(r, 1, 6)
    k = rnd(r, 2, 5)
    if tier == 1:
        fam = r.choice(['rat-same', 'rat-low', 'rat-high', 'e', 'alt0', 'altdiv', 'fact'])
        if fam == 'rat-same':
            e = (a * n ** 2 + b) / (c * n ** 2 + d * n); lim = sp.Rational(a, c)
            why = 'Divide top and bottom by $n^2$, the highest power: $$\\frac{%d + %s/n^2}{%d + %d/n} \\to \\frac{%d}{%d}$$' % (a, L(b), c, d, a, c)
        elif fam == 'rat-low':
            e = (a * n + b) / (c * n ** 2 + d); lim = 0
            why = 'The bottom has the higher degree. Dividing by $n^2$: $$\\frac{%d/n + %s/n^2}{%d + %d/n^2} \\to \\frac{0}{%d} = 0$$' % (a, L(b), c, d, c)
        elif fam == 'rat-high':
            e = (a * n ** 2 + b) / (c * n + d); lim = None
            why = 'The top has the higher degree, so the terms grow without bound: $\\frac{%dn^2 + %s}{%dn + %d} \\approx \\frac{%d}{%d}n \\to \\infty$. The sequence diverges.' % (a, L(b), c, d, a, c)
        elif fam == 'e':
            e = (1 + sp.Rational(k, 1) / n) ** n; lim = sp.exp(k)
            why = 'This is the famous limit $\\left(1 + \\frac{a}{n}\\right)^n \\to e^a$. With $a = %d$, the limit is $e^{%d}$.' % (k, k)
        elif fam == 'alt0':
            e = (-1) ** n * k / n; lim = 0
            why = '$\\left|\\frac{(-1)^n %d}{n}\\right| = \\frac{%d}{n} \\to 0$, and if $|a_n| \\to 0$ then $a_n \\to 0$.' % (k, k)
        elif fam == 'altdiv':
            e = (-1) ** n * (a * n) / (a * n + d); lim = None
            why = 'The fraction $\\frac{%dn}{%dn + %d} \\to 1$, so the terms keep flipping between values near $1$ and $-1$. A sequence that bounces between two values has no limit: it diverges.' % (a, a, d)
        else:
            e = sp.Integer(k) ** n / sp.factorial(n); lim = 0
            why = 'Factorials beat exponentials. Once $n > %d$, each new factor $\\frac{%d}{n}$ is less than 1 and shrinks toward 0, so $\\frac{%d^n}{n!} \\to 0$.' % (k, k, k)
        if lim is not None and fam not in ('alt0',):
            assert sp.simplify(sp.limit(e, n, oo) - lim) == 0
        q = 'Find $\\displaystyle\\lim_{n\\to\\infty} %s$, or type "diverges" if the sequence has no limit.' % L(e)
        return P(1, 'seq', q, NUMDIV(lim), why)
    fam = r.choice(['epow', 'nsin', 'sqrt', 'exp-ratio', 'nfact', 'nroot', 'log'])
    if fam == 'epow':
        e = (1 + sp.Rational(a, 1) / n) ** (k * n); lim = sp.exp(a * k)
        why = 'Rewrite: $\\left(1 + \\frac{%d}{n}\\right)^{%dn} = \\left[\\left(1 + \\frac{%d}{n}\\right)^{n}\\right]^{%d} \\to (e^{%d})^{%d} = e^{%d}$.' % (a, k, a, k, a, k, a * k)
    elif fam == 'nsin':
        e = n * sp.sin(sp.Rational(k, 1) / n); lim = k
        why = 'Let $t = \\frac{%d}{n} \\to 0$. Then $n\\sin\\frac{%d}{n} = %d\\cdot\\frac{\\sin t}{t} \\to %d\\cdot 1 = %d$.' % (k, k, k, k, k)
    elif fam == 'sqrt':
        e = sp.sqrt(n ** 2 + a * n) - n; lim = sp.Rational(a, 2)
        why = 'Multiply by the conjugate: $$\\frac{(n^2 + %dn) - n^2}{\\sqrt{n^2 + %dn} + n} = \\frac{%dn}{\\sqrt{n^2 + %dn} + n}$$ Divide by $n$: $\\frac{%d}{\\sqrt{1 + %d/n} + 1} \\to \\frac{%d}{2}$.' % (a, a, a, a, a, a, a)
    elif fam == 'exp-ratio':
        p = k; qq = k + rnd(r, 1, 3)
        e = (sp.Integer(p) ** n + sp.Integer(qq) ** n) / sp.Integer(qq) ** n; lim = 1
        why = 'Split it: $\\left(\\frac{%d}{%d}\\right)^n + 1$. Since $\\frac{%d}{%d} < 1$, the first part goes to 0, so the limit is $1$.' % (p, qq, p, qq)
    elif fam == 'nfact':
        e = sp.factorial(n) / n ** n; lim = 0
        why = 'Write it out: $\\frac{n!}{n^n} = \\frac{1}{n}\\cdot\\frac{2}{n}\\cdots\\frac{n}{n} \\le \\frac{1}{n}$, because every other factor is at most 1. Squeeze: the limit is $0$.'
    elif fam == 'nroot':
        e = (k * n) ** (1 / n); lim = 1
        why = 'Take logs: $\\ln a_n = \\frac{\\ln(%dn)}{n} \\to 0$ (logs grow slower than $n$). So $a_n \\to e^0 = 1$.' % k
    else:
        e = sp.log(a * n + 1) - sp.log(c * n + 2); lim = sp.log(sp.Rational(a, c))
        why = 'Combine the logs: $\\ln\\frac{%dn + 1}{%dn + 2} \\to \\ln\\frac{%d}{%d}$.' % (a, c, a, c)
    if fam not in ('nfact',):
        assert abs(float(sp.limit(e, n, oo)) - float(lim)) < 1e-9
    q = 'Find $\\displaystyle\\lim_{n\\to\\infty} %s$, or type "diverges".' % L(e)
    return P(2, 'seq', q, NUMDIV(lim), why)


L_SEQ = lesson('A sequence is an infinite list $a_1, a_2, a_3, \\dots$. It converges if the terms settle down to a single number $L$ as $n \\to \\infty$. Otherwise it diverges.',
               [('Tools you already have', 'If $a_n = f(n)$ for a function $f$ and $\\lim_{x\\to\\infty} f(x) = L$, then $a_n \\to L$ too. So every limit trick from Calc 1 works: divide by the highest power, conjugates, and L\'Hôpital\'s rule on $f(x)$.'),
                ('Limits worth memorizing', '- $\\left(1 + \\frac an\\right)^n \\to e^a$\n- $n^{1/n} \\to 1$ and $\\frac{\\ln n}{n} \\to 0$\n- $r^n \\to 0$ if $|r| < 1$, and diverges if $|r| > 1$ or $r = -1$\n- Growth order: $\\ln n \\ll n^p \\ll b^n \\ll n! \\ll n^n$'),
                ('Squeeze and absolute value', 'If $|a_n| \\to 0$, then $a_n \\to 0$. Use it for things like $\\frac{(-1)^n}{n}$ or $\\frac{\\sin n}{n}$. But if $|a_n| \\to 1$, a sign that keeps flipping means divergence.')],
               ['Saying a sequence that grows to $\\infty$ "converges to infinity". It diverges.', 'Using L\'Hôpital directly on something with $n!$ or $(-1)^n$, which aren\'t differentiable functions.', 'Mixing up the sequence $a_n$ with the series $\\sum a_n$.'],
               'Converges = terms approach one number.\nUse Calc 1 limit tools on $f(x)$.\n$(1 + a/n)^n \\to e^a$; $\\ln n \\ll n^p \\ll b^n \\ll n!$.')


# ---------------------------------------------------------------- 2 monotone & bounded
def label_mono(e):
    vals = [float(e.subs(n, i)) for i in range(1, 40)]
    inc = all(vals[i + 1] > vals[i] for i in range(len(vals) - 1))
    dec = all(vals[i + 1] < vals[i] for i in range(len(vals) - 1))
    return 0 if inc else 1 if dec else 2


def g_mono(r, tier):
    k = rnd(r, 1, 6)
    if tier == 1:
        fam = r.choice(['n/(n+k)', 'k/(n+k)', 'alt', 'n/3^n', '(n+k)/n', '1-1/n2', 'sqrtdiff', 'n2/2n'])
        if fam == 'n/(n+k)':
            e = n / (n + k); why = 'Write it as $1 - \\frac{%d}{n + %d}$. As $n$ grows, the subtracted part shrinks, so the terms increase.' % (k, k)
        elif fam == 'k/(n+k)':
            e = sp.Integer(k) / (n + k); why = 'The numerator is fixed and the denominator grows, so the terms decrease.'
        elif fam == 'alt':
            e = (-1) ** n / (n + k); why = 'The sign flips every term, so it goes down, up, down, up. It is neither increasing nor decreasing.'
        elif fam == 'n/3^n':
            b = r.choice([3, 4, 5]); e = n / sp.Integer(b) ** n
            why = 'Ratio of consecutive terms: $\\frac{a_{n+1}}{a_n} = \\frac{n+1}{%dn} < 1$ for every $n \\ge 1$, so the terms decrease.' % b
        elif fam == '(n+k)/n':
            e = (n + k) / n; why = '$\\frac{n + %d}{n} = 1 + \\frac{%d}{n}$, and $\\frac{%d}{n}$ shrinks, so the terms decrease.' % (k, k, k)
        elif fam == '1-1/n2':
            e = k - sp.Integer(1) / n ** 2; why = 'You subtract less and less as $n$ grows, so the terms increase.'
        elif fam == 'sqrtdiff':
            e = sp.sqrt(n + k) - sp.sqrt(n); why = 'Rationalize: $\\sqrt{n+%d} - \\sqrt n = \\frac{%d}{\\sqrt{n+%d} + \\sqrt n}$. The bottom grows, so the terms decrease.' % (k, k, k)
        else:
            e = n ** 2 / 2 ** n; why = 'Check terms: $\\frac12, 1, \\frac98, 1, \\frac{25}{32}, \\dots$. It rises then falls, so it is neither (on $n \\ge 1$). It is eventually decreasing, though.'
        lab = label_mono(e)
        terms = ', '.join(L(sp.nsimplify(e.subs(n, i))) for i in range(1, 5))
        q = 'Is the sequence $a_n = %s$ (for $n \\ge 1$) increasing, decreasing, or neither?' % L(e)
        sol = 'First terms: $%s, \\dots$\n%s' % (terms, why)
        return P(1, 'mono', q, CHOICE(['Increasing', 'Decreasing', 'Neither'], lab), sol)
    fam = r.choice(['sqrt', 'newton', 'affine', 'frac'])
    if fam == 'sqrt':
        Lm = rnd(r, 2, 6); c = Lm * Lm - Lm; a1 = r.choice([0, 1])
        f = lambda v: sp.sqrt(c + v); rec = 'a_{n+1} = \\sqrt{%d + a_n}' % c
        why = 'If $a_n \\to L$, then also $a_{n+1} \\to L$, so $L = \\sqrt{%d + L}$. Square: $L^2 - L - %d = 0$, so $(L - %d)(L + %d) = 0$. The terms are positive, so $L = %d$.' % (c, c, Lm, Lm - 1, Lm)
    elif fam == 'newton':
        Lm = rnd(r, 2, 7); c = Lm * Lm; a1 = Lm + rnd(r, 1, 4)
        f = lambda v: (v + sp.Integer(c) / v) / 2; rec = 'a_{n+1} = \\frac12\\left(a_n + \\frac{%d}{a_n}\\right)' % c
        why = 'Set $L = \\frac12\\left(L + \\frac{%d}{L}\\right)$. Then $2L = L + \\frac{%d}{L}$, so $L^2 = %d$ and (terms are positive) $L = %d$.' % (c, c, c, Lm)
    elif fam == 'affine':
        p = r.choice([sp.Rational(1, 2), sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(1, 4)]); qv = rnd(r, 1, 9); a1 = rnd(r, 0, 3)
        Lm = qv / (1 - p); f = lambda v: p * v + qv; rec = 'a_{n+1} = %sa_n + %d' % (L(p), qv)
        why = 'Set $L = %sL + %d$. Then $%sL = %d$, so $L = %s$.' % (L(p), qv, L(1 - p), qv, L(Lm))
    else:
        Lm = rnd(r, 1, 4); c = Lm * Lm + Lm; a1 = 1
        f = lambda v: sp.Integer(c) / (1 + v); rec = 'a_{n+1} = \\frac{%d}{1 + a_n}' % c
        why = 'Set $L = \\frac{%d}{1 + L}$, so $L^2 + L - %d = 0$, which factors as $(L - %d)(L + %d) = 0$. Terms are positive, so $L = %d$.' % (c, c, Lm, Lm + 1, Lm)
    v = sp.Integer(a1)
    for _ in range(80):
        v = sp.N(f(v), 30)
    assert abs(float(v) - float(Lm)) < 1e-6
    q = 'The sequence $a_1 = %d$, $%s$ converges (it is monotone and bounded). Find its limit.' % (a1, rec)
    sol = 'The Monotone Convergence Theorem guarantees a limit $L$. %s' % why
    return P(2, 'recur', q, NUM(Lm), sol)


L_MONO = lesson('Sometimes you can prove a sequence converges without knowing its limit. The Monotone Convergence Theorem says a sequence that only moves in one direction and can\'t escape past some bound has to settle down.',
                [('Monotone', 'A sequence is **increasing** if $a_{n+1} > a_n$ for all $n$, **decreasing** if $a_{n+1} < a_n$. Three ways to check:\n1. Look at $a_{n+1} - a_n$ (positive or negative?).\n2. Look at $\\frac{a_{n+1}}{a_n}$ (bigger or smaller than 1?), handy for powers and factorials.\n3. Differentiate $f(x)$ where $a_n = f(n)$.'),
                 ('Bounded', 'Bounded above means $a_n \\le M$ for all $n$; bounded below means $a_n \\ge m$.'),
                 ('The theorem', '**Monotone + bounded implies convergent.** Increasing and bounded above converges; decreasing and bounded below converges.\nFor recursive sequences like $a_{n+1} = \\sqrt{2 + a_n}$: once you know it converges to $L$, plug $L$ into both sides and solve. Pick the root that fits the terms (for example, positive).')],
                ['Forgetting that "bounded" alone isn\'t enough: $(-1)^n$ is bounded but diverges.', 'Solving $L = f(L)$ without first knowing the limit exists.', 'Keeping a negative root when every term is positive.'],
                'Monotone + bounded = convergent.\nCheck $a_{n+1} - a_n$, $a_{n+1}/a_n$, or $f\'(x)$.\nRecursive limit: solve $L = f(L)$, keep the root that fits.')


# ---------------------------------------------------------------- 3 partial sums
def g_partial(r, tier):
    k = rnd(r, 1, 6)
    if tier == 1:
        fam = r.choice(['sum4', 'fromS', 'fromS2'])
        if fam == 'sum4':
            terms = r.choice([(sp.Integer(k) / n, '\\frac{%d}{n}' % k), (sp.Integer(k) / 2 ** n, '\\frac{%d}{2^n}' % k), (n ** 2, 'n^2'), ((-1) ** n * n, '(-1)^n n'), (sp.Integer(1) / (n * (n + 1)), '\\frac{1}{n(n+1)}'), (2 * n - 1, '2n - 1')])
            e, tx = terms; N = r.choice([3, 4, 5])
            vals = [e.subs(n, i) for i in range(1, N + 1)]; s = sum(vals)
            q = 'For the series %s, find the partial sum $S_{%d}$.' % (S(tx), N)
            sol = '$S_{%d}$ is the sum of the first %d terms: $$S_{%d} = %s = %s$$' % (N, N, N, ' + '.join(L(v) if v >= 0 else '(%s)' % L(v) for v in vals), L(s))
            return P(1, 'partial-sum', q, NUM(s), sol)
        if fam == 'fromS':
            a, b, c = rnd(r, 1, 7), rnd(r, 1, 5), rnd(r, 1, 5)
            Sn = (a * n) / (b * n + c); lim = sp.Rational(a, b)
            q = 'The partial sums of a series are $S_n = %s$. Find the sum of the series, or type "diverges".' % L(Sn)
            sol = 'The sum of a series is the limit of its partial sums: $$\\sum a_n = \\lim_{n\\to\\infty} S_n = \\lim \\frac{%dn}{%dn + %d} = %s$$' % (a, b, c, L(lim))
            return P(1, 'partial-lim', q, NUMDIV(lim), sol)
        opts = [(k - sp.Integer(1) / 2 ** n, k, 'the $\\frac{1}{2^n}$ part goes to 0'), (sp.log(n + 1), None, '$\\ln(n+1) \\to \\infty$'), (n ** 2 / (n + 1), None, 'it grows like $n$'), (k + sp.Integer(k) / n, k, '$\\frac{%d}{n} \\to 0$' % k), (sp.atan(n), sp.pi / 2, '$\\arctan n \\to \\frac{\\pi}{2}$')]
        Sn, lim, why = r.choice(opts)
        q = 'The partial sums of a series are $S_n = %s$. Find the sum of the series, or type "diverges".' % L(Sn)
        sol = 'The series sum is $\\lim S_n$. Here %s, so the series %s.' % (why, 'converges to $%s$' % L(lim) if lim is not None else 'diverges')
        return P(1, 'partial-lim', q, NUMDIV(lim), sol)
    a, b, c = rnd(r, 1, 7), rnd(r, 1, 5), rnd(r, 1, 5)
    Sn = r.choice([(a * n) / (b * n + c), (a * n ** 2) / (n + c), k - sp.Integer(1) / (n + c)])
    m = rnd(r, 2, 6)
    am = sp.simplify(Sn.subs(n, m) - Sn.subs(n, m - 1))
    q = 'The partial sums of a series are $S_n = %s$. Find the term $a_{%d}$.' % (L(Sn), m)
    sol = 'Each partial sum adds one more term, so $a_n = S_n - S_{n-1}$ for $n \\ge 2$: $$a_{%d} = S_{%d} - S_{%d} = %s - %s = %s$$' % (m, m, m - 1, L(Sn.subs(n, m)), L(Sn.subs(n, m - 1)), L(am))
    return P(2, 'partial-term', q, NUM(am), sol)


L_PARTIAL = lesson('A series adds up infinitely many terms. You can\'t literally do that, so we define its value through partial sums: add the first $n$ terms, then see where those running totals are headed.',
                   [('Partial sums', 'For $\\sum a_n$, the $n$th partial sum is $$S_n = a_1 + a_2 + \\cdots + a_n$$\nThe series **converges** to $S$ if $S_n \\to S$. Otherwise it **diverges**.'),
                    ('Going backwards', 'If you know the formula for $S_n$, you can recover the terms: $a_1 = S_1$, and $a_n = S_n - S_{n-1}$ for $n \\ge 2$.'),
                    ('Sequence vs series', 'Two different questions: does the **sequence** $a_n$ have a limit, and does the **series** $\\sum a_n$ have a sum? $a_n = \\frac1n \\to 0$, yet $\\sum\\frac1n$ diverges.')],
                   ['Giving $\\lim a_n$ as the sum of the series.', 'Starting the count at the wrong index (check whether the series starts at $n = 0$ or $n = 1$).'],
                   '$S_n$ = sum of first $n$ terms.\nSeries sum = $\\lim S_n$.\n$a_n = S_n - S_{n-1}$.')


# ---------------------------------------------------------------- 4 geometric
def geo_tex(a, p, q_, start):
    return a, p, q_


def g_geo(r, tier):
    if tier == 1:
        num, den = r.choice([(1, 2), (1, 3), (2, 3), (3, 4), (1, 5), (-1, 2), (-1, 3), (-2, 5), (3, 2), (5, 4), (-3, 2)])
        rr = sp.Rational(num, den); c = rnd(r, 1, 9); st = r.choice([0, 1])
        tx = '%s\\left(%s\\right)^n' % ('' if c == 1 else c, L(rr))
        first = c * rr ** st
        if abs(rr) < 1:
            val = first / (1 - rr)
            sol = 'This is geometric with ratio $r = %s$. Since $|r| < 1$, it converges to $$\\frac{\\text{first term}}{1 - r} = \\frac{%s}{1 - (%s)} = %s$$' % (L(rr), L(first), L(rr), L(val))
        else:
            val = None
            sol = 'This is geometric with ratio $r = %s$. Since $|r| \\ge 1$, the terms don\'t go to 0 and the series diverges.' % L(rr)
        return P(1, 'geo-sum', 'Find the sum of %s, or type "diverges".' % S(tx, st), NUMDIV(val), sol)
    fam = r.choice(['shift', 'split', 'decimal', 'xint'])
    if fam == 'shift':
        p, q_ = r.choice([(2, 3), (3, 4), (2, 5), (3, 5), (4, 5), (1, 3), (5, 3), (3, 2)]); sh = rnd(r, 1, 3)
        rr = sp.Rational(p, q_); e = sp.Integer(p) ** n / sp.Integer(q_) ** (n + sh)
        first = e.subs(n, 1)
        tx = '\\frac{%d^{n}}{%d^{n+%d}}' % (p, q_, sh)
        if abs(rr) < 1:
            val = first / (1 - rr)
            sol = 'Rewrite: $\\frac{%d^n}{%d^{n+%d}} = \\frac{1}{%d}\\left(\\frac{%d}{%d}\\right)^n$, geometric with $r = %s$.\nFirst term ($n=1$): $%s$. Sum: $$\\frac{%s}{1 - %s} = %s$$' % (p, q_, sh, q_ ** sh, p, q_, L(rr), L(first), L(first), L(rr), L(val))
        else:
            val = None
            sol = 'Rewrite as $\\frac{1}{%d}\\left(\\frac{%d}{%d}\\right)^n$: geometric with $r = %s > 1$, so it diverges.' % (q_ ** sh, p, q_, L(rr))
        return P(2, 'geo-shift', 'Find the sum of %s, or type "diverges".' % S(tx), NUMDIV(val), sol)
    if fam == 'split':
        p1, p2, q_ = r.choice([(1, 2, 3), (2, 3, 6), (1, 3, 4), (2, 3, 4), (1, 2, 5), (3, 4, 5)])
        r1, r2 = sp.Rational(p1, q_), sp.Rational(p2, q_)
        val = r1 / (1 - r1) + r2 / (1 - r2)
        q = 'Find the sum of %s.' % S('\\frac{%d^n + %d^n}{%d^n}' % (p1, p2, q_))
        sol = 'Split into two geometric series: $\\sum\\left(\\frac{%d}{%d}\\right)^n + \\sum\\left(\\frac{%d}{%d}\\right)^n$.\nStarting at $n = 1$: $$\\frac{%s}{1 - %s} + \\frac{%s}{1 - %s} = %s + %s = %s$$' % (p1, q_, p2, q_, L(r1), L(r1), L(r2), L(r2), L(r1 / (1 - r1)), L(r2 / (1 - r2)), L(val))
        return P(2, 'geo-split', q, NUMDIV(val), sol)
    if fam == 'decimal':
        dd = rnd(r, 10, 99); val = sp.Rational(dd, 99)
        if dd % 11 == 0:
            return None
        q = 'Write the repeating decimal $0.\\overline{%d}$ as a fraction (type it like 12/99 or simplified).' % dd
        sol = '$0.\\overline{%d} = \\frac{%d}{100} + \\frac{%d}{100^2} + \\cdots$, a geometric series with first term $\\frac{%d}{100}$ and $r = \\frac{1}{100}$: $$\\frac{%d/100}{1 - 1/100} = \\frac{%d}{99} = %s$$' % (dd, dd, dd, dd, dd, dd, L(val))
        return P(2, 'geo-decimal', q, NUM(val, tol=1e-9), sol)
    c = rnd(r, -4, 5); kk = rnd(r, 2, 6)
    tx = '\\frac{(x %s)^n}{%d^n}' % (('- %d' % c) if c > 0 else ('+ %d' % -c) if c < 0 else '', kk)
    if c == 0:
        tx = '\\frac{x^n}{%d^n}' % kk
    q = 'For which $x$ does %s converge? Give an interval.' % S(tx, 0)
    sol = 'It\'s geometric with ratio $r = \\frac{x %s}{%d}$. Geometric series converge exactly when $|r| < 1$: $$|x %s| < %d \\iff %d < x < %d$$ The endpoints give $|r| = 1$, which diverges. Answer: $(%d, %d)$.' % (
        ('- %d' % c) if c > 0 else ('+ %d' % -c) if c < 0 else '', kk, ('- %d' % c) if c > 0 else ('+ %d' % -c) if c < 0 else '', kk, c - kk, c + kk, c - kk, c + kk)
    return P(2, 'geo-x', q, INTERVAL(c - kk, c + kk, False, False), sol)


L_GEO = lesson('A geometric series multiplies by the same ratio $r$ each step. It\'s the one kind of infinite series you can always sum exactly, and it shows up everywhere later (power series, Taylor series).',
               [('The formula', '$$\\sum_{n=0}^{\\infty} ar^n = a + ar + ar^2 + \\cdots = \\frac{a}{1 - r} \\quad\\text{if } |r| < 1$$\nIf $|r| \\ge 1$, it diverges.\nThe most reliable version: **sum = first term / (1 − ratio)**. That way you don\'t have to worry about whether the index starts at 0, 1, or 5.'),
                ('Putting a series in geometric form', 'Use exponent rules to get everything as $(\\text{number})^n$: $$\\frac{2^n}{3^{n+1}} = \\frac13\\left(\\frac23\\right)^n$$ Sums of geometric series can be split: $\\sum \\frac{2^n + 3^n}{6^n} = \\sum \\left(\\frac13\\right)^n + \\sum\\left(\\frac12\\right)^n$.'),
                ('Why the formula works', '$S_n = a + ar + \\cdots + ar^{n-1}$ and $rS_n = ar + \\cdots + ar^n$. Subtract: $(1 - r)S_n = a(1 - r^n)$. If $|r| < 1$, $r^n \\to 0$ and $S_n \\to \\frac{a}{1-r}$.')],
               ['Using $a$ = the coefficient instead of the actual first term when the series starts at $n = 1$.', 'Forgetting that a negative ratio like $-\\frac12$ still converges.', 'Saying $r = 1$ converges.'],
               '$\\sum = \\frac{\\text{first term}}{1 - r}$ when $|r| < 1$.\nDiverges if $|r| \\ge 1$.\nRewrite with exponent rules to find $r$.')


# ---------------------------------------------------------------- 5 telescoping
def g_tele(r, tier):
    if tier == 1:
        m = rnd(r, 1, 3); k = rnd(r, 1, 6)
        e = sp.Integer(k) / (n * (n + m))
        val = sp.Rational(k, m) * sum(sp.Rational(1, i) for i in range(1, m + 1))
        pf = '\\frac{%d}{n(n+%d)} = %s\\left(\\frac1n - \\frac{1}{n+%d}\\right)' % (k, m, L(sp.Rational(k, m)), m)
        kept = ' + '.join('\\frac{1}{%d}' % i for i in range(1, m + 1))
        q = 'Find the sum of %s.' % S('\\frac{%d}{n(n+%d)}' % (k, m))
        sol = 'Partial fractions: $%s$.\nWrite out the partial sum. Almost everything cancels; only the first %d positive term%s survive%s (the negative tail goes to 0):\n$$%s\\left(%s\\right) = %s$$' % (pf, m, 's' if m > 1 else '', '' if m > 1 else 's', L(sp.Rational(k, m)), kept, L(val))
        assert abs(float(sp.summation(e, (n, 1, oo))) - float(val)) < 1e-9
        return P(1, 'tele-pf', q, NUMDIV(val), sol)
    fam = r.choice(['quad', 'sqrt', 'atan', 'logdiv', 'log2'])
    if fam == 'quad':
        a = rnd(r, 0, 3); e = 1 / ((n + a) * (n + a + 1)); val = sp.Rational(1, a + 1)
        den = sp.expand((n + a) * (n + a + 1))
        q = 'Find the sum of %s.' % S('\\frac{1}{%s}' % L(den))
        sol = 'Factor: $%s = (n + %d)(n + %d)$, and $\\frac{1}{(n+%d)(n+%d)} = \\frac{1}{n+%d} - \\frac{1}{n+%d}$.\nThe sum telescopes: $S_N = \\frac{1}{%d} - \\frac{1}{N + %d} \\to %s$.' % (L(den), a, a + 1, a, a + 1, a, a + 1, a + 1, a + 1, L(val))
        if a == 0:
            sol = sol.replace('(n + 0)', 'n').replace('(n+0)', 'n').replace('n+0', 'n')
    elif fam == 'sqrt':
        val = 1; q = 'Find the sum of %s.' % S('\\left(\\frac{1}{\\sqrt n} - \\frac{1}{\\sqrt{n+1}}\\right)')
        sol = '$S_N = \\left(1 - \\tfrac{1}{\\sqrt2}\\right) + \\left(\\tfrac{1}{\\sqrt2} - \\tfrac{1}{\\sqrt3}\\right) + \\cdots + \\left(\\tfrac{1}{\\sqrt N} - \\tfrac{1}{\\sqrt{N+1}}\\right) = 1 - \\frac{1}{\\sqrt{N+1}} \\to 1$.'
    elif fam == 'atan':
        val = sp.pi / 4; q = 'Find the sum of %s.' % S('\\left(\\arctan(n+1) - \\arctan n\\right)')
        sol = 'Telescoping: $S_N = \\arctan(N+1) - \\arctan 1 \\to \\frac{\\pi}{2} - \\frac{\\pi}{4} = \\frac{\\pi}{4}$.'
    elif fam == 'logdiv':
        val = None; q = 'Find the sum of %s, or type "diverges".' % S('\\ln\\frac{n+1}{n}')
        sol = '$\\ln\\frac{n+1}{n} = \\ln(n+1) - \\ln n$, so $S_N = \\ln(N+1) - \\ln 1 = \\ln(N+1) \\to \\infty$. It diverges, even though the terms go to 0.'
    else:
        val = -sp.log(2); q = 'Find the sum of %s.' % S('\\ln\\left(1 - \\frac{1}{n^2}\\right)', 2)
        sol = '$1 - \\frac{1}{n^2} = \\frac{(n-1)(n+1)}{n\\cdot n}$, so the term is $[\\ln(n-1) - \\ln n] - [\\ln n - \\ln(n+1)]$.\nThe partial sums telescope to $S_N = \\ln\\frac{N+1}{2N} \\to \\ln\\frac12 = -\\ln 2$.'
    return P(2, 'tele-' + fam, q, NUMDIV(val), sol)


L_TELE = lesson('A telescoping series collapses: each term cancels part of the next one, so the partial sums simplify to just a couple of leftover pieces.',
                [('Spotting one', 'Look for terms of the form $b_n - b_{n+1}$ (or $b_n - b_{n+k}$). Partial fractions is the usual way to get there: $$\\frac{1}{n(n+1)} = \\frac1n - \\frac{1}{n+1}$$ Logs of quotients also telescope: $\\ln\\frac{n+1}{n} = \\ln(n+1) - \\ln n$.'),
                 ('The method', '1. Rewrite the term as a difference.\n2. Write out $S_N$ for the first few terms and the last couple.\n3. Cancel. What\'s left is a few starting terms and a few ending terms.\n4. Take $N \\to \\infty$.'),
                 ('Gaps bigger than 1', 'With $\\frac1n - \\frac{1}{n+2}$, two terms survive at the start: $1 + \\frac12$. In general $\\sum\\left(\\frac1n - \\frac{1}{n+m}\\right) = 1 + \\frac12 + \\cdots + \\frac1m$.')],
                ['Assuming the whole thing cancels to 0.', 'Forgetting the constant from partial fractions (like the $\\frac12$ in $\\frac{1}{n(n+2)} = \\frac12(\\frac1n - \\frac{1}{n+2})$).', 'Not checking that the leftover end terms actually go to 0.'],
                'Rewrite as $b_n - b_{n+1}$.\nWrite out $S_N$, cancel, take the limit.\nGap $m$: $m$ front terms survive.')


# ---------------------------------------------------------------- 6 nth-term test
NT = ['Diverges by the nth-term test', 'The nth-term test is inconclusive']


def g_nterm(r, tier):
    a, b, c, d = rnd(r, 1, 6), rnd(r, 1, 6), rnd(r, 1, 6), rnd(r, 1, 6)
    if tier == 1:
        opts = [((a * n + b) / (c * n + d), False, '$\\frac{%dn + %d}{%dn + %d} \\to \\frac{%d}{%d} \\ne 0$' % (a, b, c, d, a, c)),
                ((a * n + b) / (c * n ** 2 + d), True, '$\\frac{%dn + %d}{%dn^2 + %d} \\to 0$' % (a, b, c, d)),
                (sp.Integer(a) / n, True, '$\\frac{%d}{n} \\to 0$' % a),
                (sp.cos(sp.Integer(1) / n), False, '$\\cos\\frac1n \\to \\cos 0 = 1 \\ne 0$'),
                (sp.atan(n), False, '$\\arctan n \\to \\frac\\pi2 \\ne 0$'),
                (sp.sqrt(n) / (n + a), True, '$\\frac{\\sqrt n}{n + %d} \\to 0$' % a),
                ((-1) ** n, False, '$(-1)^n$ has no limit at all (so certainly not 0)'),
                (n / sp.log(n + 1), False, '$\\frac{n}{\\ln(n+1)} \\to \\infty$'),
                (sp.Integer(a) ** n / sp.factorial(n), True, '$\\frac{%d^n}{n!} \\to 0$' % a),
                (sp.Integer(c) ** n / sp.Integer(c + 1) ** n * a, True, '$%d\\left(\\frac{%d}{%d}\\right)^n \\to 0$' % (a, c, c + 1))]
    else:
        opts = [(n * sp.sin(sp.Integer(a) / n), False, '$n\\sin\\frac{%d}{n} \\to %d \\ne 0$' % (a, a)),
                ((1 - sp.Integer(a) / n) ** n, False, '$\\left(1 - \\frac{%d}{n}\\right)^n \\to e^{-%d} \\ne 0$' % (a, a)),
                (n ** (sp.Integer(1) / n), False, '$n^{1/n} \\to 1 \\ne 0$'),
                (sp.sqrt(n ** 2 + a * n) - n, False, '$\\sqrt{n^2 + %dn} - n \\to \\frac{%d}{2} \\ne 0$ (multiply by the conjugate)' % (a, a)),
                (n / sp.exp(n), True, '$\\frac{n}{e^n} \\to 0$'),
                (1 / (n * sp.log(n + 1)), True, '$\\frac{1}{n\\ln(n+1)} \\to 0$'),
                (sp.log(n) / n, True, '$\\frac{\\ln n}{n} \\to 0$ (L\'Hôpital)'),
                (n ** 2 * (1 - sp.cos(sp.Integer(1) / n)), False, '$n^2\\left(1 - \\cos\\frac1n\\right) \\to \\frac12 \\ne 0$ (let $t = 1/n$ and use $1 - \\cos t \\approx \\frac{t^2}{2}$)'),
                (sp.Integer(a) ** n / n ** b, False, ('$\\frac{%d^n}{n^{%d}} \\to \\infty$' % (a, b)) if a > 1 else '$\\frac{1}{n^{%d}} \\to 0$' % b),
                (sp.sin(n) / n, True, '$\\left|\\frac{\\sin n}{n}\\right| \\le \\frac1n \\to 0$')]
    e, zero, why = r.choice(opts)
    if e.equals(sp.Integer(1) / n ** b):
        zero = True
    q = 'What does the nth-term test say about %s?' % S(L(e))
    if zero:
        sol = '%s. When the terms go to 0, the nth-term test tells you **nothing**: the series might converge or diverge. You need another test.' % why
    else:
        sol = '%s. If the terms don\'t go to 0, the series **must diverge**.' % why
    return P(tier, 'nterm', q, CHOICE(NT, 1 if zero else 0), sol)


L_NTERM = lesson('The nth-term test (also called the divergence test) is the quickest check for any series. It can prove divergence, but it can never prove convergence.',
                 [('The test', 'If $\\lim_{n\\to\\infty} a_n \\ne 0$ (or the limit doesn\'t exist), then $\\sum a_n$ **diverges**.\nReason: if the series converged, $a_n = S_n - S_{n-1} \\to S - S = 0$.'),
                  ('What it can\'t do', 'If $a_n \\to 0$, the test says **nothing**. The harmonic series $\\sum \\frac1n$ has terms going to 0 and still diverges, while $\\sum\\frac{1}{n^2}$ converges.'),
                  ('When to use it', 'First thing, every time. If the limit of the terms is obviously not 0, you\'re done.')],
                 ['Concluding a series converges because $a_n \\to 0$.', 'Computing $\\lim S_n$ instead of $\\lim a_n$.'],
                 '$a_n \\not\\to 0 \\Rightarrow$ diverges.\n$a_n \\to 0 \\Rightarrow$ no conclusion.')


# ---------------------------------------------------------------- 7 integral test
def g_integral(r, tier):
    if tier == 1:
        k = rnd(r, 1, 9); p = r.choice([sp.Rational(1, 2), 1, 2, 3])
        opts = [('\\frac{1}{n\\ln n}', 2, False, '$\\int_2^\\infty \\frac{dx}{x\\ln x} = \\left[\\ln(\\ln x)\\right]_2^\\infty = \\infty$'),
                ('\\frac{1}{n(\\ln n)^{%s}}' % L(p), 2, p > 1, ('With $u = \\ln x$: $\\int \\frac{dx}{x(\\ln x)^{%s}} = \\int u^{-%s}du$, which converges at infinity only when the power is greater than 1. Here it is $%s$.' % (L(p), L(p), L(p)))),
                ('n e^{-n^2}', 1, True, '$\\int_1^\\infty xe^{-x^2}dx = \\left[-\\tfrac12 e^{-x^2}\\right]_1^\\infty = \\frac{1}{2e}$, finite'),
                ('\\frac{n}{n^2 + %d}' % k, 1, False, '$\\int_1^\\infty \\frac{x}{x^2 + %d}dx = \\left[\\tfrac12\\ln(x^2 + %d)\\right]_1^\\infty = \\infty$' % (k, k)),
                ('\\frac{1}{n^2 + %d}' % (k * k), 1, True, '$\\int_1^\\infty \\frac{dx}{x^2 + %d} = \\left[\\tfrac{1}{%d}\\arctan\\tfrac{x}{%d}\\right]_1^\\infty$, finite' % (k * k, k, k)),
                ('\\frac{\\ln n}{n}', 1, False, '$\\int_1^\\infty \\frac{\\ln x}{x}dx = \\left[\\tfrac12(\\ln x)^2\\right]_1^\\infty = \\infty$'),
                ('\\frac{1}{%dn + %d}' % (k, k + 1), 1, False, '$\\int_1^\\infty \\frac{dx}{%dx + %d} = \\left[\\tfrac{1}{%d}\\ln(%dx + %d)\\right]_1^\\infty = \\infty$' % (k, k + 1, k, k, k + 1)),
                ('n e^{-n}', 1, True, 'By parts, $\\int_1^\\infty xe^{-x}dx = \\left[-(x+1)e^{-x}\\right]_1^\\infty = \\frac2e$, finite'),
                ('\\frac{1}{(%dn + 1)^2}' % k, 1, True, '$\\int_1^\\infty \\frac{dx}{(%dx + 1)^2} = \\left[-\\frac{1}{%d(%dx + 1)}\\right]_1^\\infty$, finite' % (k, k, k))]
        tx, st, conv, why = r.choice(opts)
        q = 'Use the integral test: does %s converge or diverge?' % S(tx, st)
        sol = 'The function $f(x)$ matching the terms is positive, continuous and decreasing for $x \\ge %d$, so the series and the integral do the same thing.\n%s, so the series **%s**.' % (st, why, 'converges' if conv else 'diverges')
        return P(1, 'int-test', q, cd(conv), sol)
    fam = r.choice(['pbound', 'atanbound', 'expbound', 'value'])
    N = r.choice([5, 10, 20, 50])
    if fam == 'pbound':
        p = r.choice([2, 3, 4]); val = sp.Rational(1, (p - 1) * N ** (p - 1))
        q = 'Let $S = %s$ and let $S_{%d}$ be the sum of the first %d terms. Use the integral test remainder estimate to give an upper bound for $S - S_{%d}$.' % (S('\\frac{1}{n^{%d}}' % p)[1:-1], N, N, N)
        sol = 'The remainder after $N$ terms satisfies $R_N \\le \\int_N^\\infty f(x)\\,dx$. $$\\int_{%d}^\\infty x^{-%d}dx = \\left[\\frac{x^{-%d}}{-%d}\\right]_{%d}^\\infty = \\frac{1}{%d\\cdot %d^{%d}} = %s$$' % (N, p, p - 1, p - 1, N, p - 1, N, p - 1, ex(val, 6))
        return P(2, 'int-bound', q, NUM(val, tol=float(val) * 1e-3), sol)
    if fam == 'atanbound':
        val = sp.pi / 2 - sp.atan(N)
        q = 'Use the integral test remainder estimate to bound the error $S - S_{%d}$ for $S = %s$.' % (N, S('\\frac{1}{1 + n^2}')[1:-1])
        sol = '$R_N \\le \\int_N^\\infty \\frac{dx}{1 + x^2} = \\frac\\pi2 - \\arctan N$. With $N = %d$: $$\\frac\\pi2 - \\arctan %d \\approx %s$$' % (N, N, num_str(float(val), 6))
        return P(2, 'int-bound', q, NUM(val, tol=float(val) * 1e-3), sol)
    if fam == 'expbound':
        N = r.choice([3, 5, 8]); val = sp.exp(-N)
        q = 'Use the integral test remainder estimate to bound the error $S - S_{%d}$ for $S = %s$.' % (N, S('e^{-n}')[1:-1])
        sol = '$R_N \\le \\int_N^\\infty e^{-x}dx = e^{-N}$. With $N = %d$: $e^{-%d} \\approx %s$.' % (N, N, num_str(float(val), 6))
        return P(2, 'int-bound', q, NUM(val, tol=float(val) * 1e-3), sol)
    k = rnd(r, 1, 3)
    opts = [('\\frac{1}{x(\\ln x)^2}', 2, 1 / sp.log(2), '$u = \\ln x$: $\\left[-\\frac{1}{\\ln x}\\right]_2^\\infty = \\frac{1}{\\ln 2}$'),
            ('xe^{-x^2}', 1, 1 / (2 * sp.E), '$\\left[-\\tfrac12e^{-x^2}\\right]_1^\\infty = \\frac{1}{2e}$'),
            ('\\frac{1}{x^2 + %d}' % (k * k), 0, sp.pi / (2 * k), '$\\left[\\tfrac1{%d}\\arctan\\tfrac x{%d}\\right]_0^\\infty = \\frac{\\pi}{%d}$' % (k, k, 2 * k)),
            ('\\frac{1}{x^{%d}}' % (k + 1), 1, sp.Rational(1, k), '$\\left[\\frac{x^{-%d}}{-%d}\\right]_1^\\infty = \\frac{1}{%d}$' % (k, k, k))]
    tx, a, val, why = r.choice(opts)
    q = 'To apply the integral test, evaluate $\\displaystyle\\int_{%d}^\\infty %s\\,dx$ (or type "diverges").' % (a, tx)
    sol = '%s. Since the integral is finite, the matching series converges (but the series sum is **not** equal to this number).' % why
    return P(2, 'int-value', q, NUMDIV(val), sol)


L_INTEGRAL = lesson('The integral test connects a series to an improper integral. If the terms come from a nice decreasing function, the sum and the integral either both converge or both diverge.',
                    [('The test', 'Suppose $a_n = f(n)$ where $f$ is **positive, continuous, and decreasing** for $x \\ge N$. Then $$\\sum_{n=N}^\\infty a_n \\text{ and } \\int_N^\\infty f(x)\\,dx$$ either both converge or both diverge.'),
                     ('Why it works', 'Draw rectangles of width 1 under and over the curve. The sum is trapped between $\\int_N^\\infty f$ and $f(N) + \\int_N^\\infty f$, so one is finite exactly when the other is.'),
                     ('Remainder estimate', 'If $S = \\sum a_n$ converges and $S_N$ is the $N$th partial sum, the error satisfies $$\\int_{N+1}^\\infty f(x)\\,dx \\le S - S_N \\le \\int_N^\\infty f(x)\\,dx$$'),
                     ('Best uses', 'Terms with a matching antiderivative, especially ones with $\\ln n$: $\\frac{1}{n\\ln n}$, $\\frac{1}{n(\\ln n)^2}$, $ne^{-n^2}$.')],
                    ['Claiming the series equals the integral. They converge together, but the values differ.', 'Skipping the decreasing check.', 'Using the test on terms like $\\frac{\\sin^2 n}{n^2}$ that aren\'t decreasing.'],
                    'Positive, continuous, decreasing: $\\sum f(n)$ and $\\int f$ behave the same.\nSum $\\ne$ integral.\nError: $S - S_N \\le \\int_N^\\infty f$.')


# ---------------------------------------------------------------- 8 p-series
def g_pseries(r, tier):
    k = rnd(r, 1, 9)
    if tier == 1:
        opts = [(sp.Rational(3, 2), '\\frac{%d}{n\\sqrt n}' % k), (sp.Rational(1, 2), '\\frac{%d}{\\sqrt n}' % k), (sp.Rational(2, 3), '\\frac{%d}{\\sqrt[3]{n^2}}' % k), (sp.Rational(4, 3), '\\frac{%d}{\\sqrt[3]{n^4}}' % k),
                (2, '\\frac{%d}{n^2}' % k), (1, '\\frac{%d}{n}' % k), (sp.Rational(5, 4), '\\frac{1}{n^{5/4}}'), (sp.Rational(9, 10), '\\frac{1}{n^{0.9}}'), (sp.Rational(101, 100), '\\frac{1}{n^{1.01}}'),
                (sp.pi, '\\frac{1}{n^{\\pi}}'), (sp.Rational(3, 2), '\\frac{\\sqrt n}{n^2}'), (sp.Rational(1, 2), '\\frac{n}{n\\sqrt n}'), (sp.Rational(-1, 1), 'n'), (sp.Rational(5, 2), '\\frac{1}{n^2\\sqrt n}')]
        p, tx = r.choice(opts)
        conv = p > 1
        q = 'Does %s converge or diverge?' % S(tx)
        sol = 'Rewrite the terms as a constant times $\\frac{1}{n^p}$: here $p = %s$.\nA $p$-series $\\sum \\frac{1}{n^p}$ converges exactly when $p > 1$. Since $p %s 1$, it **%s**.' % (L(p) if p != sp.pi else '\\pi', '>' if conv else '\\le', 'converges' if conv else 'diverges')
        return P(1, 'pseries', q, cd(conv), sol)
    a = rnd(r, 1, 4); b = rnd(r, -3, 4)
    sign = r.choice([1, -1])
    if sign == 1:
        cut = sp.Rational(1 - b, a)
        tx = '\\frac{1}{n^{%s}}' % L(a * sp.Symbol('p') + b)
        q = 'For which values of $p$ does %s converge? Give an interval.' % S(tx)
        sol = 'It\'s a $p$-series with exponent $%s$. It converges when the exponent is greater than 1: $$%s > 1 \\iff p > %s$$ Answer: $(%s, \\infty)$.' % (L(a * sp.Symbol('p') + b), L(a * sp.Symbol('p') + b), L(cut), L(cut))
        return P(2, 'p-interval', q, INTERVAL(cut, None, False, False), sol)
    cut = sp.Rational(b - 1, a)
    ex_ = b - a * sp.Symbol('p')
    q = 'For which values of $p$ does %s converge? Give an interval.' % S('\\frac{n^{%s}}{n^{%d}}' % (L(a * sp.Symbol('p')), b) if b != 1 else '\\frac{n^{%s}}{n}' % L(a * sp.Symbol('p')))
    sol = 'Combine: $\\frac{n^{%s}}{n^{%d}} = \\frac{1}{n^{%s}}$. It converges when $%s > 1$, i.e. $p < %s$. Answer: $(-\\infty, %s)$.' % (L(a * sp.Symbol('p')), b, L(ex_), L(ex_), L(cut), L(cut))
    return P(2, 'p-interval', q, INTERVAL(None, cut, False, False), sol)


L_PSERIES = lesson('The $p$-series are the benchmark series. You\'ll compare almost everything else to one of them.',
                   [('The rule', '$$\\sum_{n=1}^\\infty \\frac{1}{n^p} \\text{ converges if } p > 1 \\text{ and diverges if } p \\le 1$$'),
                    ('The harmonic series', '$p = 1$ gives $\\sum\\frac1n = 1 + \\frac12 + \\frac13 + \\cdots$, which **diverges**, even though its terms go to 0. It grows like $\\ln n$, just very slowly.'),
                    ('Recognizing $p$', 'Convert roots to exponents and combine powers: $\\frac{1}{\\sqrt n} = n^{-1/2}$ (diverges), $\\frac{\\sqrt n}{n^2} = \\frac{1}{n^{3/2}}$ (converges), $\\frac{1}{\\sqrt[3]{n^4}} = \\frac{1}{n^{4/3}}$ (converges). A constant multiple doesn\'t change convergence.'),
                    ('Why', 'Integral test: $\\int_1^\\infty x^{-p}dx$ is finite exactly when $p > 1$.')],
                   ['Thinking $p = 1$ converges because the terms go to 0.', 'Mixing up $p$-series $\\frac{1}{n^p}$ with geometric series $\\frac{1}{p^n}$.', 'Forgetting to combine $\\frac{\\sqrt n}{n^2}$ into a single power.'],
                   '$\\sum 1/n^p$: converges iff $p > 1$.\nHarmonic ($p = 1$) diverges.\nRewrite roots as exponents.')


# ---------------------------------------------------------------- 9 direct comparison
def g_direct(r, tier):
    k = rnd(r, 1, 9); m = rnd(r, 2, 5)
    t1 = [('\\frac{1}{n^2 + %d}' % k, 1, True, '$\\frac{1}{n^2 + %d} < \\frac{1}{n^2}$, and $\\sum\\frac{1}{n^2}$ converges ($p = 2$)' % k),
          ('\\frac{\\sin^2 n}{n^2}', 1, True, '$0 \\le \\frac{\\sin^2 n}{n^2} \\le \\frac{1}{n^2}$, a convergent $p$-series'),
          ('\\frac{1}{%d^n + %d}' % (m, k), 1, True, '$\\frac{1}{%d^n + %d} < \\frac{1}{%d^n}$, a convergent geometric series' % (m, k, m)),
          ('\\frac{\\ln n}{n}', 3, False, 'For $n \\ge 3$, $\\ln n > 1$, so $\\frac{\\ln n}{n} > \\frac1n$, and the harmonic series diverges'),
          ('\\frac{%d + \\cos n}{n}' % m, 1, False, '$%d + \\cos n \\ge %d$, so $\\frac{%d + \\cos n}{n} \\ge \\frac{%d}{n}$, a divergent harmonic multiple' % (m, m - 1, m, m - 1)),
          ('\\frac{1}{n\\,%d^n}' % m, 1, True, '$\\frac{1}{n\\,%d^n} \\le \\frac{1}{%d^n}$, a convergent geometric series' % (m, m)),
          ('\\frac{1}{\\sqrt n - %s}' % L(sp.Rational(1, m)), 1, False, '$\\sqrt n - %s < \\sqrt n$, so $\\frac{1}{\\sqrt n - %s} > \\frac{1}{\\sqrt n}$, a divergent $p$-series ($p = \\frac12$)' % (L(sp.Rational(1, m)), L(sp.Rational(1, m))))]
    t2 = [('\\frac{1}{n!}', 1, True, 'For $n \\ge 1$, $n! \\ge 2^{n-1}$, so $\\frac{1}{n!} \\le \\frac{1}{2^{n-1}}$, a convergent geometric series'),
          ('\\frac{1}{\\ln n}', 2, False, '$\\ln n < n$, so $\\frac{1}{\\ln n} > \\frac{1}{n}$, and the harmonic series diverges'),
          ('\\frac{%d^n}{%d^n + %d}' % (m, m + 1, k), 1, True, '$\\frac{%d^n}{%d^n + %d} < \\left(\\frac{%d}{%d}\\right)^n$, a convergent geometric series' % (m, m + 1, k, m, m + 1)),
          ('\\frac{|\\sin n|}{n^{3}}', 1, True, '$\\frac{|\\sin n|}{n^3} \\le \\frac{1}{n^3}$, a convergent $p$-series'),
          ('\\frac{1 + %d^n}{%d^n}' % (m, m + 1) if False else '\\frac{n + %d}{n^2}' % k, 1, False, '$\\frac{n + %d}{n^2} > \\frac{n}{n^2} = \\frac1n$, and the harmonic series diverges' % k),
          ('\\frac{\\arctan n}{n^2}', 1, True, '$\\arctan n < \\frac\\pi2$, so the terms are less than $\\frac{\\pi/2}{n^2}$, a convergent $p$-series multiple'),
          ('\\frac{\\ln n}{n^{3}}', 1, True, '$\\ln n < n$, so $\\frac{\\ln n}{n^3} < \\frac{n}{n^3} = \\frac{1}{n^2}$, which converges'),
          ('\\frac{1}{\\sqrt{n^2 - %s}}' % L(sp.Rational(1, m)), 1, False, '$\\sqrt{n^2 - %s} < n$, so the terms are bigger than $\\frac1n$, and the harmonic series diverges' % L(sp.Rational(1, m)))]
    tx, st, conv, why = r.choice(t1 if tier == 1 else t2)
    q = 'Use direct comparison: does %s converge or diverge?' % S(tx, st)
    sol = '%s. So the series **%s**.\n%s' % (why, 'converges' if conv else 'diverges', 'Smaller than a convergent series means it converges.' if conv else 'Bigger than a divergent series means it diverges.')
    return P(tier, 'direct', q, cd(conv), sol)


L_DIRECT = lesson('Direct comparison lets you borrow the answer from a series you already understand. If your terms are squeezed under a convergent series, or sit on top of a divergent one, you\'re done.',
                  [('The test', 'Suppose $0 \\le a_n \\le b_n$ for all $n$ (at least eventually).\n- If $\\sum b_n$ **converges**, so does $\\sum a_n$ (smaller than a finite total).\n- If $\\sum a_n$ **diverges**, so does $\\sum b_n$ (bigger than an infinite total).'),
                   ('Picking the comparison', 'Drop the parts that don\'t matter for large $n$ and look at what\'s left: $\\frac{1}{n^2 + 5}$ looks like $\\frac{1}{n^2}$. Then check the inequality goes the right way.\nUseful bounds: $|\\sin n| \\le 1$, $|\\cos n| \\le 1$, $\\ln n < n$, $\\arctan n < \\frac\\pi2$.'),
                   ('The wrong-way trap', 'Being **smaller** than a divergent series tells you nothing. Being **bigger** than a convergent one tells you nothing. If the inequality points the wrong way, switch to limit comparison.')],
                  ['Comparing in the wrong direction and drawing a conclusion anyway.', 'Using direct comparison on series with negative terms.'],
                  'Smaller than convergent: converges.\nBigger than divergent: diverges.\nWrong direction: try limit comparison.')


# ---------------------------------------------------------------- 10 limit comparison
def g_limcomp(r, tier):
    if tier == 1:
        pn = r.choice([0, sp.Rational(1, 2), 1, 2]); qd = r.choice([1, sp.Rational(3, 2), 2, sp.Rational(5, 2), 3, 4])
        if qd - pn <= 0:
            return None
        a, b, c, d = rnd(r, 1, 6), rnd(r, -4, 5, (0,)), rnd(r, 1, 6), rnd(r, 1, 7)
        num = a * n ** pn + b if pn else sp.Integer(a)
        den = c * n ** qd + d
        e = num / den; diff = qd - pn
        conv = diff > 1
        q = 'Does %s converge or diverge?' % S(L(e))
        sol = ('For large $n$, only the leading terms matter: $a_n \\approx \\frac{%s}{%s} = \\frac{%s}{n^{%s}}$. Compare with $b_n = \\frac{1}{n^{%s}}$: '
               '$$\\lim\\frac{a_n}{b_n} = \\frac{%d}{%d}$$ which is positive and finite, so both series do the same thing. $\\sum\\frac{1}{n^{%s}}$ %s ($p = %s$), so the series **%s**.') % (
            L(a * n ** pn), L(c * n ** qd), L(sp.Rational(a, c)), L(diff), L(diff), a, c, L(diff), 'converges' if conv else 'diverges', L(diff), 'converges' if conv else 'diverges')
        return P(1, 'lct', q, cd(conv), sol)
    k = rnd(r, 1, 6)
    opts = [(sp.sin(sp.Integer(k) / n), sp.Integer(1) / n, k, False, '$\\sin t \\approx t$ for small $t$'),
            (sp.sin(sp.Integer(k) / n ** 2), 1 / n ** 2, k, True, '$\\sin t \\approx t$ for small $t$'),
            (1 - sp.cos(sp.Integer(1) / n), 1 / n ** 2, sp.Rational(1, 2), True, '$1 - \\cos t \\approx \\frac{t^2}{2}$'),
            (sp.log(1 + sp.Integer(k) / n ** 2), 1 / n ** 2, k, True, '$\\ln(1 + t) \\approx t$'),
            (sp.exp(sp.Integer(1) / n) - 1, 1 / n, 1, False, '$e^t - 1 \\approx t$'),
            (sp.sqrt(n ** 2 + k) - n, 1 / n, sp.Rational(k, 2), False, 'the conjugate gives $\\frac{%d}{\\sqrt{n^2 + %d} + n}$' % (k, k)),
            (sp.atan(sp.Integer(k) / n ** 2), 1 / n ** 2, k, True, '$\\arctan t \\approx t$'),
            (sp.log(1 + sp.Integer(k) / n), 1 / n, k, False, '$\\ln(1 + t) \\approx t$')]
    e, bn, lim, conv, why = r.choice(opts)
    assert abs(float(sp.limit(e / bn, n, oo)) - float(lim)) < 1e-9
    if r.random() < 0.5:
        q = 'To test %s, compare with $b_n = %s$. Compute $\\displaystyle\\lim_{n\\to\\infty}\\frac{a_n}{b_n}$.' % (S(L(e)), L(bn))
        sol = 'Using %s: $$\\lim_{n\\to\\infty}\\frac{%s}{%s} = %s$$ Positive and finite, so $\\sum a_n$ and $\\sum b_n$ behave the same: both %s.' % (why, L(e), L(bn), L(lim), 'converge' if conv else 'diverge')
        return P(2, 'lct-limit', q, NUM(lim), sol)
    q = 'Does %s converge or diverge?' % S(L(e))
    sol = 'Compare with $b_n = %s$ (since %s). $$\\lim\\frac{a_n}{b_n} = %s$$ which is positive and finite. $\\sum %s$ %s, so the series **%s**.' % (L(bn), why, L(lim), L(bn), 'converges' if conv else 'diverges', 'converges' if conv else 'diverges')
    return P(2, 'lct-conv', q, cd(conv), sol)


L_LIMCOMP = lesson('Limit comparison is the flexible version of comparison. Instead of proving an inequality, you just check that two series have terms that are roughly proportional for large $n$.',
                   [('The test', 'If $a_n, b_n > 0$ and $$\\lim_{n\\to\\infty} \\frac{a_n}{b_n} = c \\quad\\text{with } 0 < c < \\infty$$ then $\\sum a_n$ and $\\sum b_n$ both converge or both diverge.'),
                    ('Choosing $b_n$', 'Keep only the dominant terms of the numerator and denominator: $\\frac{3n^2 + 1}{n^4 - 7n} \\approx \\frac{3n^2}{n^4} = \\frac{3}{n^2}$, so use $b_n = \\frac{1}{n^2}$.\nFor things like $\\sin\\frac1n$, use the small-angle approximations: $\\sin t \\approx t$, $\\ln(1+t) \\approx t$, $e^t - 1 \\approx t$, $1 - \\cos t \\approx \\frac{t^2}{2}$.'),
                    ('Edge cases', 'If the limit is $0$ and $\\sum b_n$ converges, $\\sum a_n$ converges. If the limit is $\\infty$ and $\\sum b_n$ diverges, $\\sum a_n$ diverges. Other combinations give no conclusion.')],
                   ['Using a limit of 0 or $\\infty$ as if it were a regular positive number.', 'Comparing to a $b_n$ whose convergence you don\'t actually know.'],
                   '$\\lim a_n/b_n = c \\in (0, \\infty)$: same behavior.\nPick $b_n$ from the dominant terms.\nGreat for rational functions and small-angle terms.')


# ---------------------------------------------------------------- 11 alternating series test
def g_ast(r, tier):
    k = rnd(r, 1, 6)
    t1 = [('\\frac{1}{\\sqrt{n + %d}}' % k, True, '$b_n = \\frac{1}{\\sqrt{n + %d}}$ is decreasing and goes to 0' % k),
          ('\\frac{n}{n + %d}' % k, False, '$b_n = \\frac{n}{n + %d} \\to 1$, not 0, so the terms don\'t go to 0 and it diverges by the nth-term test' % k),
          ('\\frac{1}{\\ln(n + 1)}', True, '$b_n = \\frac{1}{\\ln(n+1)}$ is decreasing and goes to 0'),
          ('\\frac{%d}{n}' % k, True, '$b_n = \\frac{%d}{n}$ is decreasing and goes to 0' % k),
          ('\\frac{n + %d}{2n}' % k, False, '$b_n = \\frac{n + %d}{2n} \\to \\frac12 \\ne 0$, so it diverges by the nth-term test' % k),
          ('\\frac{n}{n^2 + %d}' % (k + 1), True, '$b_n = \\frac{n}{n^2 + %d} \\to 0$, and it is eventually decreasing (its derivative $\\frac{%d - x^2}{(x^2 + %d)^2}$ is negative for large $x$)' % (k + 1, k + 1, k + 1)),
          ('\\frac{1}{n^{1/%d}}' % (k + 1), True, '$b_n = \\frac{1}{n^{1/%d}}$ is decreasing and goes to 0' % (k + 1))]
    t2 = [('\\frac{\\ln n}{n}', True, '$b_n = \\frac{\\ln n}{n} \\to 0$, and it decreases for $n \\ge 3$ (the derivative of $\\frac{\\ln x}{x}$ is $\\frac{1 - \\ln x}{x^2} < 0$ for $x > e$)'),
          ('e^{1/n}', False, '$b_n = e^{1/n} \\to 1 \\ne 0$, so it diverges by the nth-term test'),
          ('\\frac{n^2}{n^2 + %d}' % k, False, '$b_n \\to 1 \\ne 0$, so it diverges by the nth-term test'),
          ('\\sin\\frac1n', True, '$b_n = \\sin\\frac1n$ is positive, decreasing (since $\\frac1n$ decreases in $[0, 1]$, where sine is increasing) and goes to 0'),
          ('(\\sqrt{n + 1} - \\sqrt n)', True, '$b_n = \\frac{1}{\\sqrt{n+1} + \\sqrt n}$ is decreasing and goes to 0'),
          ('n^{1/n}', False, '$b_n = n^{1/n} \\to 1 \\ne 0$, so it diverges by the nth-term test'),
          ('\\frac{%d^n}{n!}' % (k + 1), True, '$b_n = \\frac{%d^n}{n!} \\to 0$ and is decreasing once $n \\ge %d$ (each step multiplies by $\\frac{%d}{n+1} < 1$)' % (k + 1, k + 1, k + 1))]
    tx, conv, why = r.choice(t1 if tier == 1 else t2)
    sgn = r.choice(['(-1)^n', '(-1)^{n+1}'])
    q = 'Does %s converge or diverge?' % S('%s%s' % (sgn, tx))
    sol = ('The alternating series test says $\\sum(-1)^n b_n$ converges if $b_n$ is (eventually) decreasing and $b_n \\to 0$.\nHere %s, so the series **%s**.') % (why, 'converges' if conv else 'diverges')
    return P(tier, 'ast', q, cd(conv), sol)


L_AST = lesson('When the signs alternate, the terms partly cancel, and the series can converge even if the positive version wouldn\'t. The alternating series test makes that precise.',
               [('The test', 'For $\\sum (-1)^n b_n$ (or $(-1)^{n+1}b_n$) with $b_n > 0$: if\n1. $b_{n+1} \\le b_n$ (eventually), and\n2. $\\lim b_n = 0$,\nthen the series **converges**.'),
                ('Why it works', 'The partial sums bounce back and forth, each swing smaller than the last, closing in on a single value.'),
                ('Checking decreasing', 'Compare $b_{n+1}$ with $b_n$, or show $f\'(x) < 0$ for $b_n = f(n)$. "Eventually" is fine: $\\frac{\\ln n}{n}$ only starts decreasing at $n = 3$.'),
                ('If $b_n \\not\\to 0$', 'Then the terms don\'t go to 0 and the series **diverges** by the nth-term test. The AST itself never proves divergence.')],
               ['Saying the AST shows divergence when a condition fails. Failing the AST means "no conclusion", and you need the nth-term test or something else.', 'Forgetting to check the decreasing condition.'],
               'Alternating + decreasing + $b_n \\to 0$: converges.\n$b_n \\not\\to 0$: diverges (nth-term test).')


# ---------------------------------------------------------------- 12 alternating error bound
def g_asterr(r, tier):
    fams = [('\\frac{1}{n}', lambda m: sp.Rational(1, m)), ('\\frac{1}{n^2}', lambda m: sp.Rational(1, m * m)), ('\\frac{1}{n^3}', lambda m: sp.Rational(1, m ** 3)),
            ('\\frac{1}{n!}', lambda m: 1 / sp.factorial(m)), ('\\frac{1}{n\\,2^n}', lambda m: sp.Rational(1, m * 2 ** m)), ('\\frac{1}{(2n)!}', lambda m: 1 / sp.factorial(2 * m))]
    tx, b = r.choice(fams)
    ser = S('\\frac{(-1)^{n+1}}{%s}' % tx[6:-1] if tx.startswith('\\frac{1}') else tx)
    ser = S('(-1)^{n+1}%s' % tx)
    if tier == 1:
        N = rnd(r, 3, 8)
        val = b(N + 1)
        q = 'Let $S = %s$. Using the alternating series error bound, how large can $|S - S_{%d}|$ be? (Give the bound.)' % (ser[1:-1], N)
        sol = 'For an alternating series that passes the AST, the error after $N$ terms is at most the **first omitted term**: $$|S - S_N| \\le b_{N+1}$$ Here $b_{%d} = %s$.' % (N + 1, ex(val, 6))
        return P(1, 'aerr-bound', q, NUM(val, tol=float(val) * 1e-3), sol)
    m = r.choice([2, 3, 4])
    eps = sp.Rational(1, 10 ** m)
    N = 0
    while not b(N + 1) < eps:
        N += 1
        if N > 20000:
            return None
    if N > 5000:
        return None
    q = 'Let $S = %s$. What is the smallest $N$ for which the alternating series error bound guarantees $|S - S_N| < 10^{-%d}$?' % (ser[1:-1], m)
    sol = 'We need the first omitted term to be small enough: $b_{N+1} < 10^{-%d}$.\nCheck: $b_{%d} = %s$ is not small enough, but $b_{%d} = %s < 10^{-%d}$. So $N + 1 = %d$, giving $N = %d$.' % (
        m, N, ex(b(N), 6) if N >= 1 else '-', N + 1, ex(b(N + 1), 6), m, N + 1, N)
    if N == 0:
        return None
    return P(2, 'aerr-N', q, NUM(N, tol=0.01), sol)


L_ASTERR = lesson('An alternating series that passes the AST comes with a built-in error estimate: stopping early leaves you off by no more than the next term.',
                  [('The bound', 'If $\\sum (-1)^{n+1}b_n$ satisfies the AST and $S_N$ is the sum of the first $N$ terms, then $$|S - S_N| \\le b_{N+1}$$ (the first term you left out). The true sum is also between $S_N$ and $S_{N+1}$.'),
                   ('How many terms do I need?', 'To guarantee error $< \\varepsilon$, find the first $N$ with $b_{N+1} < \\varepsilon$. For example with $b_n = \\frac{1}{n^2}$ and $\\varepsilon = 0.01$: need $(N+1)^2 > 100$, so $N + 1 = 11$ and $N = 10$.')],
                  ['Using $b_N$ instead of $b_{N+1}$.', 'Applying the bound to a series that isn\'t alternating or whose terms don\'t decrease.'],
                  '$|S - S_N| \\le b_{N+1}$.\nTo hit an error target, solve $b_{N+1} < \\varepsilon$.')


# ---------------------------------------------------------------- 13 absolute vs conditional
AC = ['Absolutely convergent', 'Conditionally convergent', 'Divergent']


def g_abscond(r, tier):
    k = rnd(r, 2, 5)
    p = r.choice([sp.Rational(1, 3), sp.Rational(1, 2), sp.Rational(2, 3), 1, sp.Rational(3, 2), 2, 3])
    t1 = [('\\frac{(-1)^n}{n^{%s}}' % L(p), 0 if p > 1 else 1, 'The absolute values form the $p$-series $\\sum\\frac{1}{n^{%s}}$, which %s. %s' % (L(p), 'converges' if p > 1 else 'diverges', 'So it is absolutely convergent.' if p > 1 else 'But the alternating version converges by the AST ($\\frac{1}{n^{%s}}$ decreases to 0), so it is conditionally convergent.' % L(p))),
          ('\\frac{(-1)^n n}{n + %d}' % k, 2, 'The terms approach $\\pm1$, not 0, so it diverges by the nth-term test.'),
          ('\\frac{(-1)^n}{\\ln(n + 1)}', 1, '$\\sum\\frac{1}{\\ln(n+1)}$ diverges (compare with $\\frac1n$, since $\\ln(n+1) < n$), but the alternating series converges by the AST. Conditionally convergent.'),
          ('\\frac{\\sin(%dn)}{n^2}' % k, 0, '$\\left|\\frac{\\sin(%dn)}{n^2}\\right| \\le \\frac{1}{n^2}$, which converges. Absolutely convergent.' % k),
          ('\\frac{(-%d)^n}{n!}' % k, 0, 'Ratio test on the absolute values: $\\frac{%d}{n+1} \\to 0 < 1$. Absolutely convergent.' % k),
          ('\\frac{(-1)^n n}{n^2 + %d}' % k, 1, '$\\frac{n}{n^2 + %d}$ behaves like $\\frac1n$ (limit comparison), so the absolute series diverges. The alternating one converges by the AST. Conditionally convergent.' % k)]
    t2 = [('\\frac{(-%d)^n}{n^2}' % k, 2, '$\\frac{%d^n}{n^2} \\to \\infty$, so the terms don\'t go to 0. Divergent.' % k),
          ('\\frac{(-1)^n}{n\\,%d^n}' % k, 0, '$\\frac{1}{n\\,%d^n} \\le \\frac{1}{%d^n}$, a convergent geometric series. Absolutely convergent.' % (k, k)),
          ('\\frac{\\cos(n\\pi)}{\\sqrt n}', 1, '$\\cos(n\\pi) = (-1)^n$, so this is $\\sum\\frac{(-1)^n}{\\sqrt n}$. Absolute values: $p = \\frac12$, divergent. AST: converges. Conditionally convergent.'),
          ('\\frac{(-1)^{n}(n + 1)}{n^2}', 1, '$\\frac{n+1}{n^2} \\approx \\frac1n$, so the absolute series diverges (limit comparison). The terms decrease to 0, so the AST gives convergence. Conditionally convergent.'),
          ('\\frac{(-1)^n n^{%d}}{%d^n}' % (k, k), 0, 'Ratio test on absolute values: $\\frac{(n+1)^{%d}}{n^{%d}}\\cdot\\frac{1}{%d} \\to \\frac{1}{%d} < 1$. Absolutely convergent.' % (k, k, k, k)),
          ('(-1)^n\\left(1 + \\frac1n\\right)^n', 2, '$\\left(1 + \\frac1n\\right)^n \\to e$, so the terms don\'t go to 0. Divergent.'),
          ('\\frac{(-1)^n}{\\sqrt{n^3 + %d}}' % k, 0, '$\\frac{1}{\\sqrt{n^3 + %d}} < \\frac{1}{n^{3/2}}$, a convergent $p$-series. Absolutely convergent.' % k)]
    tx, lab, why = r.choice(t1 if tier == 1 else t2)
    q = 'Is %s absolutely convergent, conditionally convergent, or divergent?' % S(tx)
    sol = 'First test $\\sum|a_n|$. If that converges, you\'re done (absolute). If not, test the original series.\n%s' % why
    return P(tier, 'abscond', q, CHOICE(AC, lab), sol)


L_ABSCOND = lesson('A series with mixed signs can converge for two very different reasons: because the terms are small enough on their own, or only because the positive and negative terms cancel.',
                   [('Definitions', '- **Absolutely convergent**: $\\sum|a_n|$ converges.\n- **Conditionally convergent**: $\\sum a_n$ converges, but $\\sum|a_n|$ diverges.\n- **Divergent**: $\\sum a_n$ diverges.'),
                    ('Absolute convergence implies convergence', 'If $\\sum|a_n|$ converges, so does $\\sum a_n$. This is how you handle series like $\\sum\\frac{\\sin n}{n^2}$, whose signs are irregular.'),
                    ('The workflow', '1. Test $\\sum|a_n|$ with any positive-series test. Converges: **absolute**.\n2. If it diverges, test $\\sum a_n$ itself (usually with the AST). Converges: **conditional**. Otherwise: **divergent**.'),
                    ('Why it matters', 'Absolutely convergent series behave like finite sums: you can rearrange them freely. Rearranging a conditionally convergent series can change its sum (Riemann\'s rearrangement theorem).')],
                   ['Calling $\\sum\\frac{(-1)^n}{n}$ absolutely convergent.', 'Stopping after $\\sum|a_n|$ diverges without testing the original.'],
                   'Test $\\sum|a_n|$ first.\nAbsolute $\\Rightarrow$ convergent.\nConditional: converges only thanks to sign changes.')


# ---------------------------------------------------------------- 14 ratio test
def ratio_fams(r):
    k = rnd(r, 2, 6); p = rnd(r, 1, 4); m = k + rnd(r, 1, 3)
    return [(sp.Integer(k) ** n / sp.factorial(n), 0, '\\frac{%d^{n+1}}{(n+1)!}\\cdot\\frac{n!}{%d^n} = \\frac{%d}{n+1} \\to 0' % (k, k, k)),
            (n ** p / sp.Integer(k) ** n, sp.Rational(1, k), '\\frac{(n+1)^{%d}}{%d^{n+1}}\\cdot\\frac{%d^n}{n^{%d}} = \\frac{1}{%d}\\left(\\frac{n+1}{n}\\right)^{%d} \\to \\frac{1}{%d}' % (p, k, k, p, k, p, k)),
            (sp.Integer(k) ** n / n ** p, k, '\\frac{%d^{n+1}}{(n+1)^{%d}}\\cdot\\frac{n^{%d}}{%d^n} = %d\\left(\\frac{n}{n+1}\\right)^{%d} \\to %d' % (k, p, p, k, k, p, k)),
            (sp.factorial(n) / sp.Integer(k) ** n, None, '\\frac{(n+1)!}{%d^{n+1}}\\cdot\\frac{%d^n}{n!} = \\frac{n+1}{%d} \\to \\infty' % (k, k, k)),
            (sp.factorial(2 * n) / sp.factorial(n) ** 2, 4, '\\frac{(2n+2)!}{((n+1)!)^2}\\cdot\\frac{(n!)^2}{(2n)!} = \\frac{(2n+2)(2n+1)}{(n+1)^2} \\to 4'),
            (sp.factorial(n) / n ** n, 1 / sp.E, '\\frac{(n+1)!}{(n+1)^{n+1}}\\cdot\\frac{n^n}{n!} = \\left(\\frac{n}{n+1}\\right)^n \\to \\frac1e'),
            (n * sp.Integer(k) ** n / sp.Integer(m) ** n, sp.Rational(k, m), '\\frac{(n+1)%d^{n+1}}{%d^{n+1}}\\cdot\\frac{%d^n}{n\\,%d^n} = \\frac{%d}{%d}\\cdot\\frac{n+1}{n} \\to \\frac{%d}{%d}' % (k, m, m, k, k, m, k, m)),
            (sp.Integer(1) / n ** p, 1, '\\frac{n^{%d}}{(n+1)^{%d}} \\to 1' % (p, p)),
            (sp.Integer(k) ** n / sp.factorial(2 * n), 0, '\\frac{%d}{(2n+2)(2n+1)} \\to 0' % k)]


def g_ratio(r, tier):
    e, Lm, work = r.choice(ratio_fams(r))
    if tier == 1:
        q = 'For %s, compute $\\displaystyle L = \\lim_{n\\to\\infty}\\left|\\frac{a_{n+1}}{a_n}\\right|$. (Type "infinity" if it grows without bound.)' % S(L(e))
        sol = 'Write the ratio and simplify: $$%s$$ So $L = %s$.' % (work, '\\infty' if Lm is None else L(Lm))
        return P(1, 'ratio-L', q, NUMINF(Lm), sol)
    lab = 1 if Lm is None or Lm > 1 else 2 if Lm == 1 else 0
    q = 'What does the ratio test say about %s?' % S(L(e))
    sol = '$$\\left|\\frac{a_{n+1}}{a_n}\\right| = %s$$ %s' % (work, ['$L < 1$, so the series **converges** (absolutely).', '$L > 1$, so the series **diverges**.', '$L = 1$, so the ratio test is **inconclusive**. (This one is a $p$-series, which you can decide directly.)'][lab])
    return P(2, 'ratio-concl', q, CHOICE(['Converges', 'Diverges', 'Inconclusive'], lab), sol)


L_RATIO = lesson('The ratio test asks how each term compares to the one before it. If the terms eventually shrink by a fixed factor less than 1, the series acts like a convergent geometric series.',
                 [('The test', 'Let $$L = \\lim_{n\\to\\infty}\\left|\\frac{a_{n+1}}{a_n}\\right|$$\n- $L < 1$: converges absolutely.\n- $L > 1$ (or $\\infty$): diverges.\n- $L = 1$: inconclusive. Use something else.'),
                  ('When to use it', 'Factorials and exponentials: $n!$, $k^n$, $n^n$. Simplifying tips:\n- $\\frac{(n+1)!}{n!} = n + 1$\n- $\\frac{(2n+2)!}{(2n)!} = (2n+2)(2n+1)$\n- $\\left(\\frac{n}{n+1}\\right)^n \\to \\frac1e$'),
                  ('When not to', 'Polynomials and $p$-series always give $L = 1$, so the ratio test is useless there.')],
                 ['Writing $\\frac{a_n}{a_{n+1}}$ (upside down).', 'Treating $L = 1$ as convergence.', 'Expanding factorials wrong: $(2(n+1))! = (2n+2)!$, not $2(n+1)!$.'],
                 '$L = \\lim|a_{n+1}/a_n|$.\n$L < 1$ converges, $L > 1$ diverges, $L = 1$ no info.\nBest with factorials and exponentials.')


# ---------------------------------------------------------------- 15 root test
def g_root(r, tier):
    a, c = rnd(r, 1, 6), rnd(r, 1, 6); b, d = rnd(r, 1, 7), rnd(r, 1, 7); k = rnd(r, 1, 4); p = rnd(r, 1, 3)
    fams = [(((a * n + b) / (c * n + d)) ** n, sp.Rational(a, c), '\\sqrt[n]{a_n} = \\frac{%dn + %d}{%dn + %d} \\to \\frac{%d}{%d}' % (a, b, c, d, a, c)),
            ((sp.Integer(k) / n) ** n, 0, '\\sqrt[n]{a_n} = \\frac{%d}{n} \\to 0' % k),
            (n ** p / sp.Integer(k + 1) ** n, sp.Rational(1, k + 1), '\\sqrt[n]{a_n} = \\frac{(n^{1/n})^{%d}}{%d} \\to \\frac{1}{%d}' % (p, k + 1, k + 1)),
            ((1 + sp.Integer(k) / n) ** (n ** 2), sp.exp(k), '\\sqrt[n]{a_n} = \\left(1 + \\frac{%d}{n}\\right)^{n} \\to e^{%d}' % (k, k)),
            ((n / (n + k)) ** (n ** 2), sp.exp(-k), '\\sqrt[n]{a_n} = \\left(\\frac{n}{n + %d}\\right)^{n} = \\left(1 + \\frac{%d}{n}\\right)^{-n} \\to e^{-%d}' % (k, k, k)),
            ((sp.log(n) / (k * n)) ** n, 0, '\\sqrt[n]{a_n} = \\frac{\\ln n}{%dn} \\to 0' % k),
            ((sp.Integer(1) / n ** p), 1, '\\sqrt[n]{a_n} = \\frac{1}{(n^{1/n})^{%d}} \\to 1' % p)]
    e, Lm, work = r.choice(fams)
    if tier == 1:
        q = 'For %s, compute $\\displaystyle L = \\lim_{n\\to\\infty}\\sqrt[n]{|a_n|}$.' % S(L(e))
        sol = '$$%s$$ So $L = %s$.' % (work, ex(Lm))
        return P(1, 'root-L', q, NUM(Lm), sol)
    lab = 1 if Lm > 1 else 2 if Lm == 1 else 0
    q = 'What does the root test say about %s?' % S(L(e))
    sol = '$$%s$$ %s' % (work, ['$L < 1$, so the series **converges** (absolutely).', '$L > 1$, so the series **diverges**.', '$L = 1$, so the root test is **inconclusive**.'][lab])
    return P(2, 'root-concl', q, CHOICE(['Converges', 'Diverges', 'Inconclusive'], lab), sol)


L_ROOT = lesson('The root test is the ratio test\'s cousin. It\'s the natural choice when the whole term is raised to the $n$th power.',
                [('The test', 'Let $$L = \\lim_{n\\to\\infty}\\sqrt[n]{|a_n|}$$\n- $L < 1$: converges absolutely.\n- $L > 1$: diverges.\n- $L = 1$: inconclusive.'),
                 ('When to use it', 'Terms like $\\left(\\frac{2n+1}{3n-1}\\right)^n$ or $\\left(1 + \\frac1n\\right)^{n^2}$: the $n$th root cancels the outer power.\nUseful fact: $\\sqrt[n]{n} = n^{1/n} \\to 1$, so polynomial factors don\'t affect $L$.')],
                ['Forgetting that $\\sqrt[n]{x^{n^2}} = x^n$, not $x$.', 'Treating $L = 1$ as a conclusion.'],
                '$L = \\lim\\sqrt[n]{|a_n|}$; same verdicts as the ratio test.\nBest when the term is something$^n$.\n$n^{1/n} \\to 1$.')


# ---------------------------------------------------------------- 16 choosing a test
TESTS = ['Geometric series', 'p-series', 'nth-term test', 'Ratio test', 'Root test', 'Alternating series test', 'Integral test', 'Limit comparison test']


def g_choose(r, tier):
    k = rnd(r, 2, 7); m = k + 1
    fams = [('\\frac{%d^n}{n!}' % k, 1, 'Ratio test', {'Root test'}, 'Factorials point to the ratio test: $\\frac{%d}{n+1} \\to 0$, so it converges.' % k, True),
            ('\\left(\\frac{%dn}{%dn + 1}\\right)^n' % (k, m), 1, 'Root test', {'Ratio test', 'nth-term test'}, 'The whole term is raised to the $n$th power, so take the $n$th root: $\\frac{%dn}{%dn + 1} \\to \\frac{%d}{%d} < 1$. Converges.' % (k, m, k, m), True),
            ('\\frac{%dn + 1}{%dn + 5}' % (m, k), 1, 'nth-term test', {'Limit comparison test'}, 'The terms go to $\\frac{%d}{%d} \\ne 0$, so it diverges immediately.' % (m, k), False),
            ('\\frac{(-1)^n}{\\sqrt{n}}', 1, 'Alternating series test', set(), 'Signs alternate and $\\frac{1}{\\sqrt n}$ decreases to 0: converges by the AST (conditionally).', True),
            ('\\frac{1}{n\\ln n}', 2, 'Integral test', {'Limit comparison test'}, '$\\int_2^\\infty \\frac{dx}{x\\ln x} = \\ln(\\ln x)\\big|_2^\\infty = \\infty$, so it diverges.', False),
            ('\\frac{%dn^2 + 1}{n^4 + %d}' % (k, m), 1, 'Limit comparison test', {'Integral test', 'p-series'}, 'Rational function: compare with $\\frac{1}{n^2}$. The limit of the ratio is %d, so it converges like $\\sum\\frac{1}{n^2}$.' % k, True),
            ('\\frac{%d}{n^{%s}}' % (k, L(sp.Rational(m, 2))), 1, 'p-series', {'Integral test', 'Limit comparison test'}, 'A constant times $\\frac{1}{n^p}$ with $p = %s %s 1$: %s.' % (L(sp.Rational(m, 2)), '>' if m > 2 else '\\le', 'converges' if m > 2 else 'diverges'), m > 2),
            ('\\frac{%d^n}{%d^{n+1}}' % (k, m), 1, 'Geometric series', {'Ratio test', 'Root test'}, 'Geometric with $r = \\frac{%d}{%d} < 1$: converges (to a sum you can compute).' % (k, m), True)]
    tx, st, best, ok_alt, why, conv = r.choice(fams)
    if tier == 1:
        wrong = [t for t in TESTS if t != best and t not in ok_alt]
        r.shuffle(wrong); opts = [best] + wrong[:3]; r.shuffle(opts)
        q = 'Which test is the most natural first choice for %s?' % S(tx, st)
        return P(1, 'choose-test', q, CHOICE(opts, opts.index(best)), '**%s.** %s' % (best, why))
    q = 'Does %s converge or diverge?' % S(tx, st)
    return P(2, 'choose-conv', q, cd(conv), 'Best tool: **%s**. %s' % (best, why))


L_CHOOSE = lesson('On an exam the hardest part is usually picking the test. A quick checklist makes it routine.',
                  [('A checklist', '1. **Terms go to 0?** If not, it diverges (nth-term test). Always check first.\n2. **Recognizable type?** Geometric $\\sum ar^n$, $p$-series $\\sum\\frac{1}{n^p}$, telescoping.\n3. **Alternating?** Try the alternating series test (and absolute convergence).\n4. **Factorials or $k^n$?** Ratio test.\n5. **Everything raised to the $n$?** Root test.\n6. **Rational/algebraic expression?** Limit comparison with a $p$-series (or direct comparison).\n7. **Easy antiderivative, especially with $\\ln n$?** Integral test.'),
                   ('Quick reference', '| Series looks like | Try |\n|---|---|\n| $\\lim a_n \\ne 0$ | nth-term |\n| $ar^n$ | geometric |\n| $1/n^p$ | $p$-series |\n| $(-1)^n b_n$ | AST |\n| $n!$, $k^n$ | ratio |\n| $(\\cdots)^n$ | root |\n| ratio of polynomials | limit comparison |\n| $\\frac{1}{n\\ln n}$ | integral |')],
                  ['Running the ratio test on a $p$-series (it always gives $L = 1$).', 'Skipping the nth-term check and doing far more work than needed.'],
                  'Check $a_n \\to 0$ first.\nMatch the shape to the test.\nRatio/root give $L = 1$ for polynomial-type terms.')


SKILLS = {
    'sequences-and-their-limits': (L_SEQ, g_seq),
    'monotone-and-bounded-sequences': (L_MONO, g_mono),
    'infinite-series-and-partial-sums': (L_PARTIAL, g_partial),
    'geometric-series': (L_GEO, g_geo),
    'telescoping-series': (L_TELE, g_tele),
    'nth-term-divergence-test': (L_NTERM, g_nterm),
    'integral-test': (L_INTEGRAL, g_integral),
    'p-series-and-the-harmonic-series': (L_PSERIES, g_pseries),
    'direct-comparison-test': (L_DIRECT, g_direct),
    'limit-comparison-test': (L_LIMCOMP, g_limcomp),
    'alternating-series-test': (L_AST, g_ast),
    'alternating-series-error-bound': (L_ASTERR, g_asterr),
    'absolute-vs-conditional-convergence': (L_ABSCOND, g_abscond),
    'ratio-test': (L_RATIO, g_ratio),
    'root-test': (L_ROOT, g_root),
    'choosing-a-convergence-test': (L_CHOOSE, g_choose),
}
