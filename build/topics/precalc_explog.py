"""Precalculus · Exponentials & logarithms."""
import sympy as sp
from framework import *
from precalc_polynomials import dpoly, lin, kind_of as _kind_of

TOPIC = 'exp-log'
R = sp.Rational
E = sp.E
ln = sp.log


def kind_of(tier, kinds, site):
    return _kind_of(tier, kinds, 'el-' + str(site))


def approx(v, d=2, exact=None, tol=None):
    """NUM answer that accepts a value rounded to d decimal places (or the exact value).
    exact: a LaTeX string for the exact form shown with the answer."""
    fv = float(sp.N(v, 30))
    s = num_str(fv, d) if d > 0 else str(int(round(fv)))
    show = '$%s \\approx %s$' % (exact, s) if exact is not None else '$\\approx %s$' % s
    return NUM(fv, tol=tol if tol is not None else (0.51 if d == 0 else 0.6 * 10 ** (-d)), show=show)


def rnd_s(v, d=2):
    fv = float(sp.N(v, 30))
    return num_str(fv, d) if d > 0 else '{:,}'.format(int(round(fv))).replace(',', '{,}')


def co(c, var=''):
    """Coefficient in front of something: '' for 1, '-' for -1."""
    return '' if c == 1 else '-' if c == -1 else '%s' % L(c)


def an(n):
    return 'an' if str(n)[0] == '8' or str(n) in ('11', '18') else 'a'


def logb(b):
    return '\\log_{%s}' % L(b)


def pct(r):
    """r as a percent string like 4.5% (text, not math)."""
    return num_str(float(r * 100), 3) + '%'


# ------------------------------------------------------------------ 1. growth and decay
def g_growth(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['grow', 'decay', 'factor'], 'gd1')
        if kind == 'grow':
            P0 = r.choice([120, 250, 400, 800, 1500, 2400, 5000, 12000])
            rate = R(rnd(r, 2, 12), 100)
            t = rnd(r, 3, 15)
            ctx = r.choice([('A town has a population of %s and grows by %s each year.', 'years', 'What will the population be after %d years? Round to the nearest whole number.'),
                            ('A bacteria culture starts with %s cells and grows by %s every hour.', 'hours', 'How many cells are there after %d hours? Round to the nearest whole number.'),
                            ('A rare coin is worth %s dollars and its value rises %s per year.', 'years', 'What is it worth after %d years, to the nearest dollar?')])
            A = P0 * (1 + rate) ** t
            q = (ctx[0] % ('{:,}'.format(P0), pct(rate))) + ' ' + (ctx[2] % t)
            sol = 'Growing by %s means multiplying by $1 + %s = %s$ each time. After $t$ steps: $$A = %s(%s)^{t}$$ With $t = %d$: $$A = %s(%s)^{%d} \\approx %s$$' % (
                pct(rate), num_str(float(rate), 4), num_str(float(1 + rate), 4), P0, num_str(float(1 + rate), 4), t, P0, num_str(float(1 + rate), 4), t, rnd_s(A, 2))
            return P(1, 'gd-grow', q, approx(A, 0), sol)
        if kind == 'decay':
            if r.random() < 0.5:
                A0 = r.choice([10, 20, 40, 50, 80, 100, 200])
                h = r.choice([3, 5, 8, 10, 12, 20, 30])
                t = rnd(r, 2, 60)
                A = A0 * R(1, 2) ** R(t, h)
                q = 'A radioactive substance has a half-life of %d years. Starting with %d grams, how much is left after %d years? Round to two decimal places.' % (h, A0, t)
                sol = 'Every half-life the amount is cut in half, so after $t$ years there have been $\\frac{t}{%d}$ halvings: $$A = %d\\left(\\tfrac12\\right)^{t/%d}$$ With $t = %d$: $$A = %d\\left(\\tfrac12\\right)^{%d/%d} \\approx %s \\text{ grams}$$' % (h, A0, h, t, A0, t, h, rnd_s(A, 4))
                return P(1, 'gd-decay', q, approx(A, 2), sol)
            V0 = r.choice([18000, 24000, 30000, 35000, 42000])
            rate = R(rnd(r, 8, 25), 100)
            t = rnd(r, 2, 10)
            A = V0 * (1 - rate) ** t
            q = 'A car bought for %s dollars loses %s of its value each year. What is it worth after %d years, to the nearest dollar?' % ('{:,}'.format(V0), pct(rate), t)
            sol = 'Losing %s each year leaves $1 - %s = %s$ of the value. So $$V = %s(%s)^{t}$$ With $t = %d$: $V \\approx %s$ dollars.' % (
                pct(rate), num_str(float(rate), 4), num_str(float(1 - rate), 4), V0, num_str(float(1 - rate), 4), t, rnd_s(A, 2))
            return P(1, 'gd-decay', q, approx(A, 0), sol)
        a = r.choice([50, 120, 300, 800, 2000])
        grow = r.random() < 0.5
        p_ = rnd(r, 2, 35)
        b = R(100 + p_, 100) if grow else R(100 - p_, 100)
        opts = ['Growth of %d%% per year' % p_, 'Decay of %d%% per year' % p_, 'Growth of %d%% per year' % (100 + p_ if grow else 100 - p_), 'Decay of %d%% per year' % (100 + p_ if grow else 100 - p_)]
        correct = 0 if grow else 1
        order = list(range(4)); r.shuffle(order)
        q = 'The model $y = %d(%s)^t$ gives a quantity after $t$ years. Which describes it?' % (a, num_str(float(b), 2))
        sol = 'In $y = a(b)^t$, the base $b$ is the yearly multiplier. $b = %s$ is %s than $1$, so it\'s %s. The rate is the distance from $1$: $|%s - 1| = %s$, which is %d%%. So: %s.' % (
            num_str(float(b), 2), 'more' if grow else 'less', 'growth' if grow else 'decay', num_str(float(b), 2), num_str(float(abs(b - 1)), 2), p_, opts[0 if grow else 1][0].lower() + opts[0 if grow else 1][1:])
        return P(1, 'gd-factor', q, CHOICE([opts[i] for i in order], order.index(correct)), sol)
    kind = kind_of(tier, ['rate', 'time', 'half'], 'gd2')
    if kind == 'rate':
        A = r.choice([2000, 5000, 8000, 12000, 30000])
        t = rnd(r, 4, 12)
        mult = R(rnd(r, 120, 260), 100)
        B = int(A * mult)
        rr = (sp.Integer(B) / A) ** (R(1, t)) - 1
        q = 'A town grew from %s people to %s people in %d years. Assuming steady exponential growth, what was the yearly growth rate? Give the percent, rounded to two decimal places.' % ('{:,}'.format(A), '{:,}'.format(B), t)
        sol = 'Model: $P = %d(1 + r)^t$. Plug in $t = %d$: $$%d = %d(1 + r)^{%d}$$ Divide: $(1 + r)^{%d} = %s$. Take the $%d$th root: $$1 + r = \\left(%s\\right)^{1/%d} \\approx %s$$ So $r \\approx %s$, which is about $%s$ percent.' % (
            A, t, B, A, t, t, L(sp.Integer(B) / A), t, L(sp.Integer(B) / A), t, num_str(float(1 + rr), 5), num_str(float(rr), 5), rnd_s(100 * rr, 2))
        return P(2, 'gd-rate', q, approx(100 * rr, 2), sol)
    if kind == 'time':
        rate = R(rnd(r, 2, 15), 100)
        M = r.choice([2, 3, R(3, 2), 5, 10])
        t = ln(M) / ln(1 + rate)
        what = {2: 'double', 3: 'triple', R(3, 2): 'grow by 50%', 5: 'become 5 times as large', 10: 'become 10 times as large'}[M]
        q = 'An investment grows by %s per year. How many years will it take to %s? Round to two decimal places.' % (pct(rate), what)
        sol = 'We need $(1 + %s)^t = %s$ (the starting amount cancels). Take $\\ln$ of both sides and use the power rule: $$t \\ln(%s) = \\ln(%s)$$ $$t = \\frac{\\ln(%s)}{\\ln(%s)} \\approx %s \\text{ years}$$' % (
            num_str(float(rate), 3), L(M), num_str(float(1 + rate), 3), L(M), L(M), num_str(float(1 + rate), 3), rnd_s(t, 4))
        return P(2, 'gd-time', q, approx(t, 2), sol)
    A0 = r.choice([100, 200, 500, 80])
    t = rnd(r, 2, 12)
    frac = R(rnd(r, 20, 85), 100)
    A1 = A0 * frac
    h = t * ln(R(1, 2)) / ln(frac)
    q = '%s %d-milligram sample decays to %s milligrams in %d hours. Find its half-life in hours, rounded to two decimal places.' % (an(A0).capitalize(), A0, num_str(float(A1), 2), t)
    sol = 'Model: $A = %d\\left(\\tfrac12\\right)^{t/h}$. Plug in the data: $$%s = %d\\left(\\tfrac12\\right)^{%d/h}$$ Divide by $%d$: $%s = \\left(\\tfrac12\\right)^{%d/h}$. Take $\\ln$ of both sides: $$\\ln(%s) = \\frac{%d}{h}\\ln\\tfrac12$$ $$h = \\frac{%d \\ln\\frac12}{\\ln(%s)} \\approx %s \\text{ hours}$$' % (
        A0, num_str(float(A1), 2), A0, t, A0, num_str(float(frac), 2), t, num_str(float(frac), 2), t, t, num_str(float(frac), 2), rnd_s(h, 4))
    return P(2, 'gd-half', q, approx(h, 2), sol)


L_GROWTH = lesson(
    'Exponential change means multiplying by the same factor over and over, instead of adding the same amount. Populations, investments, radioactive material and car values all behave this way.',
    [('The model', '$$A = A_0 (1 + r)^t$$\n- $A_0$ is the starting amount.\n- $r$ is the rate per time step as a decimal: growth of 6% means $r = 0.06$; decay of 6% means $r = -0.06$.\n- $1 + r$ is the **growth factor** (bigger than 1) or **decay factor** (between 0 and 1).\nExample: $y = 500(0.88)^t$ shrinks by 12% per step.'),
     ('Worked example', 'A town of 4,000 grows 3% per year. After 10 years: $$A = 4000(1.03)^{10} \\approx 5375.67$$ so about 5,376 people. Notice it\'s more than $4000 + 10 \\cdot 120 = 5200$: each year\'s 3% is taken of a bigger number.'),
     ('Half-life', 'For radioactive decay we usually know the half-life $h$, the time for half to disappear: $$A = A_0\\left(\\tfrac12\\right)^{t/h}$$ 80 grams with a half-life of 5 years leaves $80\\left(\\frac12\\right)^{15/5} = 80 \\cdot \\frac18 = 10$ grams after 15 years.'),
     ('Solving for time or rate', '- **Rate:** isolate $(1 + r)^t$, then take the $t$th root.\n- **Time:** isolate $(1 + r)^t$, then take $\\ln$ of both sides: $t = \\frac{\\ln(\\text{ratio})}{\\ln(1 + r)}$.\nTime to double at 5%: $t = \\frac{\\ln 2}{\\ln 1.05} \\approx 14.21$ years.')],
    ['Using $r = 6$ instead of $0.06$.', 'Writing the decay factor as $r$ itself: 12% decay is $0.88$, not $0.12$.', 'Adding the percent of the **original** amount every year (that\'s linear growth, not exponential).'],
    '$A = A_0(1 + r)^t$.\nFactor above 1: growth. Below 1: decay.\nHalf-life: $A_0(1/2)^{t/h}$.\nSolve for $t$ with logs.')


# ------------------------------------------------------------------ 2. compound and continuous interest
NAMES = {1: 'annually', 2: 'semiannually', 4: 'quarterly', 12: 'monthly', 365: 'daily'}


def g_interest(r, tier):
    P0 = r.choice([500, 1000, 1500, 2000, 2500, 4000, 5000, 7500, 10000])
    rate = R(r.choice([15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80]), 1000)
    rs = num_str(float(rate), 4)
    if tier == 1:
        t = rnd(r, 2, 20)
        if kind_of(tier, [True, False], 'ci1'):
            n = r.choice([1, 2, 4, 12, 365])
            A = P0 * (1 + rate / n) ** (n * t)
            q = 'You deposit %s dollars at %s annual interest, compounded %s. How much is in the account after %d years? Round to the nearest cent.' % ('{:,}'.format(P0), pct(rate), NAMES[n], t)
            sol = 'Compound interest: $$A = P\\left(1 + \\frac{r}{n}\\right)^{nt}$$ Here $P = %d$, $r = %s$, $n = %d$, $t = %d$: $$A = %d\\left(1 + \\frac{%s}{%d}\\right)^{%d} \\approx %s$$ So about %s dollars.' % (
                P0, rs, n, t, P0, rs, n, n * t, rnd_s(A, 2), rnd_s(A, 2))
            return P(1, 'ci-comp', q, approx(A, 2, tol=0.011), sol)
        A = P0 * sp.exp(rate * t)
        q = 'You deposit %s dollars at %s annual interest, compounded continuously. How much is in the account after %d years? Round to the nearest cent.' % ('{:,}'.format(P0), pct(rate), t)
        sol = 'Continuous compounding uses $$A = Pe^{rt}$$ Here $P = %d$, $r = %s$, $t = %d$, so $rt = %s$: $$A = %de^{%s} \\approx %s$$ So about %s dollars.' % (P0, rs, t, num_str(float(rate * t), 4), P0, num_str(float(rate * t), 4), rnd_s(A, 2), rnd_s(A, 2))
        return P(1, 'ci-cont', q, approx(A, 2, tol=0.011), sol)
    kind = kind_of(tier, ['time', 'rate', 'compare'], 'ci2')
    if kind == 'time':
        M = r.choice([2, 3, R(3, 2), R(5, 2)])
        target = P0 * M
        cont = r.random() < 0.5
        if cont:
            t = ln(M) / rate
            q = 'How long will it take %s dollars to grow to %s dollars at %s interest compounded continuously? Give the number of years, rounded to two decimal places.' % ('{:,}'.format(P0), '{:,}'.format(int(target)), pct(rate))
            sol = 'Set up $%d e^{%s t} = %s$. Divide by $%d$: $e^{%s t} = %s$. Take $\\ln$: $$%s t = \\ln(%s) \\quad\\Rightarrow\\quad t = \\frac{\\ln(%s)}{%s} \\approx %s$$' % (
                P0, rs, int(target), P0, rs, L(M), rs, L(M), L(M), rs, rnd_s(t, 4))
            return P(2, 'ci-time', q, approx(t, 2), sol)
        n = r.choice([1, 4, 12])
        t = ln(M) / (n * ln(1 + rate / n))
        q = 'How long will it take %s dollars to grow to %s dollars at %s interest compounded %s? Give the number of years, rounded to two decimal places.' % ('{:,}'.format(P0), '{:,}'.format(int(target)), pct(rate), NAMES[n])
        sol = 'Set up $%d\\left(1 + \\frac{%s}{%d}\\right)^{%dt} = %s$. Divide by $%d$: $\\left(1 + \\frac{%s}{%d}\\right)^{%dt} = %s$. Take $\\ln$ and use the power rule: $$%dt \\ln\\left(1 + \\tfrac{%s}{%d}\\right) = \\ln(%s)$$ $$t = \\frac{\\ln(%s)}{%d \\ln\\left(1 + \\frac{%s}{%d}\\right)} \\approx %s$$' % (
            P0, rs, n, n, int(target), P0, rs, n, n, L(M), n, rs, n, L(M), L(M), n, rs, n, rnd_s(t, 4))
        sol = sol.replace('{1}t', 't').replace('1 \\ln', '\\ln')
        return P(2, 'ci-time', q, approx(t, 2), sol)
    if kind == 'rate':
        t = rnd(r, 5, 20)
        M = R(rnd(r, 130, 300), 100)
        A = P0 * M
        k = ln(M) / t
        q = 'An account with continuous compounding grows from %s dollars to %s dollars in %d years. What is the annual interest rate? Give the percent, rounded to two decimal places.' % ('{:,}'.format(P0), num_str(float(A), 2), t)
        sol = '$%d e^{%d r} = %s$, so $e^{%d r} = %s$. Take $\\ln$: $$%d r = \\ln(%s) \\quad\\Rightarrow\\quad r = \\frac{\\ln(%s)}{%d} \\approx %s$$ That\'s about $%s$ percent.' % (
            P0, t, num_str(float(A), 2), t, num_str(float(M), 2), t, num_str(float(M), 2), num_str(float(M), 2), t, num_str(float(k), 6), rnd_s(100 * k, 2))
        return P(2, 'ci-rate', q, approx(100 * k, 2), sol)
    t = rnd(r, 5, 25)
    n = r.choice([1, 4, 12])
    A1 = P0 * sp.exp(rate * t)
    A2 = P0 * (1 + rate / n) ** (n * t)
    q = 'You invest %s dollars for %d years at %s. How much **more** do you end up with if interest is compounded continuously instead of %s? Round to the nearest cent.' % ('{:,}'.format(P0), t, pct(rate), NAMES[n])
    sol = '- Continuous: $%de^{%s \\cdot %d} \\approx %s$.\n- Compounded %s: $%d\\left(1 + \\frac{%s}{%d}\\right)^{%d} \\approx %s$.\nDifference: about %s dollars. (Keep full precision until the end; rounding each amount first can change the cents.)' % (
        P0, rs, t, rnd_s(A1, 4), NAMES[n], P0, rs, n, n * t, rnd_s(A2, 4), rnd_s(A1 - A2, 2))
    return P(2, 'ci-compare', q, approx(A1 - A2, 2, tol=0.021), sol)


L_INTEREST = lesson(
    'Compound interest pays interest on your interest. The more often it\'s added, the faster your money grows, up to a limit called continuous compounding.',
    [('Compound interest', '$$A = P\\left(1 + \\frac{r}{n}\\right)^{nt}$$\n- $P$: starting amount (principal).\n- $r$: annual rate as a decimal ($4.5\\% \\to 0.045$).\n- $n$: times per year interest is added (annually 1, quarterly 4, monthly 12, daily 365).\n- $t$: years.\nEach period you earn $\\frac{r}{n}$, and there are $nt$ periods.'),
     ('Continuous compounding', 'As $n$ gets huge, the formula approaches $$A = Pe^{rt}$$ where $e \\approx 2.71828$.'),
     ('Worked example', '3,000 dollars at 5% for 10 years:\n- Quarterly: $3000\\left(1 + \\frac{0.05}{4}\\right)^{40} \\approx 4930.86$.\n- Continuously: $3000e^{0.5} \\approx 4946.16$.\nContinuous gives a little more, but not hugely more.'),
     ('Solving for time or rate', 'Isolate the exponential, then take $\\ln$ of both sides. To double at 6% continuously: $e^{0.06t} = 2$, so $t = \\frac{\\ln 2}{0.06} \\approx 11.55$ years. To find a rate: $e^{10r} = 1.8$ gives $r = \\frac{\\ln 1.8}{10} \\approx 0.0588$, about 5.88%.')],
    ['Using $r = 5$ instead of $0.05$.', 'Using $t$ as the exponent instead of $nt$.', 'Rounding in the middle of the calculation (keep all the digits until the end).'],
    'Compounded $n$ times: $A = P(1 + r/n)^{nt}$.\nContinuously: $A = Pe^{rt}$.\nSolve for $t$ or $r$: isolate, then $\\ln$.')


# ------------------------------------------------------------------ 3. the number e
def g_e(r, tier):
    if tier == 1:
        if kind_of(tier, [True, False], 'e1'):
            k = rnd(r, -6, 9, (0,))
            a = rnd(r, 2, 9)
            form = r.choice(['lnek', 'elna', 'lnroot', 'lninv', 'e2lna', 'ln1'])
            if form == 'lnek':
                ex, v, why = '\\ln\\left(e^{%d}\\right)' % k, sp.Integer(k), '$\\ln$ and $e^x$ undo each other: $\\ln(e^k) = k$.'
            elif form == 'elna':
                ex, v, why = 'e^{\\ln %d}' % a, sp.Integer(a), '$e^x$ and $\\ln$ undo each other: $e^{\\ln a} = a$.'
            elif form == 'lnroot':
                m = r.choice([2, 3, 4])
                ex, v, why = '\\ln\\sqrt[%d]{e}' % m if m > 2 else '\\ln\\sqrt{e}', R(1, m), 'Rewrite the root as a power: $\\sqrt%s{e} = e^{1/%d}$, and $\\ln(e^{1/%d}) = \\frac{1}{%d}$.' % ('' if m == 2 else '[%d]' % m, m, m, m)
            elif form == 'lninv':
                kk = abs(k)
                ex, v, why = '\\ln\\left(\\frac{1}{e^{%d}}\\right)' % kk, sp.Integer(-kk), '$\\frac{1}{e^{%d}} = e^{-%d}$, and $\\ln(e^{-%d}) = -%d$.' % (kk, kk, kk, kk)
            elif form == 'e2lna':
                m = r.choice([2, 3])
                a = rnd(r, 2, 5)
                ex, v, why = 'e^{%d\\ln %d}' % (m, a), sp.Integer(a ** m), 'Power rule first: $%d\\ln %d = \\ln(%d^{%d}) = \\ln %d$. Then $e^{\\ln %d} = %d$.' % (m, a, a, m, a ** m, a ** m, a ** m)
            else:
                ex, v, why = '\\ln 1 + \\ln e', sp.Integer(1), '$\\ln 1 = 0$ (because $e^0 = 1$) and $\\ln e = 1$ (because $e^1 = e$). Total: $1$.'
            assert sp.simplify(sp.sympify(v) - sp.nsimplify(v)) == 0
            q = 'Find the exact value of $%s$.' % ex
            return P(1, 'e-simp', q, NUM(v), why + ' So the value is $%s$.' % L(v))
        k = rnd(r, 1, 6) * r.choice([1, -1])
        form = r.choice(['kn', 'nk'])
        n = sp.Symbol('n')
        if form == 'kn':
            expr = (1 + sp.Integer(k) / n) ** n
            tex = '\\left(1 %s \\frac{%d}{n}\\right)^{n}' % ('+' if k > 0 else '-', abs(k))
        else:
            expr = (1 + 1 / n) ** (abs(k) * n)
            k = abs(k)
            tex = '\\left(1 + \\frac{1}{n}\\right)^{%dn}' % k
        v = sp.limit(expr, n, sp.oo)
        assert v == sp.exp(k)
        q = 'Find $\\displaystyle\\lim_{n \\to \\infty} %s$. (Give the exact value; you can type e^%d.)' % (tex, k) if k > 0 else 'Find $\\displaystyle\\lim_{n \\to \\infty} %s$. (Give the exact value; you can type e^(%d).)' % (tex, k)
        sol = ('The key limit is $\\displaystyle\\lim_{n \\to \\infty}\\left(1 + \\frac{k}{n}\\right)^{n} = e^{k}$. Here $k = %d$, so the limit is $e^{%d} \\approx %s$.' % (k, k, num_str(float(v), 4)) if form == 'kn' else
               'Rewrite: $\\left(1 + \\frac1n\\right)^{%dn} = \\left[\\left(1 + \\frac1n\\right)^{n}\\right]^{%d}$. The inside approaches $e$, so the limit is $e^{%d} \\approx %s$.' % (k, k, k, num_str(float(v), 4)))
        return P(1, 'e-limit', q, NUM(v), sol)
    if kind_of(tier, [True, False], 'e2'):
        n = sp.Symbol('n')
        a, b = rnd(r, 1, 5), rnd(r, 2, 4)
        form = r.choice(['abn', 'minus', 'cn'])
        if form == 'abn':
            expr = (1 + sp.Integer(a) / n) ** (b * n)
            tex = '\\left(1 + \\frac{%d}{n}\\right)^{%dn}' % (a, b)
            why = '$\\left(1 + \\frac{%d}{n}\\right)^{%dn} = \\left[\\left(1 + \\frac{%d}{n}\\right)^{n}\\right]^{%d}$, and the inside approaches $e^{%d}$. So the limit is $\\left(e^{%d}\\right)^{%d} = e^{%d}$.' % (a, b, a, b, a, a, b, a * b)
        elif form == 'minus':
            expr = (1 - sp.Integer(a) / n) ** (b * n)
            tex = '\\left(1 - \\frac{%d}{n}\\right)^{%dn}' % (a, b)
            why = 'Use $\\left(1 + \\frac{k}{n}\\right)^{n} \\to e^{k}$ with $k = -%d$, then raise to the power $%d$: $\\left(e^{-%d}\\right)^{%d} = e^{-%d}$.' % (a, b, a, b, a * b)
        else:
            expr = (1 + 1 / (b * n)) ** n
            tex = '\\left(1 + \\frac{1}{%dn}\\right)^{n}' % b
            why = 'Let $m = %dn$. Then $n = \\frac{m}{%d}$ and $\\left(1 + \\frac{1}{m}\\right)^{m/%d} = \\left[\\left(1 + \\frac1m\\right)^{m}\\right]^{1/%d} \\to e^{1/%d}$.' % (b, b, b, b, b)
        v = sp.limit(expr, n, sp.oo)
        q = 'Find $\\displaystyle\\lim_{n \\to \\infty} %s$ exactly. (You can type something like e^(2/3).)' % tex
        return P(2, 'e-limit2', q, NUM(v, show='$%s \\approx %s$' % (L(v), num_str(float(v), 4))), why)
    a, b, c = rnd(r, 2, 5), rnd(r, 2, 6), rnd(r, 1, 3)
    form = r.choice(['sum', 'quot', 'mix'])
    if form == 'sum':
        tex = 'e^{%d\\ln %d + \\ln %d}' % (c + 1, a, b)
        v = sp.Integer(a ** (c + 1) * b)
        why = 'Combine the exponent into one log: $%d\\ln %d + \\ln %d = \\ln(%d^{%d}) + \\ln %d = \\ln(%d \\cdot %d) = \\ln %d$. Then $e^{\\ln %d} = %d$.' % (c + 1, a, b, a, c + 1, b, a ** (c + 1), b, v, v, v)
    elif form == 'quot':
        tex = '\\ln\\left(\\frac{e^{%d}\\cdot e^{%d}}{e^{%d}}\\right)' % (a, b, c)
        v = sp.Integer(a + b - c)
        why = 'Simplify the inside with exponent rules: $\\frac{e^{%d}e^{%d}}{e^{%d}} = e^{%d + %d - %d} = e^{%d}$. Then $\\ln(e^{%d}) = %d$.' % (a, b, c, a, b, c, v, v, v)
    else:
        tex = 'e^{-\\ln %d} + \\ln\\left(e^{%d}\\right)' % (a, b)
        v = R(1, a) + b
        why = '$e^{-\\ln %d} = e^{\\ln(1/%d)} = \\frac{1}{%d}$ and $\\ln(e^{%d}) = %d$. Total: $%s$.' % (a, a, a, b, b, L(v))
    q = 'Find the exact value of $%s$.' % tex
    return P(2, 'e-rules', q, NUM(v), why)


L_E = lesson(
    'The number $e \\approx 2.71828$ shows up whenever growth happens continuously. It\'s the base of the natural logarithm $\\ln$, so $e^x$ and $\\ln x$ undo each other.',
    [('Where e comes from', 'Put 1 dollar in an account paying 100% a year, compounded $n$ times: you end with $\\left(1 + \\frac1n\\right)^n$.\n| $n$ | $\\left(1 + \\frac1n\\right)^n$ |\n|---|---|\n| $1$ | $2$ |\n| $12$ | $2.613$ |\n| $365$ | $2.7146$ |\n| $1{,}000{,}000$ | $2.71828$ |\nThe values level off at $e$: $$\\lim_{n \\to \\infty}\\left(1 + \\frac1n\\right)^{n} = e, \\qquad \\lim_{n \\to \\infty}\\left(1 + \\frac{k}{n}\\right)^{n} = e^{k}$$'),
     ('e and ln undo each other', '$\\ln x$ means $\\log_e x$. So $$\\ln(e^x) = x \\qquad e^{\\ln x} = x \\; (x > 0)$$ Also $\\ln 1 = 0$ and $\\ln e = 1$.\nExamples: $\\ln(e^5) = 5$, $e^{\\ln 7} = 7$, $\\ln\\sqrt{e} = \\ln e^{1/2} = \\frac12$.'),
     ('Worked example', 'Simplify $e^{2\\ln 3 + \\ln 4}$. Combine the exponent: $2\\ln 3 + \\ln 4 = \\ln 9 + \\ln 4 = \\ln 36$. So $e^{\\ln 36} = 36$.'),
     ('Limit tricks', 'Rearrange so you see $\\left(1 + \\frac{k}{n}\\right)^n$: $$\\left(1 + \\frac{2}{n}\\right)^{3n} = \\left[\\left(1 + \\frac{2}{n}\\right)^{n}\\right]^{3} \\to (e^2)^3 = e^6$$')],
    ['Thinking $\\left(1 + \\frac1n\\right)^n \\to 1$ because $1 + \\frac1n \\to 1$. The exponent grows too, and the limit is $e$.', 'Writing $e^{\\ln 3 + \\ln 4} = 3 + 4$. It\'s $3 \\cdot 4$.', 'Forgetting that $\\ln$ is base $e$, not base 10.'],
    '$e \\approx 2.718$.\n$\\ln(e^x) = x$, $e^{\\ln x} = x$.\n$(1 + k/n)^n \\to e^k$.')


# ------------------------------------------------------------------ 4. graph exponential functions
def g_gexp(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['asym', 'yint', 'gd'], 'gx1')
        if kind in ('asym', 'yint'):
            a = r.choice([1, 2, 3, -1, -2, 4])
            b = sp.nsimplify(r.choice([2, 3, 4, 5, R(1, 2), R(1, 3)]))
            h = rnd(r, -3, 3)
            k = rnd(r, -6, 6)
            f = a * b ** (x - h) + k
            tex = '%s%s^{%s} %s' % ('' if a == 1 else '-' if a == -1 else L(a) + ('\\cdot ' if b.is_Integer else ''), '\\left(%s\\right)' % L(b) if not b.is_Integer else L(b), lin(h) if h else 'x', ('+ %d' % k if k > 0 else '- %d' % -k) if k else '')
            if kind == 'asym':
                q = 'Find the horizontal asymptote of $y = %s$. Enter the number $c$ in $y = c$.' % tex.strip()
                sol = 'The basic graph $y = %s^x$ has asymptote $y = 0$, because $%s^x$ gets closer and closer to $0$ on one side. Stretching, flipping and horizontal shifts don\'t move that line. Only the vertical shift does: %s. So the asymptote is $y = %d$.' % (
                    L(b) if b.is_Integer else '\\left(%s\\right)' % L(b), L(b) if b.is_Integer else '\\left(%s\\right)' % L(b), 'here it\'s $%s$' % (('+ %d' % k) if k > 0 else ('- %d' % -k)) if k else 'there isn\'t one here', k)
                return P(1, 'gx-asym', q, NUM(k), sol)
            v = f.subs(x, 0)
            q = 'Find the $y$-intercept of $y = %s$.' % tex.strip()
            sol = 'Plug in $x = 0$: $$y = %s%s^{%s} %s = %s$$' % ('' if a == 1 else '-' if a == -1 else L(a) + ('\\cdot ' if b.is_Integer else ''), L(b) if b.is_Integer else '\\left(%s\\right)' % L(b), L(-h), ('+ %d' % k if k > 0 else '- %d' % -k) if k else '', L(v))
            return P(1, 'gx-yint', q, NUM(v), sol)
        b = r.choice([2, 3, 5, R(1, 2), R(1, 4), R(2, 3), R(3, 2), sp.Float(0.8), sp.Float(1.25)])
        neg = r.random() < 0.35
        a = rnd(r, 1, 6)
        tex = '%d\\left(%s\\right)^{%sx}' % (a, L(b) if not isinstance(b, sp.Float) else num_str(float(b), 2), '-' if neg else '')
        grow = (float(b) > 1) != neg
        q = 'Does $y = %s$ show exponential growth or exponential decay?' % tex
        sol = 'Look at the effective base. %s So it\'s %s: the graph %s as $x$ increases.' % (
            ('$b^{-x} = \\left(\\frac1b\\right)^{x}$, so the base is really $%s$, which is %s than 1.' % (L(1 / sp.nsimplify(b)) if not isinstance(b, sp.Float) else num_str(1 / float(b), 2), 'bigger' if grow else 'smaller')) if neg else
            'The base $%s$ is %s than 1.' % (L(b) if not isinstance(b, sp.Float) else num_str(float(b), 2), 'bigger' if grow else 'smaller'), 'growth' if grow else 'decay', 'rises' if grow else 'falls')
        return P(1, 'gx-gd', q, CHOICE(['Growth', 'Decay'], 0 if grow else 1), sol)
    kind = kind_of(tier, ['range', 'fit', 'fit'], 'gx2')
    if kind == 'range':
        a = r.choice([2, 3, -1, -2, 5, -4])
        b = sp.nsimplify(r.choice([2, 3, R(1, 2), 4]))
        k = rnd(r, -6, 6)
        h = rnd(r, -3, 3)
        tex = '%s\\left(%s\\right)^{%s} %s' % ('' if a == 1 else '-' if a == -1 else L(a), L(b), lin(h) if h else 'x', ('+ %d' % k if k > 0 else '- %d' % -k) if k else '')
        ans = INTERVAL(k, None, False, False) if a > 0 else INTERVAL(None, k, False, False)
        q = 'Find the range of $y = %s$ in interval notation.' % tex.strip()
        sol = '$\\left(%s\\right)^{%s}$ takes every positive value (never $0$, never negative). Multiplying by $%s$ makes the outputs %s. Then %s moves everything %s. So the outputs are all numbers %s $%d$: %s. (The asymptote $y = %d$ itself is never reached.)' % (
            L(b), lin(h) if h else 'x', L(a), 'all positive' if a > 0 else 'all negative', ('adding $%d$' % k) if k >= 0 else ('subtracting $%d$' % -k), 'up' if k >= 0 else 'down', 'above' if a > 0 else 'below', k, ans['show'], k)
        return P(2, 'gx-range', q, ans, sol)
    shifted = r.random() < 0.5
    a = r.choice([1, 2, 3, 4]) * (1 if r.random() < 0.8 else -1)
    b = sp.nsimplify(r.choice([2, 3, R(1, 2), R(1, 3), R(3, 2)]))
    k = rnd(r, -3, 3, (0,)) if shifted else 0
    f = a * b ** x + k
    pts = [(0, f.subs(x, 0)), (1, f.subs(x, 1)), (2, f.subs(x, 2))]
    use = [p for p in pts if p[1].is_Integer and abs(p[1]) <= 9]
    if len(use) < 2:
        return None
    (x1, y1), (x2, y2) = use[0], use[1]
    lo, hi = min(-1, k - 1, *[int(p[1]) - 1 for p in use]), max(1, k + 1, *[int(p[1]) + 1 for p in use])
    yr = (min(lo, -2), max(hi, 2))
    xs = (-4, 4)
    g = GRAPH(xs, yr, curves=[(f, xs[0], xs[1])], dots=[(x1, y1), (x2, y2)], hlines=[k] if shifted else [], labels=[(x1 + 0.2, float(y1) + 0.4, '(%d, %d)' % (x1, y1)), (x2 + 0.2, float(y2) + 0.4, '(%d, %d)' % (x2, y2))], grid=1, ticks=1 if yr[1] - yr[0] <= 12 else 2, alt='exponential graph through two marked points', samples=200)
    if shifted:
        q = 'The graph of $y = a\\cdot b^{x} + k$ is shown. Its horizontal asymptote (dashed) is $y = %d$, and it passes through the marked points. Find $b$.' % k + g
        sol = 'The asymptote gives $k = %d$. Now use the points in $y = a\\cdot b^{x} %s$:\n- $(%d, %d)$: $%d = a\\cdot b^{%d} %s$, so $a b^{%d} = %d$.\n- $(%d, %d)$: $%d = a\\cdot b^{%d} %s$, so $a b^{%d} = %d$.\nDivide the second by the first: $b^{%d} = \\frac{%d}{%d}$, so $b = %s$.' % (
            k, ('+ %d' % k) if k > 0 else ('- %d' % -k), x1, y1, y1, x1, ('+ %d' % k) if k > 0 else ('- %d' % -k), x1, y1 - k, x2, y2, y2, x2, ('+ %d' % k) if k > 0 else ('- %d' % -k), x2, y2 - k, x2 - x1, y2 - k, y1 - k, L(b))
    else:
        q = 'The graph of $y = a\\cdot b^{x}$ passes through the marked points. Find $b$.' + g
        sol = 'Plug in both points:\n- $(%d, %d)$: $a b^{%d} = %d$.\n- $(%d, %d)$: $a b^{%d} = %d$.\nDivide the second equation by the first; $a$ cancels: $b^{%d} = \\frac{%d}{%d}$, so $b = %s$ (and $a = %s$).' % (
            x1, y1, x1, y1, x2, y2, x2, y2, x2 - x1, y2, y1, L(b), L(a))
    sol = sol.replace('a b^{0}', 'a').replace('a\\cdot b^{0}', 'a').replace('a b^{1}', 'a b').replace('a\\cdot b^{1}', 'a\\cdot b').replace('b^{1} = ', 'b = ')
    if (y2 - k) * (y1 - k) <= 0:
        return None
    assert sp.nsimplify((sp.Integer(y2 - k) / (y1 - k))) == b ** (x2 - x1)
    return P(2, 'gx-fit', q, NUM(b), sol)


L_GEXP = lesson(
    'The graph of $y = b^x$ is a curve that hugs a horizontal line on one side and shoots off on the other. Knowing the parent shape and its key points lets you sketch any transformed version.',
    [('The parent graph', 'For $y = b^x$ with $b > 0$, $b \\ne 1$:\n- It passes through $(0, 1)$ and $(1, b)$.\n- Its horizontal asymptote is $y = 0$.\n- Domain: all reals. Range: $(0, \\infty)$.\n- $b > 1$: growth (rises left to right). $0 < b < 1$: decay (falls).\nNote $b^{-x} = \\left(\\frac1b\\right)^x$, so $2^{-x}$ is decay.' + GRAPH((-4, 4), (-1, 8), curves=[(2 ** x, -4, 3), ((R(1, 2)) ** x, -3, 4)], dots=[(0, 1), (1, 2), (-1, 2)], labels=[(1.3, 2.1, 'y = 2^x'), (-3.6, 6.6, 'y = (1/2)^x')], alt='y = 2^x rising and y = (1/2)^x falling, both through (0, 1)')),
     ('Transformations', 'For $y = a\\cdot b^{x - h} + k$:\n- $k$ moves the asymptote to $y = k$.\n- $h$ shifts the graph right $h$.\n- $a$ stretches; a negative $a$ flips it below the asymptote.\nRange: $(k, \\infty)$ if $a > 0$, $(-\\infty, k)$ if $a < 0$.'),
     ('Worked example', '$y = -2\\cdot 3^{x} + 4$. Asymptote $y = 4$. Since $a < 0$ the graph lies below it, so the range is $(-\\infty, 4)$. $y$-intercept: $-2 \\cdot 1 + 4 = 2$.'),
     ('Finding b from points', 'If $y = ab^x$ passes through $(0, 3)$ and $(2, 12)$: $a = 3$, and $3b^2 = 12$, so $b = 2$. In general, divide the two equations so $a$ cancels.')],
    ['Thinking the asymptote is always $y = 0$. It moves with vertical shifts.', 'Calling $3^{-x}$ growth.', 'Writing the range as $[k, \\infty)$; the asymptote value is never reached.'],
    '$y = b^x$: through $(0, 1)$, asymptote $y = 0$.\n$b > 1$ grows, $0 < b < 1$ decays.\n$+k$ moves the asymptote to $y = k$.')


# ------------------------------------------------------------------ 5. logarithms as inverses
def g_loginv(r, tier):
    if tier == 1:
        if kind_of(tier, [True, False], 'li1'):
            b = r.choice([2, 3, 4, 5, 10, 8, 9, 25, 16])
            k = r.choice([-3, -2, -1, 0, 1, 2, 3, 4, R(1, 2), R(-1, 2), R(3, 2)])
            if not (k.is_Integer if isinstance(k, sp.Basic) else True):
                if not sp.sqrt(b).is_Integer:
                    return None
            k = sp.nsimplify(k)
            arg = sp.Integer(b) ** k
            if arg > 10 ** 5 or (arg.q > 1000):
                return None
            v = sp.simplify(sp.log(arg, b))
            assert v == k
            q = 'Evaluate $%s %s$.' % (logb(b), L(arg) if arg.is_Integer else '\\left(%s\\right)' % L(arg))
            sol = '$%s %s$ asks: "$%d$ to what power gives $%s$?" Since $%d^{%s} = %s$, the answer is $%s$.' % (logb(b), L(arg), b, L(arg), b, L(k), L(arg), L(k))
            if k == 0:
                sol += ' (Any base to the $0$ power is $1$.)'
            return P(1, 'li-eval', q, NUM(v), sol)
        b = r.choice([2, 3, 4, 5, 6, 7, 10])
        k = rnd(r, -3, 5)
        y = sp.Integer(b) ** k
        opts = ['$%d^{%d} = %s$' % (b, k, L(y)), '$%d^{%d} = %d$' % (k, b, k ** b) if True else '', '$%s^{%d} = %d$' % (L(y), k, b), '$%d^{%s} = %d$' % (b, L(y), k)]
        opts[1] = '$%s^{%d} = %s$' % ('(%d)' % k if k < 0 else str(k), b, L(y))
        if len(set(opts)) < 4:
            return None
        order = list(range(4)); r.shuffle(order)
        q = 'Which exponential equation is equivalent to $%s %s = %d$?' % (logb(b), L(y) if y.is_Integer else '\\left(%s\\right)' % L(y), k)
        sol = '$\\log_b y = k$ means exactly $b^k = y$: the base stays the base, the log\'s answer becomes the exponent. So $%s %s = %d$ means $%d^{%d} = %s$.' % (logb(b), L(y), k, b, k, L(y))
        return P(1, 'li-convert', q, CHOICE([opts[i] for i in order], order.index(0)), sol)
    kind = kind_of(tier, ['solve', 'inv', 'nest', 'solve'], 'li2')
    if kind == 'solve':
        if r.random() < 0.5:
            b = r.choice([2, 3, 4, 5, 9, 16, 27])
            k = r.choice([2, 3, -1, -2, R(1, 2), R(3, 2), R(2, 3)])
            v = sp.Integer(b) ** k
            if not v.is_Rational:
                return None
            q = 'Solve for $x$: $%s x = %s$.' % (logb(b), L(k))
            sol = 'Rewrite in exponential form: $x = %d^{%s}$. %s$x = %s$.' % (b, L(k), '' if sp.nsimplify(k).is_Integer else 'A fractional exponent is a root: ', L(v))
            return P(2, 'li-solve', q, NUM(v), sol)
        base = r.choice([2, 3, 4, 5])
        k = r.choice([2, 3, 4, R(1, 2), R(3, 2)])
        y = sp.Integer(base) ** (k if sp.nsimplify(k).is_Integer else 2 * k) if False else None
        bb = base ** 2 if not sp.nsimplify(k).is_Integer else base
        y = sp.Integer(bb) ** sp.nsimplify(k)
        if not y.is_Integer:
            return None
        q = 'Solve for $x$: $\\log_{x} %s = %s$ (with $x > 0$).' % (L(y), L(k))
        sol = 'Exponential form: $x^{%s} = %s$. Raise both sides to the power $%s$: $$x = %s^{%s} = %d$$' % (L(k), L(y), L(1 / sp.nsimplify(k)), L(y), L(1 / sp.nsimplify(k)), bb)
        assert sp.nsimplify(sp.Integer(bb) ** sp.nsimplify(k) - y) == 0
        return P(2, 'li-solve', q, NUM(bb), sol)
    if kind == 'inv':
        b = r.choice([2, 3, 4, 5, 10])
        c = rnd(r, -6, 6, (0,))
        k = rnd(r, 0, 3) if r.random() < 0.25 else rnd(r, 1, 3)
        v = b ** k + c
        q = 'Let $f(x) = %d^{x} %s$. Find $f^{-1}(%d)$.' % (b, ('+ %d' % c) if c > 0 else ('- %d' % -c), v)
        sol = '$f^{-1}(%d)$ is the input that makes $f$ output $%d$. Solve $%d^{x} %s = %d$: $$%d^{x} = %d \\quad\\Rightarrow\\quad x = %s %d = %d$$ (In general, $f^{-1}(x) = %s(x %s)$.)' % (
            v, v, b, ('+ %d' % c) if c > 0 else ('- %d' % -c), v, b, b ** k, logb(b), b ** k, k, logb(b), ('- %d' % c) if c > 0 else ('+ %d' % -c))
        return P(2, 'li-inv', q, NUM(k), sol)
    b = r.choice([2, 3])
    m = r.choice([2, 3])
    inner = b ** (b ** m) if b ** (b ** m) < 10 ** 6 else None
    form = r.choice(['nest', 'power'])
    if form == 'nest':
        c = r.choice([2, 3])
        n_ = c ** m
        tex = '\\log_{%d}\\left(\\log_{%d} %d\\right)' % (c, b, b ** n_) if b ** n_ < 10 ** 6 else None
        if tex is None:
            return None
        v = m
        sol = 'Work from the inside out. $\\log_{%d} %d = %d$ because $%d^{%d} = %d$. Then $\\log_{%d} %d = %d$ because $%d^{%d} = %d$.' % (b, b ** n_, n_, b, n_, b ** n_, c, n_, m, c, m, n_)
    else:
        a_ = rnd(r, 2, 9)
        k = rnd(r, 2, 4)
        tex = '%d^{\\log_{%d} %d} + \\log_{%d}\\left(%d^{%d}\\right)' % (b, b, a_, b, b, k)
        v = a_ + k
        sol = '$b^{\\log_b a} = a$ and $\\log_b(b^k) = k$ because the two operations undo each other. So $%d + %d = %d$.' % (a_, k, v)
    q = 'Evaluate $%s$.' % tex
    return P(2, 'li-nest', q, NUM(v), sol)


L_LOGINV = lesson(
    'A logarithm answers the question "what exponent?" $\\log_b y$ is the power you raise $b$ to in order to get $y$. That makes $\\log_b x$ the inverse of $b^x$.',
    [('The definition', '$$\\log_b y = k \\quad\\text{means}\\quad b^k = y$$ ($b > 0$, $b \\ne 1$, $y > 0$.) Read $\\log_2 8$ as "2 to what power is 8?" Answer: $3$.\nSpecial logs: $\\log x$ means $\\log_{10} x$, and $\\ln x$ means $\\log_e x$.'),
     ('Evaluating', '- $\\log_3 81 = 4$ since $3^4 = 81$.\n- $\\log_5 \\frac{1}{25} = -2$ since $5^{-2} = \\frac{1}{25}$.\n- $\\log_9 3 = \\frac12$ since $9^{1/2} = 3$.\n- $\\log_b 1 = 0$ and $\\log_b b = 1$ for any base.'),
     ('Inverse functions', 'Because they undo each other: $$\\log_b(b^x) = x \\qquad b^{\\log_b x} = x$$ So the inverse of $f(x) = 2^x - 3$ is found by solving $y = 2^x - 3$ for $x$: $x = \\log_2(y + 3)$, so $f^{-1}(x) = \\log_2(x + 3)$.'),
     ('Worked example', 'Solve $\\log_4 x = \\frac32$. Exponential form: $x = 4^{3/2} = (\\sqrt4)^3 = 8$.')],
    ['Flipping base and answer: $\\log_2 8 = 3$ means $2^3 = 8$, not $3^2 = 8$.', 'Thinking $\\log_b$ of a fraction must be a fraction. $\\log_2 \\frac18 = -3$.', 'Trying to take the log of $0$ or a negative number.'],
    '$\\log_b y = k \\iff b^k = y$.\n$\\log_b(b^x) = x$, $b^{\\log_b x} = x$.\n$\\log_b 1 = 0$, $\\log_b b = 1$.')


# ------------------------------------------------------------------ 6. properties of logarithms
def g_props(r, tier):
    if tier == 1:
        if kind_of(tier, [True, True, False], 'pl1'):
            b = r.choice([2, 3, 6, 10, 4, 5])
            k = r.choice([1, 2, 3])
            target = b ** k
            form = r.choice(['sum', 'diff', 'power'])
            if form == 'sum':
                divs = [d for d in sp.divisors(target) if 1 < d < target and not sp.log(d, b).is_Rational]
                if not divs:
                    return None
                m = r.choice(divs)
                n_ = target // m
                tex = '%s %d + %s %d' % (logb(b), m, logb(b), n_)
                why = 'Product rule: $\\log_b M + \\log_b N = \\log_b(MN)$. So this is $%s(%d \\cdot %d) = %s %d = %d$.' % (logb(b), m, n_, logb(b), target, k)
            elif form == 'diff':
                n_ = r.choice([2, 3, 5, 7])
                if n_ == b:
                    return None
                m = target * n_
                tex = '%s %d - %s %d' % (logb(b), m, logb(b), n_)
                why = 'Quotient rule: $\\log_b M - \\log_b N = \\log_b\\frac{M}{N}$. So this is $%s\\frac{%d}{%d} = %s %d = %d$.' % (logb(b), m, n_, logb(b), target, k)
            else:
                c = r.choice([2, 3])
                rt = sp.Integer(b) ** R(k, c)
                if not rt.is_Integer:
                    return None
                tex = '%d %s %d' % (c, logb(b), rt)
                why = 'Power rule: $c\\log_b M = \\log_b(M^c)$. So this is $%s(%d^{%d}) = %s %d = %d$.' % (logb(b), rt, c, logb(b), target, k)
            q = 'Evaluate $%s$ without a calculator.' % tex
            assert sp.simplify(sp.log(target, b) - k) == 0
            return P(1, 'pl-eval', q, NUM(k), why)
        p, s = rnd(r, 2, 5), rnd(r, 2, 4)
        top_y = r.random() < 0.5
        if top_y:
            tex = '\\log\\left(\\frac{x^{%d}y}{z^{%d}}\\right)' % (p, s)
            right = '$%d\\log x + \\log y - %d\\log z$' % (p, s)
            wrong = ['$%d\\log x \\cdot \\log y - %d\\log z$' % (p, s), '$\\log(%dx) + \\log y - \\log(%dz)$' % (p, s), '$%d\\log x + \\log y + %d\\log z$' % (p, s)]
        else:
            tex = '\\log\\left(\\frac{x^{%d}}{y\\,z^{%d}}\\right)' % (p, s)
            right = '$%d\\log x - \\log y - %d\\log z$' % (p, s)
            wrong = ['$%d\\log x - \\log y + %d\\log z$' % (p, s), '$\\frac{%d\\log x}{\\log y + %d\\log z}$' % (p, s), '$(\\log x)^{%d} - \\log y - (\\log z)^{%d}$' % (p, s)]
        opts = [right] + wrong
        order = list(range(4)); r.shuffle(order)
        q = 'Which is the expanded form of $%s$?' % tex
        sol = 'Quotient rule first (top minus bottom), then the product rule, then the power rule brings exponents down in front:\n%s' % (
            '$$\\log(x^{%d}y) - \\log(z^{%d}) = %d\\log x + \\log y - %d\\log z$$' % (p, s, p, s) if top_y else '$$\\log(x^{%d}) - \\log(y z^{%d}) = %d\\log x - (\\log y + %d\\log z) = %d\\log x - \\log y - %d\\log z$$' % (p, s, p, s, p, s))
        return P(1, 'pl-expand', q, CHOICE([opts[i] for i in order], order.index(0)), sol)
    if kind_of(tier, [True, False], 'pl2'):
        i, j = rnd(r, -3, 4), rnd(r, -2, 3)
        if i == 0 and j == 0:
            return None
        N = sp.Integer(2) ** i * sp.Integer(3) ** j
        if N == 1 or N in (2, 3):
            return None
        tN = L(N)
        right = '$%s$' % L(i * sp.Symbol('A') + j * sp.Symbol('B'))
        cand = [right, '$%s$' % L(j * sp.Symbol('A') + i * sp.Symbol('B')), '$%s$' % L((i + 1) * sp.Symbol('A') + j * sp.Symbol('B')), '$%s$' % L(sp.Symbol('A') ** i * sp.Symbol('B') ** j) if i > 0 and j > 0 else '$%s$' % L(i * sp.Symbol('A') - j * sp.Symbol('B'))]
        if len(set(cand)) < 4:
            return None
        order = list(range(4)); r.shuffle(order)
        q = 'Let $\\log_b 2 = A$ and $\\log_b 3 = B$. Which expression equals $\\log_b %s$?' % (tN if N.is_Integer else '\\left(%s\\right)' % tN)
        sol = 'Factor the number into 2s and 3s: $%s = 2^{%d}\\cdot 3^{%d}$. Then $$\\log_b %s = %s = %s$$' % (tN, i, j, tN if N.is_Integer else '\\left(%s\\right)' % tN, ' + '.join('%s\\log_b %d' % (co(e_), bb) for e_, bb in ((i, 2), (j, 3)) if e_ != 0), right.strip('$'))
        sol = sol.replace('+ -', '- ')
        return P(2, 'pl-letters', q, CHOICE([cand[k] for k in order], order.index(0)), sol)
    p, s = rnd(r, 2, 4), rnd(r, 2, 4)
    c = r.choice([2, 3])
    tex = '%d\\ln x - %d\\ln y + \\frac{1}{%d}\\ln z' % (p, s, c)
    rt = '\\sqrt{z}' if c == 2 else '\\sqrt[3]{z}'
    right = '$\\ln\\left(\\frac{x^{%d}%s}{y^{%d}}\\right)$' % (p, rt, s)
    wrong = ['$\\ln\\left(\\frac{x^{%d}}{y^{%d}}\\right) + \\frac{z}{%d}$' % (p, s, c), '$\\ln\\left(\\frac{%dx \\cdot z^{%d}}{%dy}\\right)$' % (p, c, s), '$\\ln\\left(x^{%d} - y^{%d} + %s\\right)$' % (p, s, rt)]
    opts = [right] + wrong
    order = list(range(4)); r.shuffle(order)
    q = 'Write $%s$ as a single logarithm.' % tex
    sol = 'Power rule first: move each coefficient up as an exponent: $\\ln x^{%d} - \\ln y^{%d} + \\ln z^{1/%d}$. Then the plus terms multiply on top and the minus term goes on the bottom: %s. (And $z^{1/%d} = %s$.)' % (p, s, c, right, c, rt)
    return P(2, 'pl-condense', q, CHOICE([opts[k] for k in order], order.index(0)), sol)


L_PROPS = lesson(
    'Logs turn multiplication into addition. That\'s the whole reason they were invented, and it gives three rules you\'ll use constantly.',
    [('The three rules', 'For $M, N > 0$:\n- **Product:** $\\log_b(MN) = \\log_b M + \\log_b N$\n- **Quotient:** $\\log_b\\left(\\frac{M}{N}\\right) = \\log_b M - \\log_b N$\n- **Power:** $\\log_b(M^p) = p\\log_b M$\nThey come straight from exponent rules: $b^m b^n = b^{m + n}$, so the exponents (the logs) add.'),
     ('Expanding', '$$\\ln\\left(\\frac{x^3\\sqrt{y}}{z^2}\\right) = 3\\ln x + \\tfrac12\\ln y - 2\\ln z$$ Top pieces get $+$, bottom pieces get $-$, exponents come down in front.'),
     ('Condensing', 'Go backwards: coefficients become exponents first, then $+$ means multiply and $-$ means divide. $$2\\log x - \\log y + \\log 5 = \\log\\left(\\frac{5x^2}{y}\\right)$$'),
     ('Worked example', 'Evaluate $\\log_6 4 + \\log_6 9$ with no calculator. Product rule: $\\log_6 36 = 2$.\nAnd if $\\log_b 2 = A$ and $\\log_b 3 = B$, then $\\log_b 18 = \\log_b(2 \\cdot 3^2) = A + 2B$.')],
    ['Writing $\\log(M + N) = \\log M + \\log N$. There is no rule for the log of a sum.', 'Writing $\\frac{\\log M}{\\log N}$ for $\\log\\frac{M}{N}$.', 'Bringing an exponent down when it applies to only part of the argument: $\\log(3x^2) = \\log 3 + 2\\log x$, not $2\\log(3x)$.'],
    'Product $\\to$ sum. Quotient $\\to$ difference. Power $\\to$ multiply.\nNo rule for $\\log(M + N)$.\nCondense: exponents first, then combine.')


# ------------------------------------------------------------------ 7. change of base
def g_cob(r, tier):
    if tier == 1:
        if kind_of(tier, [True, False], 'cb1'):
            b = r.choice([2, 3, 5, 6, 7, 4, 8])
            N = rnd(r, 3, 200)
            if sp.log(N, b).is_Rational:
                return None
            v = ln(N) / ln(b)
            q = 'Use the change of base formula to find $%s %d$. Round to four decimal places.' % (logb(b), N)
            sol = 'Change of base: $\\log_b a = \\frac{\\ln a}{\\ln b}$ (or use $\\log$ base 10; the ratio is the same). $$%s %d = \\frac{\\ln %d}{\\ln %d} \\approx \\frac{%s}{%s} \\approx %s$$ Check: $%d^{%s} \\approx %d$. ' % (
                logb(b), N, N, b, num_str(float(ln(N)), 5), num_str(float(ln(b)), 5), num_str(float(v), 4), b, num_str(float(v), 4), N)
            return P(1, 'cb-dec', q, approx(v, 4, exact='\\frac{\\ln %d}{\\ln %d}' % (N, b)), sol)
        p = r.choice([2, 3, 5])
        m, n_ = r.sample([1, 2, 3, 4, 5], 2)
        if m == 1:
            m = 2
        if p ** max(m, n_) > 700:
            return None
        b, N = p ** m, p ** n_
        v = R(n_, m)
        assert sp.simplify(sp.log(N, b) - v) == 0
        q = 'Find the exact value of $%s %d$.' % (logb(b), N)
        sol = 'Both numbers are powers of $%d$: $%d = %d^{%d}$ and $%d = %d^{%d}$. Change to base $%d$: $$%s %d = \\frac{\\log_{%d} %d}{\\log_{%d} %d} = \\frac{%d}{%d}%s$$' % (
            p, b, p, m, N, p, n_, p, logb(b), N, p, N, p, b, n_, m, '' if v.q == m else ' = %s' % L(v))
        return P(1, 'cb-exact', q, NUM(v), sol)
    if kind_of(tier, [True, False], 'cb2'):
        a, b = r.sample([2, 3, 5, 7], 2)
        k = rnd(r, 2, 4)
        c = a ** k
        q = 'Evaluate $%s %d \\cdot %s %d$.' % (logb(a), b, logb(b), c)
        sol = 'Change both to natural logs: $$\\frac{\\ln %d}{\\ln %d} \\cdot \\frac{\\ln %d}{\\ln %d} = \\frac{\\ln %d}{\\ln %d} = %s %d$$ The $\\ln %d$ cancels. Since $%d = %d^{%d}$, the answer is $%d$.' % (b, a, c, b, c, a, logb(a), c, b, c, a, k, k)
        assert abs(float(ln(b) / ln(a) * ln(c) / ln(b)) - k) < 1e-12
        return P(2, 'cb-chain', q, NUM(k), sol)
    p, qq = r.sample([2, 3, 5, 7], 2)
    m, n_ = rnd(r, 2, 3), rnd(r, 1, 3)
    v = R(n_, m)
    q = 'Simplify $\\dfrac{%s %d}{%s %d}$ to an exact number.' % (logb(p ** m), qq ** n_, logb(p), qq)
    sol = 'Rewrite the top with natural logs: $$%s %d = \\frac{\\ln %d^{%d}}{\\ln %d^{%d}} = \\frac{%d\\ln %d}{%d\\ln %d} = \\frac{%d}{%d}\\cdot\\frac{\\ln %d}{\\ln %d} = \\frac{%d}{%d}%s %d$$ So the ratio is $%s$.' % (
        logb(p ** m), qq ** n_, qq, n_, p, m, n_, qq, m, p, n_, m, qq, p, n_, m, logb(p), qq, L(v))
    sol = sol.replace('^{1}', '').replace('\\frac{1}{1}', '').replace('1\\ln', '\\ln')
    assert abs(float((ln(qq ** n_) / ln(p ** m)) / (ln(qq) / ln(p))) - float(v)) < 1e-12
    return P(2, 'cb-ratio', q, NUM(v), sol)


L_COB = lesson(
    'Calculators usually only have $\\log$ (base 10) and $\\ln$ (base $e$). The change of base formula lets you compute a log in any base with those.',
    [('The formula', '$$\\log_b a = \\frac{\\ln a}{\\ln b} = \\frac{\\log a}{\\log b}$$ Any base works, as long as you use the same one on top and bottom.\nWhy: if $y = \\log_b a$, then $b^y = a$. Take $\\ln$ of both sides: $y\\ln b = \\ln a$, so $y = \\frac{\\ln a}{\\ln b}$.'),
     ('Worked example', '$\\log_3 50 = \\frac{\\ln 50}{\\ln 3} \\approx \\frac{3.91202}{1.09861} \\approx 3.5609$. Sanity check: $3^3 = 27$ and $3^4 = 81$, so the answer should be between 3 and 4. It is.'),
     ('Exact answers', 'When both numbers are powers of the same thing, switch to that base: $$\\log_8 32 = \\frac{\\log_2 32}{\\log_2 8} = \\frac{5}{3}$$'),
     ('Chains', 'Change of base makes products of logs telescope: $$\\log_2 5 \\cdot \\log_5 8 = \\frac{\\ln 5}{\\ln 2}\\cdot\\frac{\\ln 8}{\\ln 5} = \\frac{\\ln 8}{\\ln 2} = 3$$')],
    ['Flipping the fraction: it\'s $\\frac{\\ln(\\text{argument})}{\\ln(\\text{base})}$.', 'Writing $\\frac{\\ln a}{\\ln b} = \\ln\\frac{a}{b}$. Those are different.', 'Rounding $\\ln a$ and $\\ln b$ too early.'],
    '$\\log_b a = \\dfrac{\\ln a}{\\ln b}$.\nArgument on top, base on bottom.\nSame-base powers give exact fractions.')


# ------------------------------------------------------------------ 8. solve exponential equations
def g_sexp(r, tier):
    if tier == 1:
        if kind_of(tier, [True, False], 'se1'):
            p = r.choice([2, 3, 5])
            m1, m2 = r.choice([(1, 1), (2, 1), (1, 2), (2, 3), (3, 2), (1, 3)])
            if p ** max(m1, m2) > 30:
                return None
            a, c = rnd(r, 1, 3), rnd(r, -4, 4)
            k = rnd(r, -3, 5)
            # (p^m1)^(a x + c) = (p^m2)^k
            v = sp.solve(sp.Eq(m1 * (a * x + c), m2 * k), x)[0]
            lhs_b, rhs = p ** m1, sp.Integer(p ** m2) ** k
            if abs(rhs) > 10 ** 6 or (rhs.q > 1000):
                return None
            ex = dpoly(a * x + c)
            q = 'Solve for $x$: $%d^{%s} = %s$.' % (lhs_b, ex, L(rhs))
            conv = []
            if m1 > 1:
                conv.append('$%d = %d^{%d}$, so $%d^{%s} = %d^{%s}$' % (lhs_b, p, m1, lhs_b, dpoly(a * x + c), p, dpoly(m1 * (a * x + c))))
            conv.append('$%s = %d^{%d}$' % (L(rhs), p, m2 * k))
            sol = 'Write both sides as powers of $%d$: %s. So $$%d^{%s} = %d^{%d}$$ Same base, so the exponents are equal: $%s = %d$, giving $x = %s$.' % (
                p, ' and '.join(conv), p, dpoly(m1 * (a * x + c)), p, m2 * k, dpoly(m1 * (a * x + c)), m2 * k, L(v))
            assert sp.simplify(sp.Integer(lhs_b) ** (a * v + c) - rhs) == 0
            return P(1, 'se-common', q, NUM(v), sol)
        a = rnd(r, 1, 5)
        b = r.choice([2, 3, 5, 7, sp.E])
        c = a * rnd(r, 2, 30) + rnd(r, 1, 9)
        v = ln(sp.Rational(c, a)) / ln(b)
        bt = 'e' if b == sp.E else str(b)
        q = 'Solve $%s%s^{x} = %d$. Round to four decimal places.' % ('' if a == 1 else ('%d' % a if b == sp.E else '%d\\cdot ' % a), bt, c)
        sol = '%sTake $\\ln$ of both sides and bring the exponent down: $$%s$$' % (
            'Divide by $%d$ first: $%s^{x} = %s$. ' % (a, bt, L(sp.Rational(c, a))) if a != 1 else '',
            'x = \\ln\\left(%s\\right) \\approx %s' % (L(sp.Rational(c, a)), num_str(float(v), 4)) if b == sp.E else 'x\\ln %s = \\ln\\left(%s\\right) \\quad\\Rightarrow\\quad x = \\frac{\\ln\\left(%s\\right)}{\\ln %s} \\approx %s' % (bt, L(sp.Rational(c, a)), L(sp.Rational(c, a)), bt, num_str(float(v), 4)))
        return P(1, 'se-log', q, approx(v, 4), sol)
    kind = kind_of(tier, ['two', 'quad', 'quad'], 'se2')
    if kind == 'two':
        b1, b2 = r.sample([2, 3, 5, 7], 2)
        c = rnd(r, 1, 4) * r.choice([1, -1])
        v = c * ln(b2) / (ln(b1) - ln(b2))
        sv = sp.nsolve(b1 ** x - b2 ** (x + c), x, float(v))
        assert abs(float(sv) - float(v)) < 1e-8
        q = 'Solve $%d^{x} = %d^{%s}$. Round to four decimal places.' % (b1, b2, dpoly(x + c))
        sol = 'The bases don\'t match, so take $\\ln$ of both sides: $$x\\ln %d = (%s)\\ln %d$$ Distribute and collect the $x$ terms: $$x\\ln %d - x\\ln %d = %s\\ln %d$$ $$x = \\frac{%s\\ln %d}{\\ln %d - \\ln %d} \\approx %s$$' % (
            b1, dpoly(x + c), b2, b1, b2, co(c), b2, co(c), b2, b1, b2, num_str(float(v), 4))
        return P(2, 'se-two', q, approx(v, 4, exact='\\frac{%s\\ln %d}{\\ln %d - \\ln %d}' % (co(c), b2, b1, b2)), sol)
    m, n_ = r.sample([1, 2, 3, 4, 5, 6], 2)
    neg = r.random() < 0.4
    if neg:
        n_ = -n_
    s_, p_ = m + n_, m * n_
    eq = sp.exp(2 * x) - s_ * sp.exp(x) + p_
    sols = [v for v in sp.solve(eq, x) if v.is_real]
    good = [ln(v) for v in (m, n_) if v > 0]
    assert len(sols) == len(good) and all(any(abs(float(a - b)) < 1e-10 for b in good) for a in sols)
    big = max(good, key=lambda e: float(e))
    q = 'Solve $e^{2x} %s e^{x} %s = 0$. %s Round to four decimal places.' % (
        ('- %d' % s_) if s_ > 0 else ('+ %d' % -s_) if s_ < 0 else '', ('+ %d' % p_) if p_ > 0 else ('- %d' % -p_), 'If there are two solutions, enter the larger.')
    q = q.replace('- 1 e^{x}', '- e^{x}').replace('+ 1 e^{x}', '+ e^{x}')
    sol = 'This is a quadratic in disguise. Let $u = e^{x}$, so $e^{2x} = u^2$: $$%s = 0 \\quad\\Rightarrow\\quad (u - %d)(u %s) = 0$$ So $e^{x} = %d$ or $e^{x} = %d$.\n' % (dpoly([1, -s_, p_], 'u'), m, ('- %d' % n_) if n_ > 0 else ('+ %d' % -n_), m, n_)
    if neg:
        sol += '$e^{x}$ is always positive, so $e^{x} = %d$ is impossible. The only solution is $x = \\ln %d \\approx %s$.' % (n_, m, num_str(float(ln(m)), 4))
        if m == 1:
            sol = sol.replace('$x = \\ln 1 \\approx 0$', '$x = \\ln 1 = 0$')
    else:
        lv = lambda u: '\\ln %d' % u if u != 1 else '\\ln 1 = 0'
        sol += 'So $x = %s$ or $x = %s$. The larger is $\\ln %d \\approx %s$.' % (lv(min(m, n_)), lv(max(m, n_)), max(m, n_), num_str(float(big), 4))
    return P(2, 'se-quad', q, approx(big, 4, exact='\\ln %d' % max(m, n_)), sol)


L_SEXP = lesson(
    'An exponential equation has the variable in the exponent. There are two tools: match the bases if you can, and take a logarithm if you can\'t.',
    [('Tool 1: same base', 'If both sides can be written as powers of the same number, set the exponents equal. $$8^{x} = 32 \\;\\Rightarrow\\; (2^3)^x = 2^5 \\;\\Rightarrow\\; 3x = 5 \\;\\Rightarrow\\; x = \\tfrac53$$'),
     ('Tool 2: take a log', '1. Isolate the exponential: get $b^{(\\dots)}$ alone on one side.\n2. Take $\\ln$ of both sides.\n3. Use the power rule to bring the exponent down.\n4. Solve the ordinary equation.\nExample: $4\\cdot 3^x = 50 \\Rightarrow 3^x = 12.5 \\Rightarrow x\\ln 3 = \\ln 12.5 \\Rightarrow x = \\frac{\\ln 12.5}{\\ln 3} \\approx 2.2990$.'),
     ('Different bases on both sides', '$5^x = 2^{x + 1}$: take $\\ln$: $x\\ln 5 = (x + 1)\\ln 2$. Collect the $x$ terms: $x(\\ln 5 - \\ln 2) = \\ln 2$, so $x = \\frac{\\ln 2}{\\ln 5 - \\ln 2} \\approx 0.7565$.'),
     ('Quadratic type', '$e^{2x} - 7e^x + 12 = 0$: substitute $u = e^x$ to get $u^2 - 7u + 12 = 0$, so $u = 3$ or $4$, and $x = \\ln 3$ or $\\ln 4$. If a solution for $u$ is negative or zero, throw it out: $e^x$ is always positive.')],
    ['Taking the log before isolating: $\\ln(4\\cdot 3^x)$ is $\\ln 4 + x\\ln 3$, not $x\\ln 12$.', 'Dividing $\\frac{\\ln 12.5}{\\ln 3}$ as $\\ln\\frac{12.5}{3}$.', 'Keeping $e^x = -2$ as a solution.'],
    'Same base: set exponents equal.\nOtherwise: isolate, take $\\ln$, bring down the exponent.\n$e^{2x}$ terms: substitute $u = e^x$.')


# ------------------------------------------------------------------ 9. solve logarithmic equations
def g_slog(r, tier):
    if tier == 1:
        if kind_of(tier, [True, False], 'sl1'):
            b = r.choice([2, 3, 4, 5, 10])
            k = rnd(r, 1, 4) if b != 10 else rnd(r, 1, 3)
            a = rnd(r, 1, 4)
            c = rnd(r, -9, 9)
            v = sp.Rational(b ** k - c, a)
            q = 'Solve for $x$: $%s(%s) = %d$.' % ('\\log' if b == 10 else logb(b), dpoly(a * x + c), k)
            sol = 'Rewrite in exponential form: $%s = %d^{%d} = %d$. Then $%s = %d$, so $x = %s$. Check: the argument $%s$ is positive there (it equals $%d$), so it works.' % (
                dpoly(a * x + c), b, k, b ** k, dpoly(a * x), b ** k - c, L(v), dpoly(a * x + c), b ** k)
            sol = sol.replace('$x = %d$, so' % (b ** k - c), '$x = %d$, so')
            if a == 1:
                sol = 'Rewrite in exponential form: $%s = %d^{%d} = %d$, so $x = %s$. Check: the argument is $%d > 0$, so it works.' % (dpoly(a * x + c), b, k, b ** k, L(v), b ** k)
            return P(1, 'sl-basic', q, NUM(v), sol)
        k = rnd(r, 1, 4)
        a = rnd(r, 1, 4)
        c = rnd(r, -5, 5)
        v = (sp.exp(k) - c) / a
        q = 'Solve $\\ln(%s) = %d$. Give the exact answer or round to four decimal places.' % (dpoly(a * x + c), k)
        sol = '$\\ln$ is $\\log_e$, so in exponential form: $%s = e^{%d}$. Solve: $$x = %s \\approx %s$$' % (dpoly(a * x + c), k, L(v), num_str(float(v), 4))
        return P(1, 'sl-ln', q, approx(v, 4, exact=L(v)), sol)
    kind = kind_of(tier, ['sum', 'diff'], 'sl2')
    if kind == 'sum':
        b = r.choice([2, 3, 4, 5, 6, 10])
        for _ in range(40):
            v = rnd(r, 1, 12)
            d = rnd(r, -6, 6, (0,))
            prod = v * (v + d)
            if prod <= 0:
                continue
            k = sp.log(prod, b)
            if k.is_Integer and k > 0:
                break
        else:
            return None
        k = int(k)
        other = -v - d
        sols = sp.solve(sp.Eq(x * (x + d), b ** k), x)
        assert set(sols) == {v, other}
        valid = [s for s in sols if s > 0 and s + d > 0]
        assert valid == [v]
        bt = '\\log' if b == 10 else logb(b)
        q = 'Solve $%s x + %s(%s) = %d$.' % (bt, bt, dpoly(x + d), k)
        sol = 'Combine with the product rule: $%s\\big(x(%s)\\big) = %d$. Exponential form: $$x(%s) = %d^{%d} = %d$$ $$%s = 0 \\quad\\Rightarrow\\quad (%s)(%s) = 0$$ Candidates: $x = %d$ and $x = %d$. Check them in the **original** equation: you can only take logs of positive numbers. $x = %d$ makes %s, so it\'s extraneous. The solution is $x = %d$.' % (
            bt, dpoly(x + d), k, dpoly(x + d), b, k, b ** k, dpoly(sp.expand(x * (x + d) - b ** k)), lin(v), lin(other), v, other, other, ('$x$ negative' if other <= 0 else '$%s$ negative' % dpoly(x + d)) if other != 0 else '$x = 0$', v)
        return P(2, 'sl-sum', q, NUM(v), sol)
    b = r.choice([2, 3, 5, 10])
    k = 1 if b == 10 else rnd(r, 1, 2)
    B = b ** k
    p_ = rnd(r, -5, 9)
    q_ = rnd(r, -5, 9)
    v = sp.Rational(p_ + B * q_, B - 1)
    if v + p_ <= 0 or v - q_ <= 0 or v.q > 9:
        return None
    assert sp.simplify(sp.log(v + p_, b) - sp.log(v - q_, b) - k) == 0
    bt = '\\log' if b == 10 else logb(b)
    q = 'Solve $%s(%s) - %s(%s) = %d$.' % (bt, dpoly(x + p_), bt, dpoly(x - q_), k)
    sol = 'Quotient rule: $%s\\left(\\frac{%s}{%s}\\right) = %d$. Exponential form: $$\\frac{%s}{%s} = %d$$ Multiply: $%s = %d(%s)$, so $%s = %s$ and $x = %s$. Check: both $%s$ and $%s$ are positive there, so it works.' % (
        bt, dpoly(x + p_), dpoly(x - q_), k, dpoly(x + p_), dpoly(x - q_), B, dpoly(x + p_), B, dpoly(x - q_), dpoly(x + p_), dpoly(sp.expand(B * (x - q_))), L(v), dpoly(x + p_), dpoly(x - q_))
    return P(2, 'sl-diff', q, NUM(v), sol)


L_SLOG = lesson(
    'To solve an equation with logs in it, squeeze everything into a single log, then switch to exponential form. Then check: logs only accept positive inputs.',
    [('The method', '1. Use the log rules to combine everything into one log on one side: $\\log_b(\\text{stuff}) = k$.\n2. Rewrite as $\\text{stuff} = b^k$.\n3. Solve.\n4. **Check each answer in the original equation.** Any answer that makes a log\'s argument zero or negative is extraneous.'),
     ('Worked example', '$\\log_2 x + \\log_2(x - 2) = 3$.\n1. Product rule: $\\log_2\\big(x(x - 2)\\big) = 3$.\n2. Exponential form: $x(x - 2) = 8$.\n3. $x^2 - 2x - 8 = 0$, so $(x - 4)(x + 2) = 0$ and $x = 4$ or $x = -2$.\n4. $x = -2$ would need $\\log_2(-2)$, which doesn\'t exist. So $x = 4$ only.'),
     ('Log equals log', 'If $\\log_b M = \\log_b N$, then $M = N$. Example: $\\ln(3x - 1) = \\ln(x + 7)$ gives $3x - 1 = x + 7$, so $x = 4$ (and both arguments are positive there).'),
     ('Natural logs', '$\\ln(2x + 1) = 3$ means $2x + 1 = e^3$, so $x = \\frac{e^3 - 1}{2} \\approx 9.5428$.')],
    ['Skipping the check and keeping extraneous answers.', 'Writing $\\log_2 x + \\log_2(x - 2) = \\log_2(2x - 2)$. The product rule multiplies.', 'Converting $\\log_3(x) = 2$ to $x = 2^3$ instead of $3^2$.'],
    'Combine into one log.\n$\\log_b(\\text{stuff}) = k \\Rightarrow \\text{stuff} = b^k$.\nCheck every answer: arguments must be positive.')


# ------------------------------------------------------------------ 10. graph log functions
def g_glog(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['va', 'dom', 'xint'], 'gl1')
        b = r.choice([2, 3, 4, 10])
        h = rnd(r, -6, 6, (0,))
        k = rnd(r, -3, 3)
        bt = '\\log' if b == 10 else logb(b)
        tex = '%s(%s)%s' % (bt, lin(h), (' + %d' % k if k > 0 else ' - %d' % -k) if k else '')
        if kind == 'va':
            q = 'Find the vertical asymptote of $y = %s$. Enter the number $c$ in $x = c$.' % tex
            sol = 'The parent $y = %s x$ has vertical asymptote $x = 0$, where its input is $0$. Here the input is $%s$, which is $0$ at $x = %d$. (The vertical shift doesn\'t move a vertical line.) Asymptote: $x = %d$.' % (bt, lin(h), h, h)
            return P(1, 'gl-va', q, NUM(h), sol)
        if kind == 'dom':
            refl = r.random() < 0.4
            if refl:
                tex = '%s(%s)%s' % (bt, dpoly(h - x), (' + %d' % k if k > 0 else ' - %d' % -k) if k else '')
                ans = INTERVAL(None, h, False, False)
                sol = 'The input of a log must be positive: $%s > 0$, so $x < %d$. Domain: %s.' % (dpoly(h - x), h, ans['show'])
            else:
                ans = INTERVAL(h, None, False, False)
                sol = 'The input of a log must be positive: $%s > 0$, so $x > %d$. Domain: %s. (Notice the endpoint is left out: the graph only approaches the asymptote $x = %d$.)' % (lin(h), h, ans['show'], h)
            q = 'Find the domain of $y = %s$ in interval notation.' % tex
            return P(1, 'gl-dom', q, ans, sol)
        v = h + sp.Integer(b) ** (-k)
        q = 'Find the $x$-intercept of $y = %s$.' % tex
        sol = 'Set $y = 0$: $%s(%s) = %d$. Exponential form: $%s = %d^{%d} = %s$, so $x = %s$.' % (bt, lin(h), -k, lin(h), b, -k, L(sp.Integer(b) ** (-k)), L(v))
        if k == 0:
            sol = 'Set $y = 0$: $%s(%s) = 0$. Exponential form: $%s = %d^{0} = 1$, so $x = %s$.' % (bt, lin(h), lin(h), b, L(v))
        return P(1, 'gl-xint', q, NUM(v), sol)
    kind = kind_of(tier, ['match', 'base', 'match'], 'gl2')
    if kind == 'base':
        b = r.choice([2, 3, 4, 5])
        h = rnd(r, -3, 3)
        k = rnd(r, -2, 2)
        j = rnd(r, 1, 3)
        px = h + b ** j
        py = k + j
        if px > 70:
            return None
        q = 'The graph of $y = \\log_b(%s)%s$ passes through $(%d, %d)$. Find the base $b$.' % (lin(h), (' + %d' % k if k > 0 else ' - %d' % -k) if k else '', px, py)
        sol = 'Plug in the point: $%d = \\log_b(%d %s)%s$, so $\\log_b %d = %d$. Exponential form: $b^{%d} = %d$, so $b = %d$.' % (
            py, px, ('- %d' % h) if h > 0 else ('+ %d' % -h) if h < 0 else '- 0', (' + %d' % k if k > 0 else ' - %d' % -k) if k else '', px - h, j, j, px - h, b)
        sol = sol.replace(' - 0', '')
        if j == 1:
            sol = sol.replace('Exponential form: $b^{1} = %d$, so $b = %d$.' % (px - h, b), 'Exponential form: $b^{1} = %d$, so $b = %d$.'.replace('$b^{1} = %d$, so ', '') % b)
        assert sp.Integer(b) ** j == px - h
        return P(2, 'gl-base', q, NUM(b), sol)
    b = 2
    h = rnd(r, -3, 3)
    k = rnd(r, -3, 3)
    flip = r.random() < 0.3
    f = (-1 if flip else 1) * sp.log(x - h, 2) + k
    cands = [(flip, h, k), (flip, -h, k), (flip, h, -k), (not flip, h, k)]
    texs = []
    for fl, hh, kk in cands:
        texs.append('$y = %s\\log_{2}(%s)%s$' % ('-' if fl else '', lin(hh), (' + %d' % kk if kk > 0 else ' - %d' % -kk) if kk else ''))
    if len(set(texs)) < 4:
        return None
    order = list(range(4)); r.shuffle(order)
    dots = [(h + 1, k), (h + 2, k + (-1 if flip else 1)), (h + 4, k + (-2 if flip else 2))]
    g = GRAPH((-6, 8), (-6, 6), curves=[(f, h + 0.004, 8)], vlines=[h], dots=dots, grid=1, ticks=2, alt='logarithm graph with a dashed vertical asymptote', samples=400)
    q = 'The graph shows a transformation of $y = \\log_2 x$, with its vertical asymptote dashed. Which equation matches it?' + g
    sol = 'Track the parent\'s key points. $y = \\log_2 x$ has asymptote $x = 0$ and passes through $(1, 0)$, $(2, 1)$, $(4, 2)$.\n- The asymptote is at $x = %d$, so the graph moved %s: the input is $%s$.\n- The point $(1, 0)$ moved to $(%d, %d)$, so the graph moved %s.\n- %s\nAnswer: %s.' % (
        h, ('right %d' % h) if h > 0 else ('left %d' % -h) if h < 0 else 'neither left nor right', lin(h), h + 1, k, ('up %d' % k) if k > 0 else ('down %d' % -k) if k < 0 else 'neither up nor down',
        'The graph falls as $x$ increases, so it was reflected across the $x$-axis (a minus sign in front).' if flip else 'The graph rises as $x$ increases, so there\'s no reflection.', texs[0])
    return P(2, 'gl-match', q, CHOICE([texs[i] for i in order], order.index(0)), sol)


L_GLOG = lesson(
    'The graph of $y = \\log_b x$ is the graph of $y = b^x$ reflected across the line $y = x$. Everything about it comes from that: the asymptote turns vertical and the domain becomes positive numbers only.',
    [('The parent graph', 'For $y = \\log_b x$ with $b > 1$:\n- Passes through $(1, 0)$ and $(b, 1)$ (and $(b^2, 2)$, ...).\n- Vertical asymptote $x = 0$.\n- Domain $(0, \\infty)$, range all reals.\n- Rises slowly forever.' + GRAPH((-2, 9), (-4, 4), curves=[(sp.log(x, 2), 0.02, 9)], dots=[(1, 0), (2, 1), (4, 2), (8, 3)], vlines=[0.0001], labels=[(4.3, 1.6, '(4, 2)'), (1.2, -0.7, '(1, 0)')], alt='y = log base 2 of x through (1, 0), (2, 1), (4, 2), (8, 3)')),
     ('Transformations', 'For $y = a\\log_b(x - h) + k$:\n- Vertical asymptote $x = h$; domain $(h, \\infty)$.\n- $(1, 0)$ moves to $(h + 1, k)$.\n- $a < 0$ flips it so it falls instead of rises.\nIf the inside is $(h - x)$, it\'s reflected left: domain $(-\\infty, h)$.'),
     ('Worked example', '$y = \\log_3(x + 2) - 1$.\n- Asymptote: $x = -2$. Domain: $(-2, \\infty)$.\n- $x$-intercept: $\\log_3(x + 2) = 1$, so $x + 2 = 3$ and $x = 1$.\n- Key point $(1, 0)$ of the parent moves to $(-1, -1)$.'),
     ('Finding the base', 'If $y = \\log_b x$ passes through $(25, 2)$, then $b^2 = 25$, so $b = 5$.')],
    ['Putting the asymptote at $x = -h$ for $\\log(x - h)$.', 'Including the endpoint in the domain: it\'s $(h, \\infty)$, open.', 'Mixing up which way a horizontal shift goes.'],
    '$\\log_b x$: through $(1, 0)$ and $(b, 1)$, asymptote $x = 0$.\n$\\log_b(x - h) + k$: asymptote $x = h$, domain $(h, \\infty)$.\nInput must be positive.')


# ------------------------------------------------------------------ 11. exponential and logistic models
def g_models(r, tier):
    C = r.choice([500, 800, 1000, 1200, 2000, 5000, 10000])
    A = r.choice([4, 9, 19, 24, 39, 49, 99])
    k = R(r.choice([2, 3, 4, 5, 6, 8]), 10)
    t = sp.Symbol('t')
    Pt = C / (1 + A * sp.exp(-k * t))
    tex = '\\frac{%d}{1 + %de^{-%s t}}' % (C, A, num_str(float(k), 2))
    if tier == 1:
        kind = kind_of(tier, ['cap', 'init', 'value'], 'em1')
        ctx = r.choice(['A rumor spreads through a school', 'A flu spreads through a town', 'A deer population on an island grows', 'Sales of a new phone grow'])
        if kind == 'cap':
            q = '%s according to the logistic model $$P(t) = %s$$ where $t$ is in weeks. What is the carrying capacity (the long-run limit of $P$)?' % (ctx, tex)
            sol = 'As $t \\to \\infty$, $e^{-%s t} \\to 0$, so the denominator approaches $1$ and $P(t) \\to \\frac{%d}{1} = %d$. In a logistic model $\\frac{C}{1 + Ae^{-kt}}$, the carrying capacity is always the numerator $C$.' % (num_str(float(k), 2), C, C)
            assert sp.limit(Pt, t, sp.oo) == C
            return P(1, 'em-cap', q, NUM(C), sol)
        if kind == 'init':
            v = Pt.subs(t, 0)
            q = '%s according to the logistic model $$P(t) = %s$$ where $t$ is in weeks. Find $P(0)$, the starting amount.' % (ctx, tex)
            sol = 'At $t = 0$, $e^{0} = 1$: $$P(0) = \\frac{%d}{1 + %d} = %s$$' % (C, A, L(v))
            return P(1, 'em-init', q, NUM(v), sol)
        tv = rnd(r, 2, 12)
        v = Pt.subs(t, tv)
        q = '%s according to the logistic model $$P(t) = %s$$ where $t$ is in weeks. Find $P(%d)$, rounded to the nearest whole number.' % (ctx, tex, tv)
        sol = 'Plug in $t = %d$: the exponent is $-%s \\cdot %d = -%s$. $$P(%d) = \\frac{%d}{1 + %de^{-%s}} \\approx \\frac{%d}{%s} \\approx %s$$' % (
            tv, num_str(float(k), 2), tv, num_str(float(k * tv), 2), tv, C, A, num_str(float(k * tv), 2), C, num_str(float(1 + A * sp.exp(-k * tv)), 4), rnd_s(v, 2))
        return P(1, 'em-value', q, approx(v, 0), sol)
    kind = kind_of(tier, ['time', 'fit', 'double'], 'em2')
    if kind == 'time':
        frac = r.choice([R(1, 2), R(3, 4), R(9, 10), R(1, 4)])
        target = C * frac
        if target <= C / (1 + A):
            return None
        tv = -ln((sp.Integer(C) / target - 1) / A) / k
        assert abs(float(sp.N(Pt.subs(t, tv), 30)) - float(target)) < 1e-8
        q = 'A population follows $$P(t) = %s$$ ($t$ in years). When does it reach %s? Round to two decimal places.' % (tex, '{:,}'.format(int(target)))
        sol = 'Set $P(t) = %d$ and solve:\n1. Flip both sides (or cross-multiply): $1 + %de^{-%s t} = \\frac{%d}{%d} = %s$.\n2. Subtract 1 and divide by $%d$: $e^{-%s t} = %s$.\n3. Take $\\ln$: $-%s t = \\ln\\left(%s\\right)$, so $$t = \\frac{\\ln\\left(%s\\right)}{-%s} \\approx %s \\text{ years}$$' % (
            int(target), A, num_str(float(k), 2), C, int(target), L(sp.Integer(C) / int(target)), A, num_str(float(k), 2), L((sp.Integer(C) / int(target) - 1) / A), num_str(float(k), 2), L((sp.Integer(C) / int(target) - 1) / A), L((sp.Integer(C) / int(target) - 1) / A), num_str(float(k), 2), rnd_s(tv, 4))
        return P(2, 'em-time', q, approx(tv, 2), sol)
    if kind == 'fit':
        a = r.choice([200, 500, 1000, 3000])
        t1 = rnd(r, 2, 6)
        y1 = int(a * r.choice([R(3, 2), 2, R(5, 2), 3, R(4, 5), R(1, 2)]))
        t2 = rnd(r, t1 + 1, 15)
        kk = ln(sp.Rational(y1, a)) / t1
        y2 = a * sp.exp(kk * t2)
        assert abs(float(y2 - a * (sp.Rational(y1, a)) ** sp.Rational(t2, t1))) < 1e-6
        q = 'A quantity follows the model $y = ae^{kt}$. At $t = 0$ it is %d, and at $t = %d$ it is %d. Find $y$ at $t = %d$, rounded to the nearest whole number.' % (a, t1, y1, t2)
        sol = '- $t = 0$ gives $a = %d$.\n- $t = %d$: $%d = %de^{%dk}$, so $e^{%dk} = %s$ and $k = \\frac{\\ln(%s)}{%d} \\approx %s$.\n- At $t = %d$: $$y = %de^{%d k} \\approx %s$$' % (
            a, t1, y1, a, t1, t1, L(sp.Rational(y1, a)), L(sp.Rational(y1, a)), t1, num_str(float(kk), 5), t2, a, t2, rnd_s(y2, 2))
        return P(2, 'em-fit', q, approx(y2, 0), sol)
    d = rnd(r, 2, 12)
    kk = ln(2) / d
    tv = rnd(r, 3, 30)
    a = r.choice([100, 250, 400, 1000])
    y = a * 2 ** sp.Rational(tv, d)
    q = 'A bacteria population doubles every %d hours. Starting with %d bacteria, use the model $y = ae^{kt}$ to find the continuous growth rate $k$ and then the population after %d hours, rounded to the nearest whole number.' % (d, a, tv)
    sol = 'Doubling: $2a = ae^{%dk}$, so $e^{%dk} = 2$ and $k = \\frac{\\ln 2}{%d} \\approx %s$. Then $$y = %de^{%d k} = %d\\cdot 2^{%d/%d} \\approx %s$$' % (d, d, d, num_str(float(kk), 5), a, tv, a, tv, d, rnd_s(y, 2))
    return P(2, 'em-double', q, approx(y, 0), sol)


L_MODELS = lesson(
    'Exponential models keep growing forever. Real populations can\'t, so a logistic model starts out exponential and then levels off at a maximum called the carrying capacity.',
    [('Exponential model', '$$y = ae^{kt}$$ $a$ is the starting value and $k$ is the continuous growth rate ($k > 0$ growth, $k < 0$ decay). To build one from data, $a$ comes from $t = 0$, and a second data point gives $k$ by taking $\\ln$.\nExample: 400 at $t = 0$ and 1000 at $t = 5$: $1000 = 400e^{5k}$, so $k = \\frac{\\ln 2.5}{5} \\approx 0.1833$.'),
     ('Logistic model', '$$P(t) = \\frac{C}{1 + Ae^{-kt}}$$\n- $C$ is the **carrying capacity**: as $t \\to \\infty$, $e^{-kt} \\to 0$, so $P \\to C$.\n- $P(0) = \\frac{C}{1 + A}$.\n- Growth is fastest at $P = \\frac{C}{2}$, then slows down.' + GRAPH((0, 20), (0, 1100), curves=[(1000 / (1 + 49 * sp.exp(-R(1, 2) * x)), 0, 20)], hlines=[1000], grid=100, ticks=200, labels=[(12, 1040, 'C = 1000')], alt='S-shaped logistic curve leveling off at 1000')),
     ('Worked example', '$P(t) = \\frac{1000}{1 + 49e^{-0.5t}}$. Start: $\\frac{1000}{50} = 20$. Capacity: $1000$. When is $P = 500$? $$1 + 49e^{-0.5t} = 2 \\Rightarrow e^{-0.5t} = \\tfrac{1}{49} \\Rightarrow t = \\frac{\\ln 49}{0.5} \\approx 7.78$$'),
     ('Doubling time', 'If something doubles every $d$ units, $e^{kd} = 2$, so $k = \\frac{\\ln 2}{d}$. Equivalently $y = a\\cdot 2^{t/d}$.')],
    ['Thinking a logistic population passes $C$. It only approaches it.', 'Forgetting $e^0 = 1$ when finding the starting value.', 'Mixing up the $k$ in $ae^{kt}$ with a percent rate per year.'],
    'Exponential: $y = ae^{kt}$.\nLogistic: $C/(1 + Ae^{-kt})$, levels off at $C$.\nStart: $C/(1 + A)$.\nSolve for $t$: isolate the exponential, take $\\ln$.')


SKILLS = {
    'exponential-growth-and-decay': (L_GROWTH, g_growth),
    'compound-and-continuous-interest': (L_INTEREST, g_interest),
    'the-number-e': (L_E, g_e),
    'graph-exponential-functions': (L_GEXP, g_gexp),
    'logarithms-as-inverses': (L_LOGINV, g_loginv),
    'properties-of-logarithms': (L_PROPS, g_props),
    'change-of-base': (L_COB, g_cob),
    'solve-exponential-equations': (L_SEXP, g_sexp),
    'solve-logarithmic-equations': (L_SLOG, g_slog),
    'graph-logarithmic-functions': (L_GLOG, g_glog),
    'exponential-and-logistic-models': (L_MODELS, g_models),
}
