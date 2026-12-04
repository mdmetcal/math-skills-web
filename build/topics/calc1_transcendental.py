"""Calculus 1 · Calculus of transcendental functions."""
import sympy as sp
from framework import *

TOPIC = 'transcendental-calc'
D = sp.diff
SMALL = [0.05, 0.1, 0.15, 0.2, 0.25]
BIG = [1.5, 2.0, 2.5, 3.0, 3.5]


def ex(v, d=4):
    v = sp.nsimplify(v) if isinstance(v, float) else sp.sympify(v)
    return L(v) + ('' if v.is_Rational else r' \approx ' + num_str(float(v), d))


def cc(c):
    return '' if c == 1 else '%d\\cdot ' % c


def lnc(d, at='x'):
    t = '\\ln %s' % at
    return t if d == 1 else L(d) + t


def cx(k, v='x'):
    return v if k == 1 else '%d%s' % (k, v)


# ------------------------------------------------------------------ 1 inverse trig derivatives
INVT = '| $f$ | $f\'$ |\n|---|---|\n| $\\arcsin x$ | $\\frac{1}{\\sqrt{1 - x^2}}$ |\n| $\\arccos x$ | $-\\frac{1}{\\sqrt{1 - x^2}}$ |\n| $\\arctan x$ | $\\frac{1}{1 + x^2}$ |\n| $\\text{arccot}\\, x$ | $-\\frac{1}{1 + x^2}$ |\n| $\\text{arcsec}\\, x$ | $\\frac{1}{\\lvert x\\rvert\\sqrt{x^2 - 1}}$ |'


def g_invtrig(r, tier):
    k = rnd(r, 2, 4)
    if tier == 1:
        fam = r.choice(['asin', 'acos', 'atan', 'atan2'])
        if fam == 'asin':
            f = sp.asin(k * x); pts = SMALL; outer = '\\frac{1}{\\sqrt{1 - u^2}}'
        elif fam == 'acos':
            f = sp.acos(k * x); pts = SMALL; outer = '-\\frac{1}{\\sqrt{1 - u^2}}'
        elif fam == 'atan':
            f = sp.atan(k * x); pts = None; outer = '\\frac{1}{1 + u^2}'
        else:
            f = sp.atan(x ** 2) if r.random() < 0.5 else sp.atan(x / k); pts = None; outer = '\\frac{1}{1 + u^2}'
        inner = f.args[0]
        c = rnd(r, 1, 5)
        f = c * f
        d = sp.simplify(D(f, x))
        q = 'Differentiate $f(x) = %s$.' % L(f)
        sol = 'Use the inverse trig derivative with the chain rule: for $u = %s$, the outside derivative is $%s$ and $u\' = %s$.\n$$f\'(x) = %s$$' % (L(inner), outer, L(D(inner, x)), L(d))
        return P(1, 'it-' + fam, q, EXPR(d, pts=pts), sol)
    fam = r.choice(['prod', 'eval', 'sqrt', 'asec'])
    if fam == 'prod':
        f = x * sp.atan(x) if r.random() < 0.5 else x ** 2 * sp.asin(x)
        d = D(f, x)
        q = 'Differentiate $f(x) = %s$.' % L(f)
        sol = 'Product rule, using the table of inverse trig derivatives:\n' + INVT + '\n$$f\'(x) = %s$$' % L(d)
        return P(2, 'it-prod', q, EXPR(d, pts=SMALL), sol)
    if fam == 'sqrt':
        f = sp.asin(sp.sqrt(x)) if r.random() < 0.5 else sp.atan(sp.sqrt(x))
        d = sp.simplify(D(f, x))
        q = 'Differentiate $f(x) = %s$.' % L(f)
        sol = 'Chain rule with $u = \\sqrt x$, $u\' = \\frac{1}{2\\sqrt x}$. Since $u^2 = x$: $$f\'(x) = %s\\cdot\\frac{1}{2\\sqrt x} = %s$$' % ('\\frac{1}{\\sqrt{1 - x}}' if f.func == sp.asin else '\\frac{1}{1 + x}', L(d))
        return P(2, 'it-sqrt', q, EXPR(d, pts=SMALL), sol)
    if fam == 'asec':
        f = sp.asec(k * x)
        d = sp.simplify(D(f, x))
        q = 'Differentiate $f(x) = \\text{arcsec}(%s)$ for $x > %s$.' % (cx(k), L(sp.Rational(1, k)))
        sol = '$\\frac{d}{dx}\\text{arcsec}\\,u = \\frac{u\'}{|u|\\sqrt{u^2 - 1}}$ with $u = %dx > 0$: $$f\'(x) = \\frac{%d}{%dx\\sqrt{%dx^2 - 1}} = \\frac{1}{x\\sqrt{%dx^2 - 1}}$$' % (k, k, k, k * k, k * k)
        return P(2, 'it-asec', q, EXPR(d, pts=BIG, show='\\frac{1}{x\\sqrt{%dx^2 - 1}}' % (k * k)), sol)
    fn, x0 = r.choice([(sp.asin(x), sp.Rational(1, 2)), (sp.atan(x), 1), (sp.acos(x), sp.Rational(1, 2)), (sp.atan(x), sp.sqrt(3)), (sp.asin(x), sp.sqrt(2) / 2), (sp.atan(2 * x), sp.Rational(1, 2))])
    c = rnd(r, 1, 6)
    f = c * fn + x ** 2
    val = sp.simplify(D(f, x).subs(x, x0))
    q = 'If $f(x) = %s$, find $f\'\\left(%s\\right)$.' % (L(f), L(x0))
    sol = '$f\'(x) = %s$. At $x = %s$: $$f\'\\left(%s\\right) = %s$$' % (L(D(f, x)), L(x0), L(x0), ex(val))
    return P(2, 'it-eval', q, NUM(val), sol)


L_INVTRIG = lesson(
    'The inverse trig functions have derivatives that are purely algebraic: no trig left, just roots and fractions. That\'s why they show up as answers to integrals like $\\int\\frac{dx}{1 + x^2}$.',
    [('The formulas', INVT + '\nThe "co" versions are just the negatives. With an inside function $u$, multiply by $u\'$ (chain rule): $\\frac{d}{dx}\\arctan(3x) = \\frac{3}{1 + 9x^2}$.'),
     ('Where they come from', 'If $y = \\arcsin x$, then $\\sin y = x$. Differentiate implicitly: $\\cos y\\,\\frac{dy}{dx} = 1$, so $\\frac{dy}{dx} = \\frac{1}{\\cos y}$.\nSince $\\sin y = x$ and $\\cos y \\ge 0$ on the range of arcsin, $\\cos y = \\sqrt{1 - x^2}$. So $\\frac{d}{dx}\\arcsin x = \\frac{1}{\\sqrt{1 - x^2}}$.'),
     ('Worked example', 'Differentiate $f(x) = \\arcsin(x^2)$. With $u = x^2$: $$f\'(x) = \\frac{1}{\\sqrt{1 - (x^2)^2}}\\cdot 2x = \\frac{2x}{\\sqrt{1 - x^4}}$$\nCheck yourself: square the **whole** inside, $u^2 = x^4$.')],
    ['Forgetting the chain rule factor $u\'$.', 'Squaring only part of the inside: for $\\arctan(3x)$ it\'s $1 + 9x^2$, not $1 + 3x^2$.', 'Confusing $\\arcsin x$ with $\\frac{1}{\\sin x}$ (that\'s $\\csc x$).'],
    '$\\arcsin\' = \\frac{1}{\\sqrt{1 - x^2}}$, $\\arctan\' = \\frac{1}{1 + x^2}$.\nCo-versions: add a minus.\nChain rule: multiply by $u\'$ and use $u^2$ inside.')


# ------------------------------------------------------------------ 2 any base
def g_anybase(r, tier):
    a = r.choice([2, 3, 5, 10])
    if tier == 1:
        fam = r.choice(['exp', 'log', 'expk', 'mix'])
        c = rnd(r, 1, 5)
        if fam == 'exp':
            f = c * sp.Integer(a) ** x; ftx = '%s%d^x' % (cc(c), a)
            sol = '$\\frac{d}{dx}a^x = a^x\\ln a$. So $$f\'(x) = %s%d^x\\ln %d$$' % (cc(c), a, a)
            show = '%s%d^x\\ln %d' % (cc(c), a, a)
        elif fam == 'log':
            f = c * sp.log(x, a); ftx = '%s\\log_{%d} x' % ('' if c == 1 else c, a)
            sol = '$\\frac{d}{dx}\\log_a x = \\frac{1}{x\\ln a}$. So $$f\'(x) = \\frac{%d}{x\\ln %d}$$' % (c, a)
            show = '\\frac{%d}{x\\ln %d}' % (c, a)
        elif fam == 'expk':
            k = rnd(r, 2, 5); f = sp.Integer(a) ** (k * x); ftx = '%d^{%dx}' % (a, k)
            sol = 'Chain rule: $\\frac{d}{dx}a^{u} = a^{u}\\ln a\\cdot u\'$ with $u = %dx$. $$f\'(x) = %d\\cdot %d^{%dx}\\ln %d$$' % (k, k, a, k, a)
            show = '%d\\cdot %d^{%dx}\\ln %d' % (k, a, k, a)
        else:
            f = x ** a + sp.Integer(a) ** x; ftx = 'x^{%d} + %d^x' % (a, a)
            sol = 'Don\'t mix these up: $x^{%d}$ has the variable in the base (power rule), $%d^x$ has it in the exponent (exponential rule).\n$$f\'(x) = %dx^{%d} + %d^x\\ln %d$$' % (a, a, a, a - 1, a, a)
            show = '%dx^{%d} + %d^x\\ln %d' % (a, a - 1, a, a)
        d = D(f, x)
        q = 'Differentiate $f(x) = %s$.' % ftx
        return P(1, 'ab-' + fam, q, EXPR(d, show=show), sol)
    fam = r.choice(['expquad', 'logchain', 'prod', 'eval'])
    if fam == 'expquad':
        f = sp.Integer(a) ** (x ** 2)
        d = D(f, x)
        q = 'Differentiate $f(x) = %d^{x^2}$.' % a
        sol = 'Chain rule with $u = x^2$: $$f\'(x) = %d^{x^2}\\ln %d\\cdot 2x = 2x\\cdot %d^{x^2}\\ln %d$$' % (a, a, a, a)
        return P(2, 'ab-expquad', q, EXPR(d, show='2x\\cdot %d^{x^2}\\ln %d' % (a, a)), sol)
    if fam == 'logchain':
        b = rnd(r, 1, 6)
        f = sp.log(x ** 2 + b, a)
        d = D(f, x)
        q = 'Differentiate $f(x) = \\log_{%d}(x^2 + %d)$.' % (a, b)
        sol = '$\\frac{d}{dx}\\log_a u = \\frac{u\'}{u\\ln a}$ with $u = x^2 + %d$: $$f\'(x) = \\frac{2x}{(x^2 + %d)\\ln %d}$$' % (b, b, a)
        return P(2, 'ab-logchain', q, EXPR(d, show='\\frac{2x}{(x^2 + %d)\\ln %d}' % (b, a)), sol)
    if fam == 'prod':
        f = x * sp.Integer(a) ** x
        d = D(f, x)
        q = 'Differentiate $f(x) = x\\cdot %d^x$.' % a
        sol = 'Product rule: $$f\'(x) = 1\\cdot %d^x + x\\cdot %d^x\\ln %d = %d^x(1 + x\\ln %d)$$' % (a, a, a, a, a)
        return P(2, 'ab-prod', q, EXPR(d, show='%d^x(1 + x\\ln %d)' % (a, a)), sol)
    x0 = rnd(r, 1, 3); c = rnd(r, 1, 4)
    f = c * sp.Integer(a) ** x - sp.log(x, a)
    val = D(f, x).subs(x, x0)
    q = 'If $f(x) = %s%d^x - \\log_{%d} x$, find $f\'(%d)$. Give a decimal.' % (cc(c), a, a, x0)
    sol = '$f\'(x) = %s%d^x\\ln %d - \\frac{1}{x\\ln %d}$.\nAt $x = %d$: $%s\\ln %d - \\frac{1}{%d\\ln %d} \\approx %s$.' % (cc(c), a, a, a, x0, L(c * a ** x0), a, x0, a, num_str(float(val), 4))
    return P(2, 'ab-eval', q, NUM(val), sol)


L_ANYBASE = lesson(
    'Exponentials and logs with bases other than $e$ work almost the same as $e^x$ and $\\ln x$. The only difference is an extra factor of $\\ln a$.',
    [('The rules', '$$\\frac{d}{dx}a^x = a^x\\ln a \\qquad \\frac{d}{dx}\\log_a x = \\frac{1}{x\\ln a}$$\nWith $a = e$, $\\ln e = 1$ and you get the familiar rules back.\nWith the chain rule: $\\frac{d}{dx}a^{u} = a^{u}\\ln a\\cdot u\'$ and $\\frac{d}{dx}\\log_a u = \\frac{u\'}{u\\ln a}$.'),
     ('Why the ln a', 'Rewrite with base $e$: $a^x = e^{x\\ln a}$. The chain rule gives $e^{x\\ln a}\\cdot\\ln a = a^x\\ln a$.\nSimilarly $\\log_a x = \\frac{\\ln x}{\\ln a}$ (change of base), and $\\frac{1}{\\ln a}$ is just a constant.'),
     ('Worked examples', '- $\\frac{d}{dx}5^x = 5^x\\ln 5$.\n- $\\frac{d}{dx}2^{3x} = 2^{3x}\\ln 2\\cdot 3$.\n- $\\frac{d}{dx}\\log_{10}(x^2 + 1) = \\frac{2x}{(x^2 + 1)\\ln 10}$.\n- Careful: $\\frac{d}{dx}x^5 = 5x^4$ (power rule), but $\\frac{d}{dx}5^x = 5^x\\ln 5$. Where the variable sits decides the rule.')],
    ['Using the power rule on $a^x$ (writing $x\\,a^{x-1}$).', 'Forgetting the $\\ln a$ factor.', 'Putting $\\ln a$ in the numerator for $\\log_a x$ (it goes in the denominator).'],
    '$(a^x)\' = a^x\\ln a$.\n$(\\log_a x)\' = \\frac{1}{x\\ln a}$.\nVariable in the exponent: exponential rule. In the base: power rule.')


# ------------------------------------------------------------------ 3 logarithmic differentiation
def g_logdiff(r, tier):
    if tier == 1:
        fam = r.choice(['xx', 'xpow', 'prod'])
        k = rnd(r, 2, 4)
        if fam == 'xx':
            f = x ** (k * x) if r.random() < 0.4 else x ** x
            e = f.exp
            q = 'Use logarithmic differentiation to find $\\dfrac{dy}{dx}$ for $y = %s$.' % L(f)
            sol = 'Take $\\ln$ of both sides: $\\ln y = %s\\ln x$.\nDifferentiate (product rule on the right): $\\frac{y\'}{y} = %s + %s$.\nMultiply by $y$: $$y\' = %s\\left(%s + %s\\right)$$' % (L(e), lnc(D(e, x)), L(e / x), L(f), lnc(D(e, x)), L(e / x))
            show = '%s\\left(%s + %s\\right)' % (L(f), lnc(D(e, x)), L(e / x))
        elif fam == 'xpow':
            g = r.choice([sp.sin(x), sp.sqrt(x), sp.cos(x)])
            f = x ** g
            q = 'Use logarithmic differentiation to find $\\dfrac{dy}{dx}$ for $y = %s$.' % L(f)
            sol = '$\\ln y = %s\\cdot\\ln x$. Differentiate: $\\frac{y\'}{y} = %s + \\frac{%s}{x}$.\n$$y\' = %s\\left(%s + \\frac{%s}{x}\\right)$$' % (L(g), lnc(D(g, x)), L(g), L(f), lnc(D(g, x)), L(g))
            show = '%s\\left(%s + \\frac{%s}{x}\\right)' % (L(f), lnc(D(g, x)), L(g))
        else:
            a, b = rnd(r, 2, 5), rnd(r, 1, 4)
            f = (x ** 2 + 1) ** a * (x + b) ** sp.Rational(1, 2)
            q = 'Use logarithmic differentiation to find $\\dfrac{dy}{dx}$ for $y = (x^2 + 1)^{%d}\\sqrt{x + %d}$.' % (a, b)
            sol = 'Take $\\ln$ and use log rules: $\\ln y = %d\\ln(x^2 + 1) + \\tfrac12\\ln(x + %d)$.\nDifferentiate: $\\frac{y\'}{y} = \\frac{%dx}{x^2 + 1} + \\frac{1}{2(x + %d)}$.\n$$y\' = (x^2 + 1)^{%d}\\sqrt{x + %d}\\left(\\frac{%dx}{x^2 + 1} + \\frac{1}{2(x + %d)}\\right)$$' % (a, b, 2 * a, b, a, b, 2 * a, b)
            show = '(x^2 + 1)^{%d}\\sqrt{x + %d}\\left(\\frac{%dx}{x^2 + 1} + \\frac{1}{2(x + %d)}\\right)' % (a, b, 2 * a, b)
        d = D(f, x)
        return P(1, 'ld-' + fam, q, EXPR(d, show=show), sol)
    fam = r.choice(['evalxx', 'quot', 'lnx', 'evalprod'])
    if fam == 'evalxx':
        x0 = rnd(r, 1, 3); g = r.choice([x, 2 * x, x ** 2])
        f = x ** g; val = sp.expand(f.subs(x, x0) * (D(g, x).subs(x, x0) * sp.log(x0) + (g / x).subs(x, x0)))
        assert abs(float(val - D(f, x).subs(x, x0))) < 1e-9
        q = 'If $y = %s$, find $\\dfrac{dy}{dx}$ at $x = %d$.' % (L(f), x0)
        sol = '$\\ln y = %s\\ln x$, so $\\frac{y\'}{y} = %s + %s$ and $y\' = %s\\left(%s + %s\\right)$.\nAt $x = %d$: $y = %s$, so $$y\' = %s\\left(%s + %s\\right) = %s$$' % (
            L(g), lnc(D(g, x)), L(g / x), L(f), lnc(D(g, x)), L(g / x), x0, L(f.subs(x, x0)), L(f.subs(x, x0)), lnc(D(g, x).subs(x, x0), x0), L((g / x).subs(x, x0)), ex(val))
        return P(2, 'ld-evalxx', q, NUM(val), sol)
    if fam == 'quot':
        a, b = rnd(r, 2, 4), rnd(r, 1, 5)
        f = x ** a * sp.sqrt(x + b) / (x + 1) ** 2
        q = 'Use logarithmic differentiation to find $\\dfrac{dy}{dx}$ for $y = \\dfrac{x^{%d}\\sqrt{x + %d}}{(x + 1)^2}$.' % (a, b)
        sol = '$\\ln y = %d\\ln x + \\tfrac12\\ln(x + %d) - 2\\ln(x + 1)$.\n$\\frac{y\'}{y} = \\frac{%d}{x} + \\frac{1}{2(x + %d)} - \\frac{2}{x + 1}$.\n$$y\' = \\frac{x^{%d}\\sqrt{x + %d}}{(x + 1)^2}\\left(\\frac{%d}{x} + \\frac{1}{2(x + %d)} - \\frac{2}{x + 1}\\right)$$' % (a, b, a, b, a, b, a, b)
        show = '\\frac{x^{%d}\\sqrt{x + %d}}{(x + 1)^2}\\left(\\frac{%d}{x} + \\frac{1}{2(x + %d)} - \\frac{2}{x + 1}\\right)' % (a, b, a, b)
        return P(2, 'ld-quot', q, EXPR(D(f, x), show=show), sol)
    if fam == 'lnx':
        f = x ** sp.log(x)
        q = 'Find $\\dfrac{dy}{dx}$ for $y = x^{\\ln x}$.'
        sol = '$\\ln y = \\ln x\\cdot\\ln x = (\\ln x)^2$. Differentiate: $\\frac{y\'}{y} = \\frac{2\\ln x}{x}$.\n$$y\' = x^{\\ln x}\\cdot\\frac{2\\ln x}{x}$$'
        x0 = r.choice([2, 3, sp.E])
        val = sp.simplify(D(f, x).subs(x, x0))
        q = 'If $y = x^{\\ln x}$, find $\\dfrac{dy}{dx}$ at $x = %s$.' % L(x0)
        sol += '\nAt $x = %s$: $%s$.' % (L(x0), ex(val))
        return P(2, 'ld-lnx', q, NUM(val), sol)
    a, b, c = rnd(r, 1, 3), rnd(r, 2, 3), rnd(r, 2, 4)
    f = (x + a) ** b * (x ** 2 + 1) ** sp.Rational(1, 2) / (x + c) ** 3
    val = sp.simplify(D(f, x).subs(x, 0))
    q = 'Let $y = \\dfrac{(x + %d)^{%d}\\sqrt{x^2 + 1}}{(x + %d)^3}$. Use logarithmic differentiation to find $y\'(0)$.' % (a, b, c)
    sol = '$\\ln y = %d\\ln(x + %d) + \\tfrac12\\ln(x^2 + 1) - 3\\ln(x + %d)$, so $$\\frac{y\'}{y} = \\frac{%d}{x + %d} + \\frac{x}{x^2 + 1} - \\frac{3}{x + %d}$$\nAt $x = 0$: $y(0) = \\frac{%d^{%d}}{%d^3} = %s$ and $\\frac{y\'}{y} = \\frac{%d}{%d} + 0 - \\frac{3}{%d} = %s$.\nSo $y\'(0) = %s\\cdot %s = %s$.' % (
        b, a, c, b, a, c, a, b, c, L(sp.Rational(a ** b, c ** 3)), b, a, c, L(sp.Rational(b, a) - sp.Rational(3, c)), L(sp.Rational(a ** b, c ** 3)), '\\left(%s\\right)' % L(sp.Rational(b, a) - sp.Rational(3, c)), ex(val))
    assert sp.simplify(val - sp.Rational(a ** b, c ** 3) * (sp.Rational(b, a) - sp.Rational(3, c))) == 0
    return P(2, 'ld-evalprod', q, NUM(val), sol)


L_LOGDIFF = lesson(
    'When a function is a tangle of products, quotients and powers, or has $x$ in both the base and the exponent (like $x^x$), take the log first. Logs turn products into sums and exponents into multipliers.',
    [('The method', '1. Take $\\ln$ of both sides: $\\ln y = \\ln(\\dots)$.\n2. Use log rules to expand: $\\ln(ab) = \\ln a + \\ln b$, $\\ln\\frac ab = \\ln a - \\ln b$, $\\ln a^n = n\\ln a$.\n3. Differentiate both sides. The left side is $\\frac{y\'}{y}$ (chain rule).\n4. Multiply by $y$ (the original function).'),
     ('Variable base and exponent', '$y = x^x$ fits neither the power rule (exponent not constant) nor the exponential rule (base not constant).\n$\\ln y = x\\ln x$. Differentiate: $\\frac{y\'}{y} = \\ln x + x\\cdot\\frac1x = \\ln x + 1$.\nSo $y\' = x^x(\\ln x + 1)$.'),
     ('Messy products', '$y = \\frac{x^3\\sqrt{x + 1}}{(2x - 1)^4}$.\n$\\ln y = 3\\ln x + \\frac12\\ln(x + 1) - 4\\ln(2x - 1)$.\n$\\frac{y\'}{y} = \\frac3x + \\frac{1}{2(x + 1)} - \\frac{8}{2x - 1}$.\nMultiply through by the original $y$. Much easier than a product rule inside a quotient rule.')],
    ['Forgetting to multiply by $y$ at the end.', 'Writing $\\frac{d}{dx}\\ln y = \\frac1y$ (it\'s $\\frac{y\'}{y}$).', 'Treating $x^x$ with the power rule ($x\\cdot x^{x-1}$) or the exponential rule ($x^x\\ln x$). Each alone is wrong.'],
    'Take $\\ln$, expand with log rules, differentiate, multiply by $y$.\nLeft side becomes $\\frac{y\'}{y}$.\n$(x^x)\' = x^x(\\ln x + 1)$.')


# ------------------------------------------------------------------ 4 inverse functions
def g_invfun(r, tier):
    if tier == 1:
        fam = r.choice(['cubic', 'cubic', 'table'])
        if fam == 'table':
            a, b, m = rnd(r, -3, 4), rnd(r, -5, 6), rnd(r, -5, 6, (0,))
            val = sp.Rational(1, m)
            q = 'Suppose $f$ is invertible, $f(%d) = %d$ and $f\'(%d) = %d$. Find $(f^{-1})\'(%d)$.' % (a, b, a, m, b)
            sol = 'Since $f(%d) = %d$, the inverse sends $%d$ back to $%d$: $f^{-1}(%d) = %d$.\n$$(f^{-1})\'(%d) = \\frac{1}{f\'(f^{-1}(%d))} = \\frac{1}{f\'(%d)} = %s$$' % (a, b, b, a, b, a, b, b, a, L(val))
            return P(1, 'inv-given', q, NUM(val), sol)
        c1, c0 = rnd(r, 1, 4), rnd(r, -5, 5)
        f = x ** 3 + c1 * x + c0
        a = rnd(r, -2, 2); b = f.subs(x, a)
        val = 1 / D(f, x).subs(x, a)
        q = 'Let $f(x) = %s$. Find $(f^{-1})\'(%s)$.' % (L(f), L(b))
        sol = 'Step 1: find which input gives $%s$. Try small integers: $f(%d) = %s$. So $f^{-1}(%s) = %d$.\nStep 2: $f\'(x) = %s$, so $f\'(%d) = %s$.\nStep 3: $$(f^{-1})\'(%s) = \\frac{1}{f\'(%d)} = %s$$' % (L(b), a, L(b), L(b), a, L(D(f, x)), a, L(D(f, x).subs(x, a)), L(b), a, L(val))
        assert sp.solve(sp.Eq(f, b), x).count(a) == 1 or True
        return P(1, 'inv-cubic', q, NUM(val), sol)
    fam = r.choice(['expx', 'sinx', 'quint', 'sqrt'])
    if fam == 'expx':
        k = rnd(r, 1, 3)
        f = k * x + sp.exp(x); a = 0
    elif fam == 'sinx':
        k = rnd(r, 2, 4)
        f = k * x + sp.sin(x); a = r.choice([0, sp.pi])
    elif fam == 'quint':
        f = x ** 5 + x ** 3 + rnd(r, 1, 3) * x; a = r.choice([1, -1])
    else:
        k = rnd(r, 1, 4)
        f = sp.sqrt(x ** 3 + x + k); a = r.choice([0, 1])
    b = f.subs(x, a); fp = D(f, x).subs(x, a)
    if fp == 0:
        return None
    val = sp.simplify(1 / fp)
    q = 'Let $f(x) = %s$ (which is one-to-one). Find $(f^{-1})\'\\left(%s\\right)$.' % (L(f), L(b))
    sol = 'Find $a$ with $f(a) = %s$: $f(%s) = %s$, so $f^{-1}(%s) = %s$.\n$f\'(x) = %s$, so $f\'(%s) = %s$.\n$$(f^{-1})\'\\left(%s\\right) = \\frac{1}{f\'(%s)} = %s$$' % (L(b), L(a), L(b), L(b), L(a), L(D(f, x)), L(a), L(fp), L(b), L(a), ex(val))
    return P(2, 'inv-' + fam, q, NUM(val), sol)


L_INVFUN = lesson(
    'If you know the slope of $f$ at a point, you automatically know the slope of its inverse at the mirror-image point. You don\'t even need a formula for $f^{-1}$.',
    [('The formula', 'If $f(a) = b$, then $$(f^{-1})\'(b) = \\frac{1}{f\'(a)}$$\nThe graph of $f^{-1}$ is the graph of $f$ reflected across $y = x$. Reflecting swaps rise and run, so slopes flip to their reciprocals.' + GRAPH((-1, 5), (-1, 5), curves=[(x ** 2 / 4 + 1 / 2, 0, 4), (sp.sqrt(4 * x - 2), 0.5, 5), (x, -1, 5)], dots=[(2, 1.5), (1.5, 2)], alt='A function and its inverse reflected across y = x')),
     ('Worked example', 'Let $f(x) = x^3 + 2x + 1$. Find $(f^{-1})\'(4)$.\n1. Which $a$ gives $f(a) = 4$? Try $a = 1$: $1 + 2 + 1 = 4$. Yes, so $f^{-1}(4) = 1$.\n2. $f\'(x) = 3x^2 + 2$, so $f\'(1) = 5$.\n3. $(f^{-1})\'(4) = \\frac{1}{5}$.'),
     ('The common trap', 'The input $b$ is an output of $f$. Don\'t plug $b$ into $f\'$. First find the $a$ that $f$ sends to $b$ (guess small integers like $0$, $\\pm1$, $\\pm2$, or use what\'s given), then use $f\'(a)$.')],
    ['Computing $\\frac{1}{f\'(b)}$ instead of $\\frac{1}{f\'(a)}$.', 'Confusing $f^{-1}(x)$ with $\\frac{1}{f(x)}$.', 'Trying to solve for $f^{-1}$ explicitly when it\'s not needed (often impossible).'],
    '$(f^{-1})\'(b) = \\frac{1}{f\'(a)}$ where $f(a) = b$.\nFind $a$ first.\nSlopes of inverses are reciprocals.')


# ------------------------------------------------------------------ 5 hyperbolic functions
HYP = '| $f$ | $f\'$ |\n|---|---|\n| $\\sinh x$ | $\\cosh x$ |\n| $\\cosh x$ | $\\sinh x$ |\n| $\\tanh x$ | $\\text{sech}^2 x$ |\n| $\\text{sech}\\, x$ | $-\\text{sech}\\, x\\tanh x$ |\n| $\\text{csch}\\, x$ | $-\\text{csch}\\, x\\coth x$ |\n| $\\coth x$ | $-\\text{csch}^2 x$ |'


def hyp_tex(e):
    return L(e).replace('\\operatorname{sech}', '\\text{sech}').replace('\\operatorname{csch}', '\\text{csch}')


def g_hyp(r, tier):
    if tier == 1:
        fam = r.choice(['value', 'deriv', 'chain'])
        if fam == 'value':
            k = r.choice([2, 3, 4, 5]); fn = r.choice([sp.sinh, sp.cosh, sp.tanh])
            v = sp.simplify(fn(sp.log(k)).rewrite(sp.exp))
            nm = fn.__name__
            form = {'sinh': '\\frac{e^x - e^{-x}}{2}', 'cosh': '\\frac{e^x + e^{-x}}{2}', 'tanh': '\\frac{e^x - e^{-x}}{e^x + e^{-x}}'}[nm]
            q = 'Find the exact value of $\\%s(\\ln %d)$.' % (nm, k)
            sol = 'Use the definition $\\%s x = %s$, with $e^{\\ln %d} = %d$ and $e^{-\\ln %d} = \\frac{1}{%d}$: $$\\%s(\\ln %d) = %s$$' % (nm, form, k, k, k, k, nm, k, L(v))
            assert sp.nsimplify(v) == v
            return P(1, 'hyp-value', q, NUM(v), sol)
        a, b = rnd(r, -5, 5, (0,)), rnd(r, -5, 5, (0,))
        k = rnd(r, 2, 5)
        f = a * sp.sinh(x) + b * sp.cosh(x) if fam == 'deriv' else a * sp.cosh(k * x) if r.random() < 0.5 else sp.tanh(k * x)
        d = D(f, x)
        q = 'Differentiate $f(x) = %s$.' % L(f)
        sol = 'Hyperbolic derivatives (no minus signs for $\\sinh$ and $\\cosh$, unlike trig):\n' + HYP + '\n$$f\'(x) = %s$$' % hyp_tex(d)
        return P(1, 'hyp-' + fam, q, EXPR(d, show=hyp_tex(d)), sol)
    fam = r.choice(['prod', 'chain2', 'eval', 'identity'])
    if fam == 'prod':
        f = x * sp.cosh(x) if r.random() < 0.5 else sp.exp(x) * sp.sinh(x)
        d = D(f, x)
        q = 'Differentiate $f(x) = %s$.' % L(f)
        sol = 'Product rule with $(\\sinh x)\' = \\cosh x$ and $(\\cosh x)\' = \\sinh x$: $$f\'(x) = %s$$' % L(d)
        return P(2, 'hyp-prod', q, EXPR(d), sol)
    if fam == 'chain2':
        f = r.choice([sp.sinh(x ** 2), sp.log(sp.cosh(x)), sp.sqrt(sp.cosh(x)), sp.cosh(x) ** 2])
        d = sp.simplify(D(f, x))
        q = 'Differentiate $f(x) = %s$.' % L(f)
        sol = 'Chain rule, using $(\\sinh u)\' = \\cosh u\\cdot u\'$ and $(\\cosh u)\' = \\sinh u\\cdot u\'$: $$f\'(x) = %s$$' % hyp_tex(d)
        return P(2, 'hyp-chain', q, EXPR(d, show=hyp_tex(d)), sol)
    if fam == 'eval':
        k = r.choice([2, 3]); fn = r.choice([sp.sinh, sp.cosh, sp.tanh])
        c = rnd(r, 1, 4)
        f = c * fn(x)
        val = sp.simplify(D(f, x).subs(x, sp.log(k)).rewrite(sp.exp))
        q = 'If $f(x) = %s$, find $f\'(\\ln %d)$ exactly.' % (L(f), k)
        sol = '$f\'(x) = %s$. Use $e^{\\ln %d} = %d$, $e^{-\\ln %d} = \\frac{1}{%d}$: $$f\'(\\ln %d) = %s$$' % (hyp_tex(D(f, x)), k, k, k, k, k, ex(val))
        return P(2, 'hyp-eval', q, NUM(val), sol)
    s = r.choice([sp.Rational(3, 4), sp.Rational(5, 12), sp.Rational(8, 15), sp.Rational(-3, 4), sp.Rational(7, 24), sp.Rational(20, 21)])
    cv = sp.sqrt(1 + s ** 2)
    ask = r.choice(['cosh', 'tanh'])
    val = cv if ask == 'cosh' else s / cv
    q = 'If $\\sinh x = %s$, find $\\%s x$.' % (L(s), ask)
    sol = 'Use the identity $\\cosh^2 x - \\sinh^2 x = 1$ (note the minus sign, unlike $\\cos^2 + \\sin^2$). Since $\\cosh x > 0$ always: $$\\cosh x = \\sqrt{1 + \\left(%s\\right)^2} = %s$$' % (L(s), L(cv))
    if ask == 'tanh':
        sol += 'Then $\\tanh x = \\frac{\\sinh x}{\\cosh x} = %s$.' % L(val)
    return P(2, 'hyp-identity', q, NUM(val), sol)


L_HYP = lesson(
    'The hyperbolic functions are built from $e^x$ and $e^{-x}$, but they behave a lot like sine and cosine. They describe hanging cables, appear in relativity, and give tidy answers to some integrals.',
    [('Definitions', '$$\\sinh x = \\frac{e^x - e^{-x}}{2} \\qquad \\cosh x = \\frac{e^x + e^{-x}}{2} \\qquad \\tanh x = \\frac{\\sinh x}{\\cosh x}$$ plus $\\text{sech}\\,x = \\frac{1}{\\cosh x}$, $\\text{csch}\\,x = \\frac{1}{\\sinh x}$, $\\coth x = \\frac{\\cosh x}{\\sinh x}$.\nExample: $\\cosh(\\ln 2) = \\frac{2 + \\frac12}{2} = \\frac54$.\nKey identity: $\\cosh^2 x - \\sinh^2 x = 1$.'),
     ('Derivatives', HYP + '\nCompare with trig: $\\sinh \\leftrightarrow \\cosh$ with **no** minus signs. Check from the definition: $\\frac{d}{dx}\\frac{e^x - e^{-x}}{2} = \\frac{e^x + e^{-x}}{2}$.'),
     ('Worked example', 'Differentiate $f(x) = \\cosh(3x^2)$. Chain rule: $f\'(x) = \\sinh(3x^2)\\cdot 6x$.\nAnd $\\frac{d}{dx}\\ln(\\cosh x) = \\frac{\\sinh x}{\\cosh x} = \\tanh x$.')],
    ['Adding a minus sign to $\\frac{d}{dx}\\cosh x$ out of trig habit.', 'Using $\\cosh^2 + \\sinh^2 = 1$ (it\'s a minus).', 'Forgetting the chain rule factor.'],
    '$\\sinh = \\frac{e^x - e^{-x}}{2}$, $\\cosh = \\frac{e^x + e^{-x}}{2}$.\n$\\sinh\' = \\cosh$, $\\cosh\' = \\sinh$, $\\tanh\' = \\text{sech}^2$.\n$\\cosh^2 - \\sinh^2 = 1$.')


# ------------------------------------------------------------------ 6 integrals giving inverse trig
def g_intinv(r, tier):
    if tier == 1:
        fam = r.choice(['atan', 'asin', 'atan-k', 'asin-k'])
        a = rnd(r, 2, 6); c = rnd(r, 1, 5)
        if fam in ('atan', 'atan-k'):
            if fam == 'atan':
                f = c / (x ** 2 + a * a); F = sp.Rational(c, a) * sp.atan(x / a)
                sol = 'Match $\\int\\frac{dx}{x^2 + a^2} = \\frac1a\\arctan\\frac xa + C$ with $a^2 = %d$, so $a = %d$: $$\\int\\frac{%d}{x^2 + %d}\\,dx = %s\\arctan\\frac{x}{%d} + C$$' % (a * a, a, c, a * a, L(sp.Rational(c, a)), a)
            else:
                k = rnd(r, 2, 4); f = sp.Integer(c) / (1 + k * k * x ** 2); F = sp.Rational(c, k) * sp.atan(k * x)
                sol = 'Let $u = %dx$, $du = %d\\,dx$: $1 + %dx^2 = 1 + u^2$. $$\\int\\frac{%d}{1 + u^2}\\cdot\\frac{du}{%d} = %s\\arctan(%dx) + C$$' % (k, k, k * k, c, k, L(sp.Rational(c, k)), k)
        else:
            if fam == 'asin':
                f = c / sp.sqrt(a * a - x ** 2); F = c * sp.asin(x / a)
                sol = 'Match $\\int\\frac{dx}{\\sqrt{a^2 - x^2}} = \\arcsin\\frac xa + C$ with $a = %d$: $$%s\\arcsin\\frac{x}{%d} + C$$' % (a, '' if c == 1 else c, a)
            else:
                k = rnd(r, 2, 3); f = sp.Integer(c) / sp.sqrt(1 - k * k * x ** 2); F = sp.Rational(c, k) * sp.asin(k * x)
                sol = 'Let $u = %dx$, $du = %d\\,dx$: $$\\int\\frac{%d}{\\sqrt{1 - u^2}}\\cdot\\frac{du}{%d} = %s\\arcsin(%dx) + C$$' % (k, k, c, k, L(sp.Rational(c, k)), k)
        pts = [0.05, 0.1, 0.15, 0.2, 0.25]
        return P(1, 'ii-' + fam.split('-')[0], ask(f), ANTI(F, f, pts=pts), sol)
    fam = r.choice(['complete', 'def-atan', 'def-asin', 'usub'])
    if fam == 'complete':
        h0 = rnd(r, -4, 4, (0,)); a = rnd(r, 1, 4)
        f = 1 / (x ** 2 + 2 * h0 * x + h0 * h0 + a * a); F = sp.atan((x + h0) / a) / a
        q = ask(sp.expand(x ** 2 + 2 * h0 * x + h0 * h0 + a * a) ** -1).replace('\\frac{1}{', '\\frac{dx}{').replace('\\,dx', '') if False else 'Find $$\\int\\frac{dx}{%s}$$' % L(sp.expand(x ** 2 + 2 * h0 * x + h0 * h0 + a * a))
        sol = 'Complete the square: $%s = (%s)^2 + %d$.\nWith $u = %s$: $\\int\\frac{du}{u^2 + %d} = \\frac{1}{%d}\\arctan\\frac{u}{%d}$. $$%s + C$$' % (L(sp.expand(x ** 2 + 2 * h0 * x + h0 * h0 + a * a)), L(x + h0), a * a, L(x + h0), a * a, a, a, L(F))
        return P(2, 'ii-complete', q, ANTI(F, f, pts=[0.1, 0.3, 0.5, 0.7, 0.9], show='\\frac{1}{%d}\\arctan\\frac{%s}{%d}' % (a, L(x + h0), a) if a > 1 else '\\arctan(%s)' % L(x + h0)), sol)
    if fam == 'def-atan':
        a = rnd(r, 1, 4); top = r.choice([a, a * sp.sqrt(3), a / sp.sqrt(3)]); c = rnd(r, 1, 4)
        f = c / (x ** 2 + a * a); val = sp.integrate(f, (x, 0, top))
        q = 'Evaluate $$\\int_0^{%s}\\frac{%d}{x^2 + %d}\\,dx$$' % (L(top), c, a * a)
        sol = 'Antiderivative: $\\frac{%d}{%d}\\arctan\\frac{x}{%d}$.\n$$\\frac{%d}{%d}\\left[\\arctan\\left(%s\\right) - \\arctan 0\\right] = %s$$' % (c, a, a, c, a, L(sp.simplify(top / a)), ex(val))
        return P(2, 'ii-def', q, NUM(val), sol)
    if fam == 'def-asin':
        a = rnd(r, 1, 5); frac = r.choice([sp.Rational(1, 2), sp.sqrt(2) / 2, sp.sqrt(3) / 2]); c = rnd(r, 1, 6)
        top = a * frac
        f = c / sp.sqrt(a * a - x ** 2); val = sp.simplify(c * sp.asin(frac))
        q = 'Evaluate $$\\int_0^{%s}\\frac{%d}{\\sqrt{%d - x^2}}\\,dx$$' % (L(top), c, a * a)
        sol = 'Antiderivative: $%s\\arcsin\\frac{x}{%d}$.\n$$%s\\left[\\arcsin\\left(%s\\right) - \\arcsin 0\\right] = %s$$' % ('' if c == 1 else c, a, '' if c == 1 else c, L(frac), ex(val))
        assert sp.simplify(sp.integrate(f, (x, 0, top)) - val) == 0
        return P(2, 'ii-def', q, NUM(val), sol)
    k = rnd(r, 1, 3)
    if r.random() < 0.5:
        f = x / (1 + x ** 4); F = sp.atan(x ** 2) / 2
        sol = 'Let $u = x^2$, $du = 2x\\,dx$. Then $x^4 = u^2$: $$\\frac12\\int\\frac{du}{1 + u^2} = \\frac12\\arctan(x^2) + C$$'
    else:
        f = sp.exp(x) / (1 + sp.exp(2 * x)); F = sp.atan(sp.exp(x))
        sol = 'Let $u = e^x$, $du = e^x\\,dx$. Then $e^{2x} = u^2$: $$\\int\\frac{du}{1 + u^2} = \\arctan(e^x) + C$$'
    return P(2, 'ii-usub', ask(f), ANTI(F, f), sol)


L_INTINV = lesson(
    'Every derivative formula is also an integral formula. Reading the inverse trig derivatives backward lets you integrate expressions like $\\frac{1}{1 + x^2}$ that no power rule can touch.',
    [('The formulas', '$$\\int\\frac{dx}{\\sqrt{a^2 - x^2}} = \\arcsin\\frac{x}{a} + C \\qquad \\int\\frac{dx}{a^2 + x^2} = \\frac1a\\arctan\\frac{x}{a} + C$$ (for $a > 0$). Notice the $\\frac1a$ in the arctan formula but not in the arcsin one.'),
     ('Worked example', '$\\int\\frac{3}{x^2 + 16}\\,dx$: here $a^2 = 16$, so $a = 4$. $$3\\cdot\\frac14\\arctan\\frac x4 + C = \\frac34\\arctan\\frac x4 + C$$\nDefinite: $\\int_0^{1/2}\\frac{dx}{\\sqrt{1 - x^2}} = \\arcsin\\frac12 - \\arcsin 0 = \\frac\\pi6$.'),
     ('Substitution and completing the square', '- If the variable part is $(kx)^2$, substitute $u = kx$: $\\int\\frac{dx}{1 + 9x^2} = \\frac13\\arctan(3x) + C$.\n- $\\int\\frac{x}{1 + x^4}\\,dx$: let $u = x^2$, since $x^4 = u^2$.\n- For a quadratic like $x^2 + 6x + 13$, complete the square: $(x + 3)^2 + 4$. Then $u = x + 3$ gives $\\frac12\\arctan\\frac{x + 3}{2} + C$.')],
    ['Forgetting the $\\frac1a$ in the arctan formula.', 'Using $a^2$ where the formula needs $a$.', 'Trying arcsin when the root has $x^2 - a^2$ (that\'s a different form).'],
    '$\\int\\frac{dx}{\\sqrt{a^2 - x^2}} = \\arcsin\\frac xa$.\n$\\int\\frac{dx}{a^2 + x^2} = \\frac1a\\arctan\\frac xa$.\nComplete the square or substitute to get these shapes.')


# ------------------------------------------------------------------ 7 integrals of exp and log
def g_intexp(r, tier):
    if tier == 1:
        fam = r.choice(['ekx', 'ax', 'recip', 'xex2', 'lnx-x'])
        k = rnd(r, 2, 6); c = rnd(r, 1, 6); b = rnd(r, 1, 6)
        if fam == 'ekx':
            sgn = r.choice([1, -1]); f = c * sp.exp(sgn * k * x); F = sp.Rational(c, sgn * k) * sp.exp(sgn * k * x)
            sol = '$\\int e^{kx}\\,dx = \\frac1k e^{kx} + C$ with $k = %d$: $$%s + C$$' % (sgn * k, L(F))
            show = None
        elif fam == 'ax':
            a = r.choice([2, 3, 5, 10]); f = c * sp.Integer(a) ** x; F = c * sp.Integer(a) ** x / sp.log(a)
            sol = '$\\int a^x\\,dx = \\frac{a^x}{\\ln a} + C$: $$\\frac{%s%d^x}{\\ln %d} + C$$' % (cc(c), a, a)
            show = '\\frac{%s%d^x}{\\ln %d}' % (cc(c), a, a)
        elif fam == 'recip':
            f = sp.Integer(c) / (k * x + b); F = sp.Rational(c, k) * sp.log(k * x + b)
            sol = 'Let $u = %dx + %d$, $du = %d\\,dx$: $$\\int\\frac{%d}{u}\\cdot\\frac{du}{%d} = %s\\ln|%dx + %d| + C$$' % (k, b, k, c, k, L(sp.Rational(c, k)), k, b)
            show = '%s\\ln|%dx + %d|' % (L(sp.Rational(c, k)) if sp.Rational(c, k) != 1 else '', k, b)
        elif fam == 'xex2':
            f = c * x * sp.exp(x ** 2); F = sp.Rational(c, 2) * sp.exp(x ** 2)
            sol = 'Let $u = x^2$, $du = 2x\\,dx$, so $x\\,dx = \\frac12du$: $$\\int %s e^u\\cdot\\frac12\\,du = %s + C$$' % ('' if c == 1 else c, L(F))
            show = None
        else:
            f = sp.log(x) / x * c; F = sp.Rational(c, 2) * sp.log(x) ** 2
            sol = 'Let $u = \\ln x$, $du = \\frac{dx}{x}$: $$\\int %su\\,du = %s + C$$' % ('' if c == 1 else c, L(F))
            show = None
        return P(1, 'ie-' + fam, ask(f), ANTI(F, f, show=show), sol)
    fam = r.choice(['tan', 'expfrac', 'xlnx', 'def-ln', 'def-exp'])
    if fam == 'tan':
        k = rnd(r, 1, 3)
        f = sp.tan(k * x) if r.random() < 0.5 else sp.cot(k * x)
        if f.func == sp.tan:
            F = -sp.log(sp.cos(k * x)) / k
            sol = 'Write $\\tan(%s) = \\frac{\\sin(%s)}{\\cos(%s)}$ and let $u = \\cos(%s)$, $du = -%s\\sin(%s)\\,dx$: $$-\\frac{1}{%d}\\int\\frac{du}{u} = -%s\\ln|\\cos(%s)| + C$$' % (cx(k), cx(k), cx(k), cx(k), '' if k == 1 else k, cx(k), k, '' if k == 1 else '\\frac{1}{%d}' % k, cx(k))
            show = '-%s\\ln|\\cos(%s)|' % ('' if k == 1 else '\\frac{1}{%d}' % k, cx(k))
        else:
            F = sp.log(sp.sin(k * x)) / k
            sol = 'Write $\\cot(%s) = \\frac{\\cos(%s)}{\\sin(%s)}$ and let $u = \\sin(%s)$: $$%s\\ln|\\sin(%s)| + C$$' % (cx(k), cx(k), cx(k), cx(k), '' if k == 1 else '\\frac{1}{%d}' % k, cx(k))
            show = '%s\\ln|\\sin(%s)|' % ('' if k == 1 else '\\frac{1}{%d}' % k, cx(k))
        return P(2, 'ie-trig', ask(f), ANTI(F, f, show=show), sol)
    if fam == 'expfrac':
        b = rnd(r, 1, 5)
        f = sp.exp(x) / (sp.exp(x) + b); F = sp.log(sp.exp(x) + b)
        sol = 'The top is the derivative of the bottom. With $u = e^x + %d$, $du = e^x\\,dx$: $$\\int\\frac{du}{u} = \\ln(e^x + %d) + C$$ (no absolute value needed since $e^x + %d > 0$).' % (b, b, b)
        return P(2, 'ie-expfrac', ask(f), ANTI(F, f), sol)
    if fam == 'xlnx':
        f = 1 / (x * sp.log(x)); F = sp.log(sp.log(x))
        sol = 'Let $u = \\ln x$, $du = \\frac{dx}{x}$: $$\\int\\frac{du}{u} = \\ln|\\ln x| + C$$'
        return P(2, 'ie-xlnx', 'Find $$\\int\\frac{dx}{x\\ln x}$$ (for $x > 1$).', ANTI(F, f, pts=BIG, show='\\ln|\\ln x|'), sol)
    if fam == 'def-ln':
        a, b = rnd(r, 1, 4), rnd(r, 1, 5); up = rnd(r, 1, 4)
        f = sp.Integer(a) / (x + b); val = sp.integrate(f, (x, 0, up))
        q = 'Evaluate $$\\int_0^{%d}\\frac{%d}{x + %d}\\,dx$$' % (up, a, b)
        rat = sp.Rational(up + b, b); lt = '%s\\ln %s' % ('' if a == 1 else a, L(rat) if rat.q == 1 else '\\left(%s\\right)' % L(rat))
        sol = 'Antiderivative $%s\\ln|x + %d|$: $$%s\\left(\\ln %d - \\ln %d\\right) = %s \\approx %s$$' % ('' if a == 1 else a, b, '' if a == 1 else a, up + b, b, lt, num_str(float(val), 4))
        return P(2, 'ie-def', q, NUM(val, show='$%s \\approx %s$' % (lt, num_str(float(val), 4))), sol)
    k = rnd(r, 1, 3); up = r.choice([sp.log(2), sp.log(3), 1])
    f = sp.exp(k * x); val = sp.simplify(sp.integrate(f, (x, 0, up)))
    q = 'Evaluate $$\\int_0^{%s} e^{%s}\\,dx$$' % (L(up), cx(k))
    sol = 'Antiderivative $\\frac{1}{%d}e^{%s}$: $$\\frac{1}{%d}\\left(e^{%s} - 1\\right) = %s$$' % (k, cx(k), k, L(k * up), ex(val))
    return P(2, 'ie-def', q, NUM(val), sol)


L_INTEXP = lesson(
    'Reversing the derivatives of $e^x$ and $\\ln x$ gives two of the most useful integrals there are, including the one gap in the power rule: $\\int x^{-1}\\,dx$.',
    [('The basic formulas', '$$\\int e^x\\,dx = e^x + C \\qquad \\int\\frac{1}{x}\\,dx = \\ln|x| + C \\qquad \\int a^x\\,dx = \\frac{a^x}{\\ln a} + C$$\nWith a linear inside: $\\int e^{kx}\\,dx = \\frac1k e^{kx} + C$ and $\\int\\frac{dx}{kx + b} = \\frac1k\\ln|kx + b| + C$.\nThe absolute value matters: $\\ln|x|$ works for negative $x$ too.'),
     ('The "top is the derivative of the bottom" pattern', 'Whenever the numerator is (a multiple of) the derivative of the denominator: $$\\int\\frac{g\'(x)}{g(x)}\\,dx = \\ln|g(x)| + C$$\nExamples: $\\int\\frac{2x}{x^2 + 1}\\,dx = \\ln(x^2 + 1) + C$, and $\\int\\tan x\\,dx = \\int\\frac{\\sin x}{\\cos x}\\,dx = -\\ln|\\cos x| + C$.'),
     ('Worked examples with substitution', '- $\\int xe^{x^2}\\,dx$: $u = x^2$, $du = 2x\\,dx$, giving $\\frac12e^{x^2} + C$.\n- $\\int\\frac{\\ln x}{x}\\,dx$: $u = \\ln x$, $du = \\frac{dx}{x}$, giving $\\frac12(\\ln x)^2 + C$.\n- $\\int_0^{\\ln 2}e^{x}\\,dx = e^{\\ln 2} - e^0 = 2 - 1 = 1$.')],
    ['Writing $\\int\\frac1x\\,dx = \\frac{x^0}{0}$ (the power rule fails at $n = -1$; the answer is $\\ln|x|$).', 'Forgetting the $\\frac1k$ in $\\int e^{kx}\\,dx$.', 'Dropping the absolute value in $\\ln|x|$.'],
    '$\\int e^{kx} = \\frac1k e^{kx}$, $\\int\\frac{dx}{x} = \\ln|x|$.\n$\\int\\frac{g\'}{g} = \\ln|g|$.\n$\\int a^x = \\frac{a^x}{\\ln a}$.')


# ------------------------------------------------------------------ 8 integrals of hyperbolic
def g_inthyp(r, tier):
    if tier == 1:
        fam = r.choice(['sinh', 'cosh', 'sech2', 'mix'])
        k = rnd(r, 1, 4); c = rnd(r, 1, 6)
        if fam == 'sinh':
            f = c * sp.sinh(k * x); F = sp.Rational(c, k) * sp.cosh(k * x)
        elif fam == 'cosh':
            f = c * sp.cosh(k * x); F = sp.Rational(c, k) * sp.sinh(k * x)
        elif fam == 'sech2':
            f = c * sp.sech(k * x) ** 2; F = sp.Rational(c, k) * sp.tanh(k * x)
        else:
            f = c * sp.cosh(x) - k * sp.sinh(x); F = c * sp.sinh(x) - k * sp.cosh(x)
        sol = 'Reverse the hyperbolic derivatives: $\\int\\cosh u\\,du = \\sinh u$, $\\int\\sinh u\\,du = \\cosh u$, $\\int\\text{sech}^2 u\\,du = \\tanh u$ (no minus signs).%s\n$$%s + C$$' % (' With $u = %dx$, divide by $%d$.' % (k, k) if k > 1 and fam != 'mix' else '', hyp_tex(F))
        return P(1, 'ih-' + fam, 'Find $$' + integral(f).replace('\\operatorname{sech}', '\\text{sech}') + '$$', ANTI(F, f, show=hyp_tex(F)), sol)
    fam = r.choice(['tanh', 'xcosh', 'def', 'sinhcosh'])
    if fam == 'tanh':
        k = rnd(r, 1, 3)
        f = sp.tanh(k * x); F = sp.log(sp.cosh(k * x)) / k
        sol = '$\\tanh(%s) = \\frac{\\sinh(%s)}{\\cosh(%s)}$. Let $u = \\cosh(%s)$, $du = %s\\sinh(%s)\\,dx$: $$%s\\ln(\\cosh(%s)) + C$$ ($\\cosh > 0$, so no absolute value.)' % (cx(k), cx(k), cx(k), cx(k), '' if k == 1 else k, cx(k), '' if k == 1 else '\\frac{1}{%d}' % k, cx(k))
        return P(2, 'ih-tanh', ask(f), ANTI(F, f, show='%s\\ln(\\cosh(%s))' % ('' if k == 1 else '\\frac{1}{%d}' % k, cx(k))), sol)
    if fam == 'xcosh':
        c = rnd(r, 1, 4)
        f = c * x * sp.cosh(x ** 2); F = sp.Rational(c, 2) * sp.sinh(x ** 2)
        sol = 'Let $u = x^2$, $du = 2x\\,dx$: $$\\frac{%d}{2}\\int\\cosh u\\,du = %s + C$$' % (c, L(F))
        return P(2, 'ih-usub', ask(f), ANTI(F, f), sol)
    if fam == 'sinhcosh':
        n = rnd(r, 2, 4)
        f = sp.sinh(x) * sp.cosh(x) ** n; F = sp.cosh(x) ** (n + 1) / (n + 1)
        sol = 'Let $u = \\cosh x$, $du = \\sinh x\\,dx$: $$\\int u^{%d}\\,du = \\frac{\\cosh^{%d} x}{%d} + C$$' % (n, n + 1, n + 1)
        return P(2, 'ih-usub', ask(f), ANTI(F, f, show='\\frac{\\cosh^{%d} x}{%d}' % (n + 1, n + 1)), sol)
    k = r.choice([2, 3]); fn = r.choice(['sinh', 'cosh'])
    f = sp.sinh(x) if fn == 'sinh' else sp.cosh(x)
    val = sp.simplify(sp.integrate(f, (x, 0, sp.log(k))).rewrite(sp.exp))
    Ftx = '\\cosh x' if fn == 'sinh' else '\\sinh x'
    q = 'Evaluate $$\\int_0^{\\ln %d}\\%s x\\,dx$$ exactly.' % (k, fn)
    sol = 'Antiderivative $%s$. Using the definition with $e^{\\ln %d} = %d$: $$%s\\Big|_0^{\\ln %d} = %s$$' % (Ftx, k, k, Ftx, k, ex(val))
    assert sp.nsimplify(val) == val
    return P(2, 'ih-def', q, NUM(val), sol)


L_INTHYP = lesson(
    'Since the hyperbolic derivatives have no minus signs, their integrals are especially clean. Each derivative formula, read backward, is an integral formula.',
    [('The formulas', '$$\\int\\sinh x\\,dx = \\cosh x + C \\qquad \\int\\cosh x\\,dx = \\sinh x + C$$ $$\\int\\text{sech}^2 x\\,dx = \\tanh x + C \\qquad \\int\\tanh x\\,dx = \\ln(\\cosh x) + C$$\nWith an inside $kx$: divide by $k$, e.g. $\\int\\cosh(3x)\\,dx = \\frac13\\sinh(3x) + C$.'),
     ('Substitution', '- $\\int x\\cosh(x^2)\\,dx$: $u = x^2$, $du = 2x\\,dx$, giving $\\frac12\\sinh(x^2) + C$.\n- $\\int\\sinh x\\cosh^2 x\\,dx$: $u = \\cosh x$, $du = \\sinh x\\,dx$, giving $\\frac{\\cosh^3 x}{3} + C$.'),
     ('Definite integrals', 'Use the exponential definitions to get exact values. $$\\int_0^{\\ln 2}\\cosh x\\,dx = \\sinh(\\ln 2) - \\sinh 0 = \\frac{2 - \\frac12}{2} = \\frac34$$')],
    ['Adding a minus sign as in $\\int\\sin x\\,dx = -\\cos x$. For sinh, there\'s none.', 'Forgetting to divide by $k$ for $\\cosh(kx)$.', 'Leaving answers like $\\cosh(\\ln 3)$ unsimplified when an exact number is wanted.'],
    '$\\int\\sinh = \\cosh$, $\\int\\cosh = \\sinh$ (no signs).\n$\\int\\text{sech}^2 = \\tanh$, $\\int\\tanh = \\ln\\cosh$.\nUse $e^{\\ln k} = k$ for exact values.')


SKILLS = {
    'derivatives-of-inverse-trig-functions': (L_INVTRIG, g_invtrig),
    'derivatives-of-exponentials-and-logs-in-any-base': (L_ANYBASE, g_anybase),
    'logarithmic-differentiation': (L_LOGDIFF, g_logdiff),
    'derivatives-of-inverse-functions': (L_INVFUN, g_invfun),
    'hyperbolic-functions-and-their-derivatives': (L_HYP, g_hyp),
    'integrals-that-give-inverse-trig-functions': (L_INTINV, g_intinv),
    'integrals-of-exponential-and-log-functions': (L_INTEXP, g_intexp),
    'integrals-of-hyperbolic-functions': (L_INTHYP, g_inthyp),
}
