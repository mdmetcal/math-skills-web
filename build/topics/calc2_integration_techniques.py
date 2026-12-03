"""Calculus 2 · Integration techniques: lessons and problem generators."""
import math
import sympy as sp
from framework import *

TOPIC = 'integration-techniques'
A = sp.Abs
S = sp.sqrt
pi = sp.pi


def ask(f):
    return 'Find $$' + integral(f) + '$$'


def _lim(v):
    return v if isinstance(v, str) else L(v)


def ask_def(f, a, b):
    return 'Evaluate $$' + integral(f, _lim(a), _lim(b)) + '$$'


# =====================================================================
# 1. Integration by parts
# =====================================================================
def g_parts(r, tier):
    if tier == 1:
        fam = r.choice(['exp', 'trig', 'log'])
        if fam == 'exp':
            a, b, c = r.choice([1, 2, 3, 4]), r.randint(-4, 4), r.choice([1, 2, 3, -1, -2])
            u = a * x + b; dv = sp.exp(c * x); v = dv / c
            f = u * dv; rest = sp.integrate(a * v, x); F = u * v - rest
            sol = ('Pick $u = %s$ because it gets simpler when you differentiate it, and $dv = %s\\,dx$.\n'
                   'Then $du = %s\\,dx$ and $v = %s$.\n'
                   'Apply $\\int u\\,dv = uv - \\int v\\,du$:\n$$%s = %s - %s$$\n'
                   'The leftover integral is easy: $%s = %s$.\n'
                   'So $$%s = %s + C$$') % (L(u), L(dv), a, L(v), integral(f), L(u * v), integral(a * v), integral(a * v), L(rest), integral(f), L(sp.simplify(F)))
            return P(1, 'parts-exp', ask(f), ANTI(F, f, show=L(sp.simplify(F))), sol)
        if fam == 'trig':
            a, b, c = r.choice([1, 2, 3]), r.randint(-3, 3), r.choice([1, 2, 3])
            trig = r.choice([sp.sin, sp.cos])
            u = a * x + b; dv = trig(c * x); v = sp.integrate(dv, x)
            f = u * dv; rest = sp.integrate(a * v, x); F = u * v - rest
            sol = ('Let $u = %s$ (a polynomial, which shrinks when differentiated) and $dv = %s\\,dx$.\n'
                   'Then $du = %s\\,dx$ and $v = %s$.\n'
                   'By parts: $$%s = %s - %s$$\n'
                   'The new integral is $%s = %s$. Watch the signs when you subtract it.\n'
                   'Answer: $$%s + C$$') % (L(u), L(dv), a, L(v), integral(f), L(u * v), integral(a * v), integral(a * v), L(rest), L(sp.expand(F)))
            return P(1, 'parts-trig', ask(f), ANTI(F, f, show=L(sp.expand(F))), sol)
        n = r.choice([0, 1, 2, 3]); k = r.choice([1, 1, 2, 3])
        f = k * x ** n * sp.log(x); u = sp.log(x); dv = k * x ** n; v = sp.integrate(dv, x)
        rest = sp.integrate(sp.simplify(v / x), x); F = u * v - rest
        sol = ('Here the log is the part to differentiate: $u = \\ln x$, $dv = %s\\,dx$.\n'
               'Then $du = \\frac{1}{x}\\,dx$ and $v = %s$.\n'
               'By parts: $$%s = %s - %s$$\n'
               'Simplify the leftover integrand to $%s$, which integrates to $%s$.\n'
               'Answer: $$%s + C$$') % (L(dv), L(v), integral(f), L(u * v), integral(sp.Mul(v, 1 / x, evaluate=False)), L(sp.simplify(v / x)), L(rest), L(sp.expand(F)))
        return P(1, 'parts-log', ask(f), ANTI(F, f, show=L(sp.expand(F))), sol)
    fam = r.choice(['cyclic', 'arctan', 'xsec2', 'definite', 'cyclic'])
    if fam == 'cyclic':
        a, b = r.choice([1, 2, 3]), r.choice([1, 2, 3])
        trig = r.choice([sp.sin, sp.cos])
        f = sp.exp(a * x) * trig(b * x); F = sp.simplify(sp.integrate(f, x))
        other = sp.cos if trig == sp.sin else sp.sin
        sol = ('This one is "cyclic": integrating by parts twice brings the original integral back.\n'
               'Call the integral $I$. Use $u = %s$, $dv = e^{%s}\\,dx$ both times.\n'
               'After the first round you get a new integral with $%s(%sx)$; after the second round, the original $I$ appears again with a coefficient.\n'
               'Collect: $I + %sI = (\\text{boundary terms})$, so $%s\\,I = \\ldots$\n'
               'Solving for $I$ gives $$%s + C$$\n'
               'Shortcut to remember: $\\int e^{ax}\\sin(bx)\\,dx = \\frac{e^{ax}(a\\sin bx - b\\cos bx)}{a^2+b^2}$ and $\\int e^{ax}\\cos(bx)\\,dx = \\frac{e^{ax}(a\\cos bx + b\\sin bx)}{a^2+b^2}$.') % (
            L(trig(b * x)), L(a * x), 'cos' if trig == sp.sin else 'sin', b if b != 1 else '', L(sp.Rational(b * b, a * a)), L(1 + sp.Rational(b * b, a * a)), L(F))
        sol = sol.replace('$cos(', '$\\cos(').replace('$sin(', '$\\sin(')
        return P(2, 'parts-cyclic', ask(f), ANTI(F, f, show=L(F)), sol)
    if fam == 'arctan':
        k = r.choice([1, 2, 3, 4])
        f = sp.atan(k * x); F = x * sp.atan(k * x) - sp.log(1 + k ** 2 * x ** 2) / (2 * k)
        sol = ('There is only one factor, so pair it with $dv = dx$: $u = %s$, $dv = dx$.\n'
               'Then $du = %s\\,dx$ and $v = x$.\n'
               'By parts: $$%s = x%s - %s$$\n'
               'For the last integral use $w = 1 + %s$, $dw = %s\\,dx$: it equals $%s$.\n'
               'Answer: $$%s + C$$') % (L(f), L(sp.diff(f, x)), integral(f), L(f), integral(x * sp.diff(f, x)), L(k ** 2 * x ** 2), L(2 * k ** 2 * x), L(sp.log(1 + k ** 2 * x ** 2) / (2 * k)), L(F))
        return P(2, 'parts-inverse', ask(f), ANTI(F, f), sol)
    if fam == 'xsec2':
        k = r.choice([1, 2, 3])
        f = x * sp.sec(k * x) ** 2; F = x * sp.tan(k * x) / k + sp.log(A(sp.cos(k * x))) / k ** 2
        sol = ('Let $u = x$ and $dv = %s\\,dx$, so $du = dx$ and $v = %s$.\n'
               'By parts: $$%s = %s - %s$$\n'
               'Since $\\int \\tan(%sx)\\,dx = -\\frac{1}{%s}\\ln|\\cos(%sx)|$, the answer is $$%s + C$$') % (
            L(sp.sec(k * x) ** 2), L(sp.tan(k * x) / k), integral(f), L(x * sp.tan(k * x) / k), integral(sp.tan(k * x) / k), k if k > 1 else '', k, k if k > 1 else '', L(F))
        return P(2, 'parts-xsec2', ask(f), ANTI(F, f, pts=[0.11, 0.2, 0.3, 0.4, 0.5]), sol)
    c = r.choice([1, 2, -1]); bnd = r.choice([1, 2])
    f = x * sp.exp(c * x); F = sp.integrate(f, x); val = sp.simplify(F.subs(x, bnd) - F.subs(x, 0))
    sol = ('First find the antiderivative by parts with $u = x$, $dv = e^{%s}\\,dx$: $$%s = %s + C$$\n'
           'Now evaluate from $0$ to $%s$: $$\\left[%s\\right]_0^{%s} = %s$$') % (L(c * x), integral(f), L(sp.simplify(F)), bnd, L(sp.simplify(F)), bnd, L(val) + (r' \approx ' + num_str(float(val), 4)))
    return P(2, 'parts-definite', ask_def(f, 0, bnd), NUM(val), sol)


L_PARTS = {
    'intro': 'Integration by parts is the product rule run backwards. It turns an integral you can\'t do into one you can, by trading one factor for its derivative and the other for its antiderivative.',
    'sections': [
        {'h': 'Where it comes from', 'body': 'The product rule says $(uv)\' = u\'v + uv\'$. Integrate both sides and rearrange:\n$$\\int u\\,dv = uv - \\int v\\,du$$\nSo if a product is hard to integrate, you can split it into $u$ (which you will differentiate) and $dv$ (which you will integrate), and hope the new integral $\\int v\\,du$ is easier.'},
        {'h': 'Choosing u', 'body': 'Choose $u$ to be the factor that gets **simpler when differentiated**, and $dv$ the factor you can **integrate easily**. A handy priority list for $u$ is **LIATE**: **L**ogs, **I**nverse trig, **A**lgebraic (polynomials), **T**rig, **E**xponentials. Whatever comes first in that list is usually your $u$.\nExamples: in $\\int x e^{x}\\,dx$, $u = x$. In $\\int x^2\\ln x\\,dx$, $u = \\ln x$ (log beats algebraic).'},
        {'h': 'The method', 'body': '1. Split the integrand into $u$ and $dv$ (everything else, including $dx$).\n2. Compute $du$ (differentiate $u$) and $v$ (integrate $dv$; skip the $+C$ here).\n3. Write $uv - \\int v\\,du$.\n4. Do the new integral. If it\'s still a product of a polynomial and something, you may need parts again.\n5. Add $+C$ at the end.'},
        {'h': 'Two special cases', 'body': '**Only one factor**, like $\\int \\ln x\\,dx$ or $\\int \\arctan x\\,dx$: let $u$ be the whole thing and $dv = dx$.\n**Cyclic integrals**, like $\\int e^{x}\\sin x\\,dx$: after doing parts twice, the original integral reappears. Call it $I$, move it to one side, and solve for $I$ algebraically.'},
    ],
    'mistakes': ['Choosing $u = e^{x}$ and $dv = x\\,dx$ in $\\int xe^x\\,dx$. The new integral gets **harder** ($x^2$ appears). If that happens, swap your choices.',
                 'Dropping the minus sign in $uv - \\int v\\,du$, especially when $v$ itself is negative (like $v = -\\cos x$).',
                 'Forgetting that $v$ must come from integrating $dv$ exactly, including constants: if $dv = e^{3x}dx$, then $v = \\tfrac13 e^{3x}$, not $e^{3x}$.'],
    'summary': '$\\int u\\,dv = uv - \\int v\\,du$\nPick $u$ by LIATE (logs, inverse trig, algebraic, trig, exponential).\nOne factor only: $dv = dx$.\nIf the original integral comes back, solve for it.',
}

# =====================================================================
# 2. Repeated parts / tabular method
# =====================================================================
def tabular_sol(poly, dv, f, F):
    ders = [poly]
    while ders[-1] != 0:
        ders.append(sp.diff(ders[-1], x))
    ints = [dv]
    for _ in range(len(ders) - 1):
        ints.append(sp.integrate(ints[-1], x))
    rows = []
    for i in range(len(ders)):
        sign = '+' if i % 2 == 0 else '-'
        rows.append('| %s | $%s$ | $%s$ |' % (('$%s$' % sign) if i < len(ders) - 1 else '', L(ders[i]), L(ints[i])))
    table = '| sign | differentiate $u$ | integrate $dv$ |\n|---|---|---|\n' + '\n'.join(rows)
    terms = []
    for i in range(len(ders) - 1):
        t = ders[i] * ints[i + 1] * (1 if i % 2 == 0 else -1)
        terms.append(t)
    return ('The polynomial $%s$ needs to be differentiated down to zero, so use the **tabular method** (repeated integration by parts).\n'
            'Differentiate $u = %s$ in one column until you hit 0, integrate $dv = %s$ in the other, and alternate signs $+,-,+,\\ldots$\n%s\n'
            'Multiply each entry in the left column by the entry **one row down** in the right column, with that row\'s sign, and add:\n$$%s = %s + C$$\n'
            'Simplified: $$%s + C$$') % (L(poly), L(poly), L(dv), table, integral(f), ' + '.join(L(t) for t in terms).replace('+ -', '- '), L(F))


def g_tabular(r, tier):
    if tier == 1:
        n = 2; c = r.choice([1, 2, 3, -1])
        lead = r.choice([1, 1, 2, 3]); poly = lead * x ** 2 + r.choice([0, 0, 1, -1, 2]) * x
        dv = r.choice([sp.exp(c * x), sp.sin(abs(c) * x), sp.cos(abs(c) * x)])
    else:
        poly = r.choice([x ** 3, 2 * x ** 3, x ** 3 - x, x ** 3 + 2 * x ** 2, x ** 2 + 3 * x + 1, x ** 4])
        c = r.choice([1, 2, -1]); dv = r.choice([sp.exp(c * x), sp.sin(abs(c) * x), sp.cos(abs(c) * x)])
    f = poly * dv; F = sp.integrate(f, x)
    Fs = sp.collect(sp.expand(F), [sp.exp(c * x), sp.sin(abs(c) * x), sp.cos(abs(c) * x)])
    typ = 'tab-exp' if dv.func == sp.exp else 'tab-trig'
    return P(tier, typ, ask(f), ANTI(F, f, show=L(Fs)), tabular_sol(poly, dv, f, Fs))


L_TABULAR = {
    'intro': 'When the polynomial in an integration-by-parts problem has degree 2 or more, you have to apply parts again and again. The tabular method organizes all of those rounds into one quick table.',
    'sections': [
        {'h': 'Why parts repeats', 'body': 'In $\\int x^2e^{x}\\,dx$, one round of parts with $u = x^2$ leaves $\\int 2x\\,e^{x}\\,dx$. That still needs parts, which leaves $\\int 2e^{x}\\,dx$. Each round lowers the power of $x$ by one, so a degree-$n$ polynomial needs $n$ rounds.'},
        {'h': 'The table', 'body': 'Make two columns. In the left, write $u$ (the polynomial) and keep **differentiating** until you reach $0$. In the right, write $dv$ and keep **integrating**, one step per row. Attach alternating signs $+, -, +, -, \\ldots$ to the rows.\nThen multiply each left entry by the right entry **one row below it**, use the sign of the left entry\'s row, and add everything up. That sum is the answer (plus $C$).'},
        {'h': 'When it works', 'body': 'The tabular method works when one factor differentiates down to zero (a polynomial) and the other is easy to integrate repeatedly ($e^{kx}$, $\\sin kx$, $\\cos kx$). It does **not** directly work for $\\ln x$ or cyclic integrals like $e^x\\sin x$, because nothing reaches zero.'},
    ],
    'mistakes': ['Multiplying straight across instead of diagonally (left entry times the right entry one row down).',
                 'Losing the alternating signs, especially when the integrals in the right column are already negative (like $-\\cos x$).',
                 'Integrating $e^{kx}$ or $\\sin kx$ without dividing by $k$ each time, so the powers of $k$ come out wrong.'],
    'summary': 'Left column: differentiate the polynomial to 0. Right column: integrate $dv$ repeatedly.\nSigns alternate $+,-,+,\\ldots$\nMultiply diagonally (left times one row down on the right) and add.',
}

# =====================================================================
# 3. Powers of sine and cosine
# =====================================================================
u = sp.Symbol('u')


def g_sincos(r, tier):
    if tier == 1:
        a = r.choice([1, 1, 2])
        if r.random() < 0.5:
            k = r.choice([1, 1, 2]); n = r.choice([0, 1, 2, 3, 4])
            f = sp.sin(a * x) ** (2 * k + 1) * sp.cos(a * x) ** n
            G = -sp.integrate(sp.expand((1 - u ** 2) ** k * u ** n), u) / a
            F = G.subs(u, sp.cos(a * x))
            sol = ('The power of sine is **odd**, so peel off one $\\sin(%s)$ and convert the rest to cosines with $\\sin^2 = 1 - \\cos^2$:\n'
                   '$$%s = (1-\\cos^2(%s))^{%d}\\cos^{%d}(%s)\\,\\sin(%s)$$\n'
                   'Substitute $u = \\cos(%s)$, $du = -%s\\sin(%s)\\,dx$:\n$$%s = -\\frac{1}{%d}\\int (1-u^2)^{%d}u^{%d}\\,du = %s$$\n'
                   'Back-substitute $u = \\cos(%s)$: $$%s + C$$') % (
                L(a * x), L(f), L(a * x), k, n, L(a * x), L(a * x), L(a * x), a if a > 1 else '', L(a * x), integral(f), a, k, n, L(G), L(a * x), L(F))
            return P(1, 'sincos-oddsin', ask(f), ANTI(F, f), sol.replace('\\frac{1}{1}', ''))
        k = r.choice([1, 1, 2]); n = r.choice([0, 1, 2, 3, 4])
        f = sp.cos(a * x) ** (2 * k + 1) * sp.sin(a * x) ** n
        G = sp.integrate(sp.expand((1 - u ** 2) ** k * u ** n), u) / a
        F = G.subs(u, sp.sin(a * x))
        sol = ('The power of cosine is **odd**, so save one $\\cos(%s)$ and convert the rest with $\\cos^2 = 1 - \\sin^2$:\n'
               '$$%s = (1-\\sin^2(%s))^{%d}\\sin^{%d}(%s)\\,\\cos(%s)$$\n'
               'Substitute $u = \\sin(%s)$, $du = %s\\cos(%s)\\,dx$:\n$$%s = \\frac{1}{%d}\\int (1-u^2)^{%d}u^{%d}\\,du = %s$$\n'
               'Back-substitute: $$%s + C$$') % (
            L(a * x), L(f), L(a * x), k, n, L(a * x), L(a * x), L(a * x), a if a > 1 else '', L(a * x), integral(f), a, k, n, L(G), L(F))
        return P(1, 'sincos-oddcos', ask(f), ANTI(F, f), sol.replace('\\frac{1}{1}', ''))
    fam = r.choice(['even', 'even', 'wallis'])
    if fam == 'even':
        f = r.choice([sp.sin(x) ** 2, sp.cos(x) ** 2, sp.sin(2 * x) ** 2, sp.cos(3 * x) ** 2, sp.sin(x) ** 2 * sp.cos(x) ** 2,
                      sp.cos(x) ** 4, sp.sin(x) ** 4, sp.sin(x) ** 2 * sp.cos(x) ** 4, sp.cos(2 * x) ** 4])
        F = sp.integrate(sp.expand(sp.fu(f, measure=lambda e: e.count_ops())), x) if False else sp.integrate(f, x)
        Fshow = sp.simplify(sp.integrate(sp.expand(sp.fu(f)), x))
        sol = ('Both powers are **even**, so substitution won\'t work. Use the half-angle (power-reducing) identities:\n'
               '$$\\sin^2\\theta = \\frac{1-\\cos 2\\theta}{2}, \\qquad \\cos^2\\theta = \\frac{1+\\cos 2\\theta}{2}, \\qquad \\sin\\theta\\cos\\theta = \\tfrac12\\sin 2\\theta$$\n'
               'Rewrite until every term is a single sine or cosine to the first power (apply the identities again if a $\\cos^2(2x)$ appears):\n$$%s = %s$$\n'
               'Integrate term by term: $$%s + C$$') % (L(f), L(sp.expand(sp.fu(f))), L(Fshow))
        return P(2, 'sincos-even', ask(f), ANTI(F, f, show=L(Fshow)), sol)
    n = r.choice([2, 3, 4, 5, 6])
    f = sp.sin(x) ** n; val = sp.integrate(f, (x, 0, pi / 2))
    sol = ('You can find the antiderivative with the identities above, but for $\\int_0^{\\pi/2}$ there is a faster route, the **reduction formula**:\n'
           '$$\\int_0^{\\pi/2}\\sin^n x\\,dx = \\frac{n-1}{n}\\int_0^{\\pi/2}\\sin^{n-2}x\\,dx$$\n'
           'with $\\int_0^{\\pi/2}1\\,dx = \\frac{\\pi}{2}$ and $\\int_0^{\\pi/2}\\sin x\\,dx = 1$.\n'
           'Applying it for $n = %d$ gives $$%s$$') % (n, L(val) + r' \approx ' + num_str(float(val), 4))
    return P(2, 'sincos-wallis', ask_def(f, 0, pi / 2), NUM(val), sol)


L_SINCOS = {
    'intro': 'Integrals like $\\int \\sin^3x\\cos^2x\\,dx$ look hopeless until you notice that one trig identity, $\\sin^2 + \\cos^2 = 1$, lets you set up a simple substitution.',
    'sections': [
        {'h': 'The idea', 'body': 'If you have one spare $\\sin x$ next to a function of $\\cos x$, then $u = \\cos x$ works, because $du = -\\sin x\\,dx$ soaks up the spare sine. The trick is to **manufacture** that spare factor and turn everything else into the other function.'},
        {'h': 'Odd power: save one, convert the rest', 'body': '**If the power of sine is odd:** split off one $\\sin x$, convert the remaining (even) power using $\\sin^2x = 1-\\cos^2x$, and let $u = \\cos x$.\n**If the power of cosine is odd:** split off one $\\cos x$, convert using $\\cos^2x = 1-\\sin^2x$, and let $u = \\sin x$.\nIf both are odd, either choice works.'},
        {'h': 'Both powers even: reduce the powers', 'body': 'Substitution fails when both powers are even. Instead use the power-reducing identities\n$$\\sin^2x = \\frac{1-\\cos 2x}{2}, \\qquad \\cos^2x = \\frac{1+\\cos 2x}{2}, \\qquad \\sin x\\cos x = \\tfrac12\\sin 2x$$\nApply them repeatedly until every term is a first power of sine or cosine, then integrate term by term.'},
        {'h': 'Inner multiples', 'body': 'Everything works the same with $\\sin(ax)$ and $\\cos(ax)$; just remember $du = a\\cos(ax)\\,dx$ (or $-a\\sin(ax)\\,dx$), so a factor of $\\frac1a$ appears.'},
    ],
    'mistakes': ['Trying $u = \\cos x$ when the power of sine is even: there\'s no spare $\\sin x$ to make $du$.',
                 'Forgetting the minus sign in $du = -\\sin x\\,dx$.',
                 'Writing $\\sin^2 x = \\frac{1-\\cos x}{2}$ instead of $\\frac{1-\\cos 2x}{2}$.'],
    'summary': 'Odd sine power: keep one $\\sin x$, $u=\\cos x$.\nOdd cosine power: keep one $\\cos x$, $u = \\sin x$.\nBoth even: half-angle identities, repeat as needed.',
}

# =====================================================================
# 4. Powers of tangent and secant
# =====================================================================
def _pw(fn, n):
    return '' if n == 0 else '%s x\\,' % fn if n == 1 else '%s^{%d}x\\,' % (fn, n)


def g_tansec(r, tier):
    if tier == 1:
        if r.random() < 0.5:
            j = r.choice([1, 2]); m = r.choice([1, 2, 3, 4])
            f = sp.tan(x) ** m * sp.sec(x) ** (2 * j)
            G = sp.integrate(sp.expand(u ** m * (1 + u ** 2) ** (j - 1)), u); F = G.subs(u, sp.tan(x))
            sol = ('The power of secant is **even**, so save $\\sec^2x$ (it is the derivative of $\\tan x$) and convert the rest with $\\sec^2x = 1 + \\tan^2x$.\n'
                   '$$%s = %s\\sec^2x$$\n'
                   'Let $u = \\tan x$, $du = \\sec^2x\\,dx$: $$\\int u^{%d}(1+u^2)^{%d}\\,du = %s$$\n'
                   'Back-substitute: $$%s + C$$') % (L(f), _pw('\\tan', m) + ('(1+\\tan^2x)^{%d}\\,' % (j - 1) if j > 1 else ''), m, j - 1, L(G), L(F))
            return P(1, 'tansec-evensec', ask(f), ANTI(F, f), sol)
        k = r.choice([0, 1]); n = r.choice([1, 2, 3])
        f = sp.tan(x) ** (2 * k + 1) * sp.sec(x) ** n
        G = sp.integrate(sp.expand((u ** 2 - 1) ** k * u ** (n - 1)), u); F = G.subs(u, sp.sec(x))
        sol = ('The power of tangent is **odd**, so save $\\sec x\\tan x$ (the derivative of $\\sec x$) and convert the remaining tangents with $\\tan^2x = \\sec^2x - 1$.\n'
               '$$%s = %s(\\sec x\\tan x)$$\n'
               'Let $u = \\sec x$, $du = \\sec x\\tan x\\,dx$: $$\\int (u^2-1)^{%d}u^{%d}\\,du = %s$$\n'
               'Back-substitute: $$%s + C$$') % (L(f), ('(\\sec^2x-1)^{%d}\\,' % k if k else '') + _pw('\\sec', n - 1), k, n - 1, L(G), L(F))
        return P(1, 'tansec-oddtan', ask(f), ANTI(F, f), sol)
    fam = r.choice(['tan2', 'tan3', 'sec3', 'tan4', 'def'])
    if fam == 'tan2':
        c = r.choice([1, 2, 3]); f = c * sp.tan(x) ** 2; F = c * (sp.tan(x) - x)
        sol = ('Use $\\tan^2 x = \\sec^2 x - 1$: $$%s = %s$$ and $\\int \\sec^2x\\,dx = \\tan x$. Answer: $$%s + C$$') % (integral(f), integral(c * (sp.sec(x) ** 2 - 1)), L(F))
        return P(2, 'tansec-tan2', ask(f), ANTI(F, f), sol)
    if fam == 'tan3':
        f = sp.tan(x) ** 3; F = sp.tan(x) ** 2 / 2 + sp.log(A(sp.cos(x)))
        sol = ('Write $\\tan^3x = \\tan x(\\sec^2x - 1) = \\tan x\\sec^2 x - \\tan x$.\n'
               'First piece: $u = \\tan x$ gives $\\frac{\\tan^2x}{2}$. Second piece: $\\int \\tan x\\,dx = -\\ln|\\cos x|$.\n'
               'So $$%s = %s + C$$ (equivalently $\\frac{\\tan^2x}{2} - \\ln|\\sec x| + C$).') % (integral(f), L(F))
        return P(2, 'tansec-tan3', ask(f), ANTI(F, f), sol)
    if fam == 'sec3':
        f = sp.sec(x) ** 3; F = (sp.sec(x) * sp.tan(x) + sp.log(A(sp.sec(x) + sp.tan(x)))) / 2
        sol = ('This is the classic one that needs **integration by parts**: $u = \\sec x$, $dv = \\sec^2x\\,dx$, so $du = \\sec x\\tan x\\,dx$, $v = \\tan x$.\n'
               '$$I = \\sec x\\tan x - \\int \\sec x\\tan^2x\\,dx = \\sec x\\tan x - \\int \\sec x(\\sec^2x-1)\\,dx = \\sec x\\tan x - I + \\int\\sec x\\,dx$$\n'
               'So $2I = \\sec x\\tan x + \\ln|\\sec x+\\tan x|$, and $$I = %s + C$$') % L(F)
        return P(2, 'tansec-sec3', ask(f), ANTI(F, f), sol)
    if fam == 'tan4':
        f = sp.tan(x) ** 4; F = sp.tan(x) ** 3 / 3 - sp.tan(x) + x
        sol = ('Peel off $\\tan^2x = \\sec^2 x - 1$: $\\tan^4x = \\tan^2x\\sec^2x - \\tan^2x = \\tan^2x\\sec^2x - \\sec^2x + 1$.\n'
               'Integrate each piece: $\\frac{\\tan^3x}{3} - \\tan x + x$. Answer: $$%s + C$$') % L(F)
        return P(2, 'tansec-tan4', ask(f), ANTI(F, f), sol)
    m = r.choice([1, 2, 3]); f = sp.tan(x) ** m * sp.sec(x) ** 2; val = sp.Rational(1, m + 1)
    sol = ('Let $u = \\tan x$, $du = \\sec^2x\\,dx$. The limits change too: $x=0 \\to u=0$ and $x=\\frac{\\pi}{4} \\to u=1$.\n'
           '$$\\int_0^1 u^{%d}\\,du = \\frac{1}{%d} = %s$$') % (m, m + 1, L(val))
    return P(2, 'tansec-def', ask_def(f, 0, pi / 4), NUM(val), sol)


L_TANSEC = {
    'intro': 'Tangent and secant play the same game as sine and cosine, thanks to two derivative facts: $(\\tan x)\' = \\sec^2x$ and $(\\sec x)\' = \\sec x\\tan x$.',
    'sections': [
        {'h': 'The two moves', 'body': '**Even power of secant:** save one $\\sec^2x$, convert the rest of the secants with $\\sec^2x = 1+\\tan^2x$, and let $u = \\tan x$.\n**Odd power of tangent (and at least one secant):** save one $\\sec x\\tan x$, convert the remaining tangents with $\\tan^2x = \\sec^2x - 1$, and let $u = \\sec x$.'},
        {'h': 'The identities you need', 'body': '$$1 + \\tan^2x = \\sec^2x$$\n$$\\int \\tan x\\,dx = \\ln|\\sec x| + C = -\\ln|\\cos x| + C$$\n$$\\int \\sec x\\,dx = \\ln|\\sec x + \\tan x| + C$$'},
        {'h': 'When neither move works', 'body': 'Powers of tangent alone: peel off $\\tan^2x = \\sec^2x-1$ again and again. Odd powers of secant alone (like $\\sec^3x$): use integration by parts with $u = \\sec x$, $dv = \\sec^2x\\,dx$; the original integral comes back and you solve for it.'},
    ],
    'mistakes': ['Saving $\\sec^2 x$ when the secant power is odd: there\'s nothing left to convert evenly.',
                 'Mixing up the two derivatives: $\\frac{d}{dx}\\tan x = \\sec^2 x$, $\\frac{d}{dx}\\sec x = \\sec x\\tan x$.',
                 'Forgetting $\\int \\sec x\\,dx = \\ln|\\sec x+\\tan x|$. It shows up at the end of many of these.'],
    'summary': 'Even secant power: save $\\sec^2x$, $u = \\tan x$.\nOdd tangent power: save $\\sec x\\tan x$, $u = \\sec x$.\n$\\sec^3 x$: parts, then solve for the integral.',
}

# =====================================================================
# 5. Trig substitution, sqrt(a^2 - x^2)
# =====================================================================
def g_trigsub1(r, tier):
    a = r.choice([2, 3, 4, 5]); R = S(a ** 2 - x ** 2)
    head = ('The radical $\\sqrt{%d - x^2}$ has the form $\\sqrt{a^2-x^2}$ with $a = %d$, so let $x = %d\\sin\\theta$.\n'
            'Then $dx = %d\\cos\\theta\\,d\\theta$ and $\\sqrt{%d - x^2} = %d\\cos\\theta$.\n') % (a * a, a, a, a, a * a, a)
    back = 'Back-substitute with the triangle: $\\sin\\theta = \\frac{x}{%d}$, $\\cos\\theta = \\frac{\\sqrt{%d-x^2}}{%d}$, $\\theta = \\arcsin\\frac{x}{%d}$.\n' % (a, a * a, a, a)
    if tier == 1:
        fam = r.choice(['sqrt', 'x2', 'x2sqrt', 'pow32'])
        if fam == 'sqrt':
            f = R; F = x * R / 2 + sp.Rational(a * a, 2) * sp.asin(x / a)
            mid = 'The integral becomes $\\int %d\\cos^2\\theta\\,d\\theta = \\frac{%d}{2}(\\theta + \\sin\\theta\\cos\\theta)$.\n' % (a * a, a * a)
        elif fam == 'x2':
            f = x ** 2 / R; F = sp.Rational(a * a, 2) * sp.asin(x / a) - x * R / 2
            mid = 'The integral becomes $\\int %d\\sin^2\\theta\\,d\\theta = \\frac{%d}{2}(\\theta - \\sin\\theta\\cos\\theta)$.\n' % (a * a, a * a)
        elif fam == 'x2sqrt':
            f = 1 / (x ** 2 * R); F = -R / (a * a * x)
            mid = 'The integral becomes $\\int \\frac{%d\\cos\\theta}{%d\\sin^2\\theta\\cdot %d\\cos\\theta}\\,d\\theta = \\frac{1}{%d}\\int\\csc^2\\theta\\,d\\theta = -\\frac{1}{%d}\\cot\\theta$.\n' % (a, a * a, a, a * a, a * a)
        else:
            f = 1 / R ** 3; F = x / (a * a * R)
            mid = 'The integral becomes $\\int \\frac{%d\\cos\\theta}{%d\\cos^3\\theta}\\,d\\theta = \\frac{1}{%d}\\int\\sec^2\\theta\\,d\\theta = \\frac{1}{%d}\\tan\\theta$.\n' % (a, a ** 3, a * a, a * a)
        sol = head + mid + back + 'Answer: $$%s + C$$' % L(F)
        return P(1, 'ts1-' + fam, ask(f), ANTI(F, f, pts=[p * a for p in [0.1, 0.25, 0.4, 0.55, 0.7]]), sol)
    fam = r.choice(['area', 'sqrtx2', 'x3'])
    if fam == 'area':
        f = R; val = pi * a * a / 4
        sol = head + ('When $x = 0$, $\\theta = 0$; when $x = %d$, $\\theta = \\frac{\\pi}{2}$.\n'
                      '$$\\int_0^{\\pi/2} %d\\cos^2\\theta\\,d\\theta = \\frac{%d}{2}\\left[\\theta + \\sin\\theta\\cos\\theta\\right]_0^{\\pi/2} = %s$$\n'
                      'Check: this is a quarter of a circle of radius %d, whose area is $\\frac{\\pi(%d)^2}{4}$.') % (a, a * a, a * a, L(val) + r' \approx ' + num_str(float(val), 4), a, a)
        return P(2, 'ts1-area', ask_def(f, 0, a), NUM(val), sol)
    if fam == 'sqrtx2':
        f = R / x ** 2; F = -R / x - sp.asin(x / a)
        mid = 'The integral becomes $\\int \\frac{%d\\cos\\theta}{%d\\sin^2\\theta}%d\\cos\\theta\\,d\\theta = \\int\\cot^2\\theta\\,d\\theta = \\int(\\csc^2\\theta - 1)\\,d\\theta = -\\cot\\theta - \\theta$.\n' % (a, a * a, a)
        return P(2, 'ts1-sqrtx2', ask(f), ANTI(F, f, pts=[p * a for p in [0.1, 0.25, 0.4, 0.55, 0.7]]), head + mid + back + 'Answer: $$%s + C$$' % L(F))
    f = x ** 3 / R; F = -(x ** 2 + 2 * a * a) * R / 3
    mid = ('The integral becomes $\\int %d\\sin^3\\theta\\,d\\theta$. Odd power of sine: $\\int %d(1-\\cos^2\\theta)\\sin\\theta\\,d\\theta = %d\\left(-\\cos\\theta + \\frac{\\cos^3\\theta}{3}\\right)$.\n' % (a ** 3, a ** 3, a ** 3))
    return P(2, 'ts1-x3', ask(f), ANTI(F, f, pts=[p * a for p in [0.1, 0.25, 0.4, 0.55, 0.7]]), head + mid + back + 'Simplifying: $$%s + C$$\n(A plain substitution $w = %d - x^2$ also works here.)' % (L(F), a * a))


L_TRIGSUB1 = {
    'intro': 'A square root like $\\sqrt{a^2-x^2}$ is the side of a right triangle. Trig substitution uses that triangle to make the square root disappear.',
    'sections': [
        {'h': 'The substitution', 'body': 'For $\\sqrt{a^2 - x^2}$, let $$x = a\\sin\\theta, \\qquad dx = a\\cos\\theta\\,d\\theta$$\nThen $a^2 - x^2 = a^2(1-\\sin^2\\theta) = a^2\\cos^2\\theta$, so $\\sqrt{a^2-x^2} = a\\cos\\theta$. (We take $-\\frac{\\pi}{2}\\le\\theta\\le\\frac{\\pi}{2}$, where $\\cos\\theta\\ge 0$.)'},
        {'h': 'The method', 'body': '1. Spot $\\sqrt{a^2-x^2}$ (or $(a^2-x^2)^{3/2}$) and read off $a$.\n2. Substitute $x = a\\sin\\theta$, $dx = a\\cos\\theta\\,d\\theta$, $\\sqrt{a^2-x^2} = a\\cos\\theta$.\n3. Simplify to a trig integral and integrate (you\'ll often need $\\cos^2\\theta = \\frac{1+\\cos2\\theta}{2}$, written back as $\\frac{\\theta+\\sin\\theta\\cos\\theta}{2}$).\n4. Convert back using a right triangle with opposite side $x$, hypotenuse $a$, and adjacent side $\\sqrt{a^2-x^2}$.'},
        {'h': 'Going back to x', 'body': 'From the triangle: $$\\sin\\theta = \\frac{x}{a}, \\quad \\cos\\theta = \\frac{\\sqrt{a^2-x^2}}{a}, \\quad \\tan\\theta = \\frac{x}{\\sqrt{a^2-x^2}}, \\quad \\theta = \\arcsin\\frac{x}{a}$$\nFor a definite integral you can skip the back-substitution by changing the limits to $\\theta$ values instead.'},
    ],
    'mistakes': ['Forgetting to replace $dx$ with $a\\cos\\theta\\,d\\theta$.',
                 'Leaving the answer in terms of $\\theta$, or writing $\\sin(2\\theta)$ without converting it to $2\\sin\\theta\\cos\\theta$ first.',
                 'Using trig substitution when a simple $u$-substitution works, as in $\\int \\frac{x}{\\sqrt{a^2-x^2}}\\,dx$ (let $u = a^2 - x^2$).'],
    'summary': '$\\sqrt{a^2-x^2}$: $x = a\\sin\\theta$, $dx = a\\cos\\theta\\,d\\theta$, root $= a\\cos\\theta$.\nBack to $x$ with the triangle (opposite $x$, hypotenuse $a$).\nCheck first whether plain substitution is easier.',
}

# =====================================================================
# 6. Trig substitution, sqrt(a^2 + x^2) and sqrt(x^2 - a^2)
# =====================================================================
def g_trigsub2(r, tier):
    a = r.choice([2, 3, 4, 5])
    Rp = S(x ** 2 + a ** 2); Rm = S(x ** 2 - a ** 2)
    plus_head = ('This has $\\sqrt{x^2 + %d}$, the form $\\sqrt{x^2+a^2}$ with $a = %d$, so let $x = %d\\tan\\theta$: $dx = %d\\sec^2\\theta\\,d\\theta$ and $\\sqrt{x^2+%d} = %d\\sec\\theta$.\n') % (a * a, a, a, a, a * a, a)
    plus_back = 'Back to $x$ with the triangle: $\\tan\\theta = \\frac{x}{%d}$, $\\sec\\theta = \\frac{\\sqrt{x^2+%d}}{%d}$.\n' % (a, a * a, a)
    minus_head = ('This has $\\sqrt{x^2 - %d}$, the form $\\sqrt{x^2-a^2}$ with $a = %d$, so let $x = %d\\sec\\theta$: $dx = %d\\sec\\theta\\tan\\theta\\,d\\theta$ and $\\sqrt{x^2-%d} = %d\\tan\\theta$.\n') % (a * a, a, a, a, a * a, a)
    minus_back = 'Back to $x$: $\\sec\\theta = \\frac{x}{%d}$, $\\tan\\theta = \\frac{\\sqrt{x^2-%d}}{%d}$.\n' % (a, a * a, a)
    ptsm = [a + d for d in [0.3, 0.6, 1.0, 1.5, 2.2]]
    if tier == 1:
        fam = r.choice(['p1', 'p32', 'px2', 'm1', 'msqrt'])
        if fam == 'p1':
            f = 1 / Rp; F = sp.log(x + Rp)
            sol = plus_head + 'The integral becomes $\\int \\frac{%d\\sec^2\\theta}{%d\\sec\\theta}\\,d\\theta = \\int\\sec\\theta\\,d\\theta = \\ln|\\sec\\theta+\\tan\\theta|$.\n' % (a, a) + plus_back + \
                'So $\\ln\\left|\\frac{\\sqrt{x^2+%d}+x}{%d}\\right|$, and the constant $-\\ln %d$ can be absorbed into $C$: $$%s + C$$' % (a * a, a, a, L(F))
            return P(1, 'ts2-p1', ask(f), ANTI(F, f), sol)
        if fam == 'p32':
            f = 1 / Rp ** 3; F = x / (a * a * Rp)
            sol = plus_head + 'The integral becomes $\\int \\frac{%d\\sec^2\\theta}{%d\\sec^3\\theta}\\,d\\theta = \\frac{1}{%d}\\int\\cos\\theta\\,d\\theta = \\frac{1}{%d}\\sin\\theta$.\n' % (a, a ** 3, a * a, a * a) + plus_back + \
                'From the triangle $\\sin\\theta = \\frac{x}{\\sqrt{x^2+%d}}$, so $$%s + C$$' % (a * a, L(F))
            return P(1, 'ts2-p32', ask(f), ANTI(F, f), sol)
        if fam == 'px2':
            f = 1 / (x ** 2 * Rp); F = -Rp / (a * a * x)
            sol = plus_head + 'The integral becomes $\\frac{1}{%d}\\int \\frac{\\sec\\theta}{\\tan^2\\theta}\\,d\\theta = \\frac{1}{%d}\\int \\frac{\\cos\\theta}{\\sin^2\\theta}\\,d\\theta = -\\frac{1}{%d\\sin\\theta}$.\n' % (a * a, a * a, a * a) + plus_back + \
                'Since $\\sin\\theta = \\frac{x}{\\sqrt{x^2+%d}}$: $$%s + C$$' % (a * a, L(F))
            return P(1, 'ts2-px2', ask(f), ANTI(F, f), sol)
        if fam == 'm1':
            f = 1 / Rm; F = sp.log(x + Rm)
            sol = minus_head + 'The integral becomes $\\int \\frac{%d\\sec\\theta\\tan\\theta}{%d\\tan\\theta}\\,d\\theta = \\int\\sec\\theta\\,d\\theta = \\ln|\\sec\\theta + \\tan\\theta|$.\n' % (a, a) + minus_back + \
                'Absorbing the constant $-\\ln %d$ into $C$: $$%s + C$$' % (a, L(F))
            return P(1, 'ts2-m1', ask(f), ANTI(F, f, pts=ptsm), sol)
        f = Rm / x; F = Rm - a * sp.asec(x / a)
        sol = minus_head + 'The integral becomes $\\int \\frac{%d\\tan\\theta}{%d\\sec\\theta}%d\\sec\\theta\\tan\\theta\\,d\\theta = %d\\int\\tan^2\\theta\\,d\\theta = %d(\\tan\\theta - \\theta)$.\n' % (a, a, a, a, a) + minus_back + \
            'With $\\theta = \\operatorname{arcsec}\\frac{x}{%d}$: $$%s + C$$' % (a, L(F))
        return P(1, 'ts2-msqrt', ask(f), ANTI(F, f, pts=ptsm), sol)
    fam = r.choice(['psqrt', 'def', 'mx2', 'px3'])
    if fam == 'psqrt':
        f = Rp; F = x * Rp / 2 + sp.Rational(a * a, 2) * sp.log(x + Rp)
        sol = plus_head + 'The integral becomes $%d\\int \\sec^3\\theta\\,d\\theta = \\frac{%d}{2}\\left(\\sec\\theta\\tan\\theta + \\ln|\\sec\\theta+\\tan\\theta|\\right)$ (the $\\sec^3$ integral comes from parts).\n' % (a * a, a * a) + plus_back + \
            'Substituting and absorbing constants: $$%s + C$$' % L(F)
        return P(2, 'ts2-psqrt', ask(f), ANTI(F, f), sol)
    if fam == 'def':
        f = 1 / Rp ** 3; val = sp.sqrt(2) / (2 * a * a)
        sol = plus_head + ('The integral becomes $\\frac{1}{%d}\\int\\cos\\theta\\,d\\theta$. New limits: $x = 0 \\to \\theta = 0$, $x = %d \\to \\theta = \\frac{\\pi}{4}$.\n'
                           '$$\\frac{1}{%d}\\left[\\sin\\theta\\right]_0^{\\pi/4} = \\frac{1}{%d}\\cdot\\frac{\\sqrt2}{2} = %s$$') % (a * a, a, a * a, a * a, L(val) + r' \approx ' + num_str(float(val), 4))
        return P(2, 'ts2-def', ask_def(f, 0, a), NUM(val), sol)
    if fam == 'mx2':
        f = 1 / (x ** 2 * Rm); F = Rm / (a * a * x)
        sol = minus_head + 'The integral becomes $\\frac{1}{%d}\\int \\frac{\\sec\\theta\\tan\\theta}{\\sec^2\\theta\\tan\\theta}\\,d\\theta = \\frac{1}{%d}\\int\\cos\\theta\\,d\\theta = \\frac{\\sin\\theta}{%d}$.\n' % (a * a, a * a, a * a) + minus_back + \
            'From the triangle $\\sin\\theta = \\frac{\\sqrt{x^2-%d}}{x}$: $$%s + C$$' % (a * a, L(F))
        return P(2, 'ts2-mx2', ask(f), ANTI(F, f, pts=ptsm), sol)
    f = x ** 3 / Rp; F = (x ** 2 - 2 * a * a) * Rp / 3
    sol = plus_head + 'The integral becomes $%d\\int\\tan^3\\theta\\sec\\theta\\,d\\theta$. Odd tangent: $= %d\\int(\\sec^2\\theta-1)\\sec\\theta\\tan\\theta\\,d\\theta = %d\\left(\\frac{\\sec^3\\theta}{3} - \\sec\\theta\\right)$.\n' % (a ** 3, a ** 3, a ** 3) + plus_back + \
        'Simplifying: $$%s + C$$\n(The substitution $w = x^2 + %d$ is a quicker route here.)' % (L(F), a * a)
    return P(2, 'ts2-px3', ask(f), ANTI(F, f), sol)


L_TRIGSUB2 = {
    'intro': 'The other two radicals, $\\sqrt{a^2+x^2}$ and $\\sqrt{x^2-a^2}$, get the same treatment as $\\sqrt{a^2-x^2}$. You just use a different trig function, chosen so a Pythagorean identity kills the square root.',
    'sections': [
        {'h': 'Which substitution?', 'body': '| radical | substitute | identity used | root becomes |\n|---|---|---|---|\n| $\\sqrt{a^2-x^2}$ | $x = a\\sin\\theta$ | $1-\\sin^2 = \\cos^2$ | $a\\cos\\theta$ |\n| $\\sqrt{a^2+x^2}$ | $x = a\\tan\\theta$ | $1+\\tan^2 = \\sec^2$ | $a\\sec\\theta$ |\n| $\\sqrt{x^2-a^2}$ | $x = a\\sec\\theta$ | $\\sec^2-1 = \\tan^2$ | $a\\tan\\theta$ |'},
        {'h': 'The pieces', 'body': '**For** $x = a\\tan\\theta$: $dx = a\\sec^2\\theta\\,d\\theta$. Triangle: opposite $x$, adjacent $a$, hypotenuse $\\sqrt{x^2+a^2}$.\n**For** $x = a\\sec\\theta$: $dx = a\\sec\\theta\\tan\\theta\\,d\\theta$. Triangle: hypotenuse $x$, adjacent $a$, opposite $\\sqrt{x^2-a^2}$.'},
        {'h': 'Integrals that keep appearing', 'body': '$$\\int\\sec\\theta\\,d\\theta = \\ln|\\sec\\theta+\\tan\\theta|, \\qquad \\int\\sec^3\\theta\\,d\\theta = \\tfrac12\\left(\\sec\\theta\\tan\\theta + \\ln|\\sec\\theta+\\tan\\theta|\\right)$$\nWhen you convert a log back to $x$, constants like $-\\ln a$ split off; they get absorbed into $+C$. So $\\int\\frac{dx}{\\sqrt{x^2+a^2}} = \\ln\\left(x+\\sqrt{x^2+a^2}\\right) + C$.'},
    ],
    'mistakes': ['Using $x = a\\sin\\theta$ for $\\sqrt{x^2+a^2}$: the identity won\'t simplify.',
                 'Mixing up the triangles. Draw one every time: put $x$ and $a$ where the substitution says, then use Pythagoras for the third side.',
                 'Overlooking a simpler $u$-substitution when $x$ times the radical\'s inside derivative is already there (for example $\\int x\\sqrt{x^2+4}\\,dx$).'],
    'summary': '$\\sqrt{a^2+x^2}$: $x = a\\tan\\theta$, root $= a\\sec\\theta$.\n$\\sqrt{x^2-a^2}$: $x = a\\sec\\theta$, root $= a\\tan\\theta$.\nDraw the triangle to get back to $x$; extra log constants go into $C$.',
}

# =====================================================================
# 7. Partial fractions, distinct linear factors
# =====================================================================
def pf_den_latex(roots):
    return ''.join('(%s)' % L(x - r0) for r0 in roots)


def g_pf1(r, tier):
    nroots = 2 if tier == 1 else r.choice([2, 3, 3])
    while True:
        roots = sorted(r.sample(range(-4, 5), nroots))
        coefs = [r.choice([-3, -2, -1, 1, 2, 3, 4]) for _ in roots]
        num = sp.expand(sum(c * sp.prod([x - s for s in roots if s != r0]) for c, r0 in zip(coefs, roots)))
        if sp.degree(num, x) >= 0 and num != 0:
            break
    den = sp.expand(sp.prod([x - r0 for r0 in roots]))
    f = num / den; F = sum(c * sp.log(A(x - r0)) for c, r0 in zip(coefs, roots))
    names = ['A', 'B', 'C']
    setup = ' + '.join('\\frac{%s}{%s}' % (names[i], L(x - r0)) for i, r0 in enumerate(roots))
    cover = '\n'.join('Plug in $x = %d$: every term but one vanishes, giving $%s = %d$.' % (r0, names[i], c) for i, (c, r0) in enumerate(zip(coefs, roots)))
    qtxt = ('Find $$\\int \\frac{%s}{%s}\\,dx$$' % (L(num), pf_den_latex(roots) if r.random() < 0.6 or tier == 1 else L(den)))
    sol = ('The denominator factors as $%s$, all distinct linear factors, so write\n$$\\frac{%s}{%s} = %s$$\n'
           'Multiply both sides by the denominator: $%s = %s$.\n%s\n'
           'Each piece integrates to a log: $\\int\\frac{c}{x-r}\\,dx = c\\ln|x-r|$.\n$$%s + C$$') % (
        pf_den_latex(roots), L(num), pf_den_latex(roots), setup, L(num),
        ' + '.join('%s%s' % (names[i], ''.join('(%s)' % L(x - s) for s in roots if s != r0)) for i, r0 in enumerate(roots)), cover, L(F))
    if tier == 2 and r.random() < 0.35:
        lo = max(roots) + r.choice([1, 2]); hi = lo + r.choice([1, 2, 3])
        val = sp.nsimplify(sp.expand_log(F.subs(x, hi) - F.subs(x, lo), force=True))
        sol2 = sol.replace('\n$$%s + C$$' % L(F), '\nSo the antiderivative is $%s$.\nEvaluate from $%d$ to $%d$ (no factor is zero on that interval): $$%s$$' % (L(F), lo, hi, L(val) + r' \approx ' + num_str(float(val), 4)))
        return P(2, 'pf1-def', 'Evaluate $$\\int_{%d}^{%d} \\frac{%s}{%s}\\,dx$$' % (lo, hi, L(num), pf_den_latex(roots)), NUM(val), sol2)
    return P(tier, 'pf1-%d' % nroots, qtxt, ANTI(F, f), sol)


L_PF1 = {
    'intro': 'A rational function like $\\frac{5x-1}{(x-1)(x+2)}$ is hard to integrate as one fraction but easy as a sum of simple ones. Partial fractions is the algebra that splits it up.',
    'sections': [
        {'h': 'The idea', 'body': 'Adding fractions combines them over a common denominator. Partial fractions runs that in reverse:\n$$\\frac{5x-1}{(x-1)(x+2)} = \\frac{A}{x-1} + \\frac{B}{x+2}$$\nOnce you know $A$ and $B$, each piece integrates to a logarithm: $\\int \\frac{A}{x-r}\\,dx = A\\ln|x-r| + C$.'},
        {'h': 'The method', 'body': '1. Check the degree: the numerator\'s degree must be **less** than the denominator\'s (if not, do long division first).\n2. Factor the denominator into distinct linear factors $(x-r_1)(x-r_2)\\cdots$\n3. Write one term $\\frac{A_i}{x-r_i}$ per factor.\n4. Multiply through by the denominator to clear fractions.\n5. Find the constants by plugging in each root $x = r_i$ (the **cover-up** trick), or by matching coefficients.\n6. Integrate each term to a log.'},
        {'h': 'The cover-up shortcut', 'body': 'To find the constant over $(x - r)$, cover that factor in the original fraction and plug $x = r$ into what\'s left. For $\\frac{5x-1}{(x-1)(x+2)}$: cover $(x-1)$ and plug in $x=1$ to get $A = \\frac{4}{3}$; cover $(x+2)$ and plug in $x = -2$ to get $B = \\frac{-11}{-3} = \\frac{11}{3}$.'},
    ],
    'mistakes': ['Forgetting the absolute value: $\\int \\frac{dx}{x-3} = \\ln|x-3|$, not $\\ln(x-3)$.',
                 'Trying partial fractions when the top has the same or higher degree than the bottom. Divide first.',
                 'Arithmetic slips with signs when a root is negative: plugging in $x = -2$ into $(x - 1)$ gives $-3$.'],
    'summary': 'Numerator degree < denominator degree, or divide first.\nOne $\\frac{A}{x-r}$ per distinct linear factor.\nFind constants by plugging in roots (cover-up).\nEach term gives $A\\ln|x-r|$.',
}

# =====================================================================
# 8. Partial fractions, repeated and irreducible quadratic factors
# =====================================================================
def g_pf2(r, tier):
    if tier == 1:
        fam = r.choice(['rep', 'quad'])
    else:
        fam = r.choice(['rep3', 'quad2', 'xrep'])
    rr = r.choice([-3, -2, -1, 1, 2, 3])
    if fam == 'rep':
        Acoef, B = r.choice([1, 2, 3, -1, -2]), r.choice([1, 2, 3, 4, -1, -2])
        parts = Acoef / (x - rr) + B / (x - rr) ** 2
        F = Acoef * sp.log(A(x - rr)) - B / (x - rr)
        setup = '\\frac{A}{%s} + \\frac{B}{(%s)^2}' % (L(x - rr), L(x - rr))
        solve = 'Multiplying through: $%s = A(%s) + B$. Plug in $x = %d$ to get $B = %d$; compare the $x$-coefficients to get $A = %d$.' % (L(sp.expand(Acoef * (x - rr) + B)), L(x - rr), rr, B, Acoef)
        integ = '$\\int\\frac{A}{x-r}dx = A\\ln|x-r|$ and $\\int\\frac{B}{(x-r)^2}dx = -\\frac{B}{x-r}$.'
    elif fam == 'quad':
        C1 = r.choice([1, 2, 3, -1, -2]); k = r.choice([1, 2, 3]); Pc, Q = r.choice([0, 1, 2, -1]), r.choice([1, 2, 3, k, 2 * k])
        parts = C1 / (x - rr) + (Pc * x + Q) / (x ** 2 + k * k)
        F = C1 * sp.log(A(x - rr)) + sp.Rational(Pc, 2) * sp.log(x ** 2 + k * k) + sp.Rational(Q, k) * sp.atan(x / k)
        setup = '\\frac{A}{%s} + \\frac{Bx + C}{%s}' % (L(x - rr), L(x ** 2 + k * k))
        solve = 'Clearing denominators and plugging in $x = %d$ gives $A = %d$; matching the remaining coefficients gives $B = %d$, $C = %d$.' % (rr, C1, Pc, Q)
        integ = 'Split the quadratic piece: $\\int\\frac{Bx}{x^2+%d}dx = \\frac{B}{2}\\ln(x^2+%d)$ and $\\int\\frac{C}{x^2+%d}dx = \\frac{C}{%d}\\arctan\\frac{x}{%d}$.' % (k * k, k * k, k * k, k, k)
    elif fam == 'rep3':
        s0 = r.choice([v for v in [-3, -2, -1, 0, 1, 2, 3] if v != rr])
        Acoef, B, C1 = r.choice([1, 2, -1]), r.choice([1, 2, 3, -2]), r.choice([1, 2, -1, -3])
        parts = Acoef / (x - rr) + B / (x - rr) ** 2 + C1 / (x - s0)
        F = Acoef * sp.log(A(x - rr)) - B / (x - rr) + C1 * sp.log(A(x - s0))
        setup = '\\frac{A}{%s} + \\frac{B}{(%s)^2} + \\frac{C}{%s}' % (L(x - rr), L(x - rr), L(x - s0))
        solve = 'Clearing denominators, $x = %d$ gives $B = %d$ and $x = %d$ gives $C = %d$; then match the $x^2$ coefficients to get $A = %d$.' % (rr, B, s0, C1, Acoef)
        integ = 'Logs for the linear pieces, and $\\int\\frac{B}{(x-r)^2}dx = -\\frac{B}{x-r}$.'
    elif fam == 'quad2':
        C1 = r.choice([1, 2, -1, -2]); k = r.choice([1, 2]); Pc, Q = r.choice([1, 2, -1, 3]), r.choice([1, 2, -2, 4])
        parts = C1 / x + (Pc * x + Q) / (x ** 2 + k * k)
        F = C1 * sp.log(A(x)) + sp.Rational(Pc, 2) * sp.log(x ** 2 + k * k) + sp.Rational(Q, k) * sp.atan(x / k)
        setup = '\\frac{A}{x} + \\frac{Bx + C}{%s}' % L(x ** 2 + k * k)
        solve = 'Clearing denominators and plugging in $x = 0$ gives $A = %d$; matching coefficients of $x^2$ and $x$ gives $B = %d$, $C = %d$.' % (C1, Pc, Q)
        integ = '$\\int\\frac{Bx}{x^2+%d}dx = \\frac{B}{2}\\ln(x^2+%d)$ and $\\int\\frac{C}{x^2+%d}dx = \\frac{C}{%d}\\arctan\\frac{x}{%d}$.' % (k * k, k * k, k * k, k, k)
    else:
        Acoef, B, C1 = r.choice([1, 2, -1]), r.choice([1, 2, -1, 3]), r.choice([1, 2, -1, -2])
        parts = Acoef / x + B / x ** 2 + C1 / (x - rr)
        F = Acoef * sp.log(A(x)) - B / x + C1 * sp.log(A(x - rr))
        setup = '\\frac{A}{x} + \\frac{B}{x^2} + \\frac{C}{%s}' % L(x - rr)
        solve = '$x = 0$ gives $B = %d$, $x = %d$ gives $C = %d$, and matching the $x^2$ coefficients gives $A = %d$.' % (B, rr, C1, Acoef)
        integ = '$\\int\\frac{A}{x}dx = A\\ln|x|$, $\\int\\frac{B}{x^2}dx = -\\frac{B}{x}$, and a log for the last piece.'
    tog = sp.factor(sp.together(parts)); num, den = sp.fraction(tog)
    num = sp.expand(num)
    f = parts
    q = 'Find $$\\int \\frac{%s}{%s}\\,dx$$' % (L(num), L(sp.factor(den)))
    sol = ('The denominator $%s$ has a %s, so the partial fraction setup is\n$$\\frac{%s}{%s} = %s$$\n%s\n%s\n$$%s + C$$') % (
        L(sp.factor(den)), 'repeated factor' if fam in ('rep', 'rep3', 'xrep') else 'irreducible quadratic factor', L(num), L(sp.factor(den)), setup, solve, integ, L(F))
    pts = [p for p in [0.23, 0.41, 0.58, 0.72, 0.86, 1.37, 2.61] if all(abs(p - z) > 0.05 for z in (rr, 0))][:5]
    return P(tier, 'pf2-' + fam, q, ANTI(F, f, pts=pts), sol)


L_PF2 = {
    'intro': 'Partial fractions gets two extra rules when the denominator has a repeated factor or a quadratic that won\'t factor. The rest of the method is the same.',
    'sections': [
        {'h': 'Repeated linear factors', 'body': 'A factor $(x - r)^k$ needs one term for **each power** up to $k$:\n$$\\frac{\\ldots}{(x-r)^2} \\;\\to\\; \\frac{A}{x-r} + \\frac{B}{(x-r)^2}$$\nThe higher-power terms integrate with the power rule, not a log: $\\int \\frac{B}{(x-r)^2}\\,dx = -\\frac{B}{x-r}$.'},
        {'h': 'Irreducible quadratic factors', 'body': 'A quadratic with no real roots, like $x^2 + 4$, gets a **linear** numerator:\n$$\\frac{\\ldots}{(x-1)(x^2+4)} \\;\\to\\; \\frac{A}{x-1} + \\frac{Bx + C}{x^2+4}$$\nSplit $\\frac{Bx+C}{x^2+k^2}$ into $\\frac{Bx}{x^2+k^2}$ (a log via $u = x^2+k^2$) and $\\frac{C}{x^2+k^2}$ (an arctangent):\n$$\\int \\frac{Bx}{x^2+k^2}\\,dx = \\frac{B}{2}\\ln(x^2+k^2), \\qquad \\int \\frac{C}{x^2+k^2}\\,dx = \\frac{C}{k}\\arctan\\frac{x}{k}$$'},
        {'h': 'Finding the constants', 'body': 'Clear denominators. Plugging in roots still finds some constants quickly, but not all of them. For the rest, **match coefficients**: expand both sides and set the coefficients of $x^2$, $x$ and the constant term equal.'},
    ],
    'mistakes': ['Writing only $\\frac{A}{(x-r)^2}$ for a repeated factor and skipping $\\frac{B}{x-r}$.',
                 'Putting just a constant over an irreducible quadratic: it needs $Bx + C$.',
                 'Integrating $\\frac{1}{(x-r)^2}$ as a log. It\'s a power: $-\\frac{1}{x-r}$.'],
    'summary': 'Repeated $(x-r)^k$: terms $\\frac{A_1}{x-r} + \\cdots + \\frac{A_k}{(x-r)^k}$.\nIrreducible $x^2+k^2$: term $\\frac{Bx+C}{x^2+k^2}$, giving a log plus an arctan.\nPlug in roots, then match coefficients for the rest.',
}

# =====================================================================
# 9. Polynomial division before integrating
# =====================================================================
def g_polydiv(r, tier):
    if tier == 1:
        rr = r.choice([-3, -2, -1, 1, 2, 3])
        num = sp.expand(r.choice([1, 2]) * x ** 2 + r.randint(-4, 4) * x + r.randint(-5, 5))
        den = x - rr
    else:
        fam = r.choice(['cubic-lin', 'cubic-quad', 'quad-quad'])
        if fam == 'cubic-lin':
            rr = r.choice([-2, -1, 1, 2]); num = sp.expand(x ** 3 + r.randint(-3, 3) * x ** 2 + r.randint(-4, 4) * x + r.randint(-4, 4)); den = x - rr
        elif fam == 'cubic-quad':
            k = r.choice([1, 2, 3]); num = sp.expand(x ** 3 + r.randint(-2, 2) * x ** 2 + r.randint(-3, 3) * x + r.randint(-3, 3)); den = x ** 2 + k * k
        else:
            k = r.choice([1, 2, 3]); num = sp.expand(x ** 2 + r.randint(-3, 3) * x); den = x ** 2 + k * k
    q_, rem = sp.div(num, den, x)
    if rem == 0:
        return None
    f = num / den; F = sp.integrate(sp.expand(q_), x) + sp.integrate(sp.apart(rem / den, x), x)
    if F.has(sp.log):
        F = F.replace(sp.log, lambda a: sp.log(A(a)) if not a.is_positive else sp.log(a))
    sol = ('The numerator\'s degree (%d) is at least the denominator\'s (%d), so this is an improper rational function. **Divide first.**\n'
           'Polynomial long division gives $$\\frac{%s}{%s} = %s + \\frac{%s}{%s}$$\n'
           'Integrate the polynomial part term by term, and the remainder fraction with a log%s.\n$$%s + C$$') % (
        sp.degree(num, x), sp.degree(den, x), L(num), L(den), L(q_), L(rem), L(den),
        ' and/or arctangent (split off the $x$ part for a log, the constant part for an arctan)' if sp.degree(den, x) == 2 else '', L(F))
    pts = [p for p in [0.23, 0.41, 0.58, 0.72, 0.86, 1.37, 2.61] if all(abs(p - z) > 0.05 for z in sp.solve(den, x) if z.is_real)][:5]
    return P(tier, 'polydiv-' + str(sp.degree(den, x)), 'Find $$\\int \\frac{%s}{%s}\\,dx$$' % (L(num), L(den)), ANTI(F, f, pts=pts), sol)


L_POLYDIV = {
    'intro': 'Partial fractions only works on "proper" fractions, where the top has lower degree than the bottom. When it doesn\'t, polynomial long division splits off a polynomial you can integrate right away.',
    'sections': [
        {'h': 'Proper vs improper', 'body': '$\\frac{2x+1}{x^2+1}$ is **proper** (degree 1 over degree 2). $\\frac{x^3+1}{x^2+1}$ is **improper** (degree 3 over degree 2). Improper fractions always split into\n$$\\text{(polynomial)} + \\frac{\\text{remainder}}{\\text{denominator}}$$\nwhere the remainder has lower degree than the denominator.'},
        {'h': 'Long division in one example', 'body': 'Divide $x^2 + 3x + 5$ by $x + 1$: $x^2 \\div x = x$; subtract $x(x+1) = x^2+x$ to leave $2x+5$; $2x \\div x = 2$; subtract $2(x+1)$ to leave $3$. So\n$$\\frac{x^2+3x+5}{x+1} = x + 2 + \\frac{3}{x+1}$$\nand $\\int \\frac{x^2+3x+5}{x+1}\\,dx = \\frac{x^2}{2} + 2x + 3\\ln|x+1| + C$.'},
        {'h': 'The method', 'body': '1. Compare degrees. If top $\\ge$ bottom, divide.\n2. Integrate the polynomial quotient with the power rule.\n3. Handle the proper remainder fraction: a log for a linear denominator, partial fractions for a factorable one, or log plus arctan for $x^2 + k^2$.'},
    ],
    'mistakes': ['Skipping the division and trying partial fractions directly on an improper fraction.',
                 'Dropping terms with zero coefficients during long division. Write $x^3 + 0x^2 + 0x + 1$ to keep columns lined up.',
                 'Forgetting the remainder term entirely.'],
    'summary': 'Degree of top $\\ge$ degree of bottom: divide first.\nResult = polynomial + proper fraction.\nIntegrate the polynomial directly; use logs, partial fractions or arctan on the rest.',
}

# =====================================================================
# 10. Completing the square
# =====================================================================
def g_square(r, tier):
    h = r.choice([-4, -3, -2, -1, 1, 2, 3, 4]); k = r.choice([1, 2, 3])
    quad = sp.expand((x + h) ** 2 + k * k)
    cs = 'Complete the square: $$%s = (%s)^2 + %d$$' % (L(quad), L(x + h), k * k)
    if tier == 1:
        if r.random() < 0.6:
            c = r.choice([1, 1, 2, 3]); f = c / quad; F = sp.Rational(c, k) * sp.atan((x + h) / k)
            sol = cs + '\nLet $u = %s$, $du = dx$: the integral becomes $\\int \\frac{%d}{u^2 + %d}\\,du = \\frac{%d}{%d}\\arctan\\frac{u}{%d}$.\n$$%s + C$$' % (L(x + h), c, k * k, c, k, k, L(F))
            return P(1, 'square-atan', ask(f), ANTI(F, f), sol)
        quad2 = sp.expand(k * k - (x - h) ** 2)
        f = 1 / S(quad2); F = sp.asin((x - h) / k)
        sol = ('Complete the square inside the root: $$%s = %d - (%s)^2$$\nLet $u = %s$: $\\int \\frac{du}{\\sqrt{%d - u^2}} = \\arcsin\\frac{u}{%d}$.\n$$%s + C$$') % (L(quad2), k * k, L(x - h), L(x - h), k * k, k, L(F))
        return P(1, 'square-asin', ask(f), ANTI(F, f, pts=[h + k * d for d in [-0.6, -0.3, 0.1, 0.4, 0.7]]), sol)
    if r.random() < 0.65:
        m = r.choice([v for v in [-3, -2, -1, 0, 1, 2, 3, 5] if v != h]); f = (x + m) / quad
        F = sp.log(quad) / 2 + sp.Rational(m - h, k) * sp.atan((x + h) / k)
        sol = cs + ('\nLet $u = %s$, so $x = u %s$ and the numerator $%s$ becomes $u %s$.\n'
                    'Split: $$\\int\\frac{u}{u^2+%d}\\,du + %d\\int\\frac{du}{u^2+%d} = \\frac12\\ln(u^2+%d) + \\frac{%d}{%d}\\arctan\\frac{u}{%d}$$\n'
                    'Back in $x$: $$%s + C$$') % (L(x + h), ('- %d' % h) if h > 0 else ('+ %d' % -h), L(x + m), ('+ %d' % (m - h)) if m - h >= 0 else ('- %d' % (h - m)), k * k, m - h, k * k, k * k, m - h, k, k, L(F))
        return P(2, 'square-split', ask(f), ANTI(F, f), sol)
    f = 1 / S(quad); F = sp.log(x + h + S(quad))
    sol = cs + '\nLet $u = %s$: $\\int\\frac{du}{\\sqrt{u^2+%d}} = \\ln\\left|u + \\sqrt{u^2+%d}\\right|$ (from the trig substitution $u = %d\\tan\\theta$).\n$$%s + C$$' % (L(x + h), k * k, k * k, k, L(F))
    return P(2, 'square-log', ask(f), ANTI(F, f), sol)


L_SQUARE = {
    'intro': 'A quadratic like $x^2 + 6x + 13$ with no real roots can\'t be split by partial fractions. Completing the square turns it into $(x+3)^2 + 4$, which matches the arctangent and arcsine patterns.',
    'sections': [
        {'h': 'Completing the square', 'body': 'For $x^2 + bx + c$: take half of $b$, square it, add and subtract:\n$$x^2 + bx + c = \\left(x + \\tfrac b2\\right)^2 + \\left(c - \\tfrac{b^2}{4}\\right)$$\nExample: $x^2 + 6x + 13 = (x+3)^2 + 4$. With a negative leading coefficient, factor out the minus first: $-x^2 + 4x + 5 = 9 - (x-2)^2$.'},
        {'h': 'The patterns it unlocks', 'body': 'After the substitution $u = x + \\frac b2$:\n$$\\int\\frac{du}{u^2+k^2} = \\frac1k\\arctan\\frac uk, \\qquad \\int\\frac{du}{\\sqrt{k^2-u^2}} = \\arcsin\\frac uk, \\qquad \\int\\frac{du}{\\sqrt{u^2+k^2}} = \\ln\\left|u+\\sqrt{u^2+k^2}\\right|$$'},
        {'h': 'When the numerator has an x', 'body': 'For $\\int \\frac{x + m}{(x+h)^2 + k^2}\\,dx$, write the numerator in terms of $u = x + h$: $x + m = u + (m - h)$. The $u$ part gives $\\frac12\\ln(u^2+k^2)$ and the constant part gives an arctangent.'},
    ],
    'mistakes': ['Getting the constant wrong: $x^2 + 6x + 13 = (x+3)^2 + 4$, not $(x+3)^2 + 13$.',
                 'Using arctan when the quadratic actually factors. Check the discriminant $b^2 - 4c$ first; if it\'s positive, use partial fractions.',
                 'Forgetting the $\\frac1k$ in $\\frac1k\\arctan\\frac uk$.'],
    'summary': 'Complete the square: $x^2+bx+c = (x+\\frac b2)^2 + (c - \\frac{b^2}{4})$.\nSubstitute $u = x + \\frac b2$.\nMatch arctan, arcsin or log patterns; split off an $x$ in the numerator first.',
}

# =====================================================================
# 11. Improper integrals with infinite limits
# =====================================================================
def g_impinf(r, tier):
    if tier == 1:
        fam = r.choice(['p', 'p', 'exp', 'atan'])
        if fam == 'p':
            p = r.choice([sp.Rational(1, 2), 1, sp.Rational(3, 2), 2, 3, 4]); c = r.choice([1, 1, 2, 3])
            f = c / x ** p
            if p > 1:
                val = sp.Rational(c) / (p - 1)
                sol = ('Write it as a limit: $$\\lim_{t\\to\\infty}\\int_1^t %s\\,dx = \\lim_{t\\to\\infty}\\left[%s\\right]_1^t$$\n'
                       'Since $p = %s > 1$, the term $t^{1-p}\\to 0$, leaving $$%s$$\nIt **converges**.') % (L(f), L(sp.integrate(f, x)), L(p), L(val))
                return P(1, 'imp-p', ask_def(f, 1, r'\infty'), NUMDIV(val), sol)
            anti = sp.integrate(f, x)
            sol = ('Write it as a limit: $$\\lim_{t\\to\\infty}\\int_1^t %s\\,dx = \\lim_{t\\to\\infty}\\left[%s\\right]_1^t$$\n'
                   'Since $p = %s \\le 1$, $%s \\to \\infty$ as $t\\to\\infty$, so the integral **diverges**.\n(Rule: $\\int_1^\\infty \\frac{dx}{x^p}$ converges only when $p > 1$.)') % (L(f), L(anti), L(p), L(anti.subs(x, sp.Symbol('t'))))
            return P(1, 'imp-p', ask_def(f, 1, r'\infty'), NUMDIV(None), sol)
        if fam == 'exp':
            a = r.choice([1, 2, 3, 4, 5]); c = r.choice([1, 2, 3]); f = c * sp.exp(-a * x); val = sp.Rational(c, a)
            sol = ('$$\\lim_{t\\to\\infty}\\int_0^t %s\\,dx = \\lim_{t\\to\\infty}\\left[%s\\right]_0^t = \\lim_{t\\to\\infty}\\left(%s - (%s)\\right) = %s$$\nIt **converges**.') % (
                L(f), L(sp.integrate(f, x)), L(sp.integrate(f, x).subs(x, sp.Symbol('t'))), L(sp.integrate(f, x).subs(x, 0)), L(val))
            return P(1, 'imp-exp', ask_def(f, 0, r'\infty'), NUMDIV(val), sol)
        k = r.choice([1, 2, 3, 4]); f = 1 / (x ** 2 + k * k); val = pi / (4 * k)
        sol = ('$$\\lim_{t\\to\\infty}\\int_{%d}^t \\frac{dx}{x^2+%d} = \\lim_{t\\to\\infty}\\left[\\frac1{%d}\\arctan\\frac x{%d}\\right]_{%d}^t = \\frac1{%d}\\left(\\frac\\pi2 - \\frac\\pi4\\right) = %s$$\nIt **converges**.') % (
            k, k * k, k, k, k, k, L(val) + r' \approx ' + num_str(float(val), 4))
        return P(1, 'imp-atan', ask_def(f, k, r'\infty'), NUMDIV(val), sol)
    fam = r.choice(['xexp', 'twosided', 'lnp', 'xover', 'lnx2'])
    if fam == 'xexp':
        a = r.choice([1, 2, 3]); f = x * sp.exp(-a * x); val = sp.Rational(1, a * a)
        sol = ('By parts, $\\int x e^{-%sx}dx = %s$.\nAs $t\\to\\infty$, $t e^{-%st}\\to 0$ (exponentials beat polynomials, by L\'Hôpital). So $$\\lim_{t\\to\\infty}\\left[%s\\right]_0^t = 0 - \\left(%s\\right) = %s$$') % (
            a if a > 1 else '', L(sp.integrate(f, x)), a if a > 1 else '', L(sp.integrate(f, x)), L(sp.integrate(f, x).subs(x, 0)), L(val))
        return P(2, 'imp2-xexp', ask_def(f, 0, r'\infty'), NUMDIV(val), sol)
    if fam == 'twosided':
        k = r.choice([1, 2, 3]); f = 1 / (x ** 2 + k * k); val = pi / k
        sol = ('Both limits are infinite, so split at any point, say $0$, and check each half separately:\n'
               '$$\\int_{-\\infty}^0 \\frac{dx}{x^2+%d} + \\int_0^{\\infty}\\frac{dx}{x^2+%d}$$\n'
               'Each half equals $\\frac1{%d}\\cdot\\frac\\pi2$, so the total is $$%s$$') % (k * k, k * k, k, L(val) + r' \approx ' + num_str(float(val), 4))
        return P(2, 'imp2-twosided', 'Evaluate $$\\int_{-\\infty}^{\\infty}\\frac{dx}{x^2+%d}$$' % (k * k), NUMDIV(val), sol)
    if fam == 'lnp':
        p = r.choice([1, 2, 3, sp.Rational(3, 2)]); t = sp.Symbol('t')
        if p == 1:
            sol = ('Substitute $u = \\ln x$, $du = \\frac{dx}{x}$: the limits $e \\to \\infty$ become $1 \\to \\infty$ and the integral becomes $\\int_1^\\infty \\frac{du}{u}$, which **diverges** ($\\ln u \\to \\infty$).')
            return P(2, 'imp2-lnp', 'Evaluate $$\\int_e^\\infty \\frac{dx}{x\\ln x}$$', NUMDIV(None), sol)
        val = 1 / (p - 1)
        sol = ('Substitute $u = \\ln x$, $du = \\frac{dx}{x}$: the limits become $1 \\to \\infty$ and the integral becomes $\\int_1^\\infty u^{-%s}\\,du$.\n'
               'That\'s a $p$-integral with $p = %s > 1$, so it converges to $\\frac{1}{p-1} = %s$.') % (L(p), L(p), L(val))
        return P(2, 'imp2-lnp', 'Evaluate $$\\int_e^\\infty \\frac{dx}{x(\\ln x)^{%s}}$$' % L(p), NUMDIV(val), sol)
    if fam == 'xover':
        k = r.choice([1, 2, 4]); f = x / (x ** 2 + k)
        sol = ('$\\int \\frac{x}{x^2+%d}dx = \\frac12\\ln(x^2+%d)$, and $\\frac12\\ln(t^2+%d) \\to \\infty$ as $t \\to \\infty$. So the integral **diverges**.\n'
               'Sanity check: for large $x$ the integrand behaves like $\\frac1x$, whose integral diverges.') % (k, k, k)
        return P(2, 'imp2-xover', ask_def(f, 0, r'\infty'), NUMDIV(None), sol)
    f = sp.log(x) / x ** 2
    sol = ('By parts with $u = \\ln x$, $dv = x^{-2}dx$: $\\int\\frac{\\ln x}{x^2}dx = -\\frac{\\ln x}{x} - \\frac1x$.\n'
           'As $t\\to\\infty$, $\\frac{\\ln t}{t}\\to 0$ (L\'Hôpital) and $\\frac1t\\to0$. So $$\\lim_{t\\to\\infty}\\left[-\\frac{\\ln x}{x}-\\frac1x\\right]_1^t = 0 - (0 - 1) = 1$$')
    return P(2, 'imp2-lnx2', ask_def(f, 1, r'\infty'), NUMDIV(1), sol)


L_IMPINF = {
    'intro': 'An integral over an infinite interval measures an area that goes on forever. Sometimes that area is finite (the integral **converges**); sometimes it isn\'t (it **diverges**).',
    'sections': [
        {'h': 'Definition', 'body': 'Replace the infinite limit with a variable and take a limit:\n$$\\int_a^\\infty f(x)\\,dx = \\lim_{t\\to\\infty}\\int_a^t f(x)\\,dx$$\nIf the limit is a finite number, the integral converges to it. If it\'s infinite or doesn\'t exist, it diverges. For $\\int_{-\\infty}^{\\infty}$, split at any point and require **both** halves to converge.'},
        {'h': 'The p-integral benchmark', 'body': '$$\\int_1^\\infty\\frac{dx}{x^p} \\text{ converges if } p > 1 \\text{ (to } \\tfrac{1}{p-1}\\text{), and diverges if } p \\le 1$$\nMemorize this. It\'s the yardstick for comparison tests and for series later.'},
        {'h': 'The method', 'body': '1. Rewrite with a limit.\n2. Find the antiderivative as usual.\n3. Evaluate at $t$ and the finite endpoint.\n4. Take the limit as $t\\to\\infty$. Useful facts: $e^{-t}\\to0$, $\\arctan t\\to\\frac\\pi2$, and $\\frac{t^n}{e^t}\\to0$ and $\\frac{\\ln t}{t}\\to0$ (by L\'Hôpital).'},
    ],
    'mistakes': ['Plugging in $\\infty$ like a number instead of taking a limit.',
                 'Assuming that because the integrand goes to 0, the integral converges. $\\frac1x \\to 0$ but $\\int_1^\\infty \\frac1x dx$ diverges.',
                 'For $\\int_{-\\infty}^\\infty$, computing $\\lim_{t\\to\\infty}\\int_{-t}^{t}$ instead of checking each half separately.'],
    'summary': 'Replace $\\infty$ with $t$, integrate, take $t\\to\\infty$.\n$\\int_1^\\infty x^{-p}dx$ converges iff $p > 1$.\nTwo infinite ends: split, and both halves must converge.\nType "diverges" when it diverges.',
}

# =====================================================================
# 12. Improper integrals with discontinuous integrands
# =====================================================================
def g_impdisc(r, tier):
    if tier == 1:
        fam = r.choice(['p', 'p', 'sqrt', 'shift'])
        if fam == 'p':
            p = r.choice([sp.Rational(1, 3), sp.Rational(1, 2), sp.Rational(2, 3), 1, sp.Rational(3, 2), 2]); c = r.choice([1, 2, 3])
            f = c / x ** p
            if p < 1:
                val = sp.Rational(c) / (1 - p)
                sol = ('The integrand blows up at $x = 0$, so use a limit from the right:\n$$\\lim_{t\\to0^+}\\int_t^1 %s\\,dx = \\lim_{t\\to0^+}\\left[%s\\right]_t^1$$\n'
                       'Since $p = %s < 1$, $t^{1-p}\\to0$, leaving $$%s$$') % (L(f), L(sp.integrate(f, x)), L(p), L(val))
                return P(1, 'disc-p', ask_def(f, 0, 1), NUMDIV(val), sol)
            sol = ('The integrand blows up at $x=0$: $$\\lim_{t\\to0^+}\\int_t^1 %s\\,dx = \\lim_{t\\to0^+}\\left[%s\\right]_t^1$$\n'
                   'With $p = %s \\ge 1$ the term at $t$ goes to infinity, so it **diverges**.\n(Rule: $\\int_0^1\\frac{dx}{x^p}$ converges only when $p < 1$, the opposite of the $\\int_1^\\infty$ rule.)') % (L(f), L(sp.integrate(f, x)), L(p))
            return P(1, 'disc-p', ask_def(f, 0, 1), NUMDIV(None), sol)
        if fam == 'sqrt':
            b = r.choice([1, 4, 9, 16]); f = 1 / S(b - x); val = 2 * S(b)
            sol = ('The integrand is undefined at $x = %d$ (the upper limit). Use $$\\lim_{t\\to%d^-}\\int_0^t (%d-x)^{-1/2}dx = \\lim_{t\\to%d^-}\\left[-2\\sqrt{%d-x}\\right]_0^t = 0 + 2\\sqrt{%d} = %s$$') % (b, b, b, b, b, b, L(val))
            return P(1, 'disc-sqrt', ask_def(f, 0, b), NUMDIV(val), sol)
        a = r.choice([1, 2, 3]); w = r.choice([1, 4, 8]); f = 1 / sp.cbrt(x - a) ** 2
        val = 3 * sp.cbrt(w)
        sol = ('The integrand $(x-%d)^{-2/3}$ blows up at $x = %d$, the lower limit.\n$$\\lim_{t\\to%d^+}\\left[3(x-%d)^{1/3}\\right]_t^{%d} = 3\\sqrt[3]{%d} - 0 = %s$$') % (a, a, a, a, a + w, w, L(val))
        return P(1, 'disc-shift', 'Evaluate $$\\int_{%d}^{%d} \\frac{dx}{(x-%d)^{2/3}}$$' % (a, a + w, a), NUMDIV(val), sol)
    fam = r.choice(['inside', 'inside-div', 'ln', 'xln', 'tan'])
    if fam == 'inside':
        a, b = r.choice([1, 8]), r.choice([1, 8, 27])
        val = sp.Rational(3, 2) * (sp.cbrt(b) ** 2 - sp.cbrt(a) ** 2)
        sol = ('Careful: $x^{-1/3}$ blows up at $x = 0$, which is **inside** $[-%d, %d]$. Split there:\n'
               '$$\\int_{-%d}^0 x^{-1/3}dx + \\int_0^{%d} x^{-1/3}dx$$\n'
               'An antiderivative is $\\frac32x^{2/3}$, and both halves converge (power $\\frac13 < 1$):\n$$\\left(0 - \\tfrac32(%d)^{2/3}\\right) + \\left(\\tfrac32(%d)^{2/3} - 0\\right) = %s$$') % (a, b, a, b, a, b, L(val))
        return P(2, 'disc2-inside', 'Evaluate $$\\int_{-%d}^{%d} \\frac{dx}{\\sqrt[3]{x}}$$' % (a, b), NUMDIV(val), sol)
    if fam == 'inside-div':
        a, b = r.choice([1, 2]), r.choice([1, 2, 3])
        sol = ('Trap: $\\frac1{x^2}$ blows up at $x=0$, which is inside $[-%d, %d]$. If you ignore that, you get the nonsense answer $\\left[-\\frac1x\\right]_{-%d}^{%d} = %s$ (negative, for a positive integrand!).\n'
               'Split at 0: $\\int_0^{%d}\\frac{dx}{x^2} = \\lim_{t\\to0^+}\\left(\\frac1t - \\frac1{%d}\\right) = \\infty$. One half diverges, so the whole integral **diverges**.') % (a, b, a, b, L(sp.Rational(-1, b) - sp.Rational(1, a)), b, b)
        return P(2, 'disc2-trap', 'Evaluate $$\\int_{-%d}^{%d} \\frac{dx}{x^2}$$' % (a, b), NUMDIV(None), sol)
    if fam == 'ln':
        sol = ('$\\ln x \\to -\\infty$ as $x\\to0^+$. By parts, $\\int\\ln x\\,dx = x\\ln x - x$.\n$$\\lim_{t\\to0^+}\\left[x\\ln x - x\\right]_t^1 = (0 - 1) - \\lim_{t\\to0^+}(t\\ln t - t) = -1 - 0 = -1$$\n(Since $t\\ln t\\to0$ by L\'Hôpital.)')
        return P(2, 'disc2-ln', ask_def(sp.log(x), 0, 1), NUMDIV(-1), sol)
    if fam == 'xln':
        n = r.choice([1, 2, 3]); f = x ** n * sp.log(x); val = sp.Rational(-1, (n + 1) ** 2)
        sol = ('By parts, $\\int x^{%d}\\ln x\\,dx = %s$.\nAt $t\\to0^+$ both terms go to 0 ($t^{%d}\\ln t\\to0$), so the value is the upper-limit value: $$%s$$') % (n, L(sp.integrate(f, x)), n + 1, L(val))
        return P(2, 'disc2-xln', ask_def(f, 0, 1), NUMDIV(val), sol)
    sol = ('$\\tan x \\to \\infty$ as $x\\to\\frac\\pi2^-$. $\\int\\tan x\\,dx = -\\ln|\\cos x|$, and $-\\ln(\\cos t)\\to\\infty$ as $t\\to\\frac\\pi2^-$. So it **diverges**.')
    return P(2, 'disc2-tan', ask_def(sp.tan(x), 0, pi / 2), NUMDIV(None), sol)


L_IMPDISC = {
    'intro': 'An integral is also improper when the integrand blows up somewhere on the interval, even if the interval is finite. You handle it the same way: with a limit.',
    'sections': [
        {'h': 'Definition', 'body': 'If $f$ blows up at the endpoint $b$: $$\\int_a^b f(x)\\,dx = \\lim_{t\\to b^-}\\int_a^t f(x)\\,dx$$\nIf it blows up at $a$, take $t\\to a^+$ instead. If it blows up at a point $c$ **inside** $[a, b]$, split at $c$ and require both pieces to converge.'},
        {'h': 'The p-integral at zero', 'body': '$$\\int_0^1\\frac{dx}{x^p} \\text{ converges if } p < 1 \\text{ (to } \\tfrac{1}{1-p}\\text{), and diverges if } p \\ge 1$$\nThat\'s the mirror image of the infinite-interval rule: near zero, a **smaller** power is gentler.'},
        {'h': 'Always check the whole interval', 'body': 'Before evaluating any definite integral, look for points where the integrand is undefined: zeros of a denominator, $\\ln 0$, $\\tan\\frac\\pi2$, and so on. The Fundamental Theorem of Calculus only works when the integrand is continuous on the whole interval.'},
    ],
    'mistakes': ['Missing a discontinuity inside the interval, like $\\int_{-1}^1\\frac{dx}{x^2}$, and getting a finite (wrong) answer.',
                 'Mixing up the two $p$ rules: $\\int_1^\\infty$ needs $p>1$; $\\int_0^1$ needs $p<1$.',
                 'Saying an integral converges because one of its split pieces does. Both must.'],
    'summary': 'Find where the integrand blows up.\nEndpoint: one-sided limit. Interior point: split and check both pieces.\n$\\int_0^1 x^{-p}dx$ converges iff $p < 1$.',
}

# =====================================================================
# 13. Comparison test for improper integrals
# =====================================================================
CONV = ['Converges', 'Diverges']


def g_compare(r, tier):
    if tier == 1:
        fam = r.choice(['xp', 'sinp', 'cos2', 'expsq'])
        if fam == 'xp':
            p = r.choice([sp.Rational(1, 2), 1, 2, 3, sp.Rational(3, 2)]); c = r.choice([1, 2, 5, 10])
            q = 'Does $$\\int_1^\\infty \\frac{dx}{%s + %d}$$ converge or diverge?' % (L(x ** p), c)
            if p > 1:
                sol = 'For $x\\ge1$, $\\frac{1}{%s+%d} < \\frac{1}{%s}$. Since $\\int_1^\\infty\\frac{dx}{%s}$ converges ($p = %s > 1$), the smaller integral **converges** by comparison.' % (L(x ** p), c, L(x ** p), L(x ** p), L(p))
                return P(1, 'cmp-xp', q, CHOICE(CONV, 0), sol)
            sol = ('For $x\\ge1$, $%s + %d \\le %d%s$, so $\\frac{1}{%s+%d} \\ge \\frac{1}{%d%s}$.\nSince $\\int_1^\\infty\\frac{dx}{%s}$ diverges ($p = %s \\le 1$), the larger integral **diverges** too.\n'
                   '(You could also use the limit comparison test with $\\frac1{%s}$: the ratio tends to 1.)') % (L(x ** p), c, c + 1, L(x ** p), L(x ** p), c, c + 1, L(x ** p), L(x ** p), L(p), L(x ** p))
            return P(1, 'cmp-xp', q, CHOICE(CONV, 1), sol)
        if fam == 'sinp':
            k = r.choice([2, 3]); p = r.choice([sp.Rational(1, 2), 1, 2, 3]); trig = r.choice(['\\sin x', '\\cos x'])
            q = 'Does $$\\int_1^\\infty \\frac{%d + %s}{%s}\\,dx$$ converge or diverge?' % (k, trig, L(x ** p))
            if p > 1:
                sol = 'The numerator is between $%d$ and $%d$, so the integrand is at most $\\frac{%d}{%s}$, which has a convergent integral ($p = %s > 1$). So it **converges**.' % (k - 1, k + 1, k + 1, L(x ** p), L(p))
                return P(1, 'cmp-sin', q, CHOICE(CONV, 0), sol)
            sol = 'The numerator is at least $%d$, so the integrand is at least $\\frac{%d}{%s}$, whose integral diverges ($p = %s \\le 1$). So it **diverges**.' % (k - 1, k - 1, L(x ** p), L(p))
            return P(1, 'cmp-sin', q, CHOICE(CONV, 1), sol)
        if fam == 'cos2':
            p = r.choice([2, 3, sp.Rational(3, 2)]); trig = r.choice(['\\cos^2 x', '\\sin^2 x'])
            q = 'Does $$\\int_1^\\infty \\frac{%s}{%s}\\,dx$$ converge or diverge?' % (trig, L(x ** p))
            sol = '$0 \\le %s \\le 1$, so $0 \\le \\frac{%s}{%s} \\le \\frac{1}{%s}$, and $\\int_1^\\infty \\frac{dx}{%s}$ converges ($p = %s > 1$). So it **converges**.' % (trig, trig, L(x ** p), L(x ** p), L(x ** p), L(p))
            return P(1, 'cmp-cos2', q, CHOICE(CONV, 0), sol)
        a = r.choice([1, 2, 3])
        q = 'Does $$\\int_1^\\infty e^{-%sx^2}\\,dx$$ converge or diverge?' % (a if a > 1 else '')
        sol = 'For $x\\ge1$, $x^2\\ge x$, so $e^{-%sx^2}\\le e^{-%sx}$. And $\\int_1^\\infty e^{-%sx}dx$ converges. So it **converges** (even though there\'s no elementary antiderivative).' % ((a if a > 1 else '',) * 3)
        return P(1, 'cmp-exp', q, CHOICE(CONV, 0), sol)
    fam = r.choice(['rat-c', 'rat-d', 'ln', 'lnx3', 'sqrt', 'sqrt-d', 'zero'])
    c = r.choice([1, 2, 3, 5])
    if fam == 'rat-c':
        q = 'Does $$\\int_1^\\infty \\frac{x}{x^3 + %d}\\,dx$$ converge or diverge?' % c
        sol = '$\\frac{x}{x^3+%d} < \\frac{x}{x^3} = \\frac{1}{x^2}$, and $\\int_1^\\infty\\frac{dx}{x^2}$ converges. So it **converges**.' % c
        return P(2, 'cmp2-rat', q, CHOICE(CONV, 0), sol)
    if fam == 'rat-d':
        q = 'Does $$\\int_1^\\infty \\frac{x^2}{x^3 + %d}\\,dx$$ converge or diverge?' % c
        sol = ('For large $x$ this behaves like $\\frac{x^2}{x^3} = \\frac1x$. Limit comparison: $\\lim_{x\\to\\infty}\\frac{x^2/(x^3+%d)}{1/x} = 1$, a positive finite number, and $\\int_1^\\infty\\frac{dx}{x}$ diverges. So it **diverges**.\n'
               '(A direct comparison also works: for $x\\ge1$, $x^3+%d\\le %dx^3$, so the integrand is $\\ge\\frac{1}{%dx}$.)') % (c, c, c + 1, c + 1)
        return P(2, 'cmp2-rat', q, CHOICE(CONV, 1), sol)
    if fam == 'ln':
        q = 'Does $$\\int_2^\\infty \\frac{dx}{\\ln x}$$ converge or diverge?'
        sol = 'For $x \\ge 2$, $\\ln x < x$, so $\\frac{1}{\\ln x} > \\frac1x$. Since $\\int_2^\\infty \\frac{dx}{x}$ diverges, this **diverges**.'
        return P(2, 'cmp2-ln', q, CHOICE(CONV, 1), sol)
    if fam == 'lnx3':
        p = r.choice([3, 4]); q = 'Does $$\\int_1^\\infty \\frac{\\ln x}{x^{%d}}\\,dx$$ converge or diverge?' % p
        sol = 'For $x\\ge1$, $\\ln x < x$, so $\\frac{\\ln x}{x^{%d}} < \\frac{x}{x^{%d}} = \\frac{1}{x^{%d}}$, which has a convergent integral. So it **converges**.' % (p, p, p - 1)
        return P(2, 'cmp2-ln', q, CHOICE(CONV, 0), sol)
    if fam == 'sqrt':
        q = 'Does $$\\int_1^\\infty \\frac{dx}{\\sqrt{x^3 + %d}}$$ converge or diverge?' % c
        sol = '$\\sqrt{x^3+%d} > \\sqrt{x^3} = x^{3/2}$, so the integrand is less than $\\frac{1}{x^{3/2}}$, and $p = \\frac32 > 1$. So it **converges**.' % c
        return P(2, 'cmp2-sqrt', q, CHOICE(CONV, 0), sol)
    if fam == 'sqrt-d':
        q = 'Does $$\\int_1^\\infty \\frac{dx}{\\sqrt{x + %d}}$$ converge or diverge?' % c
        sol = 'For $x\\ge1$, $x + %d \\le %dx$, so $\\frac{1}{\\sqrt{x+%d}} \\ge \\frac{1}{\\sqrt{%d}\\,x^{1/2}}$. Since $\\int_1^\\infty x^{-1/2}dx$ diverges, this **diverges**.' % (c, c + 1, c, c + 1)
        return P(2, 'cmp2-sqrt', q, CHOICE(CONV, 1), sol)
    if r.random() < 0.5:
        q = 'Does $$\\int_0^1 \\frac{e^{x}}{\\sqrt{x}}\\,dx$$ converge or diverge?'
        sol = 'The trouble is at $x = 0$. On $[0,1]$, $e^x \\le e$, so the integrand is at most $\\frac{e}{\\sqrt x}$, and $\\int_0^1 x^{-1/2}dx$ converges ($p = \\frac12 < 1$). So it **converges**.'
        return P(2, 'cmp2-zero', q, CHOICE(CONV, 0), sol)
    q = 'Does $$\\int_0^1 \\frac{\\cos^2 x}{x^2}\\,dx$$ converge or diverge?'
    sol = 'Near $x = 0$, $\\cos^2 x \\ge \\cos^2 1 > 0.29$ on $[0,1]$, so the integrand is at least $\\frac{0.29}{x^2}$, and $\\int_0^1 x^{-2}dx$ diverges ($p = 2 \\ge 1$). So it **diverges**.'
    return P(2, 'cmp2-zero', q, CHOICE(CONV, 1), sol)


L_COMPARE = {
    'intro': 'Many improper integrals, like $\\int_1^\\infty e^{-x^2}dx$, have no antiderivative you can write down. You can still tell whether they converge by comparing them to integrals you already understand.',
    'sections': [
        {'h': 'Direct comparison', 'body': 'Suppose $0 \\le f(x) \\le g(x)$ for $x \\ge a$.\n- If $\\int_a^\\infty g$ **converges**, then $\\int_a^\\infty f$ converges (smaller than finite is finite).\n- If $\\int_a^\\infty f$ **diverges**, then $\\int_a^\\infty g$ diverges (bigger than infinite is infinite).\nThe other two directions tell you nothing: being smaller than something divergent proves nothing.'},
        {'h': 'Limit comparison', 'body': 'If $f, g > 0$ and $$\\lim_{x\\to\\infty}\\frac{f(x)}{g(x)} = L \\quad\\text{with } 0 < L < \\infty$$ then $\\int_a^\\infty f$ and $\\int_a^\\infty g$ either both converge or both diverge. This is often easier: just keep the dominant terms. $\\frac{x^2}{x^3+5}$ behaves like $\\frac1x$, so it diverges.'},
        {'h': 'Choosing what to compare with', 'body': 'Your go-to comparisons: $\\frac{1}{x^p}$ (converges on $[1,\\infty)$ iff $p > 1$; on $(0,1]$ iff $p < 1$) and $e^{-x}$ (converges). Useful bounds: $|\\sin x|, |\\cos x| \\le 1$; $\\ln x < x$; for $x \\ge 1$, $x^2 \\ge x$.'},
    ],
    'mistakes': ['Comparing in the useless direction, like "$f \\le \\frac1x$ and $\\frac1x$ diverges, so $f$ diverges."',
                 'Forgetting the comparison needs $f \\ge 0$.',
                 'Using limit comparison and getting $L = 0$ or $L = \\infty$; then the test doesn\'t apply directly.'],
    'summary': 'Below a convergent integral: converges. Above a divergent one: diverges.\nLimit comparison: ratio $\\to$ positive finite $L$ means same behavior.\nCompare with $x^{-p}$ or $e^{-x}$.',
}

# =====================================================================
# 14. Trapezoid and Simpson's rules
# =====================================================================
FUNCS = [(1 / (1 + x ** 2), 0, 1), (S(1 + x ** 3), 0, 2), (sp.exp(-x ** 2), 0, 1), (sp.log(1 + x), 0, 2), (1 / x, 1, 3), (sp.sin(x ** 2), 0, 1), (S(x), 1, 3), (sp.exp(x) / x, 1, 2), (1 / (1 + x ** 3), 0, 2)]


def g_numint(r, tier):
    f, a, b = r.choice(FUNCS)
    n = 4 if tier == 1 else r.choice([4, 6, 8])
    method = r.choice(['T', 'S']) if tier == 1 else r.choice(['T', 'S', 'S'])
    h = sp.Rational(b - a, n)
    xs = [a + i * h for i in range(n + 1)]
    ys = [float(f.subs(x, xi)) for xi in xs]
    if method == 'T':
        w = [1] + [2] * (n - 1) + [1]; val = float(h) / 2 * sum(wi * yi for wi, yi in zip(w, ys))
        rule = '$$T_{%d} = \\frac{\\Delta x}{2}\\left[f(x_0) + 2f(x_1) + \\cdots + 2f(x_{%d}) + f(x_{%d})\\right]$$' % (n, n - 1, n)
        coef = '\\frac{\\Delta x}{2} = %s' % L(h / 2)
        name = 'the Trapezoid Rule with $n = %d$' % n
    else:
        w = [1] + [4 if i % 2 else 2 for i in range(1, n)] + [1]; val = float(h) / 3 * sum(wi * yi for wi, yi in zip(w, ys))
        rule = '$$S_{%d} = \\frac{\\Delta x}{3}\\left[f(x_0) + 4f(x_1) + 2f(x_2) + \\cdots + 4f(x_{%d}) + f(x_{%d})\\right]$$' % (n, n - 1, n)
        coef = '\\frac{\\Delta x}{3} = %s' % L(h / 3)
        name = 'Simpson\'s Rule with $n = %d$' % n
    rows = '\n'.join('| $%s$ | $%s$ | %s | %d |' % ('x_%d' % i, L(xi), num_str(yi, 6), wi) for i, (xi, yi, wi) in enumerate(zip(xs, ys, w)))
    table = '| | $x_i$ | $f(x_i)$ | weight |\n|---|---|---|---|\n' + rows
    sol = ('$\\Delta x = \\frac{%s - %s}{%d} = %s$.\n%s\n%s\n'
           'Weighted sum: $%s$. Multiply by $%s$:\n$$\\approx %s$$') % (L(b), L(a), n, L(h), rule, table, num_str(sum(wi * yi for wi, yi in zip(w, ys)), 6), coef, num_str(val, 6))
    q = 'Use %s to approximate $$%s$$ Give at least 4 decimal places.' % (name, integral(f, L(a), L(b)))
    return P(tier, 'numint-' + method, q, NUM(val, tol=6e-4, show='$\\approx %s$' % num_str(val, 6)), sol)


L_NUMINT = {
    'intro': 'Most integrals can\'t be done by hand: $\\int_0^1 e^{-x^2}dx$ has no elementary antiderivative. Numerical rules approximate the area using a handful of function values.',
    'sections': [
        {'h': 'Setup', 'body': 'Split $[a, b]$ into $n$ equal pieces of width $\\Delta x = \\frac{b-a}{n}$, with points $x_0 = a, x_1, \\ldots, x_n = b$. Evaluate $f$ at each point. Making a table of $x_i$, $f(x_i)$ and the weight for each point keeps the arithmetic straight.'},
        {'h': 'Trapezoid Rule', 'body': 'Replace the curve on each piece with a straight line (a trapezoid):\n$$T_n = \\frac{\\Delta x}{2}\\left[f(x_0) + 2f(x_1) + 2f(x_2) + \\cdots + 2f(x_{n-1}) + f(x_n)\\right]$$\nWeights: $1, 2, 2, \\ldots, 2, 1$.'},
        {'h': 'Simpson\'s Rule', 'body': 'Replace the curve on each pair of pieces with a parabola. $n$ must be **even**:\n$$S_n = \\frac{\\Delta x}{3}\\left[f(x_0) + 4f(x_1) + 2f(x_2) + 4f(x_3) + \\cdots + 4f(x_{n-1}) + f(x_n)\\right]$$\nWeights: $1, 4, 2, 4, \\ldots, 2, 4, 1$. Simpson is usually much more accurate than Trapezoid for the same $n$.'},
    ],
    'mistakes': ['Using $\\frac{\\Delta x}{2}$ for Simpson (it\'s $\\frac{\\Delta x}{3}$), or the Simpson weights for Trapezoid.',
                 'Using Simpson\'s Rule with an odd $n$.',
                 'Rounding the $f(x_i)$ values too early. Keep 6 decimals until the end.',
                 'Evaluating trig functions in degrees instead of radians.'],
    'summary': '$\\Delta x = \\frac{b-a}{n}$.\nTrapezoid: $\\frac{\\Delta x}{2}$, weights $1,2,\\ldots,2,1$.\nSimpson ($n$ even): $\\frac{\\Delta x}{3}$, weights $1,4,2,4,\\ldots,4,1$.',
}

# =====================================================================
# 15. Error bounds for numerical integration
# =====================================================================
EB = [  # f, a, b, K2 (max |f''|), K4 (max |f''''|), explanations
    ('\\sin x', 0, 1, 1, 1, '$f\'\'(x) = -\\sin x$ and $f^{(4)}(x) = \\sin x$, both at most 1 in size'),
    ('\\sin x', 0, 2, 1, 1, '$f\'\'(x) = -\\sin x$ and $f^{(4)}(x) = \\sin x$, both at most 1 in size'),
    ('\\cos x', 0, 1, 1, 1, '$f\'\'(x) = -\\cos x$ and $f^{(4)}(x) = \\cos x$, both at most 1 in size'),
    ('e^x', 0, 1, sp.E, sp.E, 'every derivative is $e^x$, which is largest at $x = 1$: $K = e$'),
    ('\\frac1x', 1, 2, 2, 24, '$f\'\'(x) = \\frac{2}{x^3}$ (max 2 at $x=1$) and $f^{(4)}(x) = \\frac{24}{x^5}$ (max 24 at $x = 1$)'),
    ('\\ln x', 1, 2, 1, 6, '$f\'\'(x) = -\\frac{1}{x^2}$ (max size 1 at $x=1$) and $f^{(4)}(x) = -\\frac{6}{x^4}$ (max size 6 at $x = 1$)'),
    ('x^4', 0, 1, 12, 24, '$f\'\'(x) = 12x^2$ (max 12 at $x=1$) and $f^{(4)}(x) = 24$'),
    ('e^{2x}', 0, 1, 4 * sp.E ** 2, 16 * sp.E ** 2, '$f\'\'(x) = 4e^{2x}$ (max $4e^2$) and $f^{(4)}(x) = 16e^{2x}$ (max $16e^2$)'),
]


def g_errbound(r, tier):
    fs, a, b, K2, K4, why = r.choice(EB)
    meth = r.choice(['T', 'S'])
    L_ = b - a
    if tier == 1:
        n = r.choice([4, 6, 8, 10])
        if meth == 'T':
            bound = K2 * sp.Integer(L_) ** 3 / (12 * n ** 2)
            sol = ('Trapezoid error bound: $$|E_T| \\le \\frac{K(b-a)^3}{12n^2}$$ where $K \\ge |f\'\'(x)|$ on the interval.\nHere %s, so $K = %s$ for Trapezoid.\n$$|E_T| \\le \\frac{%s\\cdot %d^3}{12\\cdot %d^2} = %s \\approx %s$$') % (why, L(K2), L(K2), L_, n, L(bound), num_str(float(bound), 6))
        else:
            bound = K4 * sp.Integer(L_) ** 5 / (180 * n ** 4)
            sol = ('Simpson error bound: $$|E_S| \\le \\frac{K(b-a)^5}{180n^4}$$ where $K \\ge |f^{(4)}(x)|$ on the interval.\nHere %s, so $K = %s$ for Simpson.\n$$|E_S| \\le \\frac{%s\\cdot %d^5}{180\\cdot %d^4} = %s \\approx %s$$') % (why, L(K4), L(K4), L_, n, L(bound), num_str(float(bound), 8))
        name = 'Trapezoid Rule' if meth == 'T' else 'Simpson\'s Rule'
        q = 'Use the error bound formula to find the maximum possible error when $\\int_{%d}^{%d} %s\\,dx$ is approximated by the %s with $n = %d$.' % (a, b, fs, name, n)
        return P(1, 'eb-bound-' + meth, q, NUM(bound, tol=abs(float(bound)) * 0.02, show='$\\le %s \\approx %s$' % (L(bound), num_str(float(bound), 8))), sol)
    eps = r.choice([sp.Rational(1, 1000), sp.Rational(1, 10000), sp.Rational(5, 10000), sp.Rational(1, 100000)])
    if meth == 'T':
        need = sp.sqrt(K2 * sp.Integer(L_) ** 3 / (12 * eps)); nval = float(need)
        if abs(nval - round(nval)) < 1e-6:
            return None
        n = math.ceil(nval)
        sol = ('Need $\\frac{K(b-a)^3}{12n^2} \\le %s$ with $K = %s$ (%s).\nSolve for $n$: $$n^2 \\ge \\frac{%s\\cdot%d^3}{12\\cdot %s} \\quad\\Rightarrow\\quad n \\ge %s$$\nRound **up** to the next whole number: $n = %d$.') % (L(eps), L(K2), why, L(K2), L_, L(eps), num_str(nval, 3), n)
        name = 'Trapezoid Rule'
    else:
        need = (K4 * sp.Integer(L_) ** 5 / (180 * eps)) ** sp.Rational(1, 4); nval = float(need)
        n = math.ceil(nval)
        if n % 2:
            n += 1
        sol = ('Need $\\frac{K(b-a)^5}{180n^4} \\le %s$ with $K = %s$ (%s).\nSolve for $n$: $$n^4 \\ge \\frac{%s\\cdot%d^5}{180\\cdot %s} \\quad\\Rightarrow\\quad n \\ge %s$$\nRound up, and Simpson needs an **even** $n$: $n = %d$.') % (L(eps), L(K4), why, L(K4), L_, L(eps), num_str(nval, 3), n)
        name = 'Simpson\'s Rule'
    q = 'How large must $n$ be to guarantee that the %s approximation of $\\int_{%d}^{%d} %s\\,dx$ is accurate to within $%s$?' % (name, a, b, fs, L(eps))
    return P(2, 'eb-n-' + meth, q, NUM(n, tol=0.01, show='$n = %d$' % n), sol)


L_ERRBOUND = {
    'intro': 'A numerical approximation is only useful if you know how far off it might be. Error bounds give a guaranteed worst case, and tell you how many subintervals you need for a target accuracy.',
    'sections': [
        {'h': 'The bounds', 'body': 'If $|f\'\'(x)| \\le K$ on $[a,b]$: $$|E_T| \\le \\frac{K(b-a)^3}{12n^2}$$\nIf $|f^{(4)}(x)| \\le K$ on $[a,b]$: $$|E_S| \\le \\frac{K(b-a)^5}{180n^4}$$\nTrapezoid uses the **second** derivative; Simpson uses the **fourth**.'},
        {'h': 'Finding K', 'body': 'Differentiate twice (or four times), then find the largest value of $|f^{(k)}(x)|$ on the interval. Often the derivative is monotonic, so the max is at an endpoint. Any upper bound works; a smaller one gives a tighter estimate. For $\\sin x$ or $\\cos x$, $K = 1$ is always safe.'},
        {'h': 'Solving for n', 'body': 'To guarantee error at most $\\varepsilon$, set the bound $\\le \\varepsilon$ and solve for $n$:\n$$n \\ge \\sqrt{\\frac{K(b-a)^3}{12\\varepsilon}} \\;\\text{(Trapezoid)}, \\qquad n \\ge \\sqrt[4]{\\frac{K(b-a)^5}{180\\varepsilon}} \\;\\text{(Simpson)}$$\nThen round **up** to a whole number (and to an **even** number for Simpson).'},
    ],
    'mistakes': ['Using the wrong derivative: second for Trapezoid, fourth for Simpson.',
                 'Rounding $n$ down. The bound only holds if $n$ is at least the computed value.',
                 'Forgetting Simpson needs an even $n$.'],
    'summary': '$|E_T|\\le\\frac{K(b-a)^3}{12n^2}$, $K \\ge |f\'\'|$.\n$|E_S|\\le\\frac{K(b-a)^5}{180n^4}$, $K \\ge |f^{(4)}|$.\nSolve for $n$, round up (even for Simpson).',
}

# =====================================================================
# 16. Choosing an integration strategy
# =====================================================================
METHODS = ['u-substitution', 'Integration by parts', 'Trig substitution', 'Partial fractions', 'Trig identities (powers of trig functions)', 'Completing the square', 'Long division first']
STRAT1 = [
    (lambda r: '%dx\\cos(x^2 + %d)' % (r.choice([1, 2, 3]), r.randint(1, 5)), 0, 'The derivative of the inside, $x^2 + c$, is $2x$, which is sitting right there. Let $u = x^2 + c$.'),
    (lambda r: '\\frac{e^x}{%d + e^x}' % r.randint(1, 6), 0, 'The numerator is the derivative of the denominator. Let $u = c + e^x$ to get $\\ln(c + e^x)$.'),
    (lambda r: '\\frac{x}{x^2 + %d}' % r.randint(1, 9), 0, 'The numerator is (half) the derivative of the denominator. Let $u = x^2 + c$.'),
    (lambda r: 'x^%d e^{%dx}' % (r.choice([1, 2]), r.choice([2, 3, 5])), 1, 'A polynomial times an exponential: let $u$ be the polynomial (LIATE) and integrate by parts.'),
    (lambda r: 'x^%d \\ln x' % r.choice([2, 3, 4]), 1, 'Log times a power: let $u = \\ln x$ and $dv = x^n dx$.'),
    (lambda r: 'x\\sin(%dx)' % r.choice([2, 3, 4]), 1, 'Polynomial times trig: let $u = x$ and integrate by parts.'),
    (lambda r: '\\frac{1}{(x-%d)(x+%d)}' % (r.randint(1, 4), r.randint(1, 4)), 3, 'A rational function with a factored denominator of distinct linear factors: partial fractions.'),
    (lambda r: '\\frac{%dx+1}{x^2-%d}' % (r.randint(2, 5), r.choice([1, 4, 9])), 3, 'The denominator factors as a difference of squares, and the numerator isn\'t its derivative: partial fractions.'),
    (lambda r: '\\sqrt{%d-x^2}' % r.choice([4, 9, 16, 25]), 2, 'A lone $\\sqrt{a^2-x^2}$ with no $x$ outside to substitute: trig substitution $x = a\\sin\\theta$.'),
    (lambda r: '\\frac{1}{x^2\\sqrt{x^2+%d}}' % r.choice([1, 4, 9]), 2, 'The radical $\\sqrt{x^2+a^2}$ with no matching derivative outside: trig substitution $x = a\\tan\\theta$.'),
    (lambda r: '\\sin^%d x\\cos^2 x' % r.choice([3, 5]), 4, 'Powers of sine and cosine with an odd sine power: use $\\sin^2 = 1 - \\cos^2$ and $u = \\cos x$.'),
    (lambda r: '\\tan^2 x\\sec^%d x' % r.choice([2, 4]), 4, 'Even power of secant: save $\\sec^2 x$ and let $u = \\tan x$ after using $\\sec^2 = 1+\\tan^2$.'),
    (lambda r: '\\frac{1}{x^2+%dx+%d}' % (2 * r.choice([1, 2, 3]), r.choice([10, 13, 17, 20])), 5, 'The quadratic doesn\'t factor (negative discriminant). Complete the square to get an arctangent.'),
]
STRAT2 = [
    (lambda r: '\\frac{x}{\\sqrt{%d-x^2}}' % r.choice([4, 9, 16]), 0, 'It looks like a trig-substitution problem, but the $x$ outside is the derivative of the inside (up to a constant). $u = a^2 - x^2$ is much faster.'),
    (lambda r: 'x\\sqrt{x+%d}' % r.randint(1, 6), 0, 'Let $u = x + c$, so $x = u - c$. The integrand becomes $(u - c)\\sqrt u$, a sum of powers.'),
    (lambda r: '\\arctan(%dx)' % r.choice([1, 2, 3]), 1, 'A single inverse trig function: parts with $u = \\arctan(kx)$, $dv = dx$.'),
    (lambda r: '\\frac{2x+%d}{x^2+%dx+%d}' % ((lambda b: (b, b, r.randint(1, 9)))(r.choice([2, 4, 6]))), 0, 'The numerator is exactly the derivative of the denominator, so $u = $ denominator gives a log. No need for partial fractions.'),
    (lambda r: '\\frac{x^3}{x-%d}' % r.randint(1, 4), 6, 'The top has higher degree than the bottom. Divide first; the remainder gives a simple log.'),
    (lambda r: '\\frac{x^%d+1}{x^2+1}' % r.choice([3, 4]), 6, 'Improper rational function: long division first, then arctangent and log pieces.'),
    (lambda r: '\\sin x\\cos x\\,e^{\\sin x}' if r.random() < 0.5 else '\\frac{\\ln x}{x}', 0, 'One piece is the derivative of another ($\\cos x$ for $\\sin x$, or $\\frac1x$ for $\\ln x$). Plain substitution.'),
    (lambda r: '\\frac{1}{x^2-%d}' % r.choice([1, 4, 9, 16]), 3, '$x^2 - a^2 = (x-a)(x+a)$ factors, so partial fractions gives two logs (trig substitution also works but is slower).'),
    (lambda r: 'x^2 e^{x^3}', 0, 'The $x^2$ is (a third of) the derivative of $x^3$. Let $u = x^3$; parts would be a mess.'),
    (lambda r: '\\frac{x^2}{\\sqrt{%d-x^2}}' % r.choice([1, 4, 9]), 2, 'Here substitution fails: $x^2$ is not the derivative of $a^2 - x^2$. Use $x = a\\sin\\theta$.'),
    (lambda r: '\\cos^2(%dx)' % r.choice([2, 3]), 4, 'An even power of cosine alone: power-reducing identity $\\cos^2\\theta = \\frac{1+\\cos2\\theta}{2}$.'),
    (lambda r: '\\frac{%d}{\\sqrt{-x^2+%dx}}' % (r.randint(1, 3), r.choice([2, 4, 6])), 5, 'Complete the square under the root to get $\\sqrt{k^2 - (x-h)^2}$, which gives an arcsine.'),
]


def g_strategy(r, tier):
    gen, ans, why = r.choice(STRAT1 if tier == 1 else STRAT2)
    expr_tex = gen(r)
    q = 'Which method is the best first step for $$\\int %s\\,dx$$' % expr_tex
    return P(tier, 'strategy', q, CHOICE(METHODS, ans), why)


L_STRATEGY = {
    'intro': 'On an exam, integrals don\'t come labeled with their technique. The real skill is recognizing which tool fits. A quick checklist gets you there almost every time.',
    'sections': [
        {'h': 'The checklist', 'body': '1. **Simplify first.** Expand, cancel, use an identity, split a fraction.\n2. **Obvious substitution?** Is some piece the derivative of another piece (up to a constant)? Then $u$-substitution.\n3. **Classify the integrand:**\n- Product of different types (polynomial times $e^x$, $\\ln x$, trig, inverse trig) → **integration by parts**\n- Rational function → if improper, **long division**; if the bottom factors, **partial fractions**; if it\'s an irreducible quadratic, **complete the square**\n- Powers of sin/cos or tan/sec → **trig identities**\n- $\\sqrt{a^2-x^2}$, $\\sqrt{a^2+x^2}$, $\\sqrt{x^2-a^2}$ with no easy substitution → **trig substitution**\n4. **Try again.** If the first method stalls, a different substitution often turns it into one of the forms above.'},
        {'h': 'Substitution beats everything', 'body': 'Always check substitution first, even when another method "matches." $\\int\\frac{x}{\\sqrt{9-x^2}}dx$ has a trig-substitution radical, but $u = 9 - x^2$ finishes it in one line. $\\int\\frac{2x+3}{x^2+3x+5}dx$ is rational, but the top is the derivative of the bottom, so it\'s just a log.'},
    ],
    'mistakes': ['Jumping to a heavy method (trig sub, partial fractions) before checking for a simple substitution.',
                 'Trying partial fractions on an improper fraction instead of dividing first.',
                 'Forgetting that one integral can need two techniques in a row (for example, substitution and then parts).'],
    'summary': 'Simplify, then look for a substitution.\nProducts: parts. Rational: divide, factor or complete the square.\nTrig powers: identities. Radicals: trig substitution.\nIf it stalls, try a different first move.',
}

SKILLS = {
    'integration-by-parts': (L_PARTS, g_parts),
    'repeated-parts-and-the-tabular-method': (L_TABULAR, g_tabular),
    'integrals-of-powers-of-sine-and-cosine': (L_SINCOS, g_sincos),
    'integrals-of-powers-of-tangent-and-secant': (L_TANSEC, g_tansec),
    'trig-substitution-for-a2x2': (L_TRIGSUB1, g_trigsub1),
    'trig-substitution-for-a2-x2-and-x2a2': (L_TRIGSUB2, g_trigsub2),
    'partial-fractions-with-distinct-linear-factors': (L_PF1, g_pf1),
    'partial-fractions-with-repeated-and-irreducible-': (L_PF2, g_pf2),
    'polynomial-division-before-integrating': (L_POLYDIV, g_polydiv),
    'completing-the-square-in-integrals': (L_SQUARE, g_square),
    'improper-integrals-with-infinite-limits': (L_IMPINF, g_impinf),
    'improper-integrals-with-discontinuous-integrands': (L_IMPDISC, g_impdisc),
    'comparison-test-for-improper-integrals': (L_COMPARE, g_compare),
    'trapezoid-and-simpson-s-rules': (L_NUMINT, g_numint),
    'error-bounds-for-numerical-integration': (L_ERRBOUND, g_errbound),
    'choosing-an-integration-strategy': (L_STRATEGY, g_strategy),
}
