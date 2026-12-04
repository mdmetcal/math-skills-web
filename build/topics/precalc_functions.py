"""Precalculus · Functions in depth."""
import sympy as sp
from framework import *

TOPIC = 'functions'
R = sp.Rational


def ex(v, d=4):
    v = sp.nsimplify(v) if isinstance(v, float) else sp.sympify(v)
    return L(v) + ('' if v.is_Rational else r' \approx ' + num_str(float(v), d))


def sub(f, a):
    """LaTeX for f evaluated at a, showing the substitution."""
    a = sp.sympify(a)
    s = '\\left(' + L(a) + '\\right)'
    return L(f.subs(x, sp.Symbol('XX'))).replace('XX', s)


def cases(pieces):
    """pieces: [(expr, condition_tex), ...] -> LaTeX cases block."""
    return '\\begin{cases} ' + ' \\\\ '.join('%s & %s' % (L(e), c) for e, c in pieces) + ' \\end{cases}'


def lin(r, lo=-5, hi=5):
    return rnd(r, 1, 5) * r.choice([1, -1]) * x + rnd(r, lo, hi)


def quad(r):
    return r.choice([1, 1, 2, -1]) * x ** 2 + rnd(r, -4, 4) * x + rnd(r, -5, 5)


def shuffle_choice(r, correct, wrong):
    opts = [correct] + list(wrong)
    r.shuffle(opts)
    return CHOICE(opts, opts.index(correct))


# ------------------------------------------------------------------ 1. function notation
CONTEXTS = [
    ('h', 't', 'the height of a ball, in feet, $t$ seconds after it is thrown', 'seconds', 'the height is {b} feet', 'feet'),
    ('C', 'n', 'the cost, in dollars, of printing $n$ flyers', 'flyers', 'the cost is {b} dollars', 'dollars'),
    ('P', 't', 'the population of a town, in thousands, $t$ years after 2000', 'years after 2000', 'the population is {b} thousand', 'thousand people'),
    ('T', 'm', 'the temperature of a cup of coffee, in degrees Fahrenheit, $m$ minutes after it is poured', 'minutes', 'the temperature is {b} degrees', 'degrees'),
    ('D', 'g', 'the distance, in miles, a car can drive on $g$ gallons of gas', 'gallons', 'the car can drive {b} miles', 'miles'),
    ('W', 'w', 'the weight of a puppy, in pounds, at $w$ weeks old', 'weeks old', 'the puppy weighs {b} pounds', 'pounds'),
]


def g_notation(r, tier):
    if tier == 1:
        kind = r.choice(['meaning', 'solve', 'solve'])
        if kind == 'meaning':
            F, v, desc, unit_in, out, unit_out = r.choice(CONTEXTS)
            a, b = rnd(r, 2, 12), rnd(r, 15, 90)
            if a == b:
                return None
            u_in = unit_in.split()[0]
            correct = 'When the input is %d %s, %s.' % (a, unit_in, out.format(b=b))
            wrong = ['When the input is %d %s, %s.' % (b, unit_in, out.format(b=a)),
                     '$%s$ multiplied by $%d$ equals $%d$.' % (F, a, b),
                     'The output goes up by %d %s for every %d %s.' % (b, unit_out, a, u_in)]
            q = 'Let $%s(%s)$ be %s. What does $%s(%d) = %d$ mean?' % (F, v, desc, F, a, b)
            sol = 'In $%s(%d) = %d$, the number inside the parentheses is the **input** ($%s = %d$ %s) and the number on the right is the **output**. So: %s\n$%s(%d)$ does not mean multiplication; it means "%s evaluated at %d".' % (
                F, a, b, v, a, unit_in, correct, F, a, F, a)
            return P(1, 'not-meaning', q, shuffle_choice(r, correct, wrong), sol)
        f = lin(r)
        k = rnd(r, -12, 15)
        s = sp.solve(sp.Eq(f, k), x)[0]
        q = 'Let $f(x) = %s$. Find the value of $x$ for which $f(x) = %d$.' % (L(f), k)
        sol = '$f(x) = %d$ means "which input gives the output $%d$?" Set the formula equal to $%d$ and solve:\n$$%s = %d \\quad\\Rightarrow\\quad x = %s$$\nCheck: $f\\left(%s\\right) = %s$.' % (
            k, k, k, L(f), k, L(s), L(s), L(f.subs(x, s)))
        return P(1, 'not-solve', q, NUM(s), sol)
    kind = r.choice(['expr', 'expr', 'quad'])
    if kind == 'expr':
        f = r.choice([x ** 2 + rnd(r, -5, 5) * x + rnd(r, -5, 5), rnd(r, 2, 4) * x ** 2 - rnd(r, 1, 5), x ** 2 - rnd(r, 1, 6) * x])
        c = rnd(r, 1, 4)
        what = r.choice(['shift', 'scale', 'diff'])
        if what == 'shift':
            e = sp.expand(f.subs(x, x + c)); lab = 'f(x + %d)' % c
            work = 'Replace every $x$ in the formula with $(x + %d)$: $$f(x + %d) = %s$$ Expand: $%s$.' % (c, c, sub(f, x + c).replace('\\left(x + %d\\right)' % c, '(x + %d)' % c), L(e))
        elif what == 'scale':
            e = sp.expand(f.subs(x, c * x)); lab = 'f(%dx)' % c
            work = 'Replace every $x$ with $(%dx)$: $$f(%dx) = %s = %s$$' % (c, c, L(f.subs(x, sp.Symbol('XX'))).replace('XX', '(%dx)' % c), L(e))
        else:
            e = sp.expand(f.subs(x, x + c) - f); lab = 'f(x + %d) - f(x)' % c
            work = 'First $f(x + %d) = %s$. Subtract $f(x) = %s$: $$f(x + %d) - f(x) = %s$$' % (c, L(sp.expand(f.subs(x, x + c))), L(f), c, L(e))
        q = 'Let $f(x) = %s$. Find and simplify $%s$.' % (L(f), lab)
        sol = work + '\nThe key idea: whatever is inside the parentheses replaces $x$ everywhere.'
        return P(2, 'not-expr', q, EXPR(e), sol)
    p_, q_ = sorted(r.sample(range(-6, 8), 2))
    c = rnd(r, -5, 5)
    f = sp.expand((x - p_) * (x - q_) + c)
    q = 'Let $f(x) = %s$. Find all $x$ with $f(x) = %d$, and enter the larger one.' % (L(f), c)
    sol = 'Set $%s = %d$, so $%s = 0$. Factor: $%s = 0$, giving $x = %d$ or $x = %d$. The larger is $%d$.' % (L(f), c, L(sp.expand(f - c)), L(sp.factor(f - c)), p_, q_, q_)
    assert sorted(sp.solve(sp.Eq(f, c), x)) == [p_, q_]
    return P(2, 'not-quad', q, NUM(q_), sol)


L_NOTATION = lesson(
    'Function notation is a compact way to say "plug this in and see what comes out." $f(3)$ is read "f of 3": the output of $f$ when the input is $3$.',
    [('Reading it', '- $f$ is the name of the function, $x$ is the input, and $f(x)$ is the output.\n- $f(3) = 10$ says: input $3$, output $10$. The point $(3, 10)$ is on the graph.\n- It is **not** multiplication. $f(3)$ doesn\'t mean $f \\times 3$.\nIn context: if $h(t)$ is a ball\'s height in feet after $t$ seconds, $h(2) = 40$ means "after 2 seconds the ball is 40 feet up."'),
     ('Two directions', '**Evaluate** $f(a)$: you know the input, find the output. Substitute.\n**Solve** $f(x) = k$: you know the output, find the input. Set the formula equal to $k$ and solve.\nExample with $f(x) = 3x - 7$: $f(4) = 12 - 7 = 5$, but $f(x) = 5$ means $3x - 7 = 5$, so $x = 4$.'),
     ('Plugging in expressions', 'The input can be an expression. Replace **every** $x$ with it, in parentheses.\nWith $f(x) = x^2 - 3x$: $$f(x + 2) = (x + 2)^2 - 3(x + 2) = x^2 + 4x + 4 - 3x - 6 = x^2 + x - 2$$')],
    ['Treating $f(x)$ as $f$ times $x$.', 'Writing $f(x + 2) = f(x) + 2$. Those are different things.', 'Forgetting parentheses when substituting, so $(x+2)^2$ turns into $x + 2^2$.', 'Mixing up "find $f(5)$" with "solve $f(x) = 5$".'],
    '$f(a)$: input $a$, output $f(a)$.\nEvaluate: substitute. Solve $f(x) = k$: set equal, solve.\nSubstitute expressions in parentheses, everywhere.')


# ------------------------------------------------------------------ 2. domain and range
def g_domain(r, tier):
    a, b, c, k = rnd(r, -6, 6), rnd(r, 1, 4), rnd(r, -5, 5), rnd(r, 1, 3)
    if tier == 1:
        kind = r.choice(['sqrt', 'log', 'sq-range', 'rational', 'graph', 'graph'])
        if kind == 'graph':
            x1, x2 = sorted(r.sample(range(-5, 6), 2))
            if x2 - x1 < 3:
                return None
            m = r.choice([R(1, 2), 1, -1, R(-1, 2), 2, -2, R(1, 3), R(-1, 3)])
            b0 = rnd(r, -2, 2)
            f = m * x + b0
            y1, y2 = f.subs(x, x1), f.subs(x, x2)
            if not (y1.is_Integer and y2.is_Integer) or max(abs(y1), abs(y2)) > 5:
                return None
            c1, c2 = r.choice([True, False]), r.choice([True, False])
            g = GRAPH((-6, 6), (-6, 6), curves=[(f, x1, x2)], dots=[(x1, y1, not c1), (x2, y2, not c2)], alt='A line segment with endpoint dots')
            ask = r.choice(['domain', 'range'])
            if ask == 'domain':
                ans = INTERVAL(x1, x2, c1, c2)
                sol = 'The domain is the set of $x$-values the graph covers, reading left to right. It runs from $x = %d$ to $x = %d$. A filled dot means the endpoint is included (square bracket); an open dot means it isn\'t (round bracket). Domain: %s.' % (x1, x2, ans['show'])
            else:
                lo_y, hi_y = min(y1, y2), max(y1, y2)
                lc = c1 if y1 == lo_y else c2
                rc = c2 if y2 == hi_y else c1
                ans = INTERVAL(lo_y, hi_y, lc, rc)
                sol = 'The range is the set of $y$-values the graph covers, reading bottom to top. The lowest point is at height $%d$ and the highest at $%d$. Each endpoint is included only if its dot is filled. Range: %s.' % (lo_y, hi_y, ans['show'])
            q = 'Find the %s of the function graphed below. Open circles are not part of the graph. Give your answer in interval notation.%s' % (ask, g)
            return P(1, 'dom-graph', q, ans, sol)
        if kind == 'sqrt':
            f = sp.sqrt(b * x - b * a) if r.random() < 0.5 else sp.sqrt(b * a - b * x)
            inc = f == sp.sqrt(b * x - b * a)
            q = 'Find the domain of $f(x) = %s$.' % L(f)
            ans = INTERVAL(a, None, True, False) if inc else INTERVAL(None, a, False, True)
            sol = 'A square root needs a nonnegative inside: $%s \\ge 0$, which gives $x %s %d$. Domain: %s.' % (L(f.args[0]), '\\ge' if inc else '\\le', a, ans['show'])
            return P(1, 'dom-formula', q, ans, sol)
        if kind == 'log':
            f = sp.log(x - a) + c
            q = 'Find the domain of $f(x) = %s$.' % L(f)
            ans = INTERVAL(a, None, False, False)
            sol = 'A logarithm needs a strictly positive input: $%s > 0$, so $x > %d$. Domain: %s.' % (L(x - a), a, ans['show'])
            return P(1, 'dom-formula', q, ans, sol)
        if kind == 'rational':
            f = (x + c) / (b * x - b * a)
            if sp.simplify(f) != f or c == -a:
                return None
            q = 'The function $f(x) = %s$ is defined for every real number except one. Which value of $x$ is excluded?' % L(f)
            sol = 'You can\'t divide by zero. Set the denominator to zero: $%s = 0$ gives $x = %d$. So the domain is all reals except $%d$.' % (L(b * x - b * a), a, a)
            return P(1, 'dom-excl', q, NUM(a), sol)
        sgn = r.choice([1, -1])
        f = sgn * k * (x - a) ** 2 + c
        q = 'Find the range of $f(x) = %s$.' % L(f)
        ans = INTERVAL(c, None, True, False) if sgn > 0 else INTERVAL(None, c, False, True)
        sol = '$%s$ is never negative and equals $0$ at $x = %d$. %s So the %s value is $%d$ and the range is %s.' % (
            L((x - a) ** 2), a, 'Multiplying by a positive number and adding $%d$ means $f(x) \\ge %d$.' % (c, c) if sgn > 0 else 'Multiplying by a negative number flips it, so $f(x) \\le %d$.' % c,
            'smallest' if sgn > 0 else 'largest', c, ans['show'])
        return P(1, 'dom-range', q, ans, sol)
    kind = r.choice(['range2', 'range2', 'dom2', 'dom2'])
    if kind == 'range2':
        opt = r.choice(['sqrt', 'exp', 'abs', 'recip', 'negsqrt'])
        if opt == 'sqrt':
            f = sp.sqrt(x - a) + c; ans = INTERVAL(c, None, True, False)
            why = '$\\sqrt{%s}$ takes every value from $0$ up (it equals $0$ at $x = %d$). Adding $%d$ shifts that to $[%d, \\infty)$.' % (L(x - a), a, c, c)
        elif opt == 'negsqrt':
            f = -k * sp.sqrt(x - a) + c; ans = INTERVAL(None, c, False, True)
            why = '$\\sqrt{%s} \\ge 0$, so $%s \\le 0$. It hits $0$ at $x = %d$ and goes down forever. Adding $%d$: $f(x) \\le %d$.' % (L(x - a), L(-k * sp.sqrt(x - a)), a, c, c)
        elif opt == 'exp':
            f = k * sp.exp(x) + c if r.random() < 0.5 else k * 2 ** x + c; ans = INTERVAL(c, None, False, False)
            why = 'Exponentials are always positive and get as close to $0$ as you like, but never reach it. So $%s > 0$, and adding $%d$ gives $f(x) > %d$. The value $%d$ itself is never reached.' % (L(f - c), c, c, c)
        elif opt == 'abs':
            f = -k * sp.Abs(x - a) + c; ans = INTERVAL(None, c, False, True)
            why = '$|%s| \\ge 0$, so $%s \\le 0$, with equality at $x = %d$. Adding $%d$: $f(x) \\le %d$.' % (L(x - a), L(-k * sp.Abs(x - a)), a, c, c)
        else:
            f = k / (x ** 2 + 1) + c; ans = INTERVAL(c, c + k, False, True)
            why = '$x^2 + 1 \\ge 1$, so $0 < \\frac{1}{x^2 + 1} \\le 1$ (largest at $x = 0$, shrinking toward $0$ but never reaching it). Multiply by $%d$ and add $%d$: $%d < f(x) \\le %d$.' % (k, c, c, c + k)
        q = 'Find the range of $f(x) = %s$. Give your answer in interval notation.' % L(f)
        return P(2, 'dom-range2', q, ans, why + ' Range: %s.' % ans['show'])
    opt = r.choice(['prod', 'recipsqrt', 'sqrtlog'])
    p_, q_ = sorted(r.sample(range(-6, 7), 2))
    if opt == 'prod':
        f = sp.sqrt((x - p_) * (q_ - x)); ans = INTERVAL(p_, q_, True, True)
        why = 'Need $(x %s)(%d - x) \\ge 0$. The factors are zero at $x = %d$ and $x = %d$. Test a point in between, say $x = %s$: both factors are positive, so the product is positive. Outside, one factor is negative. Domain: %s.' % (
            ('- %d' % p_) if p_ >= 0 else ('+ %d' % -p_), q_, p_, q_, L(R(p_ + q_, 2)), ans['show'])
        q = 'Find the domain of $f(x) = \\sqrt{(x %s)(%d - x)}$.' % (('- %d' % p_) if p_ >= 0 else ('+ %d' % -p_), q_)
    elif opt == 'recipsqrt':
        f = k / sp.sqrt(q_ - x); ans = INTERVAL(None, q_, False, False)
        why = 'Two rules at once: the square root needs $%s \\ge 0$, and the denominator can\'t be $0$, so $%s > 0$ strictly. That gives $x < %d$. Domain: %s.' % (L(q_ - x), L(q_ - x), q_, ans['show'])
        q = 'Find the domain of $f(x) = %s$.' % L(f)
    else:
        f = sp.sqrt(x - p_) + sp.log(q_ - x); ans = INTERVAL(p_, q_, True, False)
        why = 'Every piece has to make sense. $\\sqrt{x - %s}$ needs $x \\ge %d$. $\\ln(%s)$ needs $%s > 0$, so $x < %d$. Both together: $%d \\le x < %d$. Domain: %s.' % (
            L(p_) if p_ >= 0 else '(' + L(p_) + ')', p_, L(q_ - x), L(q_ - x), q_, p_, q_, ans['show'])
        q = 'Find the domain of $f(x) = %s$.' % L(f)
    return P(2, 'dom-formula2', q, ans, why)


L_DOMAIN = lesson(
    'The **domain** is every input a function will accept. The **range** is every output it actually produces. With a formula, the domain is usually "all real numbers, except where something breaks."',
    [('What breaks a formula', '- **Division by zero**: exclude $x$ where a denominator is $0$.\n- **Even roots of negatives**: inside $\\sqrt{\\ \\ }$ must be $\\ge 0$.\n- **Logs of non-positives**: inside $\\ln$ must be $> 0$.\nIf none of these show up (like a polynomial), the domain is $(-\\infty, \\infty)$.'),
     ('Worked examples', '- $f(x) = \\sqrt{2x - 6}$: need $2x - 6 \\ge 0$, so $x \\ge 3$. Domain $[3, \\infty)$.\n- $g(x) = \\frac{1}{\\sqrt{5 - x}}$: root needs $5 - x \\ge 0$, denominator needs $\\ne 0$, so $5 - x > 0$. Domain $(-\\infty, 5)$.\n- $h(x) = -2(x - 1)^2 + 4$: the square is $\\ge 0$, so $-2(\\ldots) \\le 0$ and $h(x) \\le 4$. Range $(-\\infty, 4]$.'),
     ('Interval notation', 'Square bracket $[\\ ]$: endpoint included. Round bracket $(\\ )$: not included. Infinity always gets a round bracket.\n$x \\ge 3$ is $[3, \\infty)$; $-2 < x \\le 5$ is $(-2, 5]$.'),
     ('From a graph', 'Domain: squash the graph onto the $x$-axis and see what it covers. Range: squash it onto the $y$-axis. A filled dot at an end means that value is included; an open circle means it isn\'t.')],
    ['Using $\\ge 0$ for a log (it\'s $> 0$) or for a root in a denominator (also $> 0$).', 'Putting a square bracket next to $\\infty$.', 'Reading the range off the $x$-axis.', 'Forgetting that $e^x$ never actually reaches $0$, so $e^x + 2$ has range $(2, \\infty)$, not $[2, \\infty)$.'],
    'Domain: avoid dividing by 0, even roots of negatives, logs of non-positives.\nRange: what outputs actually happen.\n$[\\ ]$ included, $(\\ )$ not; $\\infty$ always $(\\ )$.')


# ------------------------------------------------------------------ 3. evaluate functions
def g_eval(r, tier):
    if tier == 1:
        kind = r.choice(['poly', 'rat', 'piece', 'piece'])
        if kind == 'poly':
            f = r.choice([quad(r), rnd(r, 1, 3) * x ** 3 - rnd(r, -4, 4) * x, -x ** 2 + rnd(r, -5, 5)])
            a = r.choice([rnd(r, -4, 4), R(1, 2), R(-1, 2), R(3, 2)])
            v = f.subs(x, a)
            q = 'Let $f(x) = %s$. Find $f\\left(%s\\right)$.' % (L(f), L(a))
            sol = 'Replace each $x$ with $%s$ (in parentheses, so signs and powers come out right): $$f\\left(%s\\right) = %s = %s$$' % (L(a), L(a), sub(f, a), L(v))
            return P(1, 'ev-formula', q, NUM(v), sol)
        if kind == 'rat':
            f = r.choice([(x + rnd(r, -5, 5)) / (x ** 2 + 1), (rnd(r, 1, 4) * x - 1) / (x + rnd(r, 1, 6)), sp.sqrt(x + rnd(r, 5, 10)) + rnd(r, -3, 3)])
            a = rnd(r, -4, 4)
            v = sp.simplify(f.subs(x, a))
            if v.has(sp.zoo) or not v.is_real:
                return None
            q = 'Let $f(x) = %s$. Find $f(%s)$.' % (L(f), L(a))
            sol = 'Substitute $x = %s$: $$f(%s) = %s = %s$$' % (L(a), L(a), sub(f, a), ex(v))
            return P(1, 'ev-formula', q, NUM(v), sol)
        c = rnd(r, -2, 3)
        f1, f2 = r.choice([(x ** 2, 2 * x + 1), (lin(r), x ** 2 - rnd(r, 1, 4)), (rnd(r, 1, 5) + 0 * x, lin(r)), (lin(r), lin(r))])
        a = r.choice([c, c - rnd(r, 1, 3), c + rnd(r, 1, 3)])
        v = f1.subs(x, a) if a < c else f2.subs(x, a)
        q = 'Let $$f(x) = %s$$ Find $f(%d)$.' % (cases([(f1, 'x < %d' % c), (f2, 'x \\ge %d' % c)]), a)
        sol = 'First decide which piece applies. $x = %d$ %s, so use $f(x) = %s$: $$f(%d) = %s = %s$$' % (
            a, 'is less than $%d$' % c if a < c else ('satisfies $x \\ge %d$' % c), L(f1 if a < c else f2), a, sub(f1 if a < c else f2, a), L(v))
        return P(1, 'ev-piece', q, NUM(v), sol)
    kind = r.choice(['piece3', 'expr', 'expr'])
    if kind == 'piece3':
        c1, c2 = sorted(r.sample(range(-3, 4), 2))
        f1, f2, f3 = lin(r), x ** 2 + rnd(r, -3, 3), rnd(r, -6, 6) + 0 * x
        F = lambda v: f1.subs(x, v) if v < c1 else f2.subs(x, v) if v <= c2 else f3.subs(x, v)
        a, b = rnd(r, -5, 5), rnd(r, -5, 5)
        if r.random() < 0.5:
            v = F(a) + F(b)
            q = 'Let $$f(x) = %s$$ Find $f(%d) + f(%d)$.' % (cases([(f1, 'x < %d' % c1), (f2, '%d \\le x \\le %d' % (c1, c2)), (f3, 'x > %d' % c2)]), a, b)
            sol = '$f(%d) = %s$ and $f(%d) = %s$ (check which interval each input is in first). Sum: $%s$.' % (a, L(F(a)), b, L(F(b)), L(v))
        else:
            inner = F(a)
            v = F(inner)
            q = 'Let $$f(x) = %s$$ Find $f(f(%d))$.' % (cases([(f1, 'x < %d' % c1), (f2, '%d \\le x \\le %d' % (c1, c2)), (f3, 'x > %d' % c2)]), a)
            sol = 'Work inside out. $x = %d$ is in the %s piece, so $f(%d) = %s$.\nNow $f(%s)$: the input $%s$ is in the %s piece, so $f(%s) = %s$.' % (
                a, 'first' if a < c1 else 'second' if a <= c2 else 'third', a, L(inner), L(inner), L(inner), 'first' if inner < c1 else 'second' if inner <= c2 else 'third', L(inner), L(v))
        return P(2, 'ev-piece3', q, NUM(v), sol)
    f = r.choice([quad(r), 2 * x ** 2 - rnd(r, 1, 5) * x + rnd(r, -3, 3), x ** 3 - rnd(r, 1, 3) * x])
    c = rnd(r, 1, 4) * r.choice([1, -1])
    inp = r.choice([x + c, x - c, 2 * x + c, -x])
    e = sp.expand(f.subs(x, inp))
    q = 'Let $f(x) = %s$. Find $f\\left(%s\\right)$ and simplify.' % (L(f), L(inp))
    sol = 'Substitute $%s$ for every $x$: $$f\\left(%s\\right) = %s$$ Expand and collect like terms: $$%s$$' % (L(inp), L(inp), L(f.subs(x, sp.Symbol('XX'))).replace('XX', '\\left(' + L(inp) + '\\right)'), L(e))
    return P(2, 'ev-expr', q, EXPR(e), sol)


L_EVAL = lesson(
    'Evaluating a function means plugging in an input and simplifying. Easy in principle, but this is where sign errors and order-of-operations slips live.',
    [('The method', '1. Rewrite the formula with **parentheses** where every $x$ was.\n2. Put the input inside each pair of parentheses.\n3. Simplify using order of operations (powers before multiplying, multiplying before adding).\nExample: $f(x) = x^2 - 3x + 1$, find $f(-2)$: $$f(-2) = (-2)^2 - 3(-2) + 1 = 4 + 6 + 1 = 11$$'),
     ('Piecewise functions', 'A piecewise function uses different formulas on different intervals. Check which condition your input satisfies **first**, then use only that formula.\n$$f(x) = \\begin{cases} x^2 & x < 1 \\\\ 2x + 3 & x \\ge 1 \\end{cases}$$\n$f(-3) = 9$ (since $-3 < 1$) and $f(1) = 5$ (since $1 \\ge 1$). Watch the $\\le$ vs $<$ at the break point.'),
     ('Plugging in expressions', 'Same idea with an expression as the input. With $f(x) = 2x^2 - x$: $$f(x - 1) = 2(x - 1)^2 - (x - 1) = 2x^2 - 4x + 2 - x + 1 = 2x^2 - 5x + 3$$\nFor $f(f(2))$, work inside out: find $f(2)$, then plug that number back in.')],
    ['$-2^2 = -4$ but $(-2)^2 = 4$. Without parentheses you\'ll get the sign wrong.', 'Using the wrong piece of a piecewise function at the boundary point.', 'Distributing a minus sign to only the first term: $-(x - 1) = -x + 1$.'],
    'Parentheses around every input.\nPiecewise: find the right piece first.\n$f(f(a))$: inside out.')


# ------------------------------------------------------------------ 4. operations on functions
def g_ops(r, tier):
    f, g = r.choice([(lin(r), quad(r)), (quad(r), lin(r)), (lin(r), lin(r))])
    if tier == 1:
        if r.random() < 0.65:
            op = r.choice(['+', '-', '*', '/'])
            a = rnd(r, -3, 4)
            fa, ga = f.subs(x, a), g.subs(x, a)
            if op == '/' and ga == 0:
                return None
            v = {'+': fa + ga, '-': fa - ga, '*': fa * ga, '/': R(fa, ga) if ga != 0 else None}[op]
            nm = {'+': '(f + g)', '-': '(f - g)', '*': '(fg)', '/': '\\left(\\frac{f}{g}\\right)'}[op]
            q = 'Let $f(x) = %s$ and $g(x) = %s$. Find $%s(%d)$.' % (L(f), L(g), nm, a)
            pn = lambda v: '(%s)' % L(v) if v < 0 else L(v)
            comb = {'+': '%s + %s' % (L(fa), pn(ga)), '-': '%s - %s' % (L(fa), pn(ga)), '*': '%s \\cdot %s' % (pn(fa), pn(ga)), '/': '\\frac{%s}{%s}' % (L(fa), L(ga))}[op]
            sol = 'Evaluate each function separately, then combine: $f(%d) = %s$ and $g(%d) = %s$.\n$$%s(%d) = %s = %s$$' % (a, L(fa), a, L(ga), nm, a, comb, L(v))
            return P(1, 'op-val', q, NUM(v), sol)
        op = r.choice(['+', '-'])
        e = sp.expand(f + g if op == '+' else f - g)
        q = 'Let $f(x) = %s$ and $g(x) = %s$. Find $(f %s g)(x)$.' % (L(f), L(g), op)
        sol = '$(f %s g)(x) = f(x) %s g(x) = \\left(%s\\right) %s \\left(%s\\right)$.%s Combine like terms: $$%s$$' % (
            op, op, L(f), op, L(g), ' Distribute the minus sign to **every** term of $g$.' if op == '-' else '', L(e))
        return P(1, 'op-expr', q, EXPR(e), sol)
    kind = r.choice(['prod', 'quot', 'excl'])
    if kind == 'prod':
        f, g = lin(r), r.choice([quad(r), lin(r)])
        e = sp.expand(f * g)
        q = 'Let $f(x) = %s$ and $g(x) = %s$. Find $(fg)(x)$ and simplify.' % (L(f), L(g))
        sol = '$(fg)(x) = f(x)\\,g(x) = \\left(%s\\right)\\left(%s\\right)$. Multiply every term by every term and collect: $$%s$$' % (L(f), L(g), L(e))
        return P(2, 'op-prod', q, EXPR(e), sol)
    p_, q_ = r.sample(range(-5, 6), 2)
    k = rnd(r, 1, 3)
    if kind == 'quot':
        f, g = sp.expand(k * (x - p_) * (x - q_)), x - p_
        e = sp.expand(k * (x - q_))
        q = 'Let $f(x) = %s$ and $g(x) = %s$. Simplify $\\left(\\dfrac{f}{g}\\right)(x)$.' % (L(f), L(g))
        sol = 'Factor the top: $%s = %s$. Then $$\\frac{%s}{%s} = %s, \\quad x \\ne %d$$ (The restriction stays: $g(%d) = 0$, so $%d$ is not in the domain of $f/g$ even after canceling.)' % (
            L(f), L(sp.factor(f)), L(sp.factor(f)), L(g), L(e), p_, p_, p_)
        return P(2, 'op-quot', q, EXPR(e, pts=[p_ + 0.23, p_ + 0.41, p_ + 0.58, p_ + 0.72, p_ + 0.86]), sol)
    f = sp.sqrt(x + rnd(r, 6, 9))
    g = k * x - k * p_
    q = 'Let $f(x) = %s$ and $g(x) = %s$. The function $\\dfrac{f}{g}$ is undefined at one value of $x$ that is in the domain of $f$. Find it.' % (L(f), L(g))
    sol = 'The domain of $f/g$ is the domain of $f$ with every zero of $g$ removed. $g(x) = %s = 0$ gives $x = %d$, which is in the domain of $f$ (since $%s \\ge 0$ there). So $x = %d$ is excluded.' % (L(g), p_, L(f.args[0].subs(x, p_)), p_)
    return P(2, 'op-excl', q, NUM(p_), sol)


L_OPS = lesson(
    'You can add, subtract, multiply and divide functions just like numbers. The new function does the operation on the outputs.',
    [('Definitions', '- $(f + g)(x) = f(x) + g(x)$\n- $(f - g)(x) = f(x) - g(x)$\n- $(fg)(x) = f(x)\\,g(x)$\n- $\\left(\\frac{f}{g}\\right)(x) = \\frac{f(x)}{g(x)}$, where $g(x) \\ne 0$'),
     ('Worked example', 'Let $f(x) = 2x + 1$ and $g(x) = x^2 - 3$.\n- $(f + g)(x) = x^2 + 2x - 2$.\n- $(f - g)(x) = 2x + 1 - (x^2 - 3) = -x^2 + 2x + 4$. Distribute that minus!\n- $(fg)(2) = f(2)\\,g(2) = 5 \\cdot 1 = 5$. For a single value, evaluating first is quickest.\n- $\\left(\\frac{f}{g}\\right)(x) = \\frac{2x + 1}{x^2 - 3}$, with $x \\ne \\pm\\sqrt3$.'),
     ('Domains', 'The combined function only works where **both** $f$ and $g$ work. For a quotient, also throw out every $x$ where $g(x) = 0$. That restriction stays even if a factor cancels when you simplify.')],
    ['Forgetting to distribute the minus sign in $f - g$.', 'Confusing $(fg)(x)$, a product, with $f(g(x))$, a composition.', 'Dropping the restriction $g(x) \\ne 0$ after canceling a common factor.'],
    'Combine outputs: $f(x) \\pm g(x)$, $f(x)g(x)$, $f(x)/g(x)$.\nDomain: where both work, and $g \\ne 0$ for division.')


# ------------------------------------------------------------------ 5. composition
def g_comp(r, tier):
    if tier == 1:
        if r.random() < 0.5:
            xs = [1, 2, 3, 4]
            fv = {v: r.choice(xs) for v in xs}
            gv = {v: r.choice(xs) for v in xs}
            a = r.choice(xs)
            which = r.choice(['fg', 'gf', 'ff'])
            if which == 'fg':
                inner, v, lab = gv[a], fv[gv[a]], 'f(g(%d))' % a
            elif which == 'gf':
                inner, v, lab = fv[a], gv[fv[a]], 'g(f(%d))' % a
            else:
                inner, v, lab = fv[a], fv[fv[a]], 'f(f(%d))' % a
            tbl = '| $x$ | ' + ' | '.join('$%d$' % v_ for v_ in xs) + ' |\n|---|---|---|---|---|\n| $f(x)$ | ' + ' | '.join('$%d$' % fv[v_] for v_ in xs) + ' |\n| $g(x)$ | ' + ' | '.join('$%d$' % gv[v_] for v_ in xs) + ' |'
            q = 'Use the table to find $%s$.\n%s' % (lab, tbl)
            in_name, out_name = {'fg': ('g', 'f'), 'gf': ('f', 'g'), 'ff': ('f', 'f')}[which]
            sol = 'Work from the inside out. First $%s(%d) = %d$ (column $x = %d$, row $%s$). Then $%s(%d) = %d$ (column $x = %d$, row $%s$). So $%s = %d$.' % (
                in_name, a, inner, a, in_name, out_name, inner, v, inner, out_name, lab, v)
            return P(1, 'comp-table', q, NUM(v), sol)
        f, g = r.choice([(lin(r), quad(r)), (quad(r), lin(r)), (sp.sqrt(x + rnd(r, 4, 9)), lin(r, 0, 5)), (lin(r), lin(r))])
        a = rnd(r, -3, 3)
        which = r.choice(['fg', 'gf'])
        o, i = (f, g) if which == 'fg' else (g, f)
        inner = i.subs(x, a)
        v = sp.simplify(o.subs(x, inner))
        if not v.is_real:
            return None
        nm = ('f', 'g') if which == 'fg' else ('g', 'f')
        q = 'Let $f(x) = %s$ and $g(x) = %s$. Find $(%s \\circ %s)(%d)$.' % (L(f), L(g), nm[0], nm[1], a)
        sol = '$(%s \\circ %s)(%d) = %s(%s(%d))$. Inside first: $%s(%d) = %s = %s$. Then $%s(%s) = %s = %s$.' % (
            nm[0], nm[1], a, nm[0], nm[1], a, nm[1], a, sub(i, a), L(inner), nm[0], L(inner), sub(o, inner), ex(v))
        return P(1, 'comp-val', q, NUM(v), sol)
    kind = r.choice(['expr', 'expr', 'domain', 'solve'])
    if kind == 'expr':
        f, g = r.choice([(quad(r), lin(r)), (lin(r), quad(r)), (x ** 2 + rnd(r, -3, 3), x ** 2 + rnd(r, -3, 3)), (lin(r), lin(r))])
        which = r.choice(['fg', 'gf'])
        o, i = (f, g) if which == 'fg' else (g, f)
        e = sp.expand(o.subs(x, i))
        nm = ('f', 'g') if which == 'fg' else ('g', 'f')
        q = 'Let $f(x) = %s$ and $g(x) = %s$. Find $(%s \\circ %s)(x)$ and simplify.' % (L(f), L(g), nm[0], nm[1])
        sol = '$(%s \\circ %s)(x) = %s(%s(x))$: put the whole formula for $%s$ in place of every $x$ in $%s$: $$%s\\left(%s\\right) = %s$$ Expand: $$%s$$' % (
            nm[0], nm[1], nm[0], nm[1], nm[1], nm[0], nm[0], L(i), L(o.subs(x, sp.Symbol('XX'))).replace('XX', '\\left(' + L(i) + '\\right)'), L(e))
        return P(2, 'comp-expr', q, EXPR(e), sol)
    if kind == 'domain':
        a, b = rnd(r, 1, 4) * r.choice([1, -1]), rnd(r, -6, 6)
        f, g = sp.sqrt(x), a * x + b
        bound = R(-b, a)
        ans = INTERVAL(bound, None, True, False) if a > 0 else INTERVAL(None, bound, False, True)
        q = 'Let $f(x) = \\sqrt{x}$ and $g(x) = %s$. Find the domain of $f \\circ g$ in interval notation.' % L(g)
        sol = '$(f \\circ g)(x) = \\sqrt{%s}$. The input to $f$ must be $\\ge 0$, so $%s \\ge 0$, giving $x %s %s$%s. Domain: %s.' % (
            L(g), L(g), '\\ge' if a > 0 else '\\le', L(bound), ' (dividing by a negative flips the inequality)' if a < 0 else '', ans['show'])
        return P(2, 'comp-domain', q, ans, sol)
    f, g = lin(r), lin(r)
    k = rnd(r, -10, 10)
    comp = sp.expand(f.subs(x, g))
    if sp.degree(comp, x) < 1:
        return None
    s = sp.solve(sp.Eq(comp, k), x)[0]
    q = 'Let $f(x) = %s$ and $g(x) = %s$. Solve $f(g(x)) = %d$.' % (L(f), L(g), k)
    sol = 'First build $f(g(x)) = %s = %s$. Then solve $%s = %d$: $$x = %s$$' % (L(f.subs(x, sp.Symbol('XX'))).replace('XX', '\\left(' + L(g) + '\\right)'), L(comp), L(comp), k, L(s))
    return P(2, 'comp-solve', q, NUM(s), sol)


L_COMP = lesson(
    'Composition means feeding the output of one function into another. $(f \\circ g)(x) = f(g(x))$: do $g$ first, then $f$.',
    [('Read it inside out', '$f(g(x))$ is a machine chain: $x$ goes into $g$, and whatever comes out goes into $f$. The function written on the right happens first.\nExample: $f(x) = x^2 + 1$, $g(x) = 3x - 2$. $$(f \\circ g)(2) = f(g(2)) = f(4) = 17 \\qquad (g \\circ f)(2) = g(f(2)) = g(5) = 13$$\nOrder matters: usually $f \\circ g \\ne g \\circ f$.'),
     ('Composing formulas', 'To find $f(g(x))$ as a formula, replace every $x$ in $f$ with the whole expression $g(x)$, in parentheses: $$f(g(x)) = (3x - 2)^2 + 1 = 9x^2 - 12x + 5$$'),
     ('From a table', 'Find the inner value in the table, then look that result up as the input for the outer function. Two lookups.'),
     ('Domain of a composition', '$x$ must be allowed in $g$, **and** $g(x)$ must be allowed in $f$. With $f(x) = \\sqrt x$ and $g(x) = 5 - x$, you need $5 - x \\ge 0$, so the domain of $f \\circ g$ is $(-\\infty, 5]$.')],
    ['Doing the outer function first.', 'Multiplying $f(x)\\cdot g(x)$ instead of composing.', 'Forgetting parentheses: $(3x - 2)^2$, not $3x - 2^2$.'],
    '$(f \\circ g)(x) = f(g(x))$: $g$ first.\nSubstitute the whole inner formula, in parentheses.\nOrder matters.')


# ------------------------------------------------------------------ 6. inverse functions
def inverse_of(f, pts):
    y = sp.Symbol('y')
    sols = sp.solve(sp.Eq(f.subs(x, y), x), y)
    for s in sols:
        if all(close_val(f.subs(x, s.subs(x, p)), p) for p in pts) and all(s.subs(x, p).is_real for p in pts):
            return sp.simplify(s)
    raise AssertionError('no inverse for %s' % f)


def close_val(a, b):
    return abs(complex(sp.N(a)) - complex(sp.N(b))) < 1e-9


def g_inverse(r, tier):
    if tier == 1:
        a = r.choice([2, 3, 4, 5, -2, -3, R(1, 2), R(2, 3)])
        b = rnd(r, -8, 8)
        f = a * x + b
        if r.random() < 0.55:
            inv = inverse_of(f, [0.3, 0.7, 1.2])
            q = 'Find $f^{-1}(x)$ for $f(x) = %s$.' % L(f)
            sol = ('1. Write $y = %s$.\n2. Swap $x$ and $y$: $x = %s$.\n3. Solve for $y$: $%s = %s$, so $y = %s$.\n$$f^{-1}(x) = %s$$') % (
                L(f.subs(x, sp.Symbol('y'))) if False else L(f), L(f.subs(x, sp.Symbol('y'))), L(a * sp.Symbol('y')), L(x - b), L(inv), L(inv))
            return P(1, 'inv-lin', q, EXPR(inv), sol)
        f = r.choice([a * x + b, x ** 3 + b, 2 * x ** 3 + b])
        t0 = rnd(r, -3, 3)
        k = f.subs(x, t0)
        if not k.is_Integer:
            return None
        q = 'Let $f(x) = %s$. Find $f^{-1}(%s)$.' % (L(f), L(k))
        sol = '$f^{-1}(%s)$ is the input that makes $f$ output $%s$. Solve $%s = %s$: $x = %d$. (Check: $f(%d) = %s$.) So $f^{-1}(%s) = %d$.' % (L(k), L(k), L(f), L(k), t0, t0, L(k), L(k), t0)
        assert sp.solve(sp.Eq(f, k), x) and t0 in sp.solve(sp.Eq(f, k), x)
        return P(1, 'inv-val', q, NUM(t0), sol)
    y = sp.Symbol('y')
    kind = r.choice(['rat', 'cubic', 'sqrt', 'exp'])
    a, b, c, d = rnd(r, 1, 4), rnd(r, -5, 5), rnd(r, 1, 3), rnd(r, -5, 5)
    if kind == 'rat':
        f = (a * x + b) / (c * x + d)
        if a * d - b * c == 0:
            return None
        pole = R(a, c)
        pts = [float(pole) + 0.5 + i * 0.37 for i in range(5)]
        steps = 'Swap: $x = \\dfrac{%s}{%s}$. Multiply both sides by the denominator: $x\\left(%s\\right) = %s$. Collect the $y$ terms on one side: $%s = %s$. Factor out $y$: $y\\left(%s\\right) = %s$, then divide.' % (
            L(a * y + b), L(c * y + d), L(c * y + d), L(a * y + b), L(c * x * y - a * y), L(b - d * x), L(c * x - a), L(b - d * x))
        dom = ''
    elif kind == 'cubic':
        A = r.choice([1, 8, -1, 27])
        f = A * (x - b) ** 3 + d
        pts = [d + 0.23, d + 0.41, d + 0.58, d + 0.72, d + 0.86] if A > 0 else [d - 0.23, d - 0.41, d - 0.58, d - 0.72, d - 0.86]
        acts = (['subtract $%d$' % d] if d > 0 else ['add $%d$' % -d] if d < 0 else []) + (['divide by $%d$' % A] if A != 1 else []) + ['take the cube root'] + (['add $%d$' % b] if b > 0 else ['subtract $%d$' % -b] if b < 0 else [])
        steps = 'Swap: $x = %s$. Undo the steps in reverse order: %s.' % (L(f.subs(x, y)), ', then '.join(acts))
        dom = ''
    elif kind == 'sqrt':
        f = sp.sqrt(x - b) + d
        pts = [d + 0.23, d + 0.41, d + 0.58, d + 0.72, d + 0.86]
        steps = 'Swap: $x = %s$. %sSquare both sides: $%s = %s$, so $y = %s$.' % (
            L(f.subs(x, y)), ('%s $%d$: $%s = %s$. ' % ('Subtract' if d > 0 else 'Add', abs(d), L(x - d), L(sp.sqrt(y - b)))) if d else '', L((x - d) ** 2), L(y - b), L((x - d) ** 2 + b))
        if steps is None:
            return None
        dom = '\nThe range of $f$ is $[%d, \\infty)$, so the inverse only uses $x \\ge %d$.' % (d, d)
    else:
        f = sp.exp(a * x) + d if r.random() < 0.5 else sp.log(x - b) + d
        if f.has(sp.exp):
            pts = [d + 0.5 + 0.4 * i for i in range(5)]
            steps = 'Swap: $x = e^{%s} + %d$. Subtract: $x - %d = e^{%s}$. Take $\\ln$: $\\ln(x - %d) = %s$, then divide by $%d$.' % (L(a * y), d, d, L(a * y), d, L(a * y), a) if d >= 0 else None
            if steps is None or a == 1:
                steps = None if steps is None else steps.replace(', then divide by $1$', '')
            if steps is None:
                return None
        else:
            pts = None
            steps = 'Swap: $x = %s$. Subtract $%d$: $x - %d = \\ln(%s)$. Exponentiate both sides: $e^{x - %d} = %s$, so $y = e^{x - %d} + %d$.' % (L(f.subs(x, y)), d, d, L(y - b), d, L(y - b), d, b) if d >= 0 else None
            if steps is None:
                return None
        dom = ''
    test = pts or [0.3, 0.7, 1.2, 1.9]
    inv = inverse_of(f, test)
    q = 'Find the inverse of $f(x) = %s$.%s' % (L(f), ' (Here $x \\ge %d$.)' % b if kind == 'sqrt' else '')
    sol = 'Write $y = f(x)$, swap $x$ and $y$, and solve for $y$.\n%s\n$$f^{-1}(x) = %s$$%s\nCheck: $f(f^{-1}(x)) = x$.' % (steps, L(inv), dom)
    return P(2, 'inv-expr', q, EXPR(inv, pts=pts), sol)


L_INVERSE = lesson(
    'An inverse function undoes the original. If $f$ sends $3$ to $10$, then $f^{-1}$ sends $10$ back to $3$. Inputs and outputs trade places.',
    [('Finding the formula', '1. Write $y = f(x)$.\n2. Swap $x$ and $y$.\n3. Solve for $y$. That\'s $f^{-1}(x)$.\nExample: $f(x) = 2x - 5$. Swap: $x = 2y - 5$. Solve: $y = \\frac{x + 5}{2}$. So $f^{-1}(x) = \\frac{x + 5}{2}$.\nIt makes sense: $f$ doubles then subtracts 5; the inverse adds 5 then halves. Undo the steps in reverse order.'),
     ('A single value', 'To find $f^{-1}(k)$ you don\'t need the whole formula. Just solve $f(x) = k$. With $f(x) = x^3 + 2$, $f^{-1}(10)$ solves $x^3 + 2 = 10$, so it\'s $2$.'),
     ('Harder ones', '- Fractions like $\\frac{2x + 1}{x - 3}$: after swapping, multiply both sides by the denominator, gather the $y$ terms on one side, factor out $y$, divide.\n- Square roots: the inverse of $\\sqrt{x - 1} + 2$ is $(x - 2)^2 + 1$, but only for $x \\ge 2$ (the range of the original).\n- $e^x$ and $\\ln x$ undo each other.'),
     ('When does an inverse exist?', 'Only if $f$ is one-to-one: no two inputs give the same output (the graph passes the horizontal line test). The graph of $f^{-1}$ is the graph of $f$ reflected over the line $y = x$.')],
    ['Writing $f^{-1}(x) = \\frac{1}{f(x)}$. The $-1$ is not an exponent here.', 'Forgetting to swap $x$ and $y$.', 'Losing the domain restriction on inverses of square roots and even powers.'],
    'Swap $x$ and $y$, solve for $y$.\n$f^{-1}(k)$: solve $f(x) = k$.\nUndo the steps in reverse order.\n$f^{-1} \\ne 1/f$.')


# ------------------------------------------------------------------ 7. verify inverses
YN = ['Yes, they are inverses', 'No, they are not inverses']


def g_verify(r, tier):
    a, b = r.choice([2, 3, 4, 5]), rnd(r, -6, 6, (0,))
    if tier == 1:
        pairs = [(a * x + b, (x - b) / a, True), (a * x + b, x / a - b, False), (a * x + b, (x + b) / a, False), (a * x - b, (x + b) / a, True),
                 (x ** 3 + b, (x - b) ** sp.Rational(1, 3), True), (x / a + b, a * (x - b), True), (x / a + b, a * x - b, False), (a * x + b, 1 / (a * x + b), False)]
        f, g, ok = r.choice(pairs)
        fg = sp.simplify(sp.expand(f.subs(x, g)))
        gf = sp.simplify(sp.expand(g.subs(x, f)))
        ok2 = sp.simplify(fg - x) == 0 and sp.simplify(gf - x) == 0
        if g.has(sp.Pow) and g == (x - b) ** sp.Rational(1, 3):
            ok2 = sp.simplify(fg - x) == 0
        assert ok2 == ok, (f, g)
        q = 'Are $f(x) = %s$ and $g(x) = %s$ inverses of each other?' % (L(f), L(g))
        sol = 'Compose: $$f(g(x)) = %s = %s$$' % (L(f.subs(x, sp.Symbol('XX'))).replace('XX', '\\left(' + L(g) + '\\right)'), L(fg))
        if ok:
            sol += 'and $g(f(x)) = %s$ too. Both compositions give back $x$, so **yes**, they are inverses.' % ('x' if gf == x else L(gf) + ' = x')
        else:
            sol += 'That isn\'t $x$, so **no**, they are not inverses. (One failed composition is enough.)'
        return P(1, 'ver-yn', q, CHOICE(YN, 0 if ok else 1), sol)
    kind = r.choice(['k', 'k', 'self'])
    if kind == 'k':
        mode = r.choice(['lin', 'rat'])
        if mode == 'lin':
            k = rnd(r, -6, 6, (0,))
            f = a * x - a * k
            g = x / a + sp.Symbol('k')
            q = 'Find the constant $k$ that makes $g(x) = \\dfrac{x}{%d} + k$ the inverse of $f(x) = %s$.' % (a, L(f))
            K = sp.Symbol('k')
            fg = sp.expand(f.subs(x, g))
            s = sp.solve(sp.Eq(fg, x), K)
            assert s == [k]
            sol = 'For inverses, $f(g(x))$ must equal $x$: $$f(g(x)) = %d\\left(\\frac{x}{%d} + k\\right) %s = %s$$ This equals $x$ exactly when $%s = 0$, so $k = %d$.' % (
                a, a, ('- %d' % (a * k)) if a * k > 0 else ('+ %d' % (-a * k)), L(fg), L(fg - x), k)
            return P(2, 'ver-k', q, NUM(k), sol)
        c = rnd(r, 1, 5)
        K = sp.Symbol('k')
        f = (x + c) / (x - 1)
        # f(f(x)) = x for f = (x + c)/(x - 1) always; so g = f and k = c
        g = (x + K) / (x - 1)
        num = sp.simplify(sp.together(f.subs(x, g)) - x)
        s = sp.solve(sp.numer(sp.together(num)), K)
        assert c in s
        q = 'Find the constant $k$ so that $g(x) = \\dfrac{x + k}{x - 1}$ is the inverse of $f(x) = \\dfrac{x + %d}{x - 1}$.' % c
        sol = ('Find $f^{-1}$ directly: swap to get $x = \\dfrac{y + %d}{y - 1}$, so $x(y - 1) = y + %d$, $xy - y = x + %d$, $y(x - 1) = x + %d$, and $y = \\dfrac{x + %d}{x - 1}$.\n'
               'So $f$ is its own inverse and $k = %d$. (You can confirm with composition: $f(f(x))$ simplifies to $x$.)') % (c, c, c, c, c, c)
        return P(2, 'ver-k', q, NUM(c), sol)
    m = r.choice([2, 3, 4, 5])
    n = rnd(r, 1, 9)
    f, g = r.choice([(m * x - n, (x + n) / m), ((x - n) ** 3, x ** sp.Rational(1, 3) + n), (m / (x - n), m / x + n), (sp.exp(x - n), sp.log(x) + n)])
    fg = sp.simplify(f.subs(x, g))
    gf = sp.simplify(g.subs(x, f))
    XX = sp.Symbol('XX')
    show = ('Compute both compositions.\n$$f(g(x)) = %s = x$$\n$$g(f(x)) = %s = x$$\nBoth give $x$, so $f$ and $g$ are inverses.') % (
        L(f.subs(x, XX)).replace('XX', '\\left(' + L(g) + '\\right)'), L(g.subs(x, XX)).replace('XX', '\\left(' + L(f) + '\\right)'))
    q = 'Verify by composition that $f(x) = %s$ and $g(x) = %s$ are inverses. (Write out both compositions, then compare with the model answer.)' % (L(f), L(g))
    sol = 'You need **both** $f(g(x)) = x$ and $g(f(x)) = x$ (on the domains where they make sense). Each one is "plug the whole other function in for $x$, then simplify." If the inner steps undo each other in reverse order, everything cancels down to $x$.'
    return P(2, 'ver-self', q, SELF(show), sol)


L_VERIFY = lesson(
    'Two functions are inverses exactly when each one undoes the other. You can check that directly by composing them.',
    [('The test', '$f$ and $g$ are inverses if and only if $$f(g(x)) = x \\quad\\text{and}\\quad g(f(x)) = x$$ for every $x$ in the right domains. Both have to work. If either composition gives anything other than $x$, they are not inverses.'),
     ('Worked example', 'Are $f(x) = 3x - 6$ and $g(x) = \\frac{x}{3} + 2$ inverses?\n- $f(g(x)) = 3\\left(\\frac x3 + 2\\right) - 6 = x + 6 - 6 = x$.\n- $g(f(x)) = \\frac{3x - 6}{3} + 2 = x - 2 + 2 = x$.\nBoth give $x$: yes.'),
     ('Spotting a fake', 'Compare $f(x) = 3x - 6$ with $h(x) = \\frac x3 - 6$: $f(h(x)) = x - 18 - 6 = x - 24 \\ne x$. The classic trap is undoing the steps in the same order instead of reverse order.'),
     ('Finding a missing constant', 'If one function has an unknown constant, compose and set the result equal to $x$; the constant has to make the leftover terms vanish.')],
    ['Checking only one composition when proving (for a counterexample, one failure is enough).', 'Computing $f(x)\\cdot g(x)$ instead of $f(g(x))$.', 'Algebra slips when substituting a fraction; use parentheses generously.'],
    'Inverses: $f(g(x)) = x$ and $g(f(x)) = x$.\nOne failure means not inverses.\nUndo steps in reverse order.')


# ------------------------------------------------------------------ 8. even and odd
EON = ['Even', 'Odd', 'Neither']


def classify(f):
    fm = f.subs(x, -x)
    if sp.simplify(fm - f) == 0:
        return 0
    if sp.simplify(fm + f) == 0:
        return 1
    return 2


def g_evenodd(r, tier):
    if tier == 1:
        if r.random() < 0.65:
            target = r.choice([0, 1, 2])
            cs = [rnd(r, 1, 6) * r.choice([1, -1]) for _ in range(3)]
            if target == 0:
                f = cs[0] * x ** r.choice([2, 4, 6]) + cs[1] * x ** 2 + cs[2]
            elif target == 1:
                f = cs[0] * x ** r.choice([3, 5]) + cs[1] * x
            else:
                f = cs[0] * x ** r.choice([2, 3]) + cs[1] * x + cs[2]
            idx = classify(f)
            fm = sp.expand(f.subs(x, -x))
            q = 'Is $f(x) = %s$ even, odd, or neither?' % L(f)
            sol = 'Compute $f(-x)$ by replacing $x$ with $-x$: $$f(-x) = %s$$' % L(fm)
            sol += {0: 'That is exactly $f(x)$, so $f$ is **even**. (All the powers of $x$ are even; a constant counts as $x^0$.)',
                    1: 'That is exactly $-f(x)$ (every sign flipped), so $f$ is **odd**. (All the powers are odd, and there\'s no constant.)',
                    2: 'That is neither $f(x)$ nor $-f(x)$: some terms flipped sign and some didn\'t. So $f$ is **neither**.'}[idx]
            return P(1, 'eo-poly', q, CHOICE(EON, idx), sol)
        kind = r.choice([0, 1])
        a, b = rnd(r, 1, 6), rnd(r, -9, 9, (0,))
        v = b if kind == 0 else -b
        q = '$f$ is an %s function and $f(%d) = %d$. Find $f(-%d)$.' % (['even', 'odd'][kind], a, b, a)
        sol = ('An even function satisfies $f(-x) = f(x)$ (its graph is symmetric about the $y$-axis), so $f(-%d) = f(%d) = %d$.' % (a, a, b) if kind == 0 else
               'An odd function satisfies $f(-x) = -f(x)$ (its graph is symmetric about the origin), so $f(-%d) = -f(%d) = %d$.' % (a, a, -b))
        return P(1, 'eo-value', q, NUM(v), sol)
    if r.random() < 0.7:
        k = rnd(r, 1, 4)
        f = r.choice([x * sp.sin(x), x ** 2 * sp.sin(x), sp.cos(x) + x ** 2, sp.exp(x) + sp.exp(-x), sp.exp(x) - sp.exp(-x), x * sp.Abs(x), sp.Abs(x) + k, x / (x ** 2 + k),
                      x ** 2 / (x ** 2 + k), (x + k) / (x ** 2 + 1), sp.sin(x) + sp.cos(x), x ** 3 * sp.cos(x), sp.Abs(x - k), sp.exp(x) + x, sp.sqrt(x ** 2 + k), x * sp.sqrt(x ** 2 + k), sp.tan(x) * x ** 2])
        idx = classify(f)
        fm = sp.simplify(f.subs(x, -x))
        q = 'Is $f(x) = %s$ even, odd, or neither?' % L(f)
        sol = 'Replace $x$ with $-x$ and simplify. Use $(-x)^2 = x^2$, $|-x| = |x|$, $\\sin(-x) = -\\sin x$, $\\cos(-x) = \\cos x$, $\\tan(-x) = -\\tan x$.\n$$f(-x) = %s = %s$$' % (L(f.subs(x, sp.Symbol('XX'))).replace('XX', '(-x)'), L(fm))
        sol += {0: 'This equals $f(x)$, so $f$ is **even**.', 1: 'This equals $-f(x)$, so $f$ is **odd**.', 2: 'This is neither $f(x)$ nor $-f(x)$, so $f$ is **neither**.'}[idx]
        return P(2, 'eo-func', q, CHOICE(EON, idx), sol)
    a = rnd(r, 1, 5)
    fv, gv = rnd(r, -6, 6, (0,)), rnd(r, -6, 6, (0,))
    form = r.choice(['sum', 'prod', 'comp'])
    if form == 'sum':
        v = fv - gv
        q = '$f$ is even and $g$ is odd, with $f(%d) = %d$ and $g(%d) = %d$. Find $f(-%d) + g(-%d)$.' % (a, fv, a, gv, a, a)
        sol = 'Even: $f(-%d) = f(%d) = %d$. Odd: $g(-%d) = -g(%d) = %d$. Sum: $%d$.' % (a, a, fv, a, a, -gv, v)
    elif form == 'prod':
        v = fv * (-gv)
        q = '$f$ is even and $g$ is odd, with $f(%d) = %d$ and $g(%d) = %d$. Let $h(x) = f(x)\\,g(x)$. Find $h(-%d)$.' % (a, fv, a, gv, a)
        sol = '$h(-%d) = f(-%d)\\,g(-%d) = f(%d)\\cdot(-g(%d)) = %d \\cdot %s = %d$. (Even times odd is odd, so $h(-%d) = -h(%d)$.)' % (a, a, a, a, a, fv, '(%d)' % -gv if -gv < 0 else str(-gv), v, a, a)
    else:
        b = rnd(r, 1, 5, (a,))
        v = gv
        q = '$g$ is odd with $g(%d) = %d$, and $f$ is even with $f(-%d) = %d$. Find $g(f(%d))$.' % (b, gv, a, b, a)
        sol = 'Inside first: $f$ is even, so $f(%d) = f(-%d) = %d$. Then $g(f(%d)) = g(%d) = %d$.' % (a, a, b, a, b, gv)
    return P(2, 'eo-value2', q, NUM(v), sol)


L_EVENODD = lesson(
    'Even and odd functions have mirror symmetry. Spotting it saves work: you get half the graph (or half the values) for free.',
    [('Definitions', '- **Even**: $f(-x) = f(x)$ for all $x$. The graph is symmetric about the $y$-axis. Example: $x^2$, $|x|$, $\\cos x$.\n- **Odd**: $f(-x) = -f(x)$ for all $x$. The graph is symmetric about the origin (spin it $180^\\circ$). Example: $x^3$, $\\frac1x$, $\\sin x$.\n- Most functions are **neither**.'),
     ('The test', 'Replace $x$ with $-x$, simplify, and compare with $f(x)$.\nExample: $f(x) = x^3 - 4x$. $f(-x) = (-x)^3 - 4(-x) = -x^3 + 4x = -(x^3 - 4x) = -f(x)$. Odd.\nExample: $g(x) = x^2 + x$. $g(-x) = x^2 - x$. That\'s not $g(x)$ and not $-g(x)$, so neither.'),
     ('Shortcuts', '- A polynomial with only even powers (constants count as even) is even; only odd powers is odd; a mix is neither.\n- even $\\times$ even = even, odd $\\times$ odd = even, even $\\times$ odd = odd. So $x\\sin x$ is even.\n- Using values: if $f$ is odd and $f(2) = 5$, then $f(-2) = -5$. If even, $f(-2) = 5$.')],
    ['Thinking "odd" means "not even". A function can be neither.', 'Calling $x^3 + 1$ odd. The constant ruins it: $f(-x) = -x^3 + 1 \\ne -f(x)$.', 'Only checking one value of $x$; you need it for all $x$ (although one failure proves it\'s not even or not odd).'],
    'Even: $f(-x) = f(x)$, $y$-axis symmetry.\nOdd: $f(-x) = -f(x)$, origin symmetry.\nTest by plugging in $-x$.')


# ------------------------------------------------------------------ 9. increasing/decreasing from graphs
def polyline(r):
    xs = sorted(r.sample(range(-4, 5), 3))
    xs = [-5] + xs + [5]
    if min(b - a for a, b in zip(xs, xs[1:])) < 2:
        return None
    ys = [rnd(r, -4, 4)]
    for _ in xs[1:]:
        ys.append(rnd(r, -4, 4, (ys[-1],)))
    # merge runs: direction per segment
    dirs = [1 if ys[i + 1] > ys[i] else -1 for i in range(len(xs) - 1)]
    return xs, ys, dirs


def runs(xs, dirs, d):
    out = []
    i = 0
    while i < len(dirs):
        if dirs[i] == d:
            j = i
            while j + 1 < len(dirs) and dirs[j + 1] == d:
                j += 1
            out.append((xs[i], xs[j + 1]))
            i = j + 1
        else:
            i += 1
    return out


def g_incdec(r, tier):
    if tier == 1 or r.random() < 0.5:
        pl = polyline(r)
        if pl is None:
            return None
        xs, ys, dirs = pl
        g = GRAPH((-6, 6), (-6, 6), curves=[[[a, b] for a, b in zip(xs, ys)]], dots=[(xs[0], ys[0]), (xs[-1], ys[-1])], alt='A piecewise linear graph on [-5, 5]')
        lmax = [(xs[i], ys[i]) for i in range(1, len(xs) - 1) if dirs[i - 1] == 1 and dirs[i] == -1]
        lmin = [(xs[i], ys[i]) for i in range(1, len(xs) - 1) if dirs[i - 1] == -1 and dirs[i] == 1]
        intro = 'The graph of $f$ on $[-5, 5]$ is shown.' + g
        if tier == 1:
            ask = r.choice(['inc', 'dec', 'max', 'min'])
            if ask in ('inc', 'dec'):
                rs = runs(xs, dirs, 1 if ask == 'inc' else -1)
                if len(rs) != 1:
                    return None
                lo, hi = rs[0]
                q = intro + 'On what interval is $f$ %s? Give an open interval, like $(1, 4)$.' % ('increasing' if ask == 'inc' else 'decreasing')
                sol = 'Read left to right. $f$ is %s where the graph goes %s. That happens from $x = %d$ to $x = %d$ only. Intervals of increase and decrease are written with $x$-values and round brackets: $(%d, %d)$.' % (
                    'increasing' if ask == 'inc' else 'decreasing', 'up' if ask == 'inc' else 'down', lo, hi, lo, hi)
                return P(1, 'id-interval', q, INTERVAL(lo, hi, False, False), sol)
            pts = lmax if ask == 'max' else lmin
            if len(pts) != 1:
                return None
            px, py = pts[0]
            what = r.choice(['where', 'value'])
            q = intro + ('At what $x$-value does $f$ have a local %s?' if what == 'where' else 'What is the local %s **value** of $f$?') % ('maximum' if ask == 'max' else 'minimum')
            sol = 'A local %s is a turning point where the graph goes from %s to %s. That happens at the point $(%d, %d)$. %s' % (
                'maximum' if ask == 'max' else 'minimum', 'rising' if ask == 'max' else 'falling', 'falling' if ask == 'max' else 'rising', px, py,
                'It occurs at $x = %d$.' % px if what == 'where' else 'The local %s value is the height, $%d$ (the $y$-coordinate, not the $x$).' % ('maximum' if ask == 'max' else 'minimum', py))
            return P(1, 'id-extrema', q, NUM(px if what == 'where' else py), sol)
        ask = r.choice(['absmax', 'absmin'])
        target = max(ys) if ask == 'absmax' else min(ys)
        if ys.count(target) != 1:
            return None
        i = ys.index(target)
        local = [lmax, lmin][ask == 'absmin']
        q = intro + 'What is the absolute %s value of $f$ on $[-5, 5]$?' % ('maximum' if ask == 'absmax' else 'minimum')
        sol = 'The absolute %s is the %s point on the whole graph, including the endpoints. Comparing the turning points and the endpoints, the %s is $(%d, %d)$%s. So the absolute %s value is $%d$.' % (
            'maximum' if ask == 'absmax' else 'minimum', 'highest' if ask == 'absmax' else 'lowest', 'highest' if ask == 'absmax' else 'lowest', xs[i], target,
            ', an endpoint' if i in (0, len(xs) - 1) else '', 'maximum' if ask == 'absmax' else 'minimum', target)
        return P(2, 'id-abs', q, NUM(target), sol)
    p_, q_ = sorted(r.sample(range(-3, 4), 2))
    k = r.choice([1, -1])
    fp = k * (x - p_) * (x - q_)
    f = sp.integrate(fp, x)
    f = f - f.subs(x, p_) + rnd(r, -2, 2)
    vp, vq = f.subs(x, p_), f.subs(x, q_)
    lo_, hi_ = float(min(vp, vq)), float(max(vp, vq))
    if hi_ - lo_ > 9 or hi_ - lo_ < 1:
        return None
    ymin, ymax = sp.floor(lo_) - 3, sp.ceiling(hi_) + 3
    g = GRAPH((p_ - 3, q_ + 3), (ymin, ymax), curves=[(f, p_ - 3, q_ + 3)], dots=[(p_, vp), (q_, vq)],
              labels=[(p_, vp + (0.6 if k == 1 else -0.9), '(%d, %s)' % (p_, num_str(float(vp), 2))), (q_, vq + (-0.9 if k == 1 else 0.6), '(%d, %s)' % (q_, num_str(float(vq), 2)))], alt='A cubic with two marked turning points')
    ask = r.choice(['interval', 'max'])
    intro = 'The graph of a function $f$ (defined for all real $x$) is shown, with its turning points marked.' + g
    if ask == 'interval':
        name = 'decreasing' if k == 1 else 'increasing'
        q = intro + 'On what interval is $f$ %s? Give an open interval.' % name
        sol = 'Between the turning points at $x = %d$ and $x = %d$ the graph goes %s; outside them it goes %s forever. So $f$ is %s on $(%d, %d)$.' % (p_, q_, 'down' if k == 1 else 'up', 'up' if k == 1 else 'down', name, p_, q_)
        return P(2, 'id-cubic', q, INTERVAL(p_, q_, False, False), sol)
    mx = (p_, vp) if k == 1 else (q_, vq)
    q = intro + 'What is the local maximum value of $f$?'
    sol = 'The local maximum is the top of the "hill", where the graph switches from rising to falling: the point $(%d, %s)$. The local maximum **value** is its height, $%s$. (It isn\'t an absolute maximum: the graph keeps going %s off the edge.)' % (
        mx[0], L(mx[1]), ex(mx[1]), 'up on the right' if k == 1 else 'up on the left')
    return P(2, 'id-cubic', q, NUM(mx[1]), sol)


L_INCDEC = lesson(
    'Reading a graph left to right, a function is increasing where the graph climbs, decreasing where it falls, and the turning points between are its local maxima and minima.',
    [('Increasing and decreasing', '- **Increasing** on an interval: as $x$ goes right, $f(x)$ goes up.\n- **Decreasing**: as $x$ goes right, $f(x)$ goes down.\nAlways describe these with **$x$-values**, as open intervals. If a graph rises from $x = -3$ to $x = 1$, then $f$ is increasing on $(-3, 1)$.'),
     ('Local extrema', '- **Local maximum**: a hilltop, where the graph switches from rising to falling.\n- **Local minimum**: a valley bottom, where it switches from falling to rising.\nThe extremum **occurs at** an $x$-value; its **value** is the $y$-value. If the hilltop is at $(2, 7)$: the local max occurs at $x = 2$ and the local max value is $7$.'),
     ('Absolute extrema', 'The absolute maximum is the single highest $y$-value on the whole domain, and the absolute minimum the lowest. On a closed domain, check the endpoints too: an endpoint can be the highest point even though it\'s not a hilltop.' + GRAPH((-6, 6), (-6, 6), curves=[[[-5, -2], [-2, 3], [1, -1], [5, 4]]], dots=[(-5, -2), (-2, 3), (1, -1), (5, 4)], alt='Rises to a local max at (-2, 3), falls to a local min at (1, -1), then rises to (5, 4)') +
      'Here $f$ is increasing on $(-5, -2)$ and $(1, 5)$, decreasing on $(-2, 1)$. Local max value $3$ at $x = -2$; local min value $-1$ at $x = 1$. The absolute max is $4$, at the endpoint $x = 5$.')],
    ['Giving $y$-values for intervals of increase. Intervals use $x$-values.', 'Mixing up where an extremum occurs ($x$) with its value ($y$).', 'Forgetting endpoints when looking for absolute extrema.'],
    'Rising: increasing. Falling: decreasing. Use $x$-intervals.\nHilltop: local max. Valley: local min.\n"Occurs at" is $x$; "value" is $y$.\nAbsolute: compare turning points and endpoints.')


# ------------------------------------------------------------------ 10. average rate of change
def g_aroc(r, tier):
    if tier == 1:
        if r.random() < 0.6:
            f = r.choice([quad(r), x ** 3 - rnd(r, 0, 4) * x, rnd(r, 2, 5) * x ** 2, sp.sqrt(x) * rnd(r, 1, 3) if False else x ** 2 + rnd(r, -5, 5)])
            a, b = sorted(r.sample(range(-3, 5), 2))
            v = R(f.subs(x, b) - f.subs(x, a), b - a)
            q = 'Find the average rate of change of $f(x) = %s$ from $x = %d$ to $x = %d$.' % (L(f), a, b)
            sol = 'Average rate of change $= \\dfrac{f(b) - f(a)}{b - a}$, the slope of the secant line.\n$f(%d) = %s$ and $f(%d) = %s$.\n$$\\frac{%s - %s}{%d - %s} = \\frac{%s}{%d} = %s$$' % (
                b, L(f.subs(x, b)), a, L(f.subs(x, a)), L(f.subs(x, b)), par(f.subs(x, a)) if f.subs(x, a) >= 0 else '(%s)' % L(f.subs(x, a)), b, str(a) if a >= 0 else '(%d)' % a, L(f.subs(x, b) - f.subs(x, a)), b - a, L(v))
            return P(1, 'aroc-f', q, NUM(v), sol)
        ts = sorted(r.sample(range(0, 11), 4))
        vals = [rnd(r, -10, 40) for _ in ts]
        i, j = sorted(r.sample(range(4), 2))
        v = R(vals[j] - vals[i], ts[j] - ts[i])
        tbl = '| $x$ | ' + ' | '.join('$%d$' % t for t in ts) + ' |\n|---|---|---|---|---|\n| $f(x)$ | ' + ' | '.join('$%d$' % t for t in vals) + ' |'
        q = 'Use the table to find the average rate of change of $f$ on $[%d, %d]$.\n%s' % (ts[i], ts[j], tbl)
        sol = 'Read off $f(%d) = %d$ and $f(%d) = %d$. $$\\frac{f(%d) - f(%d)}{%d - %d} = \\frac{%d - %s}{%d} = %s$$' % (
            ts[i], vals[i], ts[j], vals[j], ts[j], ts[i], ts[j], ts[i], vals[j], str(vals[i]) if vals[i] >= 0 else '(%d)' % vals[i], ts[j] - ts[i], L(v))
        return P(1, 'aroc-table', q, NUM(v), sol)
    kind = r.choice(['solve', 'context', 'context'])
    if kind == 'solve':
        a = rnd(r, -2, 3)
        c = rnd(r, 1, 3)
        b = a + rnd(r, 1, 5)
        f = c * x ** 2
        target = R(f.subs(x, b) - f.subs(x, a), b - a)
        B = sp.Symbol('b')
        s = [v for v in sp.solve(sp.Eq((f.subs(x, B) - f.subs(x, a)) / (B - a), target), B) if v != a]
        assert s == [b]
        q = 'The average rate of change of $f(x) = %s$ on the interval $[%d, b]$ is $%s$. Find $b$.' % (L(f), a, L(target))
        sol = 'Set up the formula: $$\\frac{%s - %s}{b - %s} = %s$$ Factor the top as a difference of squares: $%d(b - %s)(b + %s)$. Cancel $b - %s$ (since $b \\ne %d$): $%d(b + %s) = %s$, so $b = %d$.' % (
            L(c * B ** 2), L(f.subs(x, a)), str(a) if a >= 0 else '(%d)' % a, L(target), c, str(a) if a >= 0 else '(%d)' % a, str(a) if a >= 0 else '(%d)' % a, str(a) if a >= 0 else '(%d)' % a, a, c, str(a) if a >= 0 else '(%d)' % a, L(target), b)
        return P(2, 'aroc-solve', q, NUM(b), sol)
    v0, h0 = r.choice([32, 48, 64, 80, 96]), r.choice([0, 6, 16, 50, 100])
    s = -16 * x ** 2 + v0 * x + h0
    t1, t2 = sorted(r.sample([0, 1, 2, 3, 4], 2))
    if s.subs(x, t2) < 0 or s.subs(x, t1) < 0:
        return None
    v = R(s.subs(x, t2) - s.subs(x, t1), t2 - t1)
    q = 'A ball\'s height in feet after $t$ seconds is $h(t) = -16t^2 + %dt + %d$. Find its average velocity (average rate of change of height) between $t = %d$ and $t = %d$, in feet per second.' % (v0, h0, t1, t2)
    sol = '$h(%d) = %s$ ft and $h(%d) = %s$ ft. $$\\frac{h(%d) - h(%d)}{%d - %d} = \\frac{%s}{%d} = %s \\text{ ft/s}$$ %s' % (
        t1, L(s.subs(x, t1)), t2, L(s.subs(x, t2)), t2, t1, t2, t1, L(s.subs(x, t2) - s.subs(x, t1)), t2 - t1, L(v),
        'Positive: on average the ball rose.' if v > 0 else 'Negative: on average the ball fell.' if v < 0 else 'Zero: it ended at the same height it started.')
    return P(2, 'aroc-context', q, NUM(v), sol)


L_AROC = lesson(
    'The average rate of change is how much the output changes per unit of input, on average, over an interval. Geometrically, it\'s the slope of the line through two points on the graph (the secant line).',
    [('The formula', 'On $[a, b]$: $$\\frac{f(b) - f(a)}{b - a} = \\frac{\\text{change in output}}{\\text{change in input}}$$\nIt\'s exactly the slope formula $\\frac{y_2 - y_1}{x_2 - x_1}$ with the points $(a, f(a))$ and $(b, f(b))$.'),
     ('Worked example', '$f(x) = x^2 - 2x$ on $[1, 4]$.\n1. $f(4) = 16 - 8 = 8$ and $f(1) = 1 - 2 = -1$.\n2. $\\frac{8 - (-1)}{4 - 1} = \\frac{9}{3} = 3$.\nOn average, $f$ goes up 3 for each 1 that $x$ goes up on that interval.'),
     ('In context', 'The units are "output units per input unit". If $h(t)$ is height in feet and $t$ is seconds, the average rate of change is in feet per second: an **average velocity**. A negative value means the quantity went down overall.\nFrom a table, just read the two values and use the same formula.')],
    ['Subtracting in different orders on top and bottom (keep $b$ first in both).', 'Dividing by $b$ instead of $b - a$.', 'Sign errors with negative values; wrap them in parentheses.'],
    'AROC on $[a, b]$ $= \\frac{f(b) - f(a)}{b - a}$.\nSame as the secant slope.\nUnits: output per input.')


SKILLS = {
    'function-notation': (L_NOTATION, g_notation),
    'domain-and-range': (L_DOMAIN, g_domain),
    'evaluate-functions': (L_EVAL, g_eval),
    'operations-on-functions': (L_OPS, g_ops),
    'composition': (L_COMP, g_comp),
    'inverse-functions': (L_INVERSE, g_inverse),
    'verify-inverses-by-composition': (L_VERIFY, g_verify),
    'even-and-odd-functions': (L_EVENODD, g_evenodd),
    'increasing-decreasing-and-extrema-from-graphs': (L_INCDEC, g_incdec),
    'average-rate-of-change': (L_AROC, g_aroc),
}
