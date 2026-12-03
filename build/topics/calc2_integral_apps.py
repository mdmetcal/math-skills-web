"""Calculus 2 · Applications of integration."""
import sympy as sp
from framework import *

TOPIC = 'integral-apps'
y, t = sp.symbols('y t', real=True)
pi = sp.pi


def ex(v, d=4):
    v = sp.nsimplify(v) if not isinstance(v, float) else v
    if isinstance(v, float):
        return num_str(v, d)
    return L(v) + ('' if v.is_Integer else r' \approx ' + num_str(float(v), d))


def lesson(intro, sections, mistakes, summary):
    return {'intro': intro, 'sections': [{'h': h, 'body': b} for h, b in sections], 'mistakes': mistakes, 'summary': summary}


# 1. Average value
def g_avg(r, tier):
    c1, c2 = rnd(r, 1, 4), rnd(r, -3, 3)
    f, a, b = r.choice([(c1 * x ** 2 + c2, 0, rnd(r, 1, 4)), (c1 * x + c2, rnd(r, -2, 0), rnd(r, 1, 4)), (c1 * x ** 3 - c2 * x, 0, rnd(r, 1, 3)), (x ** 2, 0, 3), (3 * x ** 2 - 2 * x, 1, 3), (sp.sqrt(x), 0, 4), (sp.sin(x), 0, pi), (sp.exp(x), 0, 1), (1 / x, 1, sp.E), (x ** 3, 0, 2), (4 - x ** 2, -2, 2), (sp.cos(x), 0, pi / 2), (2 * x + 1, 1, 5)])
    avg = sp.simplify(sp.integrate(f, (x, a, b)) / (b - a))
    if tier == 1:
        sol = '$$f_{\\text{avg}} = \\frac{1}{b-a}\\int_a^b f(x)\\,dx = \\frac{1}{%s}%s = %s$$' % (L(b - a), integral(f, L(a), L(b)), ex(avg))
        return P(1, 'avg', 'Find the average value of $f(x) = %s$ on $[%s, %s]$.' % (L(f), L(a), L(b)), NUM(avg), sol)
    if f.has(sp.sin, sp.cos):
        return None
    cs = [c for c in sp.solve(sp.Eq(f, avg), x) if c.is_real and a <= c <= b]
    if len(cs) != 1:
        return None
    c = cs[0]
    sol = 'First the average value: $f_{\\text{avg}} = \\frac{1}{%s}%s = %s$.\nThe Mean Value Theorem for integrals says $f(c) = f_{\\text{avg}}$ for some $c$ in the interval. Solve $%s = %s$ on $[%s, %s]$: $$c = %s$$' % (
        L(b - a), integral(f, L(a), L(b)), L(avg), L(f.subs(x, sp.Symbol('c'))), L(avg), L(a), L(b), ex(c))
    return P(2, 'avg-mvt', 'Find the value $c$ in $[%s, %s]$ guaranteed by the Mean Value Theorem for integrals for $f(x) = %s$, that is, where $f(c)$ equals the average value.' % (L(a), L(b), L(f)), NUM(c), sol)


L_AVG = lesson('The average value of a function over an interval is the height of the rectangle with the same area as the region under the curve.',
               [('The formula', '$$f_{\\text{avg}} = \\frac{1}{b-a}\\int_a^b f(x)\\,dx$$\nIt\'s the continuous version of "add them up and divide by how many."'),
                ('Mean Value Theorem for integrals', 'If $f$ is continuous on $[a,b]$, there\'s at least one $c$ in $[a, b]$ where $f(c) = f_{\\text{avg}}$. To find it, compute the average, then solve $f(c) = f_{\\text{avg}}$ and keep solutions inside the interval.')],
               ['Forgetting to divide by $b - a$.', 'Averaging $f(a)$ and $f(b)$ instead of integrating.', 'Keeping a value of $c$ outside the interval.'],
               '$f_{\\text{avg}} = \\frac{1}{b-a}\\int_a^b f$.\nMVT: solve $f(c) = f_{\\text{avg}}$ in $[a,b]$.')


# 2. Area between curves (dx)
def g_area_x(r, tier):
    if tier == 1:
        k = r.choice([1, 2, 3, 4]); top, bot = r.choice([(k * x, x ** 2), (k, x ** 2) if False else (x + 2 * k if False else 2 * x + k * k - 2 * x, x ** 2), (k * x - x ** 2, 0 * x), (4, x ** 2)])
        if top == 4:
            k = 2
        pts = sorted(set(s for s in sp.solve(sp.Eq(top, bot), x) if s.is_real))
        if len(pts) < 2:
            return None
        a, b = pts[0], pts[-1]
    else:
        top, bot, a, b = r.choice([(sp.sqrt(x), x / 2, 0, 4), (sp.sqrt(x), x ** 2, 0, 1), (x + 2, x ** 2, -1, 2), (sp.cos(x), sp.sin(x), 0, pi / 4), (6 - x ** 2, x, -3, 2), (sp.exp(x), x + 1, 0, 1), (2 - x ** 2, -x, -1, 2)])
        if top == sp.exp(x):
            pass
    area = sp.simplify(sp.integrate(top - bot, (x, a, b)))
    sol = ('Find where the curves meet: $%s = %s$ gives $x = %s$ and $x = %s$.\nOn that interval $y = %s$ is on top. Area = $\\int$ (top $-$ bottom) $dx$:\n$$%s = %s$$') % (
        L(top), L(bot), L(a), L(b), L(top), integral(top - bot, L(a), L(b)), ex(area))
    q = 'Find the area of the region enclosed by $y = %s$ and $y = %s$%s.' % (L(top), L(bot), '' if tier == 1 or (a, b) in [(-1, 2), (-3, 2), (0, 1), (0, 4)] else ' between $x = %s$ and $x = %s$' % (L(a), L(b)))
    return P(tier, 'areax', q, NUM(area), sol)


L_AREAX = lesson('The area between two curves is the integral of the vertical distance between them: top minus bottom.',
                 [('The formula', 'If $f(x) \\ge g(x)$ on $[a, b]$: $$A = \\int_a^b \\big(f(x) - g(x)\\big)\\,dx$$\nThink of thin vertical rectangles of height $f - g$ and width $dx$.'),
                  ('The method', '1. Sketch the curves.\n2. Find the intersection points by solving $f(x) = g(x)$. These are usually your limits.\n3. Decide which curve is on top (test a point in between).\n4. Integrate top minus bottom.')],
                 ['Subtracting in the wrong order and getting a negative area.', 'Using the wrong limits instead of the intersection points.', 'Missing that the top and bottom curves swap partway through (see the next skill).'],
                 'Area = $\\int_a^b$ (top $-$ bottom) $dx$.\nLimits: where the curves meet.\nTest a point to see which is on top.')


# 3. Area between curves (dy)
def g_area_y(r, tier):
    if tier == 1:
        p_, q_ = r.choice([(-1, 2), (-2, 1), (-1, 3), (-2, 3), (-3, 2), (0, 2), (0, 3), (-1, 4), (-4, 1), (1, 3)])
        right, left = (p_ + q_) * y - p_ * q_, y ** 2
    else:
        k, m = rnd(r, 2, 5), rnd(r, 1, 4)
        right, left = r.choice([(k * k - y ** 2 + m * 0, 0 * y), (2 * k * k - y ** 2, y ** 2), (y + m * m + m, y ** 2), (2 * y + k * k - 1, y ** 2 - 1 + 0 * k)])
    pts = sorted(s for s in sp.solve(sp.Eq(right, left), y) if s.is_real)
    if len(pts) != 2:
        return None
    c, d = pts
    area = sp.integrate(right - left, (y, c, d))
    q = 'Find the area of the region enclosed by $x = %s$ and $x = %s$.' % (L(right), L(left)) if left != 0 else 'Find the area of the region enclosed by $x = %s$ and the $y$-axis.' % L(right)
    sol = ('These are functions of $y$, so use horizontal strips and integrate in $y$: area $= \\int$ (right $-$ left) $dy$.\n'
           'They meet where $%s = %s$: $y = %s$ and $y = %s$. Between them, $x = %s$ is on the right.\n$$\\int_{%s}^{%s}\\left(%s\\right)dy = %s$$') % (
        L(right), L(left), L(c), L(d), L(right), L(c), L(d), L(sp.expand(right - left)), ex(area))
    return P(tier, 'areay', q, NUM(area), sol)


L_AREAY = lesson('Some regions are much easier to slice horizontally. When the curves are given as $x$ in terms of $y$, or a vertical slice would need two formulas, integrate with respect to $y$.',
                 [('The formula', 'If $x = f(y)$ is to the right of $x = g(y)$ for $c \\le y \\le d$: $$A = \\int_c^d \\big(f(y) - g(y)\\big)\\,dy$$\nIt\'s **right minus left**, with $y$-limits.'),
                  ('When to switch', 'Integrate in $y$ when the curves are naturally $x = \\ldots$ (like $x = y^2$), or when the top boundary of a vertical slice changes partway across but the left/right boundaries don\'t.')],
                 ['Using $x$-values as limits for a $dy$ integral.', 'Doing top minus bottom instead of right minus left.', 'Forgetting to solve both curves for $x$ first.'],
                 'Horizontal strips: $\\int_c^d$ (right $-$ left) $dy$.\nLimits are $y$-values where the curves meet.')


# 4. Several intersection points
def g_area_multi(r, tier):
    if tier == 1:
        if r.random() < 0.5:
            k = r.choice([1, 4, 9, 16]); f, g = x ** 3, k * x
        else:
            p_, q_ = sorted(r.sample([1, 2, 3, 4], 2)); f, g = x * (x - p_) * (x - q_), 0 * x
    else:
        k = rnd(r, 1, 3)
        f, g = r.choice([(x ** 3 - x, (k * k - 1) * x + 0 * x if k > 1 else 3 * x), (x ** 3 - k * k * x, x ** 2 - k * k), (sp.sin(x), sp.cos(x)), (x ** 3 - 2 * x ** 2, k * x - 2 * k if False else -x ** 2 + k * k * x - 0 * x)])
    if f == sp.sin(x):
        a, b = 0, pi; pts = [0, pi / 4, pi]
    else:
        pts = sorted(s for s in sp.solve(sp.Eq(f, g), x) if s.is_real)
    pieces = [sp.integrate(f - g, (x, pts[i], pts[i + 1])) for i in range(len(pts) - 1)]
    area = sp.simplify(sum(abs(p) for p in pieces))
    q = 'Find the total area of the region(s) enclosed by $y = %s$ and $y = %s$.' % (L(f), L(g)) if f != sp.sin(x) else 'Find the total area between $y = \\sin x$ and $y = \\cos x$ from $x = 0$ to $x = \\pi$.'
    sol = ('The curves cross at $x = %s$, so the top curve changes. Integrate $|f - g|$ by splitting at each crossing:\n%s\nTotal area: $$%s$$') % (
        ', '.join(L(p) for p in pts), '\n'.join('On $[%s, %s]$: $\\left|%s\\right| = %s$' % (L(pts[i]), L(pts[i + 1]), integral(f - g, L(pts[i]), L(pts[i + 1])), L(abs(pieces[i]))) for i in range(len(pieces))), ex(area))
    return P(tier, 'areamulti', q, NUM(area), sol)


L_AREAMULTI = lesson('When two curves cross more than once, the top curve switches. Integrating top minus bottom all the way through would let pieces cancel, so you split at every crossing.',
                     [('The method', '1. Solve $f(x) = g(x)$ to find every crossing.\n2. On each piece, figure out which curve is on top.\n3. Integrate top minus bottom on each piece separately.\n4. Add the (positive) areas.\nEquivalently, $A = \\int_a^b |f(x) - g(x)|\\,dx$.'),
                      ('Symmetry saves time', 'For odd setups like $y = x^3$ and $y = x$, the two regions are mirror images. Compute one and double it.')],
                     ['Integrating $f - g$ over the whole interval, so regions cancel.', 'Missing a crossing point.', 'Keeping a negative piece as negative.'],
                     'Find every crossing.\nIntegrate top $-$ bottom on each piece.\nAdd the absolute values.')


# 5/6. Cross sections
SHAPES = {'square': (lambda s: s ** 2, 'squares', 's^2'), 'rect2': (lambda s: 2 * s ** 2, 'rectangles whose height is twice the base', '2s^2'),
          'equi': (lambda s: sp.sqrt(3) / 4 * s ** 2, 'equilateral triangles', '\\frac{\\sqrt3}{4}s^2'), 'isos': (lambda s: s ** 2 / 2, 'isosceles right triangles with a leg on the base', '\\frac12 s^2'),
          'semi': (lambda s: pi * s ** 2 / 8, 'semicircles', '\\frac{\\pi}{8}s^2')}
BASES = [(lambda: (sp.sqrt(x), 0, 9), 'under $y = \\sqrt{x}$ from $x = 0$ to $x = 9$'), (lambda: (9 - x ** 2, -3, 3), 'between $y = 9 - x^2$ and the $x$-axis'), (lambda: (2 * x, 0, 2), 'under $y = 2x$ from $x = 0$ to $x = 2$'), (lambda: (1 - x ** 2, -1, 1), 'between $y = 1 - x^2$ and the $x$-axis'),
         (lambda: (sp.sqrt(x), 0, 4), 'under $y = \\sqrt{x}$ from $x = 0$ to $x = 4$'), (lambda: (4 - x ** 2, -2, 2), 'between $y = 4 - x^2$ and the $x$-axis'),
         (lambda: (2 * x - x ** 2, 0, 2), 'between $y = 2x - x^2$ and the $x$-axis'), (lambda: (1 - x / 2, 0, 2), 'the triangle under $y = 1 - \\frac{x}{2}$ in the first quadrant'),
         (lambda: (sp.exp(x), 0, 1), 'under $y = e^x$ from $x = 0$ to $x = 1$'), (lambda: (x, 0, 3), 'under $y = x$ from $x = 0$ to $x = 3$')]


def g_cross(r, tier, kinds):
    sk = r.choice(kinds); area, nm, form = SHAPES[sk]
    (mk, desc) = r.choice(BASES[4:] if tier == 2 else BASES[:6])
    s_, a, b = mk()
    V = sp.simplify(sp.integrate(area(s_), (x, a, b)))
    q = 'The base of a solid is the region %s. Cross sections perpendicular to the $x$-axis are %s. Find the volume.' % (desc, nm)
    sol = ('Each slice has side (base) $s = %s$, the height of the region at $x$. Its area is $A(x) = %s = %s$.\nAdd up the slices: $$V = \\int_{%s}^{%s} A(x)\\,dx = %s$$') % (L(s_), form, L(sp.expand(area(s_))), L(a), L(b), ex(V))
    return P(tier, 'cross-' + sk, q, NUM(V), sol)


L_CROSS1 = lesson('Slice a solid into thin pieces, find each slice\'s area, and integrate. If every slice is a square or rectangle, its area comes straight from the base region.',
                  [('Volume by slicing', '$$V = \\int_a^b A(x)\\,dx$$ where $A(x)$ is the area of the cross section at $x$. The base region tells you the side length $s(x)$ of each slice: usually top curve minus bottom curve.'),
                   ('Square and rectangle slices', 'Square: $A = s^2$. Rectangle with height $k$ times the base: $A = k\\,s^2$. So the work is finding $s(x)$, squaring, and integrating.')],
                  ['Using the region\'s area instead of each slice\'s area.', 'Forgetting to square the side.', 'Using $y$-limits when slices are perpendicular to the $x$-axis.'],
                  '$V = \\int A(x)\\,dx$.\n$s(x)$ = length across the base at $x$.\nSquare: $s^2$. Rectangle (height $k\\cdot$base): $ks^2$.')
L_CROSS2 = lesson('Triangle and semicircle cross sections work exactly like squares. Only the area formula for each slice changes.',
                  [('Area formulas in terms of the side s', '| shape | area |\n|---|---|\n| equilateral triangle | $\\frac{\\sqrt3}{4}s^2$ |\n| isosceles right triangle, leg on base | $\\frac12 s^2$ |\n| isosceles right triangle, hypotenuse on base | $\\frac14 s^2$ |\n| semicircle, diameter on base | $\\frac{\\pi}{8}s^2$ |'),
                   ('Method', 'Find $s(x)$ from the base region, plug it into the right formula to get $A(x)$, and integrate over the base\'s $x$-range.')],
                  ['Using $\\pi s^2$ for a semicircle. The radius is $\\frac s2$, so it\'s $\\frac12\\pi\\left(\\frac s2\\right)^2 = \\frac{\\pi}{8}s^2$.', 'Mixing up which triangle side sits on the base.', 'Forgetting the $\\frac{\\sqrt3}{4}$.'],
                  'Equilateral: $\\frac{\\sqrt3}{4}s^2$. Right isosceles (leg): $\\frac12s^2$. Semicircle: $\\frac\\pi8s^2$.\nThen $V = \\int A(x)\\,dx$.')


# 7. Disk
def g_disk(r, tier):
    c, bb = rnd(r, 1, 4), rnd(r, 1, 4)
    f, a, b = r.choice([(sp.sqrt(c * x), 0, bb), (c * x ** 2, 0, bb), (c * x, 0, bb), (sp.sqrt(c * c - x ** 2), -c, c), (1 / x, 1, bb + 1), (sp.exp(x), 0, 1), (c * sp.sqrt(x), 1, bb + 1)] if tier == 1 else
                       [(sp.sin(x), 0, pi), (sp.sec(x), 0, pi / 4), (x * sp.sqrt(x), 0, 2), (sp.sqrt(x) * sp.exp(x), 0, 1), (1 / sp.sqrt(1 + x ** 2), 0, 1), (x ** 2 + 1, -1, 1)])
    V = sp.simplify(pi * sp.integrate(f ** 2, (x, a, b)))
    q = 'The region under $y = %s$ from $x = %s$ to $x = %s$ is revolved about the $x$-axis. Find the volume.' % (L(f), L(a), L(b))
    sol = 'Each slice is a disk of radius $R = %s$, area $\\pi R^2$. $$V = \\pi\\int_{%s}^{%s} %s\\,dx = %s$$' % (L(f), L(a), L(b), par(sp.simplify(f ** 2)), ex(V))
    return P(tier, 'disk', q, NUM(V), sol)


L_DISK = lesson('Spin a region around an axis and you get a solid of revolution. When the region touches the axis, every slice is a solid disk.',
                [('The formula', 'Revolving $y = f(x)$, $a \\le x \\le b$, about the $x$-axis: $$V = \\pi\\int_a^b [f(x)]^2\\,dx$$\nEach slice is a disk with radius $f(x)$.'),
                 ('About the y-axis', 'For $x = g(y)$ revolved about the $y$-axis, use $V = \\pi\\int_c^d [g(y)]^2\\,dy$.')],
                ['Forgetting to square the radius.', 'Leaving out $\\pi$.', 'Using the disk method when there\'s a gap between the region and the axis (that\'s washers).'],
                '$V = \\pi\\int R(x)^2\\,dx$.\nRadius = distance from the axis to the curve.')


# 8. Washer
def g_washer(r, tier):
    k = rnd(r, 1, 4)
    top, bot, a, b = r.choice([(k * x, x ** 2, 0, k), (k * k, x ** 2, -k, k), (sp.sqrt(k * x), x, 0, k), (x + k * k - k, x ** 2, sp.Integer(1) - k, k) if False else (k * x, x ** 3 / k, 0, k)] if tier == 1 else
                              [(sp.sqrt(x), x ** 2, 0, 1), (2, sp.sqrt(x), 0, 4), (sp.exp(x), 1, 0, 1), (4 - x ** 2, 3, -1, 1), (sp.cos(x), sp.sin(x), 0, pi / 4)])
    V = sp.simplify(pi * sp.integrate(top ** 2 - bot ** 2, (x, a, b)))
    q = 'The region between $y = %s$ and $y = %s$ for $%s \\le x \\le %s$ is revolved about the $x$-axis. Find the volume.' % (L(top), L(bot), L(a), L(b))
    sol = 'Each slice is a washer: outer radius $R = %s$ (the farther curve), inner radius $r = %s$. $$V = \\pi\\int_{%s}^{%s}\\left(R^2 - r^2\\right)dx = \\pi%s = %s$$' % (L(top), L(bot), L(a), L(b), integral(sp.simplify(top ** 2 - bot ** 2), L(a), L(b)), ex(V))
    return P(tier, 'washer', q, NUM(V), sol)


L_WASHER = lesson('When the region doesn\'t touch the axis of rotation, each slice has a hole in the middle: a washer.',
                  [('The formula', '$$V = \\pi\\int_a^b \\big(R(x)^2 - r(x)^2\\big)\\,dx$$\n$R$ is the outer radius (distance from the axis to the farther curve) and $r$ is the inner radius (distance to the nearer curve).'),
                   ('The key detail', 'It\'s $R^2 - r^2$, **not** $(R - r)^2$. Each washer is a big disk with a small disk removed.')],
                  ['Writing $(R - r)^2$.', 'Swapping inner and outer radii.', 'Using the region\'s height instead of distances to the axis.'],
                  '$V = \\pi\\int(R^2 - r^2)\\,dx$.\n$R$: farther curve. $r$: nearer curve.')


# 9. Other axes
def g_otheraxis(r, tier):
    top, bot, a, b = r.choice([(x, x ** 2, 0, 1), (2 * x, x ** 2, 0, 2), (sp.sqrt(x), x, 0, 1), (4, x ** 2, -2, 2)])
    k = r.choice([1, 2, 3]) if tier == 1 else r.choice([-1, -2, 5, 6])
    if tier == 1:
        k = -k
    if k < 0:
        R_, r_ = top - k, bot - k; axis = 'y = %d' % k; where = 'below'
    else:
        R_, r_ = k - bot, k - top; axis = 'y = %d' % k; where = 'above'
    V = sp.simplify(pi * sp.integrate(R_ ** 2 - r_ ** 2, (x, a, b)))
    q = 'The region between $y = %s$ and $y = %s$ ($%s \\le x \\le %s$) is revolved about the line $%s$. Find the volume.' % (L(top), L(bot), L(a), L(b), axis)
    sol = ('The axis $%s$ is %s the region, so radii are distances to that line.\nOuter radius $R = %s$, inner radius $r = %s$.\n$$V = \\pi\\int_{%s}^{%s}\\left[\\left(%s\\right)^2 - \\left(%s\\right)^2\\right]dx = %s$$') % (
        axis, where, L(R_), L(r_), L(a), L(b), L(R_), L(r_), ex(V))
    return P(tier, 'otheraxis', q, NUM(V), sol)


L_OTHERAXIS = lesson('Revolving around a line like $y = -1$ or $y = 3$ uses the same disk and washer formulas. The only change is how you measure the radii.',
                     [('Radius = distance to the axis', 'For a horizontal axis $y = k$:\n- If the axis is **below** the region: radius to a curve $y = f(x)$ is $f(x) - k$.\n- If the axis is **above** the region: radius is $k - f(x)$.\nThe outer radius goes to the curve **farther** from the axis.'),
                      ('Then the usual formula', '$$V = \\pi\\int_a^b (R^2 - r^2)\\,dx$$')],
                     ['Using $f(x)$ as the radius instead of $f(x) - k$.', 'Getting outer and inner backwards when the axis is above the region.', 'Forgetting that a gap between region and axis turns disks into washers.'],
                     'Radius = |curve $-$ axis|.\nAxis above: $k - f$. Axis below: $f - k$.\nFarther curve is outer.')


# 10. Shells
def g_shell(r, tier):
    c, bb = rnd(r, 1, 4), rnd(r, 1, 4)
    f, a, b = r.choice([(c * x ** 2, 0, bb), (sp.sqrt(x), 0, bb * bb), (c * x - x ** 2, 0, c), (c * c - x ** 2, 0, c), (c * x ** 3, 0, bb), (c * x, 0, bb)] if tier == 1 else
                       [(sp.exp(-x ** 2), 0, bb), (sp.sin(x ** 2), 0, sp.sqrt(pi)), (x - x ** 3, 0, 1), (c / x, 1, bb + 1), (sp.sqrt(c * c - x ** 2), 0, c), (sp.exp(x), 0, bb), (x * sp.exp(-x), 0, bb)])
    V = sp.simplify(2 * pi * sp.integrate(x * f, (x, a, b)))
    q = 'The region under $y = %s$ from $x = %s$ to $x = %s$ is revolved about the $y$-axis. Use cylindrical shells to find the volume.' % (L(f), L(a), L(b))
    sol = 'A thin vertical strip at $x$ sweeps out a shell of radius $x$, height $%s$ and thickness $dx$. $$V = 2\\pi\\int_{%s}^{%s} x\\cdot %s\\,dx = %s$$' % (L(f), L(a), L(b), par(f), ex(V))
    return P(tier, 'shell', q, NUM(V), sol)


L_SHELL = lesson('Shells slice the region parallel to the axis of rotation. Each strip sweeps out a thin cylindrical shell, which is often easier than solving for washers.',
                 [('The formula', 'Revolving about the $y$-axis: $$V = 2\\pi\\int_a^b x\\,f(x)\\,dx$$\nRadius $x$, height $f(x)$, thickness $dx$. Think "circumference times height times thickness."'),
                  ('Other axes', 'About $x = k$: radius becomes $|x - k|$. About the $x$-axis with horizontal strips: $V = 2\\pi\\int y\\,g(y)\\,dy$.'),
                  ('Shells or washers?', 'Use shells when washers would need you to solve for $x$ in terms of $y$ (or split the region), and vice versa. Both give the same answer.')],
                 ['Forgetting the radius factor $x$.', 'Using $\\pi$ instead of $2\\pi$.', 'Using the wrong radius when the axis isn\'t $x = 0$.'],
                 '$V = 2\\pi\\int$ (radius)(height)$\\,dx$.\nAbout the $y$-axis: radius $x$.')


# 11. Arc length
ARC = [(sp.Rational(2, 3) * x ** sp.Rational(3, 2), 0, 3, 1 + x), (sp.Rational(2, 3) * x ** sp.Rational(3, 2), 0, 8, 1), (sp.Rational(2, 3) * x ** sp.Rational(3, 2), 3, 8, 1), (x ** 3 / 6 + 1 / (2 * x), 1, 2, None), (x ** 3 / 6 + 1 / (2 * x), 1, 3, None),
       (x ** 2 / 4 - sp.log(x) / 2, 1, sp.E, None), (x ** 2 / 4 - sp.log(x) / 2, 1, 2, None), (sp.log(sp.cos(x)), 0, pi / 4, None), (sp.log(sp.cos(x)), 0, pi / 3, None), (x ** 4 / 8 + 1 / (4 * x ** 2), 1, 2, None),
       (sp.Rational(2, 3) * (x ** 2 + 1) ** sp.Rational(3, 2), 0, 1, None), (sp.Rational(1, 3) * x ** sp.Rational(3, 2) - x ** sp.Rational(1, 2), 1, 4, None), ((sp.exp(x) + sp.exp(-x)) / 2, 0, 1, None)]


def g_arc(r, tier):
    if tier == 1:
        f, a, b, _ = r.choice(ARC)
        d = sp.diff(f, x); integrand = sp.simplify(sp.powdenest(sp.sqrt(sp.factor(sp.simplify(1 + d ** 2))), force=True))
        if integrand.subs(x, (a + b) / 2).evalf() < 0:
            integrand = -integrand
        chk = float(sp.Integral(sp.sqrt(1 + d ** 2), (x, a, b)).evalf(15))
        Lval = sp.simplify(sp.integrate(integrand, (x, a, b)))
        assert abs(float(Lval) - chk) < 1e-9, (f, Lval, chk)
        sol = ('$L = \\int_a^b\\sqrt{1 + (y\')^2}\\,dx$. Here $y\' = %s$, and $1 + (y\')^2$ simplifies to a perfect square, so $\\sqrt{1+(y\')^2} = %s$.\n$$L = %s = %s$$') % (L(d), L(integrand), integral(integrand, L(a), L(b)), ex(Lval))
        return P(1, 'arc-exact', 'Find the arc length of $y = %s$ from $x = %s$ to $x = %s$.' % (L(f), L(a), L(b)), NUM(Lval), sol)
    f, a, b = r.choice([(x ** 2, 0, 1), (sp.sin(x), 0, pi), (x ** 3, 0, 1), (sp.exp(x), 0, 1), (1 / x, 1, 2), (sp.sqrt(x), 1, 4)])
    d = sp.diff(f, x); Lval = float(sp.Integral(sp.sqrt(1 + d ** 2), (x, a, b)).evalf(15))
    sol = ('Set up $L = \\int\\sqrt{1 + (y\')^2}\\,dx$ with $y\' = %s$: $$L = \\int_{%s}^{%s}\\sqrt{1 + %s}\\,dx$$\nThis has no simple antiderivative (or a messy one), so evaluate it numerically: $$L \\approx %s$$') % (L(d), L(a), L(b), L(d ** 2), num_str(Lval, 4))
    return P(2, 'arc-numeric', 'Set up and evaluate (to 4 decimal places) the arc length of $y = %s$ from $x = %s$ to $x = %s$.' % (L(f), L(a), L(b)), NUM(Lval, tol=6e-4), sol)


L_ARC = lesson('Arc length adds up the lengths of tiny straight segments along a curve. By Pythagoras, each segment has length $\\sqrt{dx^2 + dy^2}$.',
               [('The formula', '$$L = \\int_a^b \\sqrt{1 + \\big(f\'(x)\\big)^2}\\,dx$$\nor, for $x = g(y)$, $L = \\int_c^d\\sqrt{1 + (g\'(y))^2}\\,dy$.'),
                ('Why textbook problems are rigged', 'The square root makes most arc length integrals impossible by hand. Exercises are built so that $1 + (f\')^2$ is a **perfect square**: expand it, factor it, and the root disappears. If it doesn\'t factor, the intended route is a numerical answer.')],
               ['Forgetting to square the derivative.', 'Writing $\\sqrt{1 + f\'}$.', 'Expanding $(f\')^2$ incorrectly; look for the pattern $(a - b)^2 + 4ab = (a + b)^2$.'],
               '$L = \\int\\sqrt{1 + (y\')^2}\\,dx$.\nExpect $1 + (y\')^2$ to be a perfect square in hand problems.')


# 12. Surface area
def g_surf(r, tier):
    c, bb = rnd(r, 1, 4), rnd(r, 1, 3); R0 = rnd(r, 2, 5)
    opts = [(sp.sqrt(x), 0, bb), (x ** 3, 0, 1), (c * x, 0, bb), (sp.sqrt(R0 ** 2 - x ** 2), 0, rnd(r, 1, R0 - 1)), (sp.sqrt(R0 ** 2 - x ** 2), -1, 1), (x / 2 + c, 0, bb), (sp.sqrt(c * x), 0, bb)] if tier == 1 else [(sp.sqrt(x + 1), 0, 3), (x ** 3 / 3, 0, 1), (sp.sqrt(16 - x ** 2), -2, 3), (sp.exp(x), 0, 1), (x ** 2, 0, 1)]
    f, a, b = r.choice(opts)
    d = sp.diff(f, x); integrand = sp.simplify(2 * pi * f * sp.sqrt(1 + d ** 2))
    S = sp.simplify(sp.integrate(integrand, (x, a, b)))
    if S.has(sp.Integral):
        S = float(sp.Integral(integrand, (x, a, b)).evalf(15))
    q = 'The curve $y = %s$, $%s \\le x \\le %s$, is revolved about the $x$-axis. Find the surface area.' % (L(f), L(a), L(b))
    sol = ('$S = 2\\pi\\int_a^b f(x)\\sqrt{1 + (f\'(x))^2}\\,dx$, with $f\'(x) = %s$.\nThe integrand simplifies to $%s$.\n$$S = %s$$') % (L(d), L(integrand), ex(S) if not isinstance(S, float) else '\\approx ' + num_str(S, 4))
    return P(tier, 'surf', q, NUM(S), sol)


L_SURF = lesson('Revolve a curve (not a region) and you get a surface. Its area adds up thin bands, each a circle of radius $f(x)$ times a little arc length.',
                [('The formula', 'About the $x$-axis: $$S = 2\\pi\\int_a^b f(x)\\sqrt{1 + (f\'(x))^2}\\,dx$$\nAbout the $y$-axis: replace $f(x)$ by $x$ (the radius).'),
                 ('Why not just 2πf dx?', 'The band\'s width is the slanted arc length $\\sqrt{1 + (f\')^2}\\,dx$, not $dx$. Leaving it out undercounts the area of any sloped surface.')],
                ['Using $dx$ instead of arc length.', 'Using the wrong radius for the axis.', 'Forgetting the $2\\pi$.'],
                '$S = 2\\pi\\int(\\text{radius})\\sqrt{1 + (y\')^2}\\,dx$.')


# 13. Work
def g_work(r, tier):
    fam = r.choice(['spring', 'spring', 'cable']) if tier == 1 else r.choice(['tank', 'cone', 'cable2', 'spring2'])
    if fam == 'spring':
        F0, d0 = r.choice([(10, sp.Rational(1, 5)), (6, sp.Rational(1, 2)), (40, sp.Rational(1, 10)), (12, sp.Rational(1, 4))]); a, b = 0, r.choice([sp.Rational(3, 10), sp.Rational(1, 2), 1])
        k = F0 / d0; W = k / 2 * (b ** 2 - a ** 2)
        q = 'A force of $%s$ N stretches a spring $%s$ m beyond its natural length. How much work (in joules) does it take to stretch it from natural length to $%s$ m beyond?' % (L(F0), L(d0), L(b))
        sol = 'Hooke\'s law: $F = kx$, so $k = \\frac{%s}{%s} = %s$ N/m.\n$$W = \\int_0^{%s} %sx\\,dx = \\frac{%s}{2}(%s)^2 = %s \\text{ J}$$' % (L(F0), L(d0), L(k), L(b), L(k), L(k), L(b), ex(W))
        return P(1, 'work-spring', q, NUM(W), sol)
    if fam == 'spring2':
        F0, d0 = r.choice([(10, sp.Rational(1, 5)), (30, sp.Rational(1, 2))]); a, b = sp.Rational(1, 2), 1
        k = F0 / d0; W = k / 2 * (b ** 2 - a ** 2)
        q = 'A force of $%s$ N holds a spring stretched $%s$ m beyond its natural length. How much work does it take to stretch it from $%s$ m to $%s$ m beyond natural length?' % (L(F0), L(d0), L(a), L(b))
        sol = '$k = \\frac{%s}{%s} = %s$. Measure $x$ from natural length: $$W = \\int_{%s}^{%s} %sx\\,dx = \\frac{%s}{2}\\left(%s^2 - %s^2\\right) = %s \\text{ J}$$' % (L(F0), L(d0), L(k), L(a), L(b), L(k), L(k), L(b), L(a), ex(W))
        return P(2, 'work-spring2', q, NUM(W), sol)
    if fam == 'cable':
        Lc, w = r.choice([(20, 2), (50, 1), (30, 3), (40, sp.Rational(1, 2))])
        W = w * Lc ** 2 / 2
        q = 'A $%d$ ft cable weighing $%s$ lb/ft hangs from the top of a building. How much work (ft-lb) is needed to pull it all up to the top?' % (Lc, L(w))
        sol = 'A piece at distance $y$ below the top weighs $%s\\,dy$ and must rise $y$ ft. $$W = \\int_0^{%d} %s\\,y\\,dy = %s \\text{ ft-lb}$$' % (L(w), Lc, L(w), ex(W))
        return P(1, 'work-cable', q, NUM(W), sol)
    if fam == 'cable2':
        Lc, w, load = r.choice([(20, 2, 100), (50, 1, 200), (30, 3, 50)])
        W = w * Lc ** 2 / 2 + load * Lc
        q = 'A $%d$ ft cable weighing $%d$ lb/ft lifts a $%d$ lb load from the bottom of a shaft to the top. How much work (ft-lb) is done?' % (Lc, w, load)
        sol = 'Cable: $\\int_0^{%d} %d\\,y\\,dy = %s$. Load: constant force times distance $= %d\\cdot%d = %d$.\nTotal: $$%s \\text{ ft-lb}$$' % (Lc, w, L(w * Lc ** 2 / 2), load, Lc, load * Lc, ex(W))
        return P(2, 'work-cable2', q, NUM(W), sol)
    if fam == 'tank':
        R, H, extra = r.choice([(2, 5, 0), (3, 4, 1), (1, 6, 2)]); rho = 9800
        W = rho * pi * R ** 2 * sp.integrate(H + extra - y, (y, 0, H))
        q = 'A cylindrical tank of radius $%d$ m and height $%d$ m is full of water (weight density $9800$ N/m$^3$). Find the work needed to pump all the water %s.' % (R, H, 'out over the top' if extra == 0 else 'to a point %d m above the top' % extra)
        sol = ('Slice the water into horizontal disks. A slice at height $y$ (from the bottom) has volume $\\pi(%d)^2\\,dy$, weight $9800\\pi(%d)^2\\,dy$, and must be lifted $%s$ m.\n$$W = 9800\\pi(%d)\\int_0^{%d}(%s)\\,dy = %s \\text{ J}$$') % (R, R, L(H + extra - y), R ** 2, H, L(H + extra - y), L(sp.simplify(W)) + r' \approx ' + num_str(float(W), 0))
        return P(2, 'work-tank', q, NUM(W, tol=float(W) * 1e-3), sol)
    R, H = r.choice([(2, 4), (3, 6), (1, 3)]); rho = 9800
    W = rho * pi * sp.integrate((R * y / H) ** 2 * (H - y), (y, 0, H))
    q = 'A tank shaped like a cone, point down, has top radius $%d$ m and height $%d$ m. It\'s full of water ($9800$ N/m$^3$). Find the work to pump the water out over the top.' % (R, H)
    sol = ('At height $y$ above the point, similar triangles give the radius $%s$. A slice weighs $9800\\pi\\left(%s\\right)^2dy$ and rises $%d - y$.\n$$W = 9800\\pi\\int_0^{%d}\\left(%s\\right)^2(%d - y)\\,dy = %s \\text{ J}$$') % (L(R * y / H), L(R * y / H), H, H, L(R * y / H), H, L(sp.simplify(W)) + r' \approx ' + num_str(float(W), 0))
    return P(2, 'work-cone', q, NUM(W, tol=float(W) * 1e-3), sol)


L_WORK = lesson('Work is force times distance. When the force changes, or different pieces move different distances, you add up the work in small pieces with an integral.',
                [('Variable force', '$$W = \\int_a^b F(x)\\,dx$$\n**Springs:** Hooke\'s law $F = kx$, with $x$ measured from natural length. Find $k$ from the given force and stretch first.'),
                 ('Lifting things in pieces', 'For cables and tanks, each piece moves a different distance. Slice it, and for each slice: **work = (weight of the slice) × (distance it moves)**.\n- Cable of weight $w$ per unit length: a piece $dy$ at depth $y$ contributes $w\\,y\\,dy$.\n- Tank: a horizontal slice at height $y$ has weight $\\rho\\cdot(\\text{area at }y)\\,dy$ and moves (top $-$ $y$) plus any extra height.'),
                 ('Units', 'SI: force in newtons, distance in meters, work in joules (water: $9800$ N/m$^3$). US: pounds, feet, ft-lb (water: $62.5$ lb/ft$^3$).')],
                ['Measuring spring stretch from the wrong point (it\'s from natural length).', 'Using the slice\'s height instead of the distance it travels.', 'Forgetting the extra lift when water is pumped to a spout above the tank.'],
                'Springs: $F = kx$, $W = \\int kx\\,dx$.\nPumping/lifting: $\\int$ (weight of slice)(distance moved).\nWater: $9800$ N/m$^3$ or $62.5$ lb/ft$^3$.')


# 14. Hydrostatic force
def g_hydro(r, tier):
    rho = 9800
    if tier == 1:
        w, h, d = rnd(r, 1, 6), rnd(r, 1, 4), rnd(r, 0, 3)
        F = rho * sp.integrate(y * w, (y, d, d + h))
        q = 'A rectangular plate $%d$ m wide and $%d$ m tall is submerged vertically in water with its top edge %s. Find the hydrostatic force on one side (water: $9800$ N/m$^3$).' % (w, h, 'at the surface' if d == 0 else '%d m below the surface' % d)
        sol = 'Pressure at depth $y$ is $9800y$. A horizontal strip at depth $y$ has area $%d\\,dy$. $$F = \\int_{%d}^{%d} 9800\\,y\\cdot %d\\,dy = %s \\text{ N}$$' % (w, d, d + h, w, L(F))
        return P(1, 'hydro-rect', q, NUM(F, tol=float(F) * 1e-3), sol)
    b, h, d = rnd(r, 2, 6), rnd(r, 1, 4), rnd(r, 0, 2)
    if r.random() < 0.5:
        width = b * (y - d) / h; shape = 'with its vertex at the top'
    else:
        width = b * (d + h - y) / h; shape = 'with its base at the top'
    F = rho * sp.integrate(y * width, (y, d, d + h))
    q = 'A triangular plate with base $%d$ m and height $%d$ m is submerged vertically, %s, %s. Find the hydrostatic force on one side (water: $9800$ N/m$^3$).' % (b, h, shape, 'touching the surface' if d == 0 else 'its top %d m below the surface' % d)
    sol = 'At depth $y$, similar triangles give the plate\'s width $w(y) = %s$. $$F = \\int_{%d}^{%d} 9800\\,y\\,w(y)\\,dy = %s \\text{ N}$$' % (L(width), d, d + h, L(sp.nsimplify(F)) + r' \approx ' + num_str(float(F), 0))
    return P(2, 'hydro-tri', q, NUM(F, tol=float(F) * 1e-3), sol)


L_HYDRO = lesson('Water pressure grows with depth, so the force on a submerged wall isn\'t just pressure times area. Slice the plate into horizontal strips, each at a single depth.',
                 [('Pressure and force', 'At depth $y$, pressure is $\\rho y$ ($\\rho$ = weight density: $9800$ N/m$^3$ or $62.5$ lb/ft$^3$). A horizontal strip of width $w(y)$ and thickness $dy$ feels force $\\rho\\,y\\,w(y)\\,dy$.\n$$F = \\int_c^d \\rho\\,y\\,w(y)\\,dy$$ with $y$ measured **down from the surface**.'),
                  ('Finding w(y)', 'Rectangles: constant width. Triangles and other shapes: use similar triangles or the shape\'s equation to write the width at depth $y$.')],
                 ['Measuring $y$ from the bottom instead of the surface.', 'Using the plate\'s total area times surface pressure.', 'Getting the width backwards for a triangle point-up vs point-down.'],
                 '$F = \\int\\rho\\,(\\text{depth})\\,(\\text{width})\\,dy$.\nDepth measured from the surface.')


# 15. Center of mass
def g_com(r, tier):
    if tier == 1:
        if r.random() < 0.5:
            rho, a, b = r.choice([(1 + x, 0, 2), (x ** 2, 0, 3), (2 + x ** 2, 0, 1), (sp.sqrt(x), 0, 4), (3 - x, 0, 3)])
            xb = sp.integrate(x * rho, (x, a, b)) / sp.integrate(rho, (x, a, b))
            q = 'A rod lies on $[%s, %s]$ with density $\\rho(x) = %s$. Find its center of mass $\\bar{x}$.' % (L(a), L(b), L(rho))
            sol = '$$\\bar{x} = \\frac{\\int x\\rho(x)\\,dx}{\\int \\rho(x)\\,dx} = \\frac{%s}{%s} = %s$$' % (L(sp.integrate(x * rho, (x, a, b))), L(sp.integrate(rho, (x, a, b))), ex(xb))
            return P(1, 'com-rod', q, NUM(xb), sol)
        c, bb = rnd(r, 1, 3), rnd(r, 1, 4)
        f, a, b = r.choice([(c * x ** 2, 0, bb), (sp.sqrt(x), 0, bb * bb), (bb * bb - x ** 2, 0, bb), (c * x, 0, bb), (x ** 3, 0, bb)])
        A = sp.integrate(f, (x, a, b)); xb = sp.integrate(x * f, (x, a, b)) / A
        q = 'Find $\\bar{x}$, the $x$-coordinate of the centroid of the region under $y = %s$ from $x = %s$ to $x = %s$.' % (L(f), L(a), L(b))
        sol = 'Area $A = %s$. $$\\bar{x} = \\frac1A\\int x f(x)\\,dx = \\frac{%s}{%s} = %s$$' % (L(A), L(sp.integrate(x * f, (x, a, b))), L(A), ex(xb))
        return P(1, 'com-xbar', q, NUM(xb), sol)
    c, bb = rnd(r, 1, 3), rnd(r, 1, 4)
    f, a, b = r.choice([(c * x ** 2, 0, bb), (sp.sqrt(x), 0, bb * bb), (bb * bb - x ** 2, 0, bb), (c * x, 0, bb), (sp.sin(x), 0, pi), (c, 0, bb)])
    A = sp.integrate(f, (x, a, b)); yb = sp.simplify(sp.integrate(f ** 2 / 2, (x, a, b)) / A)
    q = 'Find $\\bar{y}$, the $y$-coordinate of the centroid of the region under $y = %s$ from $x = %s$ to $x = %s$.' % (L(f), L(a), L(b))
    sol = 'Area $A = %s$. Each vertical strip has its own center at height $\\frac{f(x)}{2}$, so $$\\bar{y} = \\frac1A\\int \\frac12 f(x)^2\\,dx = \\frac{%s}{%s} = %s$$' % (L(A), L(sp.integrate(f ** 2 / 2, (x, a, b))), L(A), ex(yb))
    return P(2, 'com-ybar', q, NUM(yb), sol)


L_COM = lesson('The center of mass is the balance point. For a region of constant density it\'s the centroid, the average position of all its points.',
               [('Rods', 'A rod on $[a,b]$ with density $\\rho(x)$: $$\\bar{x} = \\frac{\\int_a^b x\\rho(x)\\,dx}{\\int_a^b\\rho(x)\\,dx}$$ (moment divided by mass).'),
                ('Plane regions (centroids)', 'For the region under $y = f(x)$ with area $A$: $$\\bar{x} = \\frac1A\\int_a^b x f(x)\\,dx, \\qquad \\bar{y} = \\frac1A\\int_a^b \\tfrac12 f(x)^2\\,dx$$\nBetween two curves, use $f - g$ for $\\bar x$ and $\\frac12(f^2 - g^2)$ for $\\bar y$.'),
                ('Symmetry', 'If the region is symmetric about a line, the centroid is on that line, which can save you an integral.')],
               ['Forgetting to divide by the area (or mass).', 'Using $x f(x)$ for $\\bar y$.', 'Dropping the $\\frac12$ in the $\\bar y$ formula.'],
               '$\\bar x = \\frac{1}{A}\\int xf\\,dx$, $\\bar y = \\frac1A\\int\\frac12f^2\\,dx$.\nRods: moment over mass.')


# 16. Motion and total distance
def g_motion(r, tier):
    p_, q_ = sorted(r.sample([1, 2, 3, 4, 5], 2)); c = rnd(r, 1, 3)
    v, T = r.choice([(c * (t - p_) * (t - q_), q_ + rnd(r, 0, 2)), (c * (t - p_), p_ + rnd(r, 1, 3)), (3 * t ** 2 - 3 * p_ * p_, p_ + 1), (c * (q_ * t - t ** 2), q_ + 1), (sp.sin(t), 2 * pi), (sp.cos(t), pi), (t ** 3 - p_ * p_ * t, p_ + 1)])
    roots = sorted(s for s in sp.solve(v, t) if s.is_real and 0 < s < T)
    pts = [0] + roots + [T]
    dist = sp.simplify(sum(abs(sp.integrate(v, (t, pts[i], pts[i + 1]))) for i in range(len(pts) - 1)))
    disp = sp.integrate(v, (t, 0, T))
    if tier == 1 or r.random() < 0.5:
        q = 'A particle moves with velocity $v(t) = %s$ for $0 \\le t \\le %s$. Find the **total distance** traveled.' % (L(v), L(T))
        sol = ('Total distance is $\\int |v(t)|\\,dt$. The velocity changes sign at $t = %s$, so split there:\n%s\nAdd the absolute values: $$%s$$\n(For comparison, the displacement $\\int v\\,dt$ is $%s$.)') % (
            ', '.join(L(s) for s in roots) or 'nowhere in the interval', '\n'.join('$\\left|\\int_{%s}^{%s} v\\,dt\\right| = %s$' % (L(pts[i]), L(pts[i + 1]), L(abs(sp.integrate(v, (t, pts[i], pts[i + 1]))))) for i in range(len(pts) - 1)), ex(dist), L(disp))
        return P(tier, 'motion-dist', q, NUM(dist), sol)
    s0 = r.choice([2, -1, 5])
    q = 'A particle has velocity $v(t) = %s$ and position $s(0) = %d$. Find its position at $t = %s$.' % (L(v), s0, L(T))
    sol = 'Position = initial position + displacement: $$s(%s) = %d + \\int_0^{%s} %s\\,dt = %d + %s = %s$$' % (L(T), s0, L(T), par(v), s0, L(disp), ex(s0 + disp))
    return P(2, 'motion-pos', q, NUM(s0 + disp), sol)


L_MOTION = lesson('Integrating velocity tells you where a particle ends up. But to know how far it actually traveled, you have to count backward motion as distance too.',
                  [('Displacement vs distance', 'Displacement (net change in position): $\\int_a^b v(t)\\,dt$.\nTotal distance traveled: $\\int_a^b |v(t)|\\,dt$.\nThey\'re equal only if the particle never reverses direction.'),
                   ('Computing total distance', '1. Solve $v(t) = 0$ to find where the particle turns around.\n2. Split the interval at those times.\n3. Integrate $v$ on each piece and take absolute values.\n4. Add.'),
                   ('Position', '$s(b) = s(a) + \\int_a^b v(t)\\,dt$. Similarly, $v(b) = v(a) + \\int_a^b a(t)\\,dt$.')],
                  ['Reporting displacement when distance is asked.', 'Missing a turnaround time.', 'Forgetting the initial position.'],
                  'Displacement: $\\int v$. Distance: $\\int|v|$, split where $v = 0$.\n$s(b) = s(a) + \\int_a^b v$.')


# 17. Probability density functions
def g_pdf(r, tier):
    if tier == 1:
        n, a = r.choice([(1, 2), (2, 3), (2, 1), (3, 2), (1, 4)])
        k = 1 / sp.integrate(x ** n, (x, 0, a))
        if r.random() < 0.5:
            q = 'For what value of $k$ is $f(x) = kx^{%d}$ (for $0 \\le x \\le %d$, and $0$ elsewhere) a probability density function?' % (n, a)
            sol = 'A PDF must integrate to 1: $\\int_0^{%d} kx^{%d}\\,dx = k\\cdot %s = 1$, so $$k = %s$$' % (a, n, L(1 / k), ex(k))
            return P(1, 'pdf-k', q.replace('x^{1}', 'x'), NUM(k), sol)
        lo, hi = sp.Rational(a, 4), sp.Rational(a, 2)
        pr = sp.integrate(k * x ** n, (x, lo, hi))
        q = 'A random variable has density $f(x) = %s$ for $0 \\le x \\le %d$ (and $0$ elsewhere). Find $P(%s \\le X \\le %s)$.' % (L(k * x ** n), a, L(lo), L(hi))
        sol = 'Probability is area under the density: $$\\int_{%s}^{%s} %s\\,dx = %s$$' % (L(lo), L(hi), L(k * x ** n), ex(pr))
        return P(1, 'pdf-prob', q, NUM(pr), sol)
    lam = r.choice([sp.Rational(1, 2), sp.Rational(1, 5), sp.Rational(1, 10), 2])
    if r.random() < 0.5:
        T = r.choice([1, 2, 5, 10])
        pr = 1 - sp.exp(-lam * T)
        q = 'Waiting times have the exponential density $f(t) = %s e^{-%s t}$ for $t \\ge 0$. Find the probability of waiting **more** than $%d$ minutes.' % (L(lam), L(lam), T)
        pr = sp.exp(-lam * T)
        sol = '$$P(T > %d) = \\int_{%d}^{\\infty} %s e^{-%s t}\\,dt = \\lim_{b\\to\\infty}\\left[-e^{-%s t}\\right]_{%d}^{b} = e^{-%s} \\approx %s$$' % (T, T, L(lam), L(lam), L(lam), T, L(lam * T), num_str(float(pr), 4))
        return P(2, 'pdf-exp', q, NUM(pr), sol)
    n, a = r.choice([(1, 2), (2, 3), (2, 1), (3, 2)]); k = 1 / sp.integrate(x ** n, (x, 0, a)); mu = sp.integrate(x * k * x ** n, (x, 0, a))
    q = 'A random variable has density $f(x) = %s$ on $[0, %d]$. Find its mean $E[X]$.' % (L(k * x ** n), a)
    sol = '$$E[X] = \\int x f(x)\\,dx = \\int_0^{%d} x\\cdot %s\\,dx = %s$$' % (a, L(k * x ** n), ex(mu))
    return P(2, 'pdf-mean', q, NUM(mu), sol)


L_PDF = lesson('For a continuous random variable, probabilities are areas under a density curve. Integrals turn questions about chance into calculus.',
               [('What makes a density', 'A probability density function $f$ satisfies $f(x) \\ge 0$ and $\\int_{-\\infty}^{\\infty} f(x)\\,dx = 1$. Use the second condition to solve for an unknown constant.'),
                ('Probabilities and the mean', '$$P(a \\le X \\le b) = \\int_a^b f(x)\\,dx, \\qquad E[X] = \\int_{-\\infty}^{\\infty} x f(x)\\,dx$$'),
                ('Exponential distribution', '$f(t) = \\lambda e^{-\\lambda t}$ for $t\\ge0$ models waiting times. $P(T > a) = e^{-\\lambda a}$ and the mean is $\\frac1\\lambda$.')],
               ['Treating $f(x)$ itself as a probability (it can be bigger than 1).', 'Forgetting the density is $0$ outside its stated interval.', 'Mixing up $P(T > a)$ and $P(T < a)$.'],
               'Total area under $f$ is 1.\n$P(a\\le X\\le b) = \\int_a^b f$.\n$E[X] = \\int xf$.')


# 18. Consumer surplus
def g_surplus(r, tier):
    a, b = r.choice([(100, 2), (50, 1), (200, 4), (80, sp.Rational(1, 2))]); Q = r.choice([10, 20, 30])
    D = a - b * x if tier == 1 else a - b * x ** 2 / 10
    Pq = D.subs(x, Q)
    if Pq <= 0:
        return None
    if tier == 2 and r.random() < 0.4:
        S = 10 + x if True else None; Sp = S.subs(x, Q)
        PS = Sp * Q - sp.integrate(S, (x, 0, Q)) if False else None
    CS = sp.integrate(D - Pq, (x, 0, Q))
    q = 'The demand function for a product is $p = %s$ (dollars, with $x$ in units). Find the consumer surplus when the sales level is $x = %d$.' % (L(D), Q)
    sol = 'At $x = %d$ the price is $P = %s$. Consumer surplus is the area between the demand curve and the price line: $$CS = \\int_0^{%d}\\left(%s - %s\\right)dx = %s$$ dollars.' % (Q, L(Pq), Q, L(D), L(Pq), ex(CS))
    return P(tier, 'surplus', q, NUM(CS), sol)


L_SURPLUS = lesson('Consumer surplus measures how much buyers would have been willing to pay beyond what they actually paid. It\'s an area between the demand curve and the price.',
                   [('The formula', 'With demand curve $p = D(x)$ and sales level $X$ at price $P = D(X)$: $$CS = \\int_0^X \\big(D(x) - P\\big)\\,dx$$'),
                    ('Producer surplus', 'With supply curve $p = S(x)$: $PS = \\int_0^X \\big(P - S(x)\\big)\\,dx$, the area between the price line and the supply curve.')],
                   ['Forgetting to compute $P = D(X)$ first.', 'Integrating $D(x)$ alone (that\'s total willingness to pay, not the surplus).'],
                   '$CS = \\int_0^X (D(x) - P)\\,dx$.\n$PS = \\int_0^X (P - S(x))\\,dx$.')


SKILLS = {
    'average-value-of-a-function': (L_AVG, g_avg),
    'area-between-curves-integrating-in-x': (L_AREAX, g_area_x),
    'area-between-curves-integrating-in-y': (L_AREAY, g_area_y),
    'regions-with-several-intersection-points': (L_AREAMULTI, g_area_multi),
    'volumes-with-square-and-rectangle-cross-sections': (L_CROSS1, lambda r, t: g_cross(r, t, ['square', 'rect2'])),
    'volumes-with-triangle-and-semicircle-cross-secti': (L_CROSS2, lambda r, t: g_cross(r, t, ['equi', 'isos', 'semi'])),
    'disk-method': (L_DISK, g_disk),
    'washer-method': (L_WASHER, g_washer),
    'revolving-around-lines-other-than-the-axes': (L_OTHERAXIS, g_otheraxis),
    'shell-method': (L_SHELL, g_shell),
    'arc-length': (L_ARC, g_arc),
    'surface-area-of-revolution': (L_SURF, g_surf),
    'work-springs-pumping-cables': (L_WORK, g_work),
    'hydrostatic-force': (L_HYDRO, g_hydro),
    'center-of-mass-and-centroids': (L_COM, g_com),
    'motion-and-total-distance-traveled': (L_MOTION, g_motion),
    'probability-density-functions': (L_PDF, g_pdf),
    'economics-applications-consumer-surplus': (L_SURPLUS, g_surplus),
}
