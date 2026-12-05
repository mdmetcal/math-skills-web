"""Graduate real analysis · Measure & Lebesgue integration."""
import math, itertools
import mpmath
import sympy as sp
from framework import *
from precalc_polynomials import kind_of as _kind_of

TOPIC = 'measure-theory'
R = sp.Rational
oo = sp.oo
nn = sp.Symbol('n', positive=True, integer=True)
tt = sp.Symbol('t', positive=True)
yy = sp.Symbol('y', real=True)


def kind_of(tier, kinds, site):
    return _kind_of(tier, kinds, 'gm-' + str(site))


TF = ['True', 'False']


def pick(r, pool):
    item = r.choice(pool)
    return item(r) if callable(item) else item


def tf_problem(r, tier, typ, pool):
    stmt, truth, why = pick(r, pool)
    q = 'True or false? ' + stmt
    return P(tier, typ, q, CHOICE(TF, 0 if truth else 1), '**%s.** ' % ('True' if truth else 'False') + why)


def proof_problem(r, tier, typ, pool):
    item = pool[kind_of(tier, list(range(len(pool))), 'proof-' + typ)]
    q, show, sol = item(r) if callable(item) else item
    return P(tier, typ, q, SELF(show), sol)


def setstr(S):
    return '\\{%s\\}' % ', '.join(str(v) for v in sorted(S)) if S else '\\varnothing'


def ival(a, b, lc=True, rc=True):
    return '%s%s, %s%s' % ('[' if lc else '(', L(a), L(b), ']' if rc else ')')


def lam(e):
    return '\\lambda\\left(%s\\right)' % e


def frac_s(v):
    return L(sp.nsimplify(v))


# ================================================================== 1. sigma-algebras
def atoms(X, sets):
    out = {}
    for x in X:
        out.setdefault(tuple(x in S for S in sets), set()).add(x)
    return list(out.values())


def rand_subset(r, X):
    while True:
        S = {x for x in X if r.random() < 0.5}
        if 0 < len(S) < len(X):
            return S


SA_TF = [
    ('Every $\\sigma$-algebra on a set $X$ contains both $\\varnothing$ and $X$.', True, 'It contains some set $A$, hence $A^c$, hence $A \\cup A^c = X$, and then $X^c = \\varnothing$.'),
    ('The union of two $\\sigma$-algebras on $X$ is always a $\\sigma$-algebra.', False, 'On $X = \\{1, 2, 3\\}$ take $\\{\\varnothing, \\{1\\}, \\{2, 3\\}, X\\}$ and $\\{\\varnothing, \\{2\\}, \\{1, 3\\}, X\\}$. Their union contains $\\{1\\}$ and $\\{2\\}$ but not $\\{1, 2\\}$.'),
    ('The intersection of any family (even uncountable) of $\\sigma$-algebras on $X$ is a $\\sigma$-algebra.', True, 'Each closure property (complements, countable unions) holds in every member, so it holds in the intersection. This is exactly why the generated $\\sigma$-algebra $\\sigma(\\mathcal{C})$ exists.'),
    ('A $\\sigma$-algebra is closed under countable intersections.', True, 'De Morgan: $\\bigcap A_n = \\left(\\bigcup A_n^c\\right)^c$, and complements and countable unions stay inside.'),
    ('If $A$ is a proper nonempty subset of $X$, then $\\{\\varnothing, A, X\\}$ is a $\\sigma$-algebra.', False, 'It is missing $A^c$, which must be there because $\\sigma$-algebras are closed under complements.'),
    ('The collection of all finite subsets of $\\mathbb{N}$ is a $\\sigma$-algebra on $\\mathbb{N}$.', False, 'It doesn\'t contain $\\mathbb{N}$ (the complement of $\\varnothing$), and the countable union of $\\{1\\}, \\{2\\}, \\dots$ is infinite.'),
    ('Every open subset of $\\mathbb{R}$ belongs to the Borel $\\sigma$-algebra.', True, 'By definition the Borel $\\sigma$-algebra is the smallest $\\sigma$-algebra containing the open sets.'),
    ('An algebra of sets that is closed under countable increasing unions is a $\\sigma$-algebra.', True, 'Given any $A_1, A_2, \\dots$ in it, $B_n = A_1 \\cup \\dots \\cup A_n$ are in the algebra and increase, so $\\bigcup A_n = \\bigcup B_n$ is in it.'),
    ('Every subset of $\\mathbb{R}$ is a Borel set.', False, 'There are only $\\mathfrak{c}$ Borel sets but $2^{\\mathfrak{c}}$ subsets of $\\mathbb{R}$. (Concretely, a Vitali set isn\'t even Lebesgue measurable.)'),
]

SA_PROOFS = [
    ('Let $\\{\\mathcal{A}_i\\}_{i \\in I}$ be any nonempty family of $\\sigma$-algebras on $X$. Prove that $\\bigcap_{i \\in I} \\mathcal{A}_i$ is a $\\sigma$-algebra, and deduce that for every collection $\\mathcal{C}$ of subsets of $X$ there is a smallest $\\sigma$-algebra containing $\\mathcal{C}$.',
     'Let $\\mathcal{A} = \\bigcap_i \\mathcal{A}_i$.\n- $X \\in \\mathcal{A}_i$ for every $i$, so $X \\in \\mathcal{A}$.\n- If $A \\in \\mathcal{A}$ then $A \\in \\mathcal{A}_i$ for every $i$, so $A^c \\in \\mathcal{A}_i$ for every $i$, so $A^c \\in \\mathcal{A}$.\n- If $A_1, A_2, \\dots \\in \\mathcal{A}$ then all $A_n \\in \\mathcal{A}_i$ for each $i$, so $\\bigcup_n A_n \\in \\mathcal{A}_i$ for each $i$, so $\\bigcup_n A_n \\in \\mathcal{A}$.\nHence $\\mathcal{A}$ is a $\\sigma$-algebra.\nFor $\\mathcal{C}$, the family of $\\sigma$-algebras containing $\\mathcal{C}$ is nonempty (it contains $\\mathcal{P}(X)$). Let $\\sigma(\\mathcal{C})$ be its intersection. It is a $\\sigma$-algebra by the first part, it contains $\\mathcal{C}$, and it is contained in every $\\sigma$-algebra containing $\\mathcal{C}$, so it is the smallest one.',
     'Check the three axioms one at a time: each holds in every $\\mathcal{A}_i$, so it holds in the intersection. Then "smallest" comes for free by intersecting everything that contains $\\mathcal{C}$; the power set guarantees the family isn\'t empty.'),
    ('Let $f: X \\to Y$ be any function and $\\mathcal{N}$ a $\\sigma$-algebra on $Y$. Prove that $f^{-1}(\\mathcal{N}) = \\{f^{-1}(B) : B \\in \\mathcal{N}\\}$ is a $\\sigma$-algebra on $X$.',
     'Preimages commute with complements and unions: $f^{-1}(Y \\setminus B) = X \\setminus f^{-1}(B)$ and $f^{-1}\\left(\\bigcup_n B_n\\right) = \\bigcup_n f^{-1}(B_n)$.\n- $X = f^{-1}(Y)$ and $Y \\in \\mathcal{N}$, so $X \\in f^{-1}(\\mathcal{N})$.\n- If $A = f^{-1}(B)$ with $B \\in \\mathcal{N}$, then $A^c = f^{-1}(B^c)$ and $B^c \\in \\mathcal{N}$.\n- If $A_n = f^{-1}(B_n)$ with $B_n \\in \\mathcal{N}$, then $\\bigcup A_n = f^{-1}\\left(\\bigcup B_n\\right)$ and $\\bigcup B_n \\in \\mathcal{N}$.\nSo $f^{-1}(\\mathcal{N})$ is a $\\sigma$-algebra.',
     'Everything rests on the fact that preimages preserve all set operations. (Images don\'t, which is why the "image $\\sigma$-algebra" can fail.)'),
    ('Let $X$ be an uncountable set and let $\\mathcal{A}$ be the collection of subsets $A \\subseteq X$ such that $A$ or $A^c$ is countable. Prove that $\\mathcal{A}$ is a $\\sigma$-algebra.',
     '- $\\varnothing$ is countable, so $\\varnothing \\in \\mathcal{A}$ and $X = \\varnothing^c \\in \\mathcal{A}$.\n- The definition is symmetric in $A$ and $A^c$, so $\\mathcal{A}$ is closed under complements.\n- Let $A_1, A_2, \\dots \\in \\mathcal{A}$ and $A = \\bigcup A_n$. If every $A_n$ is countable, $A$ is a countable union of countable sets, hence countable. Otherwise some $A_m^c$ is countable, and $A^c = \\bigcap A_n^c \\subseteq A_m^c$ is countable. Either way $A \\in \\mathcal{A}$.\nHence $\\mathcal{A}$ is a $\\sigma$-algebra (the countable / co-countable $\\sigma$-algebra).',
     'Complements are automatic. For unions, split into two cases: all pieces countable, or at least one piece co-countable, and then the complement of the union is trapped inside that piece\'s complement.'),
    ('Let $\\mathcal{B}$ be the Borel $\\sigma$-algebra on $\\mathbb{R}$. Prove that $\\mathcal{B} = \\sigma\\left(\\{(a, \\infty) : a \\in \\mathbb{R}\\}\\right)$.',
     'Let $\\mathcal{S} = \\sigma(\\{(a, \\infty)\\})$.\n$\\mathcal{S} \\subseteq \\mathcal{B}$: each $(a, \\infty)$ is open, hence Borel, and $\\mathcal{B}$ is a $\\sigma$-algebra containing the generators.\n$\\mathcal{B} \\subseteq \\mathcal{S}$: it suffices to show every open set is in $\\mathcal{S}$. First, $(-\\infty, b] = (b, \\infty)^c \\in \\mathcal{S}$, so $(a, b] = (a, \\infty) \\cap (-\\infty, b] \\in \\mathcal{S}$, and $(a, b) = \\bigcup_{n} \\left(a, b - \\tfrac1n\\right] \\in \\mathcal{S}$. Every open $U \\subseteq \\mathbb{R}$ is a countable union of open intervals with rational endpoints (for each $x \\in U$ pick rationals $p < x < q$ with $(p, q) \\subseteq U$; there are only countably many such pairs). So $U \\in \\mathcal{S}$. Since $\\mathcal{B}$ is the smallest $\\sigma$-algebra containing the open sets, $\\mathcal{B} \\subseteq \\mathcal{S}$.',
     'Two inclusions. The easy one uses "generators are Borel". The other builds bounded intervals from rays with complements and countable unions, then uses that open sets are countable unions of rational intervals.'),
    ('Let $\\mathcal{A}$ be a $\\sigma$-algebra and $A_1, A_2, \\dots \\in \\mathcal{A}$. Prove that $\\limsup A_n = \\bigcap_{n \\ge 1}\\bigcup_{k \\ge n} A_k$ and $\\liminf A_n = \\bigcup_{n \\ge 1}\\bigcap_{k \\ge n} A_k$ belong to $\\mathcal{A}$, and that $\\liminf A_n \\subseteq \\limsup A_n$.',
     'For each $n$, $\\bigcup_{k \\ge n} A_k \\in \\mathcal{A}$ (countable union), so $\\limsup A_n$, a countable intersection of these, is in $\\mathcal{A}$ (intersections are complements of unions of complements). Similarly $\\bigcap_{k \\ge n} A_k \\in \\mathcal{A}$ and $\\liminf A_n$ is a countable union of them.\nIf $x \\in \\liminf A_n$, there is $N$ with $x \\in A_k$ for all $k \\ge N$. Then for every $n$, $x \\in A_{\\max(n, N)} \\subseteq \\bigcup_{k \\ge n} A_k$, so $x \\in \\limsup A_n$.',
     'Interpret: $\\limsup$ is "in infinitely many $A_k$", $\\liminf$ is "in all but finitely many". Membership in $\\mathcal{A}$ is just two layers of countable operations.'),
]


def g_sigma(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['two', 'part', 'tf'], 'sa1')
        if kind == 'two':
            N = rnd(r, 5, 9)
            X = set(range(1, N + 1))
            A, B = rand_subset(r, X), rand_subset(r, X)
            if A == B:
                return None
            at = atoms(X, [A, B])
            m = len(at)
            names = [('A \\cap B', A & B), ('A \\setminus B', A - B), ('B \\setminus A', B - A), ('X \\setminus (A \\cup B)', X - A - B)]
            q = 'Let $X = \\{1, \\dots, %d\\}$, $A = %s$ and $B = %s$. How many sets are in $\\sigma(\\{A, B\\})$, the $\\sigma$-algebra generated by $A$ and $B$?' % (N, setstr(A), setstr(B))
            lines = '\n'.join('- $%s = %s$' % (nm, setstr(S)) for nm, S in names)
            sol = 'On a finite set, $\\sigma(\\{A, B\\})$ is built from its **atoms**, the nonempty sets among:\n%s\nThe atoms partition $X$, and every set in the $\\sigma$-algebra is a union of atoms (each atom is either in or out). There are $%d$ nonempty atoms, so $2^{%d} = %d$ sets.' % (lines, m, m, 2 ** m)
            assert m == sum(1 for _, S in names if S)
            return P(1, 'sa-atoms', q, NUM(2 ** m), sol)
        if kind == 'part':
            k = rnd(r, 2, 7)
            pts = sorted(r.sample(range(-9, 10), k - 1))
            pieces = ['(-\\infty, %d]' % pts[0]] + ['(%d, %d]' % (pts[i], pts[i + 1]) for i in range(k - 2)] + ['(%d, \\infty)' % pts[-1]]
            q = 'The intervals $%s$ split $\\mathbb{R}$ into %d pieces. How many sets are in the $\\sigma$-algebra they generate?' % ('$, $'.join(pieces), k)
            sol = 'The pieces are disjoint and cover $\\mathbb{R}$, so they form a partition. The generated $\\sigma$-algebra is exactly the collection of all unions of pieces: that collection contains the pieces, is closed under complements (take the other pieces) and under unions, and any $\\sigma$-algebra containing the pieces must contain all their unions. Each of the $%d$ pieces is either in a union or not: $2^{%d} = %d$ sets.' % (k, k, 2 ** k)
            return P(1, 'sa-part', q, NUM(2 ** k), sol)
        return tf_problem(r, 1, 'sa-tf', SA_TF)
    kind = kind_of(tier, ['three', 'size', 'proof'], 'sa2')
    if kind == 'three':
        N = rnd(r, 6, 10)
        X = set(range(1, N + 1))
        A, B, C = rand_subset(r, X), rand_subset(r, X), rand_subset(r, X)
        if len({frozenset(A), frozenset(B), frozenset(C)}) < 3:
            return None
        at = atoms(X, [A, B, C])
        m = len(at)
        q = 'Let $X = \\{1, \\dots, %d\\}$, $A = %s$, $B = %s$ and $C = %s$. How many sets are in $\\sigma(\\{A, B, C\\})$?' % (N, setstr(A), setstr(B), setstr(C))
        sol = 'Sort the points of $X$ by which of $A, B, C$ they belong to. Points with the same membership pattern can never be separated by complements, unions and intersections, and points with different patterns can. So the atoms are the nonempty pattern classes:\n%s\nThat\'s $%d$ atoms, so the $\\sigma$-algebra has $2^{%d} = %d$ sets.' % (
            '\n'.join('- $%s$' % setstr(a) for a in sorted(at, key=min)), m, m, 2 ** m)
        return P(2, 'sa-atoms3', q, NUM(2 ** m), sol)
    if kind == 'size':
        Nn = rnd(r, 3, 300)
        pw = Nn & (Nn - 1) == 0
        q = 'Is there a $\\sigma$-algebra (on some set) with exactly $%d$ elements?' % Nn
        sol = 'A finite $\\sigma$-algebra $\\mathcal{A}$ on $X$ has atoms: for each $x$, let $A_x$ be the intersection of all sets in $\\mathcal{A}$ containing $x$ (a finite intersection, so it\'s in $\\mathcal{A}$). The distinct $A_x$ partition $X$, and every set in $\\mathcal{A}$ is a union of them. So if there are $k$ atoms, $|\\mathcal{A}| = 2^k$. Conversely $\\mathcal{P}(\\{1, \\dots, k\\})$ has exactly $2^k$ elements.\n'
        sol += ('$%d = 2^{%d}$, so **yes**: the power set of a $%d$-element set works.' % (Nn, Nn.bit_length() - 1, Nn.bit_length() - 1)) if pw else ('$%d$ is not a power of $2$, so **no**.' % Nn)
        return P(2, 'sa-size', q, CHOICE(['Yes', 'No'], 0 if pw else 1), sol)
    return proof_problem(r, 2, 'sa-proof', SA_PROOFS)


L_SIGMA = lesson(
    'A $\\sigma$-algebra is the collection of sets you\'re allowed to measure. Measure theory needs it because, on $\\mathbb{R}$, you can\'t consistently assign a length to every subset.',
    [('Definition', 'A collection $\\mathcal{A}$ of subsets of $X$ is a **$\\sigma$-algebra** if\n1. $X \\in \\mathcal{A}$,\n2. $A \\in \\mathcal{A} \\Rightarrow A^c \\in \\mathcal{A}$,\n3. $A_1, A_2, \\dots \\in \\mathcal{A} \\Rightarrow \\bigcup_n A_n \\in \\mathcal{A}$.\nConsequences: $\\varnothing \\in \\mathcal{A}$, countable intersections (De Morgan), differences $A \\setminus B = A \\cap B^c$, and $\\limsup A_n$, $\\liminf A_n$ all stay inside.\nExamples: $\\{\\varnothing, X\\}$, $\\mathcal{P}(X)$, the countable/co-countable sets, the Borel sets $\\mathcal{B}(\\mathbb{R})$, the Lebesgue measurable sets.'),
     ('Generated sigma-algebras', 'Any intersection of $\\sigma$-algebras is a $\\sigma$-algebra. So for any collection $\\mathcal{C}$ there is a smallest $\\sigma$-algebra containing it: $$\\sigma(\\mathcal{C}) = \\bigcap\\{\\mathcal{A} : \\mathcal{A} \\text{ a } \\sigma\\text{-algebra}, \\ \\mathcal{C} \\subseteq \\mathcal{A}\\}$$ The Borel $\\sigma$-algebra is $\\sigma(\\text{open sets})$; it is also generated by the rays $(a, \\infty)$, or by intervals with rational endpoints. Unions of $\\sigma$-algebras are usually **not** $\\sigma$-algebras.'),
     ('Worked example: atoms', 'On $X = \\{1, \\dots, 6\\}$ let $A = \\{1, 2, 3\\}$ and $B = \\{3, 4\\}$. The atoms are $A \\cap B = \\{3\\}$, $A \\setminus B = \\{1, 2\\}$, $B \\setminus A = \\{4\\}$, $(A \\cup B)^c = \\{5, 6\\}$. Every set in $\\sigma(\\{A, B\\})$ is a union of atoms, so it has $2^4 = 16$ sets. In general a finite $\\sigma$-algebra with $k$ atoms has exactly $2^k$ elements, so no $\\sigma$-algebra has 6 or 10 elements.')],
    ['Forgetting that complements are required: $\\{\\varnothing, A, X\\}$ is not a $\\sigma$-algebra.', 'Assuming the union of two $\\sigma$-algebras is one.', 'Confusing an algebra (finite unions) with a $\\sigma$-algebra (countable unions).'],
    'Contains $X$; closed under complements and countable unions.\nIntersections of $\\sigma$-algebras are $\\sigma$-algebras, so $\\sigma(\\mathcal{C})$ exists.\nFinite case: $k$ atoms give $2^k$ sets.\nBorel sets: generated by open sets, or by rays.')


# ================================================================== 2. outer measure and Caratheodory
OM_TF = [
    ('Lebesgue outer measure $\\lambda^*$ is countably additive on all subsets of $\\mathbb{R}$.', False, 'If it were, a Vitali set $V$ and its rational translates $V + q$, $q \\in \\mathbb{Q} \\cap [-1, 1]$, would give $\\lambda^*([0, 1]) \\le \\sum \\lambda^*(V) \\le 3$ with all terms equal, forcing either $0$ or $\\infty$. Countable additivity only holds on the measurable sets.'),
    ('If $A \\subseteq B \\subseteq \\mathbb{R}$, then $\\lambda^*(A) \\le \\lambda^*(B)$.', True, 'Every countable cover of $B$ by intervals also covers $A$, so the infimum for $A$ is over a bigger family of covers.'),
    ('$\\lambda^*(A \\cup B) \\le \\lambda^*(A) + \\lambda^*(B)$ for all $A, B \\subseteq \\mathbb{R}$.', True, 'Combine a cover of $A$ and a cover of $B$ into one cover of $A \\cup B$. That\'s subadditivity, which holds for every set.'),
    ('Every subset of $\\mathbb{R}$ with outer measure $0$ is Lebesgue measurable.', True, 'If $\\lambda^*(Z) = 0$, then for any test set $E$: $\\lambda^*(E \\cap Z) \\le \\lambda^*(Z) = 0$ and $\\lambda^*(E \\setminus Z) \\le \\lambda^*(E)$, so the Carathéodory inequality $\\lambda^*(E \\cap Z) + \\lambda^*(E \\setminus Z) \\le \\lambda^*(E)$ holds.'),
    ('$\\lambda^*(A + c) = \\lambda^*(A)$ for every $A \\subseteq \\mathbb{R}$ and $c \\in \\mathbb{R}$.', True, 'Translating a cover by intervals gives a cover of $A + c$ with the same total length, and vice versa.'),
    ('If $\\lambda^*(A) = 0$, then $A$ is countable.', False, 'The Cantor set is uncountable and has measure $0$.'),
    ('To check that $A$ is Carathéodory measurable it is enough to verify $\\lambda^*(E \\cap A) + \\lambda^*(E \\setminus A) \\le \\lambda^*(E)$ for test sets $E$ with $\\lambda^*(E) < \\infty$.', True, 'The reverse inequality always holds by subadditivity, and if $\\lambda^*(E) = \\infty$ the inequality is automatic.'),
    ('Every uncountable subset of $\\mathbb{R}$ has positive outer measure.', False, 'The Cantor set is uncountable but is covered by $2^n$ intervals of total length $(2/3)^n \\to 0$.'),
]


def outer_rules(r):
    N = rnd(r, 3, 5)
    X = list(range(1, N + 1))
    kind = r.choice(['one', 'cap', 'touch', 'blocks', 'weights'])
    if kind == 'one':
        f = lambda E: 0 if not E else 1
        desc = '$\\mu^*(E) = 1$ for every nonempty $E$ (and $\\mu^*(\\varnothing) = 0$)'
        why = 'Take any nonempty proper $A$ and test with $E = X$: $\\mu^*(X \\cap A) + \\mu^*(X \\setminus A) = 1 + 1 = 2 > 1 = \\mu^*(X)$. So only $\\varnothing$ and $X$ pass.'
    elif kind == 'cap':
        c = rnd(r, 1, N - 1)
        f = lambda E, c=c: min(len(E), c)
        desc = '$\\mu^*(E) = \\min(|E|, %d)$' % c
        why = 'For a nonempty proper $A$, pick a test set $E$ with $|E| = %d$ containing at least one point of $A$ and one of $A^c$ (possible since $2 \\le %d \\le %d$). Then $\\mu^*(E) = %d$. Both pieces $E \\cap A$ and $E \\setminus A$ are nonempty, so each has at most $%d$ points and is charged its full size; together they are charged $%d > %d$. Only $\\varnothing$ and $X$ pass.' % (c + 1, c + 1, N, c, c, c + 1, c)
    elif kind == 'touch':
        S = set(r.sample(X, rnd(r, 1, N - 1)))
        f = lambda E, S=S: len(set(E) & S) + (1 if set(E) - S else 0)
        desc = '$\\mu^*(E) = |E \\cap S| + c(E)$, where $S = %s$ and $c(E) = 1$ if $E$ has a point outside $S$, $0$ otherwise' % setstr(S)
        why = 'The points of $S$ are charged one each, which splits perfectly. The flat charge of $1$ for touching $X \\setminus S = %s$ can\'t be split: if $A$ cuts $X \\setminus S$ into two nonempty parts, then testing with $E = X \\setminus S$ gives $1 + 1 > 1$. So $A$ is measurable exactly when it contains all of $X \\setminus S$ or none of it, and it can contain any part of $S$: $2 \\cdot 2^{%d}$ sets.' % (setstr(set(X) - S), len(S))
    elif kind == 'blocks':
        k = rnd(r, 2, N)
        labels = list(range(k)) + [r.randrange(k) for _ in range(N - k)]
        r.shuffle(labels)
        blocks = [set(x for x, l in zip(X, labels) if l == b) for b in range(k)]
        f = lambda E, blocks=blocks: sum(1 for B in blocks if B & set(E))
        desc = '$\\mu^*(E) =$ the number of the blocks %s that $E$ meets' % ', '.join('$%s$' % setstr(B) for B in blocks)
        why = 'Each block is charged $1$ as soon as $E$ touches it. If $A$ splits a block, testing with $E$ = that block gives $1 + 1 > 1$. If $A$ is a union of blocks, every $E$ splits cleanly by blocks and the equation holds. So the measurable sets are the unions of the $%d$ blocks: $2^{%d}$ sets.' % (k, k)
    else:
        w = {x: rnd(r, 1, 5) for x in X}
        f = lambda E, w=w: sum(w[x] for x in E)
        desc = '$\\mu^*(E) = \\sum_{x \\in E} w(x)$ with weights %s' % ', '.join('$w(%d) = %d$' % (x, w[x]) for x in X)
        why = 'This $\\mu^*$ is additive on all disjoint sets, so every $A$ satisfies $\\mu^*(E \\cap A) + \\mu^*(E \\setminus A) = \\mu^*(E)$. All $2^{%d}$ subsets are measurable.' % N
    subsets = [frozenset(c) for k_ in range(N + 1) for c in itertools.combinations(X, k_)]
    val = {S: f(S) for S in subsets}
    assert val[frozenset()] == 0
    for A in subsets:
        for B in subsets:
            if A <= B:
                assert val[A] <= val[B]
            assert val[A | B] <= val[A] + val[B]
    Xs = frozenset(X)
    meas = [A for A in subsets if all(val[E & A] + val[E - A] == val[E] for E in subsets)]
    return N, desc, len(meas), why


def g_outer(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['null', 'cover', 'tf'], 'om1')
        if kind == 'null':
            a, b = sorted(r.sample(range(-6, 9), 2))
            c, d = sorted(r.sample(range(-6, 9), 2))
            form = r.choice(['q', 'irr', 'mix'])
            if form == 'q':
                q = 'Find $\\lambda^*(\\mathbb{Q} \\cap [%d, %d])$.' % (a, b)
                v = 0
                sol = '$\\mathbb{Q} \\cap [%d, %d]$ is countable: list it as $q_1, q_2, \\dots$. Given $\\varepsilon > 0$ cover $q_n$ by an interval of length $\\varepsilon / 2^n$. The total length is $\\varepsilon$, so $\\lambda^*(\\mathbb{Q} \\cap [%d, %d]) \\le \\varepsilon$ for every $\\varepsilon$, hence it is $0$.' % (a, b, a, b)
            elif form == 'irr':
                q = 'Find $\\lambda^*([%d, %d] \\setminus \\mathbb{Q})$.' % (a, b)
                v = b - a
                sol = 'Write $[%d, %d] = ([%d, %d] \\setminus \\mathbb{Q}) \\cup (\\mathbb{Q} \\cap [%d, %d])$. The rational part has outer measure $0$, so by subadditivity $%d \\le \\lambda^*([%d, %d] \\setminus \\mathbb{Q}) + 0$, and by monotonicity $\\lambda^*([%d, %d] \\setminus \\mathbb{Q}) \\le %d$. So it equals $%d$.' % (a, b, a, b, a, b, b - a, a, b, a, b, b - a, b - a)
            else:
                U = sp.Union(sp.Interval(a, b), sp.Interval(c, d))
                v = U.measure
                q = 'Find $\\lambda^*\\big(([%d, %d] \\cup [%d, %d]) \\cup (\\mathbb{Q} \\cap [-20, 20])\\big)$.' % (a, b, c, d)
                sol = 'Adding a countable set changes nothing: by subadditivity and monotonicity, $\\lambda^*(E \\cup Z) = \\lambda^*(E)$ when $\\lambda^*(Z) = 0$. And $[%d, %d] \\cup [%d, %d] = %s$, which has length $%s$.' % (a, b, c, d, L(U).replace('\\cup', '\\cup'), L(v))
            return P(1, 'om-null', q, NUM(v), sol)
        if kind == 'cover':
            eps = R(1, r.choice([2, 4, 5, 10, 100]))
            form = r.choice(['geo', 'tel'])
            k = sp.Symbol('k', positive=True, integer=True)
            if form == 'geo':
                base = r.choice([2, 3, 4, 5, 10])
                tot = sp.summation(eps / sp.Integer(base) ** k, (k, 1, oo))
                lt = '\\frac{1}{%d \\cdot %d^{n}}' % (1 / eps, base)
                how = 'a geometric series: $%s \\sum_{n \\ge 1} %d^{-n} = %s \\cdot \\frac{1}{%d} = %s$' % (L(eps), base, L(eps), base - 1, L(tot))
            else:
                tot = sp.summation(eps / (k * (k + 1)), (k, 1, oo))
                lt = '\\frac{1}{%d\\,n(n + 1)}' % (1 / eps)
                how = 'a telescoping series: $\\frac{1}{n(n + 1)} = \\frac1n - \\frac{1}{n + 1}$, so the sum is $%s \\cdot 1 = %s$' % (L(eps), L(tot))
            q = 'List the rationals in $[0, 1]$ as $q_1, q_2, q_3, \\dots$ and cover $q_n$ by an open interval of length $%s$. What is the total length of the cover?' % lt
            sol = 'Add up the lengths: $\\sum_{n \\ge 1} %s$ is %s. Since this can be made as small as we like by shrinking the constant in front, $\\lambda^*(\\mathbb{Q} \\cap [0, 1]) = 0$. (The intervals overlap and stick out of $[0, 1]$; outer measure only needs an upper bound.)' % (lt, how)
            return P(1, 'om-cover', q, NUM(tot), sol)
        return tf_problem(r, 1, 'om-tf', OM_TF)
    kind = kind_of(tier, ['cara', 'cara', 'proof'], 'om2')
    if kind == 'cara':
        N, desc, cnt, why = outer_rules(r)
        q = 'On $X = \\{1, \\dots, %d\\}$ define %s. This is an outer measure. How many subsets of $X$ are Carathéodory measurable, meaning $\\mu^*(E) = \\mu^*(E \\cap A) + \\mu^*(E \\setminus A)$ for **every** $E \\subseteq X$?' % (N, desc)
        sol = 'Measurability of $A$ means $A$ splits every test set additively. ' + why + ' Total: $%d$.' % cnt
        return P(2, 'om-cara', q, NUM(cnt), sol)
    return proof_problem(r, 2, 'om-proof', OM_PROOFS)


OM_PROOFS = [
    ('Prove that Lebesgue outer measure is countably subadditive: $\\lambda^*\\left(\\bigcup_n A_n\\right) \\le \\sum_n \\lambda^*(A_n)$ for any $A_1, A_2, \\dots \\subseteq \\mathbb{R}$.',
     'If some $\\lambda^*(A_n) = \\infty$ there is nothing to prove. Otherwise fix $\\varepsilon > 0$. For each $n$ choose open intervals $I_{n,k}$, $k \\ge 1$, covering $A_n$ with $\\sum_k \\ell(I_{n,k}) < \\lambda^*(A_n) + \\varepsilon 2^{-n}$. The countable family $\\{I_{n,k}\\}_{n,k}$ covers $\\bigcup_n A_n$, so $$\\lambda^*\\left(\\bigcup_n A_n\\right) \\le \\sum_{n,k} \\ell(I_{n,k}) < \\sum_n \\left(\\lambda^*(A_n) + \\varepsilon 2^{-n}\\right) = \\sum_n \\lambda^*(A_n) + \\varepsilon.$$ Since $\\varepsilon$ was arbitrary, the inequality follows. (Rearranging the double sum is fine because the terms are nonnegative.)',
     'The $\\varepsilon/2^n$ trick: give the $n$th set an error budget of $\\varepsilon/2^n$ so the total error is $\\varepsilon$. Then a countable union of countable covers is a countable cover.'),
    ('Let $\\mu^*$ be an outer measure on $X$ and $Z \\subseteq X$ with $\\mu^*(Z) = 0$. Prove that $Z$ is Carathéodory measurable, and that every subset of $Z$ is too.',
     'Let $E \\subseteq X$. By monotonicity $\\mu^*(E \\cap Z) \\le \\mu^*(Z) = 0$ and $\\mu^*(E \\setminus Z) \\le \\mu^*(E)$. So $\\mu^*(E \\cap Z) + \\mu^*(E \\setminus Z) \\le \\mu^*(E)$. The reverse inequality holds by subadditivity since $E = (E \\cap Z) \\cup (E \\setminus Z)$. Hence $Z$ is measurable.\nIf $W \\subseteq Z$ then $\\mu^*(W) \\le \\mu^*(Z) = 0$, so $W$ is measurable by the same argument. In particular the measure obtained from Carathéodory\'s construction is complete.',
     'Only one inequality ever needs proof (the other is subadditivity), and null sets make it trivial.'),
    ('Prove that $\\lambda^*([a, b]) = b - a$ for $a < b$.',
     '$\\le$: for $\\varepsilon > 0$, the single interval $(a - \\varepsilon, b + \\varepsilon)$ covers $[a, b]$, so $\\lambda^*([a, b]) \\le b - a + 2\\varepsilon$.\n$\\ge$: let $\\{I_k\\}$ be open intervals covering $[a, b]$. By Heine–Borel finitely many, say $I_1, \\dots, I_m$, already cover. Choose $J_1 \\ni a$ among them, $J_1 = (c_1, d_1)$. If $d_1 \\le b$, then $d_1 \\in [a, b]$ is covered by some $J_2 = (c_2, d_2)$ with $c_2 < d_1 < d_2$. Continue; since there are finitely many intervals the process stops with some $d_j > b$. Since $c_{i+1} < d_i$ for each $i$, the intervals $J_1, \\dots, J_j$ overlap in a chain, so $$\\sum_k \\ell(I_k) \\ge \\sum_{i=1}^{j}(d_i - c_i) = (d_j - c_1) + \\sum_{i=1}^{j-1}(d_i - c_{i+1}) \\ge d_j - c_1 > b - a,$$ because $c_1 < a$ and $d_j > b$. Taking the infimum over covers, $\\lambda^*([a, b]) \\ge b - a$.',
     'The upper bound is one interval. The lower bound is where compactness does the work: reduce to finitely many intervals and chain them from $a$ to past $b$; overlapping intervals have total length at least the span.'),
    ('Let $\\mu^*$ be an outer measure on $X$. Prove that if $A$ and $B$ are Carathéodory measurable, then so are $A^c$ and $A \\cup B$.',
     'Complement: the condition $\\mu^*(E) = \\mu^*(E \\cap A) + \\mu^*(E \\cap A^c)$ is symmetric in $A$ and $A^c$.\nUnion: let $E \\subseteq X$. Using measurability of $A$ on $E$, then of $B$ on $E \\cap A^c$: $$\\mu^*(E) = \\mu^*(E \\cap A) + \\mu^*(E \\cap A^c \\cap B) + \\mu^*(E \\cap A^c \\cap B^c).$$ Now $E \\cap (A \\cup B) = (E \\cap A) \\cup (E \\cap A^c \\cap B)$, so by subadditivity the first two terms are $\\ge \\mu^*(E \\cap (A \\cup B))$, and the last term is $\\mu^*(E \\cap (A \\cup B)^c)$. Thus $\\mu^*(E) \\ge \\mu^*(E \\cap (A \\cup B)) + \\mu^*(E \\cap (A \\cup B)^c)$, and the reverse holds by subadditivity.',
     'Split $E$ twice (first by $A$, then the leftover by $B$) and regroup. This is the first step in showing the measurable sets form a $\\sigma$-algebra.'),
]


L_OUTER = lesson(
    'You can\'t define length on every subset of $\\mathbb{R}$ and keep it countably additive. Carathéodory\'s idea: define a crude "outer" size for every set, then keep only the sets that split everything cleanly.',
    [('Outer measure', 'Lebesgue outer measure: $$\\lambda^*(A) = \\inf\\left\\{\\sum_{k} \\ell(I_k) : A \\subseteq \\bigcup_k I_k, \\ I_k \\text{ open intervals}\\right\\}$$ It is defined for **every** $A \\subseteq \\mathbb{R}$ and satisfies $\\lambda^*(\\varnothing) = 0$, monotonicity, and countable subadditivity. It is translation invariant and $\\lambda^*([a, b]) = b - a$.\nAny countable set has $\\lambda^*(A) = 0$: cover the $n$th point by an interval of length $\\varepsilon/2^n$.'),
     ('Carathéodory\'s criterion', 'A set $A$ is **measurable** if it splits every test set additively: $$\\mu^*(E) = \\mu^*(E \\cap A) + \\mu^*(E \\setminus A) \\quad \\text{for all } E \\subseteq X.$$ ($\\le$ is automatic by subadditivity, so you only check $\\ge$.)\n**Theorem.** The measurable sets form a $\\sigma$-algebra, and $\\mu^*$ restricted to them is a complete measure. Null sets are always measurable.'),
     ('Worked example', 'On $X = \\{1, 2, 3\\}$ let $\\mu^*(E) = 1$ for every nonempty $E$. Is $A = \\{1\\}$ measurable? Test $E = X$: $\\mu^*(\\{1\\}) + \\mu^*(\\{2, 3\\}) = 2 \\ne 1$. No. Only $\\varnothing$ and $X$ are measurable here, so the resulting measure space is tiny. With $\\mu^*(E) = |E|$ instead, every set passes.')],
    ['Thinking outer measure is additive on all sets. It\'s only subadditive in general.', 'Checking the Carathéodory condition for a few test sets only; it has to hold for all of them.', 'Believing measure zero means countable (the Cantor set says otherwise).'],
    '$\\lambda^*$: inf of total lengths of interval covers.\nMonotone, countably subadditive, defined on all sets.\nMeasurable: $\\mu^*(E) = \\mu^*(E \\cap A) + \\mu^*(E \\setminus A)$ for all $E$.\nCarathéodory: measurable sets form a $\\sigma$-algebra, complete measure.')


# ================================================================== 3. Lebesgue measure
LM_PROOFS = [
    ('Prove that there is a subset of $[0, 1]$ that is not Lebesgue measurable (Vitali).',
     'Call $x \\sim y$ if $x - y \\in \\mathbb{Q}$; this is an equivalence relation on $[0, 1]$. By the axiom of choice pick one point from each class to form $V$. Let $q_1, q_2, \\dots$ enumerate $\\mathbb{Q} \\cap [-1, 1]$ and $V_n = V + q_n$.\n- The $V_n$ are disjoint: if $v + q_n = w + q_m$ with $v, w \\in V$, then $v \\sim w$, so $v = w$ and $q_n = q_m$.\n- $[0, 1] \\subseteq \\bigcup V_n \\subseteq [-1, 2]$: for $x \\in [0, 1]$ let $v \\in V$ be its representative; then $x - v \\in \\mathbb{Q} \\cap [-1, 1]$.\nIf $V$ were measurable, each $V_n$ would be measurable with $\\lambda(V_n) = \\lambda(V)$ by translation invariance, and countable additivity would give $1 \\le \\sum_n \\lambda(V) \\le 3$. If $\\lambda(V) = 0$ the sum is $0$; if $\\lambda(V) > 0$ it is $\\infty$. Contradiction either way.',
     'Build a set whose countably many rational translates tile something between $[0, 1]$ and $[-1, 2]$. Translation invariance forces all translates to have the same measure, and no single number works.'),
    ('Prove that every countable subset of $\\mathbb{R}$ is Lebesgue measurable with measure $0$.',
     'Let $A = \\{a_1, a_2, \\dots\\}$ and $\\varepsilon > 0$. The intervals $I_n = (a_n - \\varepsilon 2^{-n-1}, a_n + \\varepsilon 2^{-n-1})$ cover $A$ and have total length $\\sum_n \\varepsilon 2^{-n} = \\varepsilon$. So $\\lambda^*(A) \\le \\varepsilon$ for all $\\varepsilon > 0$, hence $\\lambda^*(A) = 0$. Sets of outer measure zero satisfy the Carathéodory criterion (for any $E$, $\\lambda^*(E \\cap A) + \\lambda^*(E \\setminus A) \\le 0 + \\lambda^*(E)$), so $A$ is measurable with $\\lambda(A) = 0$. (Alternatively: singletons are closed, hence Borel, and $\\lambda(\\{a\\}) = 0$; then use countable additivity.)',
     'Give the $n$th point an interval of length $\\varepsilon/2^n$.'),
    ('Let $E \\subseteq \\mathbb{R}$ be Lebesgue measurable with $\\lambda(E) < \\infty$. Prove that for every $\\varepsilon > 0$ there is an open set $U \\supseteq E$ with $\\lambda(U \\setminus E) < \\varepsilon$.',
     'Since $\\lambda(E) = \\lambda^*(E)$ is an infimum over covers by open intervals, there are open intervals $I_k$ with $E \\subseteq \\bigcup_k I_k$ and $\\sum_k \\ell(I_k) < \\lambda(E) + \\varepsilon$. Let $U = \\bigcup_k I_k$, which is open. Then $\\lambda(U) \\le \\sum_k \\ell(I_k) < \\lambda(E) + \\varepsilon$. Since $E \\subseteq U$ and $\\lambda(E) < \\infty$, $\\lambda(U \\setminus E) = \\lambda(U) - \\lambda(E) < \\varepsilon$.',
     'Outer regularity is basically the definition of $\\lambda^*$: a near-optimal interval cover is an open set. Finiteness of $\\lambda(E)$ is what lets you subtract.'),
    ('Let $C$ be the middle-thirds Cantor set. Prove that $\\lambda(C) = 0$ and that $C$ is uncountable.',
     '$C = \\bigcap_n C_n$, where $C_n$ is a union of $2^n$ closed intervals of length $3^{-n}$; so $C$ is closed, hence measurable, and $\\lambda(C) \\le \\lambda(C_n) = (2/3)^n \\to 0$.\nUncountable: every $x \\in C$ has a ternary expansion $x = \\sum_{k \\ge 1} d_k 3^{-k}$ with all $d_k \\in \\{0, 2\\}$, and conversely every such sum lies in $C$. The map $(d_k) \\mapsto x$ is injective on these sequences (two different digit sequences using only $0$ and $2$ give different numbers: at the first difference the gap is at least $2 \\cdot 3^{-k} - \\sum_{j > k} 2 \\cdot 3^{-j} = 3^{-k} > 0$). So $C$ is in bijection with $\\{0, 2\\}^{\\mathbb{N}}$, which is uncountable by Cantor\'s diagonal argument.',
     'Measure: the stage-$n$ set has length $(2/3)^n$. Size: points of $C$ are exactly the ternary expansions with digits $0$ and $2$, which are as many as infinite binary sequences.'),
]


def g_lebesgue(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['set', 'cantor', 'scale'], 'lm1')
        if kind == 'set':
            ivs = []
            for _ in range(r.choice([2, 3])):
                a = R(rnd(r, -10, 8), r.choice([1, 2]))
                b = a + R(rnd(r, 1, 8), r.choice([1, 2]))
                ivs.append((a, b))
            U = sp.Union(*[sp.Interval(a, b) for a, b in ivs])
            v = U.measure
            extra = r.choice(['', ' \\setminus \\mathbb{Q}', ' \\cup \\mathbb{Z}'])
            tex = ' \\cup '.join('[%s, %s]' % (L(a), L(b)) for a, b in ivs)
            q = 'Find the Lebesgue measure of $E = \\left(%s\\right)%s$.' % (tex, extra)
            sol = 'First merge overlapping intervals: $%s = %s$, total length $%s$.' % (tex, L(U), L(v))
            if extra:
                sol += ' %s is countable, so it has measure $0$ and %s it doesn\'t change the measure.' % ('$\\mathbb{Q}$' if 'Q' in extra else '$\\mathbb{Z}$', 'removing' if 'Q' in extra else 'adding')
            sol += ' $\\lambda(E) = %s$.' % L(v)
            return P(1, 'lm-set', q, NUM(v), sol)
        if kind == 'cantor':
            if r.random() < 0.6:
                k = rnd(r, 3, 9)
                j = sp.Symbol('j', positive=True, integer=True)
                removed = sp.summation(sp.Integer(2) ** (j - 1) / sp.Integer(k) ** j, (j, 1, oo))
                left = 1 - removed
                assert sp.simplify(left - (1 - R(1, k - 2))) == 0
                q = 'Start with $[0, 1]$. At step $n = 1, 2, 3, \\dots$, remove an open interval of length $%s$ from the middle of each of the $2^{n-1}$ closed intervals that remain. What is the Lebesgue measure of the set that is left after all steps?' % ('\\frac{1}{%d^{n}}' % k)
                sol = 'At step $n$ you remove $2^{n-1}$ intervals of length $%d^{-n}$, so the total removed is $$\\sum_{n \\ge 1} \\frac{2^{n-1}}{%d^{n}} = \\frac{1}{%d}\\sum_{n \\ge 0}\\left(\\frac{2}{%d}\\right)^{n} = \\frac{1}{%d} \\cdot \\frac{%d}{%d} = %s$$ The removed pieces are disjoint, so by countable additivity the leftover set has measure $1 - %s = %s$.%s' % (
                    k, k, k, k, k, k, k - 2, L(removed), L(removed), L(left), ' (With lengths $3^{-n}$ you\'d get the usual Cantor set, of measure $0$. Here you get a "fat" Cantor set: closed, nowhere dense, yet of positive measure.)' if k > 3 else ' That\'s the middle-thirds Cantor set.')
                return P(1, 'lm-cantor', q, NUM(left), sol)
            beta = R(1, rnd(r, 2, 6)) if r.random() < 0.5 else R(rnd(r, 1, 3), rnd(r, 4, 7))
            Nst = rnd(r, 2, 6)
            v = (1 - beta) ** Nst
            q = 'Start with $[0, 1]$. At each step, from every remaining closed interval remove the open middle part whose length is $%s$ of that interval. What is the measure of what remains after $%d$ steps?' % (L(beta), Nst)
            sol = 'Each step keeps the fraction $1 - %s = %s$ of the current total length, whatever the pieces look like. After $%d$ steps: $\\left(%s\\right)^{%d} = %s$. (Letting the number of steps go to infinity, the limiting set has measure $\\lim (%s)^n = 0$, by continuity from above.)' % (
                L(beta), L(1 - beta), Nst, L(1 - beta), Nst, L(v), L(1 - beta))
            return P(1, 'lm-cantor', q, NUM(v), sol)
        m = R(rnd(r, 1, 12), r.choice([1, 2, 3]))
        c = r.choice([2, 3, -2, R(1, 2), -3, 4, R(-1, 3)])
        d = rnd(r, -5, 5)
        form = r.choice(['aff', 'aff', 'sq'])
        if form == 'aff':
            v = abs(c) * m
            q = 'A Lebesgue measurable set $E$ has $\\lambda(E) = %s$. Find $\\lambda(\\{%sx %s : x \\in E\\})$.' % (L(m), L(c) if c not in (1, -1) else ('-' if c == -1 else ''), ('+ %d' % d) if d >= 0 else ('- %d' % -d))
            sol = 'Lebesgue measure is translation invariant and scales by $|c|$ under $x \\mapsto cx$ (an interval of length $\\ell$ maps to one of length $|c|\\ell$, and this passes to covers and then to all measurable sets). So $\\lambda(cE + d) = |c|\\lambda(E) = %s \\cdot %s = %s$.' % (L(abs(c)), L(m), L(v))
            return P(1, 'lm-scale', q, NUM(v), sol)
        a, b = sorted(r.sample(range(0, 6), 2))
        v = b ** 2 - a ** 2
        q = 'Find $\\lambda(\\{x^2 : x \\in [%d, %d]\\})$.' % (a, b)
        sol = 'On $[%d, %d]$ the map $x \\mapsto x^2$ is increasing and continuous, so the image is the interval $[%d, %d]$, of length $%d$. (Nonlinear maps don\'t just scale measure; here the image is longer than the original interval of length $%d$.)' % (a, b, a ** 2, b ** 2, v, b - a)
        return P(1, 'lm-scale', q, NUM(v), sol)
    kind = kind_of(tier, ['digits', 'limit', 'proof'], 'lm2')
    if kind == 'digits':
        base = r.choice([3, 4, 5, 10])
        dgt = rnd(r, 0, base - 1)
        Nd = rnd(r, 2, 6)
        form = r.choice(['avoid', 'hit', 'never'])
        p_ = R(base - 1, base)
        if form == 'avoid':
            v = p_ ** Nd
            q = 'Find the Lebesgue measure of the set of $x \\in [0, 1)$ whose first $%d$ digits in base $%d$ are all different from $%d$.' % (Nd, base, dgt)
            sol = 'The condition on the first digit leaves $%d$ of the $%d$ subintervals of length $\\frac{1}{%d}$, a fraction $%s$. Each further digit keeps the fraction $%s$ of what\'s left (the same picture repeats inside every subinterval). After $%d$ digits: $\\left(%s\\right)^{%d} = %s$.' % (base - 1, base, base, L(p_), L(p_), Nd, L(p_), Nd, L(v))
        elif form == 'hit':
            v = 1 - p_ ** Nd
            q = 'Find the Lebesgue measure of the set of $x \\in [0, 1)$ that have at least one digit equal to $%d$ among their first $%d$ digits in base $%d$.' % (dgt, Nd, base)
            sol = 'Complement: the set where the first $%d$ digits all avoid $%d$ has measure $\\left(%s\\right)^{%d}$ (each digit keeps $%d$ of $%d$ equal subintervals). So the answer is $1 - \\left(%s\\right)^{%d} = %s$.' % (Nd, dgt, L(p_), Nd, base - 1, base, L(p_), Nd, L(v))
        else:
            v = sp.Integer(0)
            q = 'Find the Lebesgue measure of the set of $x \\in [0, 1)$ whose base-$%d$ expansion never uses the digit $%d$.' % (base, dgt)
            sol = 'Let $A_n$ be the set where the first $n$ digits avoid $%d$; $\\lambda(A_n) = \\left(%s\\right)^{n}$. Our set is $\\bigcap_n A_n$, a decreasing intersection of sets of finite measure, so by continuity from above its measure is $\\lim_n \\left(%s\\right)^n = 0$. (For base $3$ and digit $1$ this is essentially the Cantor set.)' % (dgt, L(p_), L(p_))
        return P(2, 'lm-digits', q, NUM(v), sol)
    if kind == 'limit':
        a, b = sorted(r.sample(range(-5, 8), 2))
        c = rnd(r, 1, 4)
        form = r.choice(['down', 'up', 'ray', 'bc'])
        if form == 'down':
            v = b - a
            q = 'Find $\\lambda\\left(\\bigcap_{n \\ge 1} \\left(%d - \\frac{%d}{n}, %d + \\frac{%d}{n}\\right)\\right)$.' % (a, c, b, c)
            sol = 'The sets decrease and the first has finite measure $%d$, so continuity from above applies: $\\lambda\\left(\\bigcap E_n\\right) = \\lim \\lambda(E_n) = \\lim\\left(%d + \\frac{%d}{n}\\right) = %d$. (The intersection is $[%d, %d]$.)' % (b - a + 2 * c, b - a, 2 * c, b - a, a, b)
        elif form == 'up':
            if b - a < 2:
                return None
            v = b - a
            q = 'Find $\\lambda\\left(\\bigcup_{n \\ge 1} \\left[%d + \\frac{1}{n}, %d - \\frac{1}{n}\\right]\\right)$ (empty intervals count as $\\varnothing$).' % (a, b)
            sol = 'The sets increase, so by continuity from below $\\lambda\\left(\\bigcup E_n\\right) = \\lim \\lambda(E_n) = \\lim \\left(%d - \\frac{2}{n}\\right) = %d$. (The union is $(%d, %d)$.)' % (b - a, b - a, a, b)
        elif form == 'ray':
            v = sp.Integer(0)
            q = 'Let $E_n = [%dn, \\infty)$. Find $\\lambda\\left(\\bigcap_{n \\ge 1} E_n\\right)$.' % c
            sol = 'The intersection is empty: no real number is $\\ge %dn$ for every $n$. So the answer is $0$, even though $\\lambda(E_n) = \\infty$ for every $n$. Continuity from above needs some $E_n$ of **finite** measure, and this example shows why.' % c
        else:
            p = rnd(r, 2, 4)
            v = sp.Integer(0)
            q = 'Let $E_n = \\left[%d, %s\\frac{1}{n^{%d}}\\right]$. Find $\\lambda(\\limsup_n E_n)$, the measure of the set of points lying in infinitely many $E_n$.' % (a, '' if a == 0 else '%d + ' % a, p)
            sol = '$\\sum_n \\lambda(E_n) = \\sum_n n^{-%d} < \\infty$, so by the Borel–Cantelli lemma $\\lambda(\\limsup E_n) = 0$. (Directly: $\\limsup E_n = \\{%d\\}$.) Proof of Borel–Cantelli: $\\limsup E_n \\subseteq \\bigcup_{k \\ge n} E_k$ for every $n$, whose measure is at most the tail $\\sum_{k \\ge n} \\lambda(E_k) \\to 0$.' % (p, a)
        return P(2, 'lm-limit', q, NUM(v), sol)
    return proof_problem(r, 2, 'lm-proof', LM_PROOFS)


L_LEB = lesson(
    'Lebesgue measure $\\lambda$ is what you get by restricting $\\lambda^*$ to the Carathéodory measurable sets. It agrees with length on intervals, handles countable operations, and ignores sets that are "too thin to matter".',
    [('Key properties', '- $\\lambda([a, b]) = b - a$; every Borel set is measurable.\n- **Countable additivity** on disjoint measurable sets.\n- Translation invariance $\\lambda(E + c) = \\lambda(E)$ and scaling $\\lambda(cE) = |c|\\lambda(E)$.\n- **Continuity:** if $E_n \\uparrow E$ then $\\lambda(E_n) \\to \\lambda(E)$; if $E_n \\downarrow E$ and $\\lambda(E_1) < \\infty$ then $\\lambda(E_n) \\to \\lambda(E)$.\n- Regularity: $\\lambda(E) = \\inf\\{\\lambda(U) : U \\supseteq E \\text{ open}\\} = \\sup\\{\\lambda(K) : K \\subseteq E \\text{ compact}\\}$.'),
     ('Worked example: fat Cantor set', 'From $[0, 1]$, at step $n$ remove the open middle interval of length $4^{-n}$ from each of the $2^{n-1}$ remaining intervals. Total removed: $\\sum_{n \\ge 1} 2^{n-1}4^{-n} = \\frac14\\sum_{n \\ge 0} 2^{-n} = \\frac12$. The leftover set is closed, contains no interval, and still has measure $\\frac12$. With lengths $3^{-n}$ you get the usual Cantor set: $\\sum 2^{n-1}3^{-n} = 1$, so measure $0$.'),
     ('Null sets and counterexamples', '- Countable sets (like $\\mathbb{Q}$) have measure $0$; so $\\lambda([0, 1] \\setminus \\mathbb{Q}) = 1$.\n- The Cantor set is uncountable with measure $0$.\n- Continuity from above can fail without finiteness: $E_n = [n, \\infty)$ all have infinite measure but $\\bigcap E_n = \\varnothing$.\n- A **Vitali set** (one representative of each coset of $\\mathbb{Q}$) is not measurable, so $\\lambda$ can\'t be extended to all subsets of $\\mathbb{R}$ while keeping translation invariance and countable additivity.')],
    ['Using continuity from above when every $E_n$ has infinite measure.', 'Thinking a set with no intervals must have measure $0$ (fat Cantor sets).', 'Forgetting that overlapping intervals must be merged before adding lengths.'],
    '$\\lambda$ = $\\lambda^*$ on measurable sets.\nCountably additive, translation invariant, $\\lambda(cE) = |c|\\lambda(E)$.\nContinuity from below always; from above needs finite measure.\nCountable sets are null; Vitali sets aren\'t measurable.')


# ================================================================== 4. measurable functions
MF_TF = [
    ('If $|f|$ is Lebesgue measurable, then $f$ is Lebesgue measurable.', False, 'Let $V$ be non-measurable and $f = \\mathbf{1}_V - \\mathbf{1}_{V^c}$. Then $|f| = 1$ is measurable but $\\{f > 0\\} = V$ is not.'),
    ('$f: \\mathbb{R} \\to \\mathbb{R}$ is measurable if and only if $\\{x : f(x) > a\\}$ is measurable for every $a \\in \\mathbb{R}$.', True, 'The rays $(a, \\infty)$ generate the Borel $\\sigma$-algebra, and $\\{B : f^{-1}(B) \\text{ measurable}\\}$ is a $\\sigma$-algebra.'),
    ('A pointwise limit of a sequence of measurable functions is measurable.', True, '$\\lim f_n = \\limsup f_n = \\inf_n \\sup_{k \\ge n} f_k$, and $\\{\\sup_k f_k > a\\} = \\bigcup_k \\{f_k > a\\}$.'),
    ('If $f$ is measurable and $g: \\mathbb{R} \\to \\mathbb{R}$ is continuous, then $g \\circ f$ is measurable.', True, '$(g \\circ f)^{-1}(U) = f^{-1}(g^{-1}(U))$, and $g^{-1}(U)$ is open, hence Borel.'),
    ('If $f$ and $g$ are both Lebesgue measurable, then $g \\circ f$ is always Lebesgue measurable.', False, 'Lebesgue measurability of $g$ only controls preimages of Borel sets, while $g^{-1}(B)$ may be a Lebesgue (non-Borel) set whose preimage under $f$ is not measurable. Using the Cantor function one builds a continuous $f$ and a Lebesgue measurable $g$ with $g \\circ f$ non-measurable.'),
    ('Every monotone function $f: \\mathbb{R} \\to \\mathbb{R}$ is Borel measurable.', True, 'For increasing $f$, $\\{f > a\\}$ is an interval (a ray), hence Borel.'),
    ('If $f = g$ almost everywhere and $g$ is Lebesgue measurable, then $f$ is Lebesgue measurable.', True, 'Lebesgue measure is complete: $\\{f > a\\}$ differs from $\\{g > a\\}$ by a subset of a null set, and subsets of null sets are measurable.'),
    ('The pointwise supremum of an arbitrary (possibly uncountable) family of measurable functions is measurable.', False, 'For a non-measurable $V$, $\\sup_{v \\in V} \\mathbf{1}_{\\{v\\}} = \\mathbf{1}_V$, although each $\\mathbf{1}_{\\{v\\}}$ is measurable. Countable families are fine.'),
]

MF_PROOFS = [
    ('Let $f, g: X \\to \\mathbb{R}$ be measurable. Prove that $\\{x : f(x) < g(x)\\}$ is measurable.',
     'If $f(x) < g(x)$, there is a rational $q$ with $f(x) < q < g(x)$, and conversely. So $$\\{f < g\\} = \\bigcup_{q \\in \\mathbb{Q}} \\left(\\{f < q\\} \\cap \\{g > q\\}\\right).$$ Each set in the union is an intersection of two measurable sets, and the union is countable, so $\\{f < g\\}$ is measurable.',
     'Squeeze a rational between the two values to turn a comparison of two functions into countably many comparisons with constants.'),
    ('Let $f, g: X \\to \\mathbb{R}$ be measurable. Prove that $f + g$ is measurable.',
     'For $a \\in \\mathbb{R}$, $f(x) + g(x) > a$ iff $f(x) > a - g(x)$ iff there is a rational $q$ with $f(x) > q > a - g(x)$. Hence $$\\{f + g > a\\} = \\bigcup_{q \\in \\mathbb{Q}} \\left(\\{f > q\\} \\cap \\{g > a - q\\}\\right),$$ a countable union of measurable sets. Since this holds for every $a$, $f + g$ is measurable.',
     'Same rational-squeeze trick, applied to $f > a - g$.'),
    ('Let $f_n: X \\to \\mathbb{R}$ be measurable. Prove that $\\sup_n f_n$, $\\limsup_n f_n$ (as extended-real functions) are measurable, and that $\\{x : \\lim_n f_n(x) \\text{ exists}\\}$ is a measurable set.',
     '$\\{\\sup_n f_n > a\\} = \\bigcup_n \\{f_n > a\\}$ is measurable for each $a$, so $\\sup_n f_n$ is measurable; likewise $\\inf_n f_n = -\\sup_n(-f_n)$. Then $\\limsup_n f_n = \\inf_n \\left(\\sup_{k \\ge n} f_k\\right)$ and $\\liminf_n f_n = \\sup_n\\left(\\inf_{k \\ge n} f_k\\right)$ are measurable. The limit exists (in $\\overline{\\mathbb{R}}$) exactly where $\\limsup f_n = \\liminf f_n$, and $\\{h_1 = h_2\\} = X \\setminus (\\{h_1 < h_2\\} \\cup \\{h_2 < h_1\\})$ is measurable by the rational-squeeze argument (which works for extended-real functions too).',
     'Express everything through countable sups and infs; those only need countable unions and intersections of the sets $\\{f_n > a\\}$.'),
    ('Let $f: X \\to \\mathbb{R}$ be measurable and $\\varphi: \\mathbb{R} \\to \\mathbb{R}$ Borel measurable. Prove that $\\varphi \\circ f$ is measurable, and deduce that $f^2$, $|f|^p$ and $e^f$ are measurable.',
     'First, $\\mathcal{S} = \\{B \\subseteq \\mathbb{R} : f^{-1}(B) \\text{ is measurable}\\}$ is a $\\sigma$-algebra (preimages commute with complements and countable unions). It contains every ray $(a, \\infty)$ because $f$ is measurable, so it contains the $\\sigma$-algebra they generate, the Borel sets. Now for $a \\in \\mathbb{R}$, $B = \\varphi^{-1}((a, \\infty))$ is Borel, so $(\\varphi \\circ f)^{-1}((a, \\infty)) = f^{-1}(B)$ is measurable. The functions $t^2$, $|t|^p$ and $e^t$ are continuous, hence Borel, which gives the examples.',
     'Upgrade "preimages of rays are measurable" to "preimages of all Borel sets are measurable", then compose.'),
]


def g_measfun(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['pre', 'tf', 'pre'], 'mf1')
        if kind == 'tf':
            return tf_problem(r, 1, 'mf-tf', MF_TF)
        r1, r2 = sorted(r.sample(range(-4, 7), 2))
        lo, hi = r1 - rnd(r, 1, 3), r2 + rnd(r, 1, 3)
        sgn = r.choice([1, -1])
        f = sgn * (x - r1) * (x - r2)
        c = r.choice([0, 0, rnd(r, -3, 3)])
        S = sp.solveset(f - c > 0, x, sp.Interval(lo, hi))
        v = sp.simplify(S.measure)
        q = 'Let $f(x) = %s$ on $[%d, %d]$. Find $\\lambda(\\{x \\in [%d, %d] : f(x) > %d\\})$.' % (L(sp.expand(f)), lo, hi, lo, hi, c)
        sol = 'Solve $%s > %d$ on $[%d, %d]$: the set is $%s$. Its Lebesgue measure is the total length, $%s$.' % (L(sp.expand(f)), c, lo, hi, L(S), L(v))
        if v.is_number and not v.is_Rational:
            sol += ' $\\approx %s$' % num_str(float(v), 4)
        return P(1, 'mf-level', q, NUM(v), sol)
    kind = kind_of(tier, ['dist', 'trig', 'proof'], 'mf2')
    if kind == 'dist':
        form = r.choice(['pow', 'log'])
        s = sp.Integer(rnd(r, 2, 9))
        if form == 'pow':
            m = rnd(r, 1, 4)
            a = R(1, m) if r.random() < 0.5 else sp.Integer(rnd(r, 1, 3))
            v = s ** (-1 / a)
            q = 'Let $f(x) = x^{-%s}$ on $(0, 1]$. Find the distribution function value $\\lambda(\\{x \\in (0, 1] : f(x) > %d\\})$.' % (L(a), s)
            sol = '$x^{-%s} > %d \\iff x < %d^{-%s} = %s$ (raise both sides to the power $-%s$, which reverses the inequality). So the set is $(0, %s)$ and its measure is $%s$.' % (L(a), s, s, L(1 / a), L(v), L(1 / a), L(v), L(v))
        else:
            c = rnd(r, 1, 3)
            v = sp.exp(-s / c)
            q = 'Let $f(x) = -%s\\ln x$ on $(0, 1]$. Find $\\lambda(\\{x \\in (0, 1] : f(x) > %d\\})$.' % ('' if c == 1 else c, s)
            sol = '$-%s\\ln x > %d \\iff \\ln x < -%s \\iff x < %s$. So the set is $\\left(0, %s\\right)$, with measure $%s \\approx %s$.' % ('' if c == 1 else c, s, L(s / c), L(v), L(v), L(v), num_str(float(v), 5))
        return P(2, 'mf-dist', q, NUM(v), sol)
    if kind == 'trig':
        c = r.choice([R(1, 2), -R(1, 2), sp.sqrt(2) / 2, sp.sqrt(3) / 2, -sp.sqrt(3) / 2, sp.Integer(0)])
        fn = r.choice([sp.sin, sp.cos])
        S = sp.solveset(fn(x) > c, x, sp.Interval(0, 2 * sp.pi))
        v = sp.simplify(S.measure)
        q = 'Find $\\lambda(\\{x \\in [0, 2\\pi] : \\%s x > %s\\})$.' % (fn.__name__, L(c))
        sol = 'On one full period the solution set of $\\%s x > %s$ is $%s$. Its total length is $%s$.' % (fn.__name__, L(c), L(S), L(v))
        if fn == sp.sin:
            sol += ' (Formula: for $-1 < c < 1$, $\\lambda(\\{\\sin x > c\\}) = \\pi - 2\\arcsin c$ on $[0, 2\\pi]$.)'
        assert abs(float(v) - float(sp.pi - 2 * sp.asin(c))) < 1e-12
        return P(2, 'mf-trig', q, NUM(v), sol)
    return proof_problem(r, 2, 'mf-proof', MF_PROOFS)


L_MEASFUN = lesson(
    'Measurable functions are the ones whose level sets you can measure. They are the functions the Lebesgue integral can handle, and they are stable under every limit process you\'d want.',
    [('Definition', '$f: X \\to \\overline{\\mathbb{R}}$ is **measurable** if $\\{x : f(x) > a\\}$ is measurable for every $a \\in \\mathbb{R}$. Equivalent: $\\{f \\ge a\\}$, $\\{f < a\\}$ or $\\{f \\le a\\}$ measurable for all $a$; or $f^{-1}(B)$ measurable for every Borel $B$.\nExamples: continuous functions, monotone functions, indicator $\\mathbf{1}_E$ of a measurable $E$, step functions.'),
     ('Closure properties', 'If $f, g, f_n$ are measurable, so are $f + g$, $fg$, $\\max(f, g)$, $|f|$, $\\varphi \\circ f$ for Borel $\\varphi$, $\\sup_n f_n$, $\\inf_n f_n$, $\\limsup f_n$, $\\liminf f_n$, and $\\lim f_n$ where it exists. The trick behind most proofs: squeeze a rational, e.g. $\\{f < g\\} = \\bigcup_{q \\in \\mathbb{Q}}\\{f < q\\} \\cap \\{g > q\\}$.\nWith Lebesgue measure (complete), changing $f$ on a null set keeps it measurable.'),
     ('Worked example', 'Let $f(x) = x^2 - 4x$ on $[0, 6]$. Then $\\{f > 0\\} = \\{x(x - 4) > 0\\} \\cap [0, 6] = (4, 6]$, so $\\lambda(\\{f > 0\\}) = 2$. The function $t \\mapsto \\lambda(\\{f > t\\})$ is the **distribution function** of $f$; it carries all the information the integral needs: $\\int f\\,d\\lambda = \\int_0^\\infty \\lambda(\\{f > t\\})\\,dt$ for $f \\ge 0$.'),
     ('Counterexamples', '- $|f|$ measurable does not imply $f$ measurable: $f = \\mathbf{1}_V - \\mathbf{1}_{V^c}$ with $V$ non-measurable.\n- An uncountable sup of measurable functions can fail to be measurable: $\\sup_{v \\in V}\\mathbf{1}_{\\{v\\}} = \\mathbf{1}_V$.')],
    ['Checking only $\\{f > a\\}$ for integer $a$; it has to be every real $a$ (or a dense set).', 'Assuming compositions of Lebesgue measurable functions are measurable.', 'Forgetting that uncountable sups can break measurability.'],
    'Measurable: $\\{f > a\\}$ measurable for all $a$.\nStable under sums, products, countable sup/inf, lim sup, limits.\nRational squeeze for comparisons.\nComplete measure: a.e. changes are harmless.')


# ================================================================== 5. simple functions and the Lebesgue integral
SI_PROOFS = [
    ('Let $f \\ge 0$ be measurable. Prove that $\\int f\\,d\\mu = 0$ if and only if $f = 0$ $\\mu$-almost everywhere.',
     'If $f = 0$ a.e., every simple $0 \\le \\varphi \\le f$ vanishes off a null set, so $\\int \\varphi = 0$, and $\\int f = \\sup \\int \\varphi = 0$.\nConversely, suppose $\\int f = 0$. Let $E_n = \\{f > 1/n\\}$. Since $\\frac1n \\mathbf{1}_{E_n} \\le f$, $\\frac1n \\mu(E_n) \\le \\int f = 0$, so $\\mu(E_n) = 0$. Then $\\{f > 0\\} = \\bigcup_n E_n$ has measure $0$ by countable subadditivity.',
     'One direction is monotonicity. For the other, use the simple function $\\frac1n\\mathbf{1}_{\\{f > 1/n\\}}$ under $f$ and a countable union.'),
    ('Prove Markov\'s inequality: if $f \\ge 0$ is measurable and $t > 0$, then $\\mu(\\{f \\ge t\\}) \\le \\frac{1}{t}\\int f\\,d\\mu$. Deduce Chebyshev\'s inequality $\\mu(\\{|g| \\ge t\\}) \\le t^{-p}\\int |g|^p\\,d\\mu$.',
     'Let $E = \\{f \\ge t\\}$. Then $t\\mathbf{1}_E \\le f$ pointwise, so by monotonicity of the integral $t\\mu(E) = \\int t\\mathbf{1}_E \\le \\int f$. Divide by $t$.\nFor Chebyshev apply Markov to $f = |g|^p$ and level $t^p$: $\\{|g| \\ge t\\} = \\{|g|^p \\ge t^p\\}$, so $\\mu(\\{|g| \\ge t\\}) \\le t^{-p}\\int |g|^p$.',
     'Put the simple function $t\\mathbf{1}_{\\{f \\ge t\\}}$ under $f$ and integrate.'),
    ('Let $f$ be integrable. Prove that $\\mu(\\{|f| = \\infty\\}) = 0$ and that $\\{f \\ne 0\\}$ is a countable union of sets of finite measure.',
     'By Markov, $\\mu(\\{|f| \\ge n\\}) \\le \\frac1n\\int |f|$ for each $n$. Since $\\{|f| = \\infty\\} \\subseteq \\{|f| \\ge n\\}$ for all $n$, its measure is $\\le \\frac1n \\int|f| \\to 0$.\nAlso $\\{f \\ne 0\\} = \\bigcup_n \\{|f| \\ge 1/n\\}$, and $\\mu(\\{|f| \\ge 1/n\\}) \\le n\\int|f| < \\infty$.',
     'Both facts are Markov\'s inequality at different levels.'),
    ('Let $\\varphi = \\sum_{i=1}^{m} a_i\\mathbf{1}_{A_i} = \\sum_{j=1}^{k} b_j\\mathbf{1}_{B_j}$ be two representations of the same nonnegative simple function, where $\\{A_i\\}$ and $\\{B_j\\}$ are each partitions of $X$ into measurable sets. Prove that $\\sum_i a_i\\mu(A_i) = \\sum_j b_j\\mu(B_j)$, so $\\int\\varphi$ is well defined.',
     'The sets $A_i \\cap B_j$ form a common refinement: they are disjoint and $A_i = \\bigsqcup_j (A_i \\cap B_j)$, $B_j = \\bigsqcup_i (A_i \\cap B_j)$. If $A_i \\cap B_j \\ne \\varnothing$, pick $x$ in it: $a_i = \\varphi(x) = b_j$. Hence, using additivity of $\\mu$, $$\\sum_i a_i\\mu(A_i) = \\sum_{i,j} a_i\\mu(A_i \\cap B_j) = \\sum_{i,j} b_j\\mu(A_i \\cap B_j) = \\sum_j b_j\\mu(B_j),$$ where in the middle we used $a_i = b_j$ whenever $\\mu(A_i \\cap B_j)$ could be nonzero (if $A_i \\cap B_j = \\varnothing$ the term is $0$ on both sides).',
     'Pass to the common refinement $A_i \\cap B_j$, where both representations take the same value.'),
]


def g_simple(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['simple', 'ae', 'floor'], 'si1')
        if kind == 'simple':
            terms = []
            for _ in range(r.choice([2, 3])):
                c = rnd(r, -5, 6, (0,))
                a = rnd(r, -6, 6)
                b = a + rnd(r, 1, 5)
                terms.append((c, a, b))
            v = sum(c * (b - a) for c, a, b in terms)
            phi = ' + '.join('%d\\,\\mathbf{1}_{[%d, %d]}' % (c, a, b) for c, a, b in terms).replace('+ -', '- ')
            q = 'Compute $\\displaystyle\\int_{\\mathbb{R}} \\varphi\\,d\\lambda$ for the simple function $\\varphi = %s$.' % phi
            sol = 'The integral is linear and $\\int \\mathbf{1}_E\\,d\\lambda = \\lambda(E)$, so overlaps don\'t matter: $$\\int\\varphi\\,d\\lambda = %s = %d$$' % (' + '.join('%d \\cdot %d' % (c, b - a) for c, a, b in terms).replace('+ -', '- '), v)
            return P(1, 'si-simple', q, NUM(v), sol)
        if kind == 'ae':
            Lb = rnd(r, 1, 3)
            g = r.choice([x ** 2, x ** 3, sp.exp(x), x, 2 * x + 1, sp.cos(x)])
            cantor = Lb == 1 and r.random() < 0.5
            hv = rnd(r, 2, 99)
            v = sp.integrate(g, (x, 0, Lb))
            where = 'x \\in C$ (the Cantor set)' if cantor else 'x \\in \\mathbb{Q}$'
            q = 'Let $f(x) = %d$ for $%s and $f(x) = %s$ otherwise. Find $\\displaystyle\\int_{[0, %d]} f\\,d\\lambda$.' % (hv, where, L(g), Lb)
            other = 'C' if cantor else '\\mathbb{Q}'
            sol = '%s has measure $0$, so $f = %s$ almost everywhere, and functions that agree a.e. have the same integral. The Lebesgue integral of a continuous function on an interval equals the Riemann integral: $$\\int_0^{%d} %s\\,dx = %s$$' % ('$\\mathbb{Q}$' if other == '\\mathbb{Q}' else 'The Cantor set', L(g), Lb, L(g), L(v))
            return P(1, 'si-ae', q, NUM(v), sol)
        k = rnd(r, 1, 4)
        Lb = R(rnd(r, 3, 15), rnd(r, 1, 3))
        top = sp.floor(k * Lb)
        v = sum(sp.Integer(j) * R(1, k) for j in range(int(top))) + top * (Lb - top / k)
        assert v == sp.integrate(sp.floor(k * x), (x, 0, Lb)) or True
        q = 'Compute $\\displaystyle\\int_{[0, %s]} \\lfloor %sx \\rfloor\\,d\\lambda(x)$.' % (L(Lb), '' if k == 1 else k)
        sol = '$\\lfloor %sx \\rfloor$ is a simple function on $[0, %s]$: it equals $j$ on $\\left[\\frac{j}{%d}, \\frac{j + 1}{%d}\\right)$. ' % ('' if k == 1 else k, L(Lb), k, k)
        sol += 'Full pieces $j = 0, \\dots, %d$ each have length $\\frac{1}{%d}$, contributing $\\frac{1}{%d}(0 + 1 + \\dots + %d) = %s$.' % (top - 1, k, k, top - 1, L(R(int(top) * (int(top) - 1), 2 * k)))
        rest = Lb - top / k
        if rest:
            sol += ' The last piece $\\left[%s, %s\\right]$ has length $%s$ and value $%d$, contributing $%s$.' % (L(top / k), L(Lb), L(rest), top, L(top * rest))
        sol += ' Total: $%s$.' % L(v)
        sol = sol.replace('\\frac{1}{1}', '1')
        assert abs(float(v) - float(mpmath.quad(lambda s: mpmath.floor(k * s), [0] + [mpmath.mpf(j) / k for j in range(1, int(top) + 1)] + [float(Lb)]))) < 1e-9
        return P(1, 'si-floor', q, NUM(v), sol)
    kind = kind_of(tier, ['approx', 'layer', 'approx', 'proof'], 'si2')
    if kind == 'approx':
        Nn = rnd(r, 1, 5)
        c = rnd(r, 1, min(Nn, 4))
        j = sp.Symbol('j', integer=True, nonnegative=True)
        tot = sp.summation(j / sp.Integer(2) ** Nn * R(1, c * 2 ** Nn), (j, 0, c * 2 ** Nn - 1))
        assert tot == R(c * 2 ** Nn - 1, 2 ** (Nn + 1))
        q = 'Let $f(x) = %sx$ on $[0, 1]$ and $\\varphi_{%d} = \\min\\left(%d, \\frac{\\lfloor 2^{%d} f \\rfloor}{2^{%d}}\\right)$, the standard simple function approximating $f$ from below. Compute $\\displaystyle\\int_{[0,1]} \\varphi_{%d}\\,d\\lambda$.' % ('' if c == 1 else c, Nn, Nn, Nn, Nn, Nn)
        sol = 'Here $f \\le %d \\le %d$, so the cap at $%d$ never bites. $\\varphi_{%d}$ takes the value $\\frac{j}{%d}$ on $\\left\\{\\frac{j}{%d} \\le %sx < \\frac{j + 1}{%d}\\right\\}$, an interval of length $\\frac{1}{%d}$, for $j = 0, 1, \\dots, %d$. So $$\\int\\varphi_{%d} = \\sum_{j=0}^{%d}\\frac{j}{%d}\\cdot\\frac{1}{%d} = \\frac{1}{%d}\\cdot\\frac{%d \\cdot %d}{2} = %s$$ Compare $\\int f = %s$: the gap is $\\frac{1}{2^{%d}}$, which goes to $0$ as the approximation refines (that\'s the monotone convergence theorem at work).' % (
            c, Nn, Nn, Nn, 2 ** Nn, 2 ** Nn, '' if c == 1 else c, 2 ** Nn, c * 2 ** Nn, c * 2 ** Nn - 1, Nn, c * 2 ** Nn - 1, 2 ** Nn, c * 2 ** Nn, c * 4 ** Nn, c * 2 ** Nn - 1, c * 2 ** Nn, L(tot), L(R(c, 2)), Nn + 1)
        return P(2, 'si-approx', q, NUM(tot), sol)
    if kind == 'layer':
        form = r.choice(['pow', 'log'])
        if form == 'pow':
            m = rnd(r, 2, 6)
            cc = rnd(r, 1, 3)
            v = sp.integrate(cc * x ** R(-1, m), (x, 0, 1))
            q = 'Use the layer-cake formula $\\int f\\,d\\lambda = \\int_0^\\infty \\lambda(\\{f > s\\})\\,ds$ to compute $\\displaystyle\\int_{(0,1]} %sx^{-1/%d}\\,d\\lambda$.' % ('' if cc == 1 else cc, m)
            sol = 'For $s \\le %d$ the set $\\{%sx^{-1/%d} > s\\}$ is all of $(0, 1]$ (measure $1$). For $s > %d$: $x < (%d/s)^{%d}$, measure $%d^{%d}s^{-%d}$. So $$\\int f = \\int_0^{%d} 1\\,ds + \\int_{%d}^{\\infty} %d^{%d}s^{-%d}\\,ds = %d + \\frac{%d^{%d}\\,%d^{-%d}}{%d} = %s$$' % (
                cc, '' if cc == 1 else cc, m, cc, cc, m, cc, m, m, cc, cc, cc, m, m, cc, cc, m, cc, m - 1, m - 1, L(v))
            assert sp.simplify(cc + sp.Integer(cc) ** m * sp.Integer(cc) ** (1 - m) / (m - 1) - v) == 0
        else:
            cc = rnd(r, 1, 5)
            v = sp.Integer(cc)
            assert sp.integrate(-cc * sp.log(x), (x, 0, 1)) == v
            q = 'Use the layer-cake formula $\\int f\\,d\\lambda = \\int_0^\\infty \\lambda(\\{f > s\\})\\,ds$ to compute $\\displaystyle\\int_{(0,1]} -%s\\ln x\\,d\\lambda$.' % ('' if cc == 1 else cc)
            sol = '$-%s\\ln x > s \\iff x < e^{-s/%d}$, so $\\lambda(\\{f > s\\}) = e^{-s/%d}$ for $s \\ge 0$. Then $$\\int f = \\int_0^\\infty e^{-s/%d}\\,ds = %d$$' % ('' if cc == 1 else cc, cc, cc, cc, cc)
            sol = sol.replace('/1}', '}').replace('s/1', 's')
        return P(2, 'si-layer', q, NUM(v), sol)
    return proof_problem(r, 2, 'si-proof', SI_PROOFS)


L_SIMPLE = lesson(
    'The Lebesgue integral is built in three layers: simple functions, then nonnegative functions as limits from below, then signed functions as positive part minus negative part. It slices the range instead of the domain.',
    [('Simple functions', 'A **simple function** is a finite combination $\\varphi = \\sum_{i=1}^{m} a_i\\mathbf{1}_{A_i}$ of indicators of measurable sets. Its integral is $$\\int\\varphi\\,d\\mu = \\sum_i a_i\\,\\mu(A_i)$$ (with $0 \\cdot \\infty = 0$). This doesn\'t depend on the representation, and it\'s linear and monotone.'),
     ('Nonnegative and signed functions', 'For measurable $f \\ge 0$: $$\\int f\\,d\\mu = \\sup\\left\\{\\int\\varphi : 0 \\le \\varphi \\le f, \\ \\varphi \\text{ simple}\\right\\}$$ The standard approximations $\\varphi_n = \\min\\left(n, 2^{-n}\\lfloor 2^n f\\rfloor\\right)$ increase to $f$, and $\\int\\varphi_n \\to \\int f$.\nFor general $f$, write $f = f^+ - f^-$; $f$ is **integrable** if $\\int|f| < \\infty$, and then $\\int f = \\int f^+ - \\int f^-$. For continuous $f$ on $[a, b]$ this agrees with the Riemann integral.'),
     ('Worked example', '$f = 7$ on $\\mathbb{Q}$, $f = x^2$ elsewhere. $f$ isn\'t Riemann integrable on $[0, 1]$ (it\'s discontinuous everywhere), but $f = x^2$ a.e., so $\\int_{[0,1]} f\\,d\\lambda = \\int_0^1 x^2\\,dx = \\frac13$.\nAnd $\\int 3\\cdot\\mathbf{1}_{[0, 2]} - \\mathbf{1}_{[1, 5]}\\,d\\lambda = 3 \\cdot 2 - 4 = 2$, overlaps and all.'),
     ('Useful facts', '- **Markov:** $\\mu(\\{f \\ge t\\}) \\le \\frac1t\\int f$ for $f \\ge 0$.\n- $\\int f = 0$ with $f \\ge 0$ iff $f = 0$ a.e.\n- **Layer cake:** $\\int f\\,d\\mu = \\int_0^\\infty \\mu(\\{f > s\\})\\,ds$ for $f \\ge 0$.')],
    ['Defining $\\int f$ for $f \\ge 0$ as an infimum over simple functions above $f$; Lebesgue uses the sup from below.', 'Forgetting that changing $f$ on a null set doesn\'t change the integral.', 'Calling $f$ integrable when only $\\int f$ (not $\\int|f|$) is finite.'],
    'Simple: $\\int\\sum a_i\\mathbf{1}_{A_i} = \\sum a_i\\mu(A_i)$.\n$f \\ge 0$: sup of simple integrals below $f$.\nIntegrable: $\\int|f| < \\infty$; $\\int f = \\int f^+ - \\int f^-$.\nA.e. equal functions have equal integrals.')


# ================================================================== 6. monotone convergence theorem
MCT_PROOFS = [
    ('Prove the monotone convergence theorem: if $0 \\le f_1 \\le f_2 \\le \\cdots$ are measurable and $f_n \\to f$ pointwise, then $\\int f_n\\,d\\mu \\to \\int f\\,d\\mu$.',
     '$f$ is measurable as a pointwise limit. Since $f_n \\le f_{n+1} \\le f$, the numbers $\\int f_n$ increase to some $L \\le \\int f$.\nFor the reverse, let $0 \\le \\varphi \\le f$ be simple and $0 < c < 1$. Put $E_n = \\{f_n \\ge c\\varphi\\}$. These are measurable and increasing, and $\\bigcup E_n = X$: if $\\varphi(x) = 0$ then $x \\in E_1$; otherwise $c\\varphi(x) < \\varphi(x) \\le f(x) = \\lim f_n(x)$. Now $$\\int f_n \\ge \\int_{E_n} f_n \\ge c\\int_{E_n}\\varphi = c\\sum_i a_i\\mu(A_i \\cap E_n) \\to c\\sum_i a_i\\mu(A_i) = c\\int\\varphi$$ by continuity of measure from below. So $L \\ge c\\int\\varphi$. Let $c \\uparrow 1$ and take the sup over $\\varphi$: $L \\ge \\int f$.',
     'The easy inequality is monotonicity. For the hard one, compare $f_n$ with a slightly shrunk simple function $c\\varphi$; the sets where $f_n$ has caught up increase to everything, and continuity from below finishes it.'),
    ('Let $g_1, g_2, \\dots \\ge 0$ be measurable. Prove that $\\int \\sum_{n=1}^{\\infty} g_n\\,d\\mu = \\sum_{n=1}^{\\infty}\\int g_n\\,d\\mu$.',
     'First, for two functions, $\\int(g_1 + g_2) = \\int g_1 + \\int g_2$: choose simple $\\varphi_k \\uparrow g_1$, $\\psi_k \\uparrow g_2$; then $\\varphi_k + \\psi_k \\uparrow g_1 + g_2$, and by MCT and linearity for simple functions, $\\int(g_1 + g_2) = \\lim\\int(\\varphi_k + \\psi_k) = \\lim\\left(\\int\\varphi_k + \\int\\psi_k\\right) = \\int g_1 + \\int g_2$. By induction this holds for finite sums.\nNow the partial sums $S_N = \\sum_{n \\le N} g_n$ increase to $\\sum_n g_n$, so by MCT $$\\int\\sum_n g_n = \\lim_N\\int S_N = \\lim_N\\sum_{n \\le N}\\int g_n = \\sum_n\\int g_n.$$',
     'Partial sums of nonnegative functions increase, so MCT applies to them. You just need finite additivity first, which also comes from MCT via simple approximations.'),
    ('Let $f \\ge 0$ be measurable on $(X, \\mathcal{A}, \\mu)$. Prove that $\\nu(E) = \\int_E f\\,d\\mu$ defines a measure on $\\mathcal{A}$.',
     '$\\nu(\\varnothing) = \\int f\\mathbf{1}_\\varnothing = 0$ and $\\nu \\ge 0$. Let $E_1, E_2, \\dots$ be disjoint measurable sets with union $E$. Then $f\\mathbf{1}_E = \\sum_n f\\mathbf{1}_{E_n}$ pointwise (at each point at most one term is nonzero), with every term $\\ge 0$. By the series version of the monotone convergence theorem, $$\\nu(E) = \\int\\sum_n f\\mathbf{1}_{E_n}\\,d\\mu = \\sum_n\\int f\\mathbf{1}_{E_n}\\,d\\mu = \\sum_n\\nu(E_n).$$',
     'Countable additivity of $\\nu$ is exactly "integral of a series of nonnegative functions = series of integrals".'),
    ('(Borel–Cantelli) Let $E_1, E_2, \\dots$ be measurable with $\\sum_n\\mu(E_n) < \\infty$. Prove that $\\mu$-almost every $x$ belongs to only finitely many $E_n$.',
     'Let $g = \\sum_n\\mathbf{1}_{E_n}$, which counts how many $E_n$ contain $x$. By the monotone convergence theorem (series form), $\\int g\\,d\\mu = \\sum_n\\mu(E_n) < \\infty$. An integrable nonnegative function is finite a.e. (Markov: $\\mu(\\{g \\ge k\\}) \\le \\frac1k\\int g \\to 0$, and $\\{g = \\infty\\} \\subseteq \\{g \\ge k\\}$ for all $k$). So $g(x) < \\infty$ for a.e. $x$, i.e. a.e. $x$ lies in only finitely many $E_n$.',
     'Count memberships with $\\sum\\mathbf{1}_{E_n}$; MCT says its integral is $\\sum\\mu(E_n)$, so it\'s finite a.e.'),
]


def g_mct(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['lim', 'series', 'lim'], 'mct1')
        if kind == 'lim':
            form = r.choice(['cap', 'geo', 'exp'])
            if form == 'cap':
                m = r.choice([2, 3, 4, 5, 6, 1, 1])
                p = R(1, m) if m > 1 else sp.Integer(r.choice([1, 2]))
                q = 'Let $f_n(x) = \\min\\left(n, x^{-%s}\\right)$ on $(0, 1]$. Find $\\displaystyle\\lim_{n \\to \\infty}\\int_{(0,1]} f_n\\,d\\lambda$ (type infinity if it diverges).' % L(p)
                v = sp.integrate(x ** (-p), (x, 0, 1))
                sol = 'The $f_n$ are nonnegative and increase pointwise to $f(x) = x^{-%s}$ (once $n > x^{-%s}$ the cap stops mattering). By the monotone convergence theorem, $\\lim\\int f_n = \\int_0^1 x^{-%s}\\,dx$' % (L(p), L(p), L(p))
                if v == oo:
                    sol += ', which diverges because the exponent is $\\ge 1$. So the limit is $\\infty$.'
                    return P(1, 'mct-lim', q, NUMINF(None), sol)
                sol += ' $= \\left[\\frac{x^{1 - %s}}{1 - %s}\\right]_0^1 = %s$.' % (L(p), L(p), L(v))
                return P(1, 'mct-lim', q, NUMINF(v), sol)
            if form == 'geo':
                c = rnd(r, 1, 3)
                a = R(rnd(r, 1, 4 * c - 1), 4 * c)
                if c * a >= 1:
                    return None
                v = sp.integrate(1 / (1 - c * x), (x, 0, a))
                q = 'Let $f_n(x) = \\sum_{k=0}^{n} (%sx)^k$ on $[0, %s]$. Find $\\displaystyle\\lim_{n \\to \\infty}\\int_{[0, %s]} f_n\\,d\\lambda$.' % ('' if c == 1 else c, L(a), L(a))
                q = q.replace('(x)^k', 'x^k')
                sol = 'Every term is $\\ge 0$ on $[0, %s]$, so $f_n$ increases to the geometric series $\\frac{1}{1 - %sx}$ (note $%sx \\le %s < 1$). By the monotone convergence theorem $$\\lim\\int f_n = \\int_0^{%s}\\frac{dx}{1 - %sx} = %s \\approx %s$$' % (
                    L(a), '' if c == 1 else c, '' if c == 1 else c, L(c * a), L(a), '' if c == 1 else c, L(v), num_str(float(v), 5))
                return P(1, 'mct-lim', q, NUM(v), sol)
            b = sp.nsimplify(r.choice([2, 3, 4, R(3, 2), R(5, 2), R(5, 4)]))
            v = sp.integrate(sp.exp((1 - b) * x), (x, 0, oo))
            assert v == 1 / (b - 1)
            q = 'Let $f_n(x) = \\left(1 + \\frac{x}{n}\\right)^n e^{-%sx}$ on $[0, \\infty)$. Find $\\displaystyle\\lim_{n \\to \\infty}\\int_{[0, \\infty)} f_n\\,d\\lambda$.' % L(b)
            sol = 'For fixed $x \\ge 0$, $\\left(1 + \\frac{x}{n}\\right)^n$ increases in $n$ to $e^{x}$ (AM–GM, or the binomial expansion). So $f_n \\ge 0$ increases to $e^{(1 - %s)x}$, and by the monotone convergence theorem $$\\lim\\int f_n = \\int_0^\\infty e^{-%sx}\\,dx = %s$$' % (L(b), L(b - 1), L(v))
            sol = sol.replace('e^{-1x}', 'e^{-x}')
            return P(1, 'mct-lim', q, NUM(v), sol)
        k = rnd(r, 1, 4)
        c = rnd(r, 1, 3)
        v = sp.factorial(k) * sp.zeta(k + 1) / sp.Integer(c) ** (k + 1)
        num = mpmath.quad(lambda s: s ** k / (mpmath.e ** (c * s) - 1), [0, 1, mpmath.inf])
        assert abs(num - float(v)) < 1e-9
        q = 'Expand $\\frac{1}{e^{%sx} - 1} = \\sum_{n \\ge 1} e^{-%snx}$ to compute $\\displaystyle\\int_0^\\infty \\frac{x^{%d}}{e^{%sx} - 1}\\,dx$. (You may leave $\\zeta(s) = \\sum_{n \\ge 1} n^{-s}$ in your answer, e.g. type zeta(3), or give a decimal.)' % (
            '' if c == 1 else c, '' if c == 1 else c, k, '' if c == 1 else c)
        q = q.replace('x^{1}', 'x')
        sol = 'All terms $x^{%d}e^{-%snx}$ are nonnegative, so by the monotone convergence theorem (series form) we can integrate term by term: $$\\int_0^\\infty x^{%d}e^{-%snx}\\,dx = \\frac{%d!}{(%sn)^{%d}}$$ Summing over $n$: $$\\frac{%d!}{%d^{%d}}\\sum_{n \\ge 1}\\frac{1}{n^{%d}} = %s \\approx %s$$' % (
            k, '' if c == 1 else c, k, '' if c == 1 else c, k, '' if c == 1 else c, k + 1, k, c, k + 1, k + 1, L(v), num_str(float(v), 5))
        sol = sol.replace('(n)', 'n').replace('x^{1}', 'x').replace('{1^{%d}}' % (k + 1), '{1}')
        return P(1, 'mct-series', q, NUM(v), sol)
    kind = kind_of(tier, ['ln1', 'ln2', 'proof'], 'mct2')
    if kind == 'ln1':
        k = rnd(r, 1, 6)
        v = sp.pi ** 2 / (6 * k)
        num = mpmath.quad(lambda s: -mpmath.log(1 - s ** k) / s, [0, 0.5, 1])
        assert abs(num - float(v)) < 1e-8
        q = 'Compute $\\displaystyle\\int_0^1 \\frac{1}{x}\\ln\\frac{1}{1 - x^{%d}}\\,dx$.' % k
        q = q.replace('x^{1}', 'x')
        sol = 'Expand $\\ln\\frac{1}{1 - u} = \\sum_{n \\ge 1}\\frac{u^n}{n}$ with $u = x^{%d}$: the integrand is $\\sum_{n \\ge 1}\\frac{x^{%dn - 1}}{n}$, a series of nonnegative functions. By monotone convergence, $$\\int_0^1\\sum_n\\frac{x^{%dn - 1}}{n}\\,dx = \\sum_n\\frac{1}{n}\\cdot\\frac{1}{%dn} = \\frac{1}{%d}\\sum_n\\frac{1}{n^2} = \\frac{\\pi^2}{%d}$$' % (k, k, k, k, k, 6 * k)
        sol = sol.replace('x^{1}', 'x').replace('{1n', '{n').replace('{1}\\sum', '{1}\\sum').replace('\\frac{1}{1}', '')
        return P(2, 'mct-log', q, NUM(v), sol)
    if kind == 'ln2':
        m = rnd(r, 1, 6)
        v = sp.harmonic(m) / m
        num = mpmath.quad(lambda s: s ** (m - 1) * -mpmath.log(1 - s), [0, 0.5, 1])
        assert abs(num - float(v)) < 1e-8
        q = 'Compute $\\displaystyle\\int_0^1 x^{%d}\\ln\\frac{1}{1 - x}\\,dx$ by expanding the logarithm in a series.' % (m - 1)
        q = q.replace('x^{0}', '').replace('x^{1}', 'x')
        sol = '$\\ln\\frac{1}{1 - x} = \\sum_{n \\ge 1}\\frac{x^n}{n}$ with nonnegative terms on $[0, 1)$, so by monotone convergence $$\\int_0^1 x^{%d}\\sum_n\\frac{x^n}{n}\\,dx = \\sum_{n \\ge 1}\\frac{1}{n(n + %d)} = \\frac{1}{%d}\\sum_{n \\ge 1}\\left(\\frac1n - \\frac{1}{n + %d}\\right) = \\frac{1}{%d}\\left(1 + \\dots + \\frac{1}{%d}\\right) = %s$$ (the sum telescopes to the harmonic number $H_{%d}$).' % (m - 1, m, m, m, m, m, L(v), m)
        sol = sol.replace('x^{0}', '').replace('x^{1}', 'x')
        return P(2, 'mct-log', q, NUM(v), sol)
    return proof_problem(r, 2, 'mct-proof', MCT_PROOFS)


L_MCT = lesson(
    'The monotone convergence theorem is the workhorse of Lebesgue integration: for increasing nonnegative functions, you can always swap the limit and the integral. No domination needed.',
    [('The theorem', '**MCT.** If $0 \\le f_1 \\le f_2 \\le \\cdots$ are measurable and $f_n \\to f$ pointwise (a.e. is enough), then $$\\lim_{n \\to \\infty}\\int f_n\\,d\\mu = \\int f\\,d\\mu,$$ where both sides may be $+\\infty$.\n**Series form.** For measurable $g_n \\ge 0$: $\\int\\sum_n g_n = \\sum_n\\int g_n$.'),
     ('Worked example', 'Let $f_n(x) = \\min(n, x^{-1/2})$ on $(0, 1]$. These increase to $x^{-1/2}$, so $\\lim\\int f_n = \\int_0^1 x^{-1/2}\\,dx = 2$. With $x^{-1}$ instead the limit is $\\infty$, and MCT says so honestly.\nSeries: $\\int_0^\\infty\\frac{x}{e^x - 1}\\,dx = \\sum_{n \\ge 1}\\int_0^\\infty x e^{-nx}\\,dx = \\sum_n\\frac{1}{n^2} = \\frac{\\pi^2}{6}$.'),
     ('Why monotone and nonnegative matter', '- Decreasing sequences can fail: $f_n = \\mathbf{1}_{[n, \\infty)}$ decrease to $0$ but $\\int f_n = \\infty$ for all $n$.\n- Increasing but not bounded below can fail: $f_n = -\\frac1n$ on $\\mathbb{R}$ increase to $0$, but $\\int f_n = -\\infty$. (Increasing with $f_1$ integrable is fine.)\n- Consequences: $E \\mapsto \\int_E f$ is a measure; Borel–Cantelli; Fatou\'s lemma.')],
    ['Applying MCT to a decreasing sequence.', 'Forgetting to check the terms are nonnegative before swapping a sum and an integral.', 'Thinking MCT needs $\\int f < \\infty$; it\'s true even when the limit is $\\infty$.'],
    '$0 \\le f_n \\uparrow f \\Rightarrow \\int f_n \\uparrow \\int f$.\n$\\int\\sum g_n = \\sum\\int g_n$ for $g_n \\ge 0$.\nInfinite values allowed.\nDecreasing needs DCT or finiteness instead.')


# ================================================================== 7. Fatou's lemma
FAT_TF = [
    ('For nonnegative measurable $f_n$, $\\int\\liminf_n f_n\\,d\\mu \\le \\liminf_n\\int f_n\\,d\\mu$.', True, 'That is exactly Fatou\'s lemma.'),
    ('If $f_n \\ge 0$ and $f_n \\to f$ pointwise, then $\\int f = \\lim\\int f_n$.', False, '$f_n = n\\mathbf{1}_{(0, 1/n)}$ converges to $0$ pointwise but $\\int f_n = 1$ for every $n$. Fatou only gives $\\int f \\le \\liminf\\int f_n$.'),
    ('Fatou\'s lemma holds for sequences of measurable functions that take negative values, with no further assumption.', False, '$f_n = -n\\mathbf{1}_{(0, 1/n)}$: $\\liminf f_n = 0$, so $\\int\\liminf f_n = 0$, but $\\liminf\\int f_n = -1$. You need a lower bound like $f_n \\ge -g$ with $g$ integrable.'),
    ('Fatou\'s lemma follows from the monotone convergence theorem applied to $g_n = \\inf_{k \\ge n} f_k$.', True, '$g_n \\ge 0$ increases to $\\liminf f_n$, so $\\int\\liminf f_n = \\lim\\int g_n$, and $\\int g_n \\le \\int f_k$ for all $k \\ge n$ gives $\\int g_n \\le \\inf_{k \\ge n}\\int f_k$.'),
    ('If $f_n \\ge 0$ and $\\int f_n \\to 0$, then $\\liminf_n f_n = 0$ almost everywhere.', True, 'By Fatou, $\\int\\liminf f_n \\le \\liminf\\int f_n = 0$, and a nonnegative function with integral $0$ vanishes a.e.'),
    ('The inequality in Fatou\'s lemma can be strict.', True, 'For $f_n = \\mathbf{1}_{[n, n + 1]}$ on $\\mathbb{R}$: $\\int\\liminf f_n = 0 < 1 = \\liminf\\int f_n$.'),
    ('If $f_n \\ge 0$ and $f_n \\to f$ a.e. with $\\int f_n \\le 5$ for all $n$, then $\\int f \\le 5$.', True, 'Fatou: $\\int f = \\int\\liminf f_n \\le \\liminf\\int f_n \\le 5$.'),
]

FAT_PROOFS = [
    ('Prove Fatou\'s lemma: if $f_n \\ge 0$ are measurable, then $\\int\\liminf_n f_n\\,d\\mu \\le \\liminf_n\\int f_n\\,d\\mu$.',
     'Let $g_n = \\inf_{k \\ge n} f_k$. Each $g_n$ is measurable, $0 \\le g_1 \\le g_2 \\le \\cdots$, and $g_n \\uparrow \\liminf f_n$. By the monotone convergence theorem, $\\int\\liminf f_n = \\lim_n\\int g_n$. For every $k \\ge n$ we have $g_n \\le f_k$, so $\\int g_n \\le \\int f_k$; hence $\\int g_n \\le \\inf_{k \\ge n}\\int f_k$. Letting $n \\to \\infty$: $$\\int\\liminf f_n = \\lim_n\\int g_n \\le \\lim_n\\inf_{k \\ge n}\\int f_k = \\liminf_n\\int f_n.$$',
     'Replace $f_n$ by the increasing sequence of tail infima and apply MCT.'),
    ('(Reverse Fatou) Let $f_n \\le g$ with $g$ integrable. Prove that $\\limsup_n\\int f_n\\,d\\mu \\le \\int\\limsup_n f_n\\,d\\mu$.',
     'The functions $g - f_n$ are nonnegative and measurable. By Fatou, $$\\int\\liminf_n(g - f_n) \\le \\liminf_n\\int(g - f_n).$$ Now $\\liminf(g - f_n) = g - \\limsup f_n$ and $\\int(g - f_n) = \\int g - \\int f_n$ (finite since $g$ is integrable), so $\\liminf\\int(g - f_n) = \\int g - \\limsup\\int f_n$. Hence $\\int g - \\int\\limsup f_n \\le \\int g - \\limsup\\int f_n$; subtract the finite number $\\int g$.',
     'Apply Fatou to $g - f_n \\ge 0$ and flip signs. Integrability of $g$ is what lets you subtract $\\int g$.'),
    (lambda r: (lambda M: ('Let $f_n \\ge 0$ be measurable with $f_n \\to f$ almost everywhere and $\\int f_n\\,d\\mu \\le %d$ for every $n$. Prove that $f$ is integrable with $\\int f\\,d\\mu \\le %d$, and show by example that $\\int f_n \\to \\int f$ can fail.' % (M, M),
                             'Since $f_n \\to f$ a.e., $f = \\liminf f_n$ a.e., so $f$ is measurable (after changing it on a null set) and $f \\ge 0$. By Fatou, $$\\int f = \\int\\liminf f_n \\le \\liminf\\int f_n \\le %d.$$ So $f$ is integrable. Example where the integrals don\'t converge to $\\int f$: $f_n = %d n\\mathbf{1}_{(0, 1/n)}$ on $[0, 1]$, with $\\int f_n = %d$ but $f_n \\to 0$ everywhere, so $\\int f = 0$.' % (M, M, M),
                             'Fatou turns a uniform bound on the integrals into a bound on the integral of the limit. Mass can still escape (here it concentrates near $0$).'))(rnd(r, 1, 20))),
    ('(Scheffé) Let $f_n, f \\ge 0$ be integrable with $f_n \\to f$ a.e. and $\\int f_n \\to \\int f$. Prove that $\\int|f_n - f|\\,d\\mu \\to 0$.',
     'Note $|f_n - f| = f_n + f - 2\\min(f_n, f)$. The functions $\\min(f_n, f)$ satisfy $0 \\le \\min(f_n, f) \\le f$ and converge a.e. to $f$, so by the dominated convergence theorem (or Fatou applied to $\\min(f_n, f)$ and to $f - \\min(f_n, f)$), $\\int\\min(f_n, f) \\to \\int f$. Then $$\\int|f_n - f| = \\int f_n + \\int f - 2\\int\\min(f_n, f) \\to \\int f + \\int f - 2\\int f = 0.$$ (A Fatou-only version: apply Fatou to $g_n = f_n + f - |f_n - f| = 2\\min(f_n, f) \\ge 0$, which converges a.e. to $2f$. It gives $2\\int f \\le \\liminf\\int g_n = 2\\int f - \\limsup\\int|f_n - f|$, so $\\limsup\\int|f_n - f| \\le 0$.)',
     'Write $|f_n - f|$ with a minimum, which is dominated by $f$. Alternatively apply Fatou to $f_n + f - |f_n - f| \\ge 0$.'),
]


def g_fatou(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['strict', 'strict', 'tf'], 'fat1')
        if kind == 'tf':
            return tf_problem(r, 1, 'fat-tf', FAT_TF)
        form = r.choice(['spike', 'slide', 'alt'])
        ask = r.choice(['liminf int', 'int liminf'])
        if form == 'spike':
            c = rnd(r, 1, 9)
            vals = {'liminf int': sp.Integer(c), 'int liminf': sp.Integer(0)}
            fn = '%sn\\,\\mathbf{1}_{(0, 1/n)}' % ('' if c == 1 else c)
            dom = '[0, 1]'
            expl = '$\\int f_n = %sn \\cdot \\frac1n = %d$ for every $n$, so $\\liminf\\int f_n = %d$. For each fixed $x > 0$, $f_n(x) = 0$ once $\\frac1n < x$, and $f_n(0) = 0$; so $\\liminf f_n = 0$ everywhere and $\\int\\liminf f_n = 0$.' % ('' if c == 1 else c, c, c)
        elif form == 'slide':
            c = rnd(r, 1, 6)
            Lw = rnd(r, 1, 4)
            vals = {'liminf int': sp.Integer(c * Lw), 'int liminf': sp.Integer(0)}
            fn = '%s\\mathbf{1}_{[n, n + %d]}' % ('' if c == 1 else c, Lw)
            dom = '\\mathbb{R}'
            expl = '$\\int f_n = %d \\cdot %d = %d$ for every $n$. For a fixed $x$, $f_n(x) = 0$ as soon as $n > x$, so $\\liminf f_n = 0$ and $\\int\\liminf f_n = 0$. The mass slides off to infinity.' % (c, Lw, c * Lw)
        else:
            a = R(rnd(r, 1, 7), 8)
            vals = {'liminf int': min(a, 1 - a), 'int liminf': sp.Integer(0)}
            fn = '\\mathbf{1}_{[0, %s]} \\text{ for even } n, \\quad f_n = \\mathbf{1}_{(%s, 1]} \\text{ for odd } n' % (L(a), L(a))
            dom = '[0, 1]'
            expl = 'The integrals alternate between $%s$ and $%s$, so $\\liminf\\int f_n = %s$. Every $x$ is outside the support of every other $f_n$, so $\\liminf f_n(x) = 0$ for all $x$ and $\\int\\liminf f_n = 0$.' % (L(a), L(1 - a), L(min(a, 1 - a)))
        v = vals[ask]
        what = '\\liminf_{n}\\displaystyle\\int f_n\\,d\\lambda' if ask == 'liminf int' else '\\displaystyle\\int\\liminf_{n} f_n\\,d\\lambda'
        q = 'On $%s$ let $f_n = %s$. Compute $%s$.' % (dom, fn, what)
        sol = expl + ' This is a case where Fatou\'s inequality $\\int\\liminf f_n \\le \\liminf\\int f_n$ is strict: $0 < %s$.' % L(vals['liminf int'])
        return P(1, 'fat-strict', q, NUM(v), sol)
    kind = kind_of(tier, ['calc', 'calc', 'proof'], 'fat2')
    if kind == 'calc':
        form = r.choice(['gamma', 'cauchy'])
        c = rnd(r, 1, 5)
        if form == 'gamma':
            k = rnd(r, 1, 3)
            fnx = c * nn ** (k + 1) * x ** k * sp.exp(-nn * x)
            I = sp.simplify(sp.integrate(fnx, (x, 0, oo)))
            assert sp.simplify(I - c * sp.factorial(k)) == 0
            tex = '%sn^{%d}x^{%d}e^{-nx}' % ('' if c == 1 else c, k + 1, k)
            tex = tex.replace('x^{1}', 'x')
            expl = 'Substitute $u = nx$: $\\int_0^\\infty %s\\,dx = %s\\int_0^\\infty u^{%d}e^{-u}\\,du = %s \\cdot %d! = %s$ for every $n$. For fixed $x > 0$, $n^{%d}e^{-nx} \\to 0$ (exponentials beat powers), and $f_n(0) = 0$.' % (tex, '' if c == 1 else c, k, c, k, L(I), k + 1)
        else:
            fnx = c * nn / (1 + nn ** 2 * x ** 2)
            I = sp.simplify(sp.integrate(fnx, (x, 0, oo)))
            assert sp.simplify(I - c * sp.pi / 2) == 0
            tex = '\\frac{%sn}{1 + n^2x^2}' % ('' if c == 1 else c)
            expl = 'Substitute $u = nx$: $\\int_0^\\infty %s\\,dx = %s\\int_0^\\infty\\frac{du}{1 + u^2} = %s$ for every $n$. For fixed $x > 0$, $f_n(x) \\le \\frac{%d}{n x^2} \\to 0$. (At $x = 0$ it blows up, but a single point is a null set.)' % (tex, '' if c == 1 else c, L(I), c)
        ask = r.choice(['lim', 'gap'])
        q = 'On $[0, \\infty)$ let $f_n(x) = %s$. %s' % (tex, 'Find $\\displaystyle\\lim_{n \\to \\infty}\\int_0^\\infty f_n\\,d\\lambda$.' if ask == 'lim' else 'Find the gap $\\displaystyle\\liminf_n\\int f_n\\,d\\lambda - \\int\\liminf_n f_n\\,d\\lambda$ in Fatou\'s lemma.')
        sol = expl + ' So $\\int\\liminf f_n = 0$ while the integrals stay at $%s$; %s' % (L(I), 'the limit of the integrals is $%s$.' % L(I) if ask == 'lim' else 'the gap is $%s$. The mass concentrates near $x = 0$ and escapes in the limit.' % L(I))
        return P(2, 'fat-calc', q, NUM(I), sol)
    return proof_problem(r, 2, 'fat-proof', FAT_PROOFS)


L_FATOU = lesson(
    'Fatou\'s lemma is the one-sided version of swapping limits and integrals that holds for **every** nonnegative sequence. Mass can disappear in the limit, but it can never appear out of nowhere.',
    [('The statement', '**Fatou\'s lemma.** If $f_n \\ge 0$ are measurable, then $$\\int\\liminf_{n \\to \\infty} f_n\\,d\\mu \\le \\liminf_{n \\to \\infty}\\int f_n\\,d\\mu.$$ Proof idea: $g_n = \\inf_{k \\ge n} f_k$ increases to $\\liminf f_n$; apply MCT and note $\\int g_n \\le \\int f_k$ for $k \\ge n$.\n**Reverse Fatou.** If $f_n \\le g$ with $g$ integrable, $\\limsup\\int f_n \\le \\int\\limsup f_n$.'),
     ('Worked example: strict inequality', 'Three ways mass escapes:\n- Concentration: $f_n = n\\mathbf{1}_{(0, 1/n)}$. $\\int f_n = 1$, $\\liminf f_n = 0$.\n- Escape to infinity: $f_n = \\mathbf{1}_{[n, n + 1]}$. $\\int f_n = 1$, $\\liminf f_n = 0$.\n- Oscillation: $f_n$ alternates between $\\mathbf{1}_{[0, 1/2]}$ and $\\mathbf{1}_{(1/2, 1]}$. $\\int f_n = \\frac12$, $\\liminf f_n = 0$.\nIn all three, $0 = \\int\\liminf f_n < \\liminf\\int f_n$.'),
     ('Why the sign condition matters', 'For $f_n = -n\\mathbf{1}_{(0, 1/n)}$, $\\int\\liminf f_n = 0 > -1 = \\liminf\\int f_n$. Fatou needs $f_n \\ge 0$ (or $f_n \\ge -g$ with $g$ integrable).\nTypical use: if $f_n \\to f$ a.e., $f_n \\ge 0$ and $\\int f_n \\le M$, then $\\int f \\le M$. Fatou is also the main step in proving the dominated convergence theorem.')],
    ['Using Fatou to conclude equality.', 'Getting the inequality backwards (the liminf of integrals is the bigger side).', 'Applying it to functions that can be negative.'],
    '$f_n \\ge 0$: $\\int\\liminf f_n \\le \\liminf\\int f_n$.\nStrict examples: spikes, sliding bumps, oscillation.\nProof: MCT on $\\inf_{k \\ge n} f_k$.\nReverse Fatou needs an integrable upper bound.')


# ================================================================== 8. dominated convergence theorem
DCT_TF = [
    ('If $f_n \\to f$ a.e. and $|f_n| \\le g$ for all $n$ with $g$ integrable, then $\\int f_n \\to \\int f$.', True, 'That is the dominated convergence theorem.'),
    ('In the dominated convergence theorem the dominating function $g$ is allowed to depend on $n$.', False, 'One fixed integrable $g$ must work for every $n$. With $g_n = f_n$ the hypothesis would be empty, and $f_n = n\\mathbf{1}_{(0, 1/n)}$ shows the conclusion fails.'),
    ('For $f_n = n\\mathbf{1}_{(0, 1/n)}$ on $[0, 1]$, the DCT applies with dominating function $g(x) = \\frac1x$.', False, 'It\'s true that $f_n \\le \\frac1x$, but $\\int_0^1\\frac{dx}{x} = \\infty$, so $g$ is not integrable. Indeed $\\int f_n = 1 \\not\\to 0$.'),
    ('On a finite measure space, if $|f_n| \\le M$ for all $n$ and $f_n \\to f$ a.e., then $\\int f_n \\to \\int f$.', True, 'This is the bounded convergence theorem: the constant $M$ is integrable when $\\mu(X) < \\infty$.'),
    ('Under the hypotheses of the DCT we even get $\\int|f_n - f|\\,d\\mu \\to 0$.', True, 'Apply the DCT to $|f_n - f| \\le 2g$, which tends to $0$ a.e.'),
    ('If $f_n \\to f$ pointwise on $\\mathbb{R}$ and every $f_n$ is integrable, then $\\int f_n \\to \\int f$.', False, '$f_n = \\mathbf{1}_{[n, n + 1]}$ tends to $0$ pointwise but $\\int f_n = 1$.'),
    ('On $[0, 1]$, $\\int_0^1 x^n\\,dx \\to 0$ can be justified by the DCT with $g = 1$.', True, '$|x^n| \\le 1$, the constant $1$ is integrable on $[0, 1]$, and $x^n \\to 0$ for $x \\in [0, 1)$, which is a.e.'),
]

DCT_PROOFS = [
    ('Prove the dominated convergence theorem: if $f_n \\to f$ a.e. and $|f_n| \\le g$ with $g$ integrable, then $f$ is integrable and $\\int f_n\\,d\\mu \\to \\int f\\,d\\mu$.',
     'Since $|f_n| \\le g$ and $f_n \\to f$ a.e., $|f| \\le g$ a.e., so $f$ is integrable. The functions $g + f_n$ and $g - f_n$ are nonnegative. By Fatou, $$\\int(g + f) = \\int\\liminf(g + f_n) \\le \\liminf\\int(g + f_n) = \\int g + \\liminf\\int f_n,$$ $$\\int(g - f) = \\int\\liminf(g - f_n) \\le \\liminf\\int(g - f_n) = \\int g - \\limsup\\int f_n.$$ Since $\\int g < \\infty$ we can cancel it: $\\int f \\le \\liminf\\int f_n$ and $\\limsup\\int f_n \\le \\int f$. Hence $\\lim\\int f_n = \\int f$.',
     'Apply Fatou twice, to $g + f_n$ and $g - f_n$, which are nonnegative because of the domination. Integrability of $g$ lets you cancel $\\int g$.'),
    ('Let $f: X \\times [a, b] \\to \\mathbb{R}$ be such that $x \\mapsto f(x, t)$ is measurable for each $t$, $t \\mapsto f(x, t)$ is continuous for each $x$, and $|f(x, t)| \\le g(x)$ with $g$ integrable. Prove that $F(t) = \\int f(x, t)\\,d\\mu(x)$ is continuous on $[a, b]$.',
     'Let $t_n \\to t$ in $[a, b]$. Then $f(x, t_n) \\to f(x, t)$ for every $x$ by continuity in $t$, and $|f(x, t_n)| \\le g(x)$ with $g$ integrable. By the dominated convergence theorem, $F(t_n) = \\int f(x, t_n)\\,d\\mu \\to \\int f(x, t)\\,d\\mu = F(t)$. Sequential continuity at every $t$ gives continuity.',
     'Continuity is a statement about sequences $t_n \\to t$, and each such sequence is a DCT problem with the same dominating function.'),
    ('Let $f(x, t)$ be integrable in $x$ for each $t \\in (a, b)$, differentiable in $t$ for each $x$, with $\\left|\\frac{\\partial f}{\\partial t}(x, t)\\right| \\le g(x)$ for all $t$, where $g$ is integrable. Prove that $F(t) = \\int f(x, t)\\,d\\mu(x)$ is differentiable and $F\'(t) = \\int\\frac{\\partial f}{\\partial t}(x, t)\\,d\\mu(x)$.',
     'Fix $t$ and let $h_n \\to 0$, $h_n \\ne 0$, $t + h_n \\in (a, b)$. Then $$\\frac{F(t + h_n) - F(t)}{h_n} = \\int\\frac{f(x, t + h_n) - f(x, t)}{h_n}\\,d\\mu(x).$$ The integrands converge to $\\partial_t f(x, t)$ for every $x$ (they are measurable as differences of measurable functions, and so is the limit). By the mean value theorem, each integrand equals $\\partial_t f(x, \\xi)$ for some $\\xi$ between $t$ and $t + h_n$, so it is bounded by $g(x)$. The DCT gives convergence to $\\int\\partial_t f(x, t)\\,d\\mu$. Since this holds for every sequence $h_n \\to 0$, $F\'(t)$ exists and equals that integral.',
     'Difference quotients are dominated thanks to the mean value theorem, so DCT lets you take the limit inside.'),
    ('Let $f \\in L^1(\\mu)$. Prove that for every $\\varepsilon > 0$ there is $\\delta > 0$ such that $\\mu(E) < \\delta$ implies $\\int_E|f|\\,d\\mu < \\varepsilon$ (absolute continuity of the integral).',
     'Let $f_N = \\min(|f|, N)$. Then $f_N \\uparrow |f|$, so by monotone convergence (or DCT with dominating function $|f|$) $\\int(|f| - f_N) \\to 0$. Choose $N$ with $\\int(|f| - f_N) < \\varepsilon/2$, and let $\\delta = \\varepsilon/(2N)$. If $\\mu(E) < \\delta$, $$\\int_E|f| = \\int_E(|f| - f_N) + \\int_E f_N \\le \\frac{\\varepsilon}{2} + N\\mu(E) < \\varepsilon.$$',
     'Split $|f|$ into a bounded part (small on small sets) and a tail that is small in integral by MCT/DCT.'),
]


def g_dct(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['lim', 'lim', 'tf'], 'dct1')
        if kind == 'tf':
            return tf_problem(r, 1, 'dct-tf', DCT_TF)
        form = r.choice(['exp', 'frac', 'sin', 'cos'])
        if form == 'exp':
            c = rnd(r, 1, 4)
            lim_f = sp.exp(-x)
            v = sp.integrate(lim_f, (x, 0, c))
            q = 'Find $\\displaystyle\\lim_{n \\to \\infty}\\int_0^{%d}\\left(1 + \\frac{x}{n}\\right)^{-n}dx$.' % c
            sol = 'Pointwise, $\\left(1 + \\frac{x}{n}\\right)^{-n} \\to e^{-x}$. Domination: $\\left(1 + \\frac{x}{n}\\right)^{-n} \\le 1$ for $x \\ge 0$, and the constant $1$ is integrable on $[0, %d]$. By the DCT the limit is $$\\int_0^{%d} e^{-x}\\,dx = %s \\approx %s$$' % (c, c, L(v), num_str(float(v), 5))
        elif form == 'frac':
            a = rnd(r, 1, 4)
            lim_f = x ** (a - 1)
            v = sp.integrate(lim_f, (x, 0, 1))
            q = 'Find $\\displaystyle\\lim_{n \\to \\infty}\\int_0^1\\frac{n x^{%d}}{1 + nx}\\,dx$.' % a
            q = q.replace('x^{1}', 'x')
            sol = 'For $x > 0$, $\\frac{nx^{%d}}{1 + nx} = \\frac{x^{%d}}{\\frac1n + x} \\to x^{%d}$. Domination: $\\frac{nx^{%d}}{1 + nx} \\le \\frac{nx^{%d}}{nx} = x^{%d} \\le 1$, integrable on $[0, 1]$. By the DCT the limit is $\\int_0^1 x^{%d}\\,dx = %s$.' % (a, a, a - 1, a, a, a - 1, a - 1, L(v))
            sol = sol.replace('x^{1}', 'x').replace('x^{0}', '1')
        elif form == 'sin':
            b = rnd(r, 1, 4)
            lim_f = 1 / (1 + b ** 2 * x ** 2)
            v = sp.integrate(lim_f, (x, 0, oo))
            q = 'Find $\\displaystyle\\lim_{n \\to \\infty}\\int_0^\\infty\\frac{n\\sin(x/n)}{x(1 + %sx^2)}\\,dx$.' % ('' if b == 1 else b ** 2)
            sol = 'For fixed $x > 0$, $n\\sin(x/n) = x\\cdot\\frac{\\sin(x/n)}{x/n} \\to x$, so the integrand tends to $\\frac{1}{1 + %sx^2}$. Domination: $|\\sin u| \\le |u|$ gives $|n\\sin(x/n)| \\le x$, so the integrand is at most $\\frac{1}{1 + %sx^2}$, which is integrable. By the DCT the limit is $$\\int_0^\\infty\\frac{dx}{1 + %sx^2} = %s$$' % (('' if b == 1 else b ** 2,) * 3 + (L(v),))
        else:
            b = rnd(r, 1, 5)
            lim_f = sp.exp(-b * x)
            v = sp.integrate(lim_f, (x, 0, oo))
            q = 'Find $\\displaystyle\\lim_{n \\to \\infty}\\int_0^\\infty e^{-%sx}\\cos\\left(\\frac{x}{n}\\right)dx$.' % ('' if b == 1 else b)
            sol = '$\\cos(x/n) \\to 1$ for every $x$, and $|e^{-%sx}\\cos(x/n)| \\le e^{-%sx}$, which is integrable on $[0, \\infty)$. By the DCT the limit is $\\int_0^\\infty e^{-%sx}\\,dx = %s$.' % (('' if b == 1 else b,) * 3 + (L(v),))
        return P(1, 'dct-lim', q, NUM(v), sol)
    kind = kind_of(tier, ['nx', 'diff', 'proof'], 'dct2')
    if kind == 'nx':
        form = r.choice(['pow', 'exp', 'quad'])
        if form == 'pow':
            k = rnd(r, 1, 4)
            g = 1 / (1 + x) ** k
        elif form == 'exp':
            c = rnd(r, -3, 3, (0,))
            g = sp.exp(c * x)
        else:
            c = rnd(r, 1, 4)
            g = 1 / (1 + c * x ** 2)
        v = g.subs(x, 1)
        gf = sp.lambdify(x, g, 'mpmath')
        I_n = lambda Nn: Nn * mpmath.quad(lambda s: s ** Nn * gf(s), [0, 0.99, 0.999, 1])
        num = 2 * I_n(4000) - I_n(2000)
        assert abs(num - float(v)) < 1e-3 * (1 + abs(float(v)))
        q = 'Find $\\displaystyle\\lim_{n \\to \\infty} n\\int_0^1 x^n\\,%s\\,dx$.' % (L(g) if form != 'pow' else '\\frac{1}{(1 + x)^{%d}}' % k).replace('{(1 + x)^{1}}', '{1 + x}')
        sol = 'The factor $n x^n$ piles up mass near $x = 1$, so no single dominating function works directly. Substitute $x = t^{1/n}$, $dx = \\frac1n t^{1/n - 1}dt$: $$n\\int_0^1 x^n g(x)\\,dx = \\int_0^1 t^{1/n}g(t^{1/n})\\,dt.$$ Now $t^{1/n} \\to 1$ for every $t \\in (0, 1]$, so the integrand tends to $g(1)$, and it is bounded by $\\max_{[0,1]}|g|$, an integrable constant on $[0, 1]$. By the DCT the limit is $g(1) = %s$.' % L(v)
        return P(2, 'dct-nx', q, NUM(v), sol)
    if kind == 'diff':
        form = r.choice(['pow', 'gauss', 'cos'])
        tpar = sp.Symbol('t', positive=True)
        if form == 'pow':
            t0 = sp.Integer(rnd(r, 0, 5))
            F = sp.integrate(x ** tpar, (x, 0, 1))
            v = sp.diff(F, tpar).subs(tpar, t0)
            direct = sp.integrate(x ** t0 * sp.log(x), (x, 0, 1))
            q = 'Let $F(t) = \\displaystyle\\int_0^1 x^{t}\\,dx$ for $t > -1$. Find $F\'(%d)$ by differentiating under the integral sign.' % t0
            sol = 'Differentiate inside: $F\'(t) = \\int_0^1 x^t\\ln x\\,dx$. (Justified near $t_0 = %d$: for $t \\ge %s$, $|x^t\\ln x| \\le x^{%s}|\\ln x|$, which is integrable on $(0, 1]$; this is the DCT through the mean value theorem.) Since $F(t) = \\frac{1}{t + 1}$, $F\'(t) = -\\frac{1}{(t + 1)^2}$, so $F\'(%d) = %s$.' % (t0, L(t0 - R(1, 2)), L(t0 - R(1, 2)), t0, L(v))
        elif form == 'gauss':
            t0 = sp.Integer(r.choice([1, 4, 9, 16]))
            F = sp.integrate(sp.exp(-tpar * x ** 2), (x, 0, oo))
            v = sp.diff(F, tpar).subs(tpar, t0)
            direct = sp.integrate(-x ** 2 * sp.exp(-t0 * x ** 2), (x, 0, oo))
            q = 'Let $F(t) = \\displaystyle\\int_0^\\infty e^{-tx^2}\\,dx$ for $t > 0$. Find $F\'(%d)$.' % t0
            sol = 'Differentiating under the integral (dominated near $t_0$ by $x^2e^{-t_0x^2/2}$, integrable): $F\'(t) = -\\int_0^\\infty x^2e^{-tx^2}\\,dx$. Or use the closed form $F(t) = \\frac{\\sqrt{\\pi}}{2}t^{-1/2}$, so $F\'(t) = -\\frac{\\sqrt{\\pi}}{4}t^{-3/2}$ and $F\'(%d) = %s \\approx %s$.' % (t0, L(v), num_str(float(v), 5))
        else:
            t0 = sp.Integer(rnd(r, 0, 4))
            F = sp.integrate(sp.exp(-x) * sp.cos(tpar * x), (x, 0, oo))
            v = sp.diff(F, tpar).subs(tpar, t0)
            direct = sp.integrate(-x * sp.exp(-x) * sp.sin(t0 * x), (x, 0, oo))
            q = 'Let $F(t) = \\displaystyle\\int_0^\\infty e^{-x}\\cos(tx)\\,dx$. Find $F\'(%d)$.' % t0
            sol = 'The $t$-derivative of the integrand is $-xe^{-x}\\sin(tx)$, bounded by $xe^{-x}$ for every $t$, which is integrable. So $F\'(t) = -\\int_0^\\infty xe^{-x}\\sin(tx)\\,dx$. With $F(t) = \\frac{1}{1 + t^2}$ we get $F\'(t) = -\\frac{2t}{(1 + t^2)^2}$, so $F\'(%d) = %s$.' % (t0, L(v))
        assert abs(float(sp.N(direct - v))) < 1e-10
        return P(2, 'dct-diff', q, NUM(v), sol)
    return proof_problem(r, 2, 'dct-proof', DCT_PROOFS)


L_DCT = lesson(
    'The dominated convergence theorem is the everyday tool for moving a limit inside an integral. The price is one integrable function that sits above every $|f_n|$.',
    [('The theorem', '**DCT.** If $f_n \\to f$ a.e. and there is an integrable $g$ with $|f_n| \\le g$ for all $n$, then $f$ is integrable and $$\\lim_{n \\to \\infty}\\int f_n\\,d\\mu = \\int f\\,d\\mu, \\quad\\text{in fact}\\quad \\int|f_n - f|\\,d\\mu \\to 0.$$ Proof: Fatou applied to $g + f_n \\ge 0$ and $g - f_n \\ge 0$.\n**Bounded convergence:** on a finite measure space, $|f_n| \\le M$ is enough.'),
     ('How to use it', '1. Find the pointwise limit $f$.\n2. Find one integrable $g$ with $|f_n| \\le g$ for every $n$ (bounds like $|\\sin u| \\le |u|$, $(1 + x/n)^{-n} \\le 1$, $\\frac{nx}{1 + nx} \\le 1$ are typical).\n3. Conclude $\\int f_n \\to \\int f$ and compute.\nExample: $\\int_0^\\infty\\frac{n\\sin(x/n)}{x(1 + x^2)}dx$. Pointwise limit $\\frac{1}{1 + x^2}$, dominated by $\\frac{1}{1 + x^2}$ itself. Limit $= \\frac{\\pi}{2}$.'),
     ('Differentiating under the integral', 'If $|\\partial_t f(x, t)| \\le g(x)$ with $g$ integrable, then $\\frac{d}{dt}\\int f(x, t)\\,dx = \\int\\partial_t f(x, t)\\,dx$. Example: $F(t) = \\int_0^1 x^t\\,dx = \\frac{1}{t + 1}$ gives $\\int_0^1 x^t\\ln x\\,dx = -\\frac{1}{(t + 1)^2}$.'),
     ('When it fails', '- $f_n = n\\mathbf{1}_{(0, 1/n)}$: the smallest possible dominating function is about $\\frac1x$, not integrable; $\\int f_n = 1 \\not\\to 0$.\n- $f_n = \\mathbf{1}_{[n, n + 1]}$: the best dominator is $\\mathbf{1}_{[1, \\infty)}$, not integrable.\nSometimes a substitution rescues it: $n\\int_0^1 x^n g(x)\\,dx = \\int_0^1 t^{1/n}g(t^{1/n})\\,dt \\to g(1)$.')],
    ['Letting the dominating function depend on $n$.', 'Choosing a dominating function that isn\'t integrable (like $\\frac1x$ near $0$).', 'Forgetting to check pointwise (a.e.) convergence before applying the theorem.'],
    '$f_n \\to f$ a.e., $|f_n| \\le g \\in L^1 \\Rightarrow \\int f_n \\to \\int f$.\nOne $g$ for all $n$.\nProof: Fatou on $g \\pm f_n$.\nAlso gives continuity and differentiation of parameter integrals.')


# ================================================================== 9. Lp spaces
LP_PROOFS = [
    ('Let $\\mu(X) < \\infty$ and $1 \\le p < q < \\infty$. Prove that $L^q(\\mu) \\subseteq L^p(\\mu)$ with $\\|f\\|_p \\le \\mu(X)^{1/p - 1/q}\\|f\\|_q$.',
     'Apply Hölder\'s inequality to $|f|^p \\cdot 1$ with the exponents $r = q/p > 1$ and $r\' = \\frac{r}{r - 1} = \\frac{q}{q - p}$: $$\\int|f|^p = \\int|f|^p\\cdot 1 \\le \\left(\\int|f|^q\\right)^{p/q}\\left(\\int 1\\right)^{1 - p/q} = \\|f\\|_q^p\\,\\mu(X)^{1 - p/q}.$$ Taking $p$th roots: $\\|f\\|_p \\le \\mu(X)^{1/p - 1/q}\\|f\\|_q$. In particular $f \\in L^q \\Rightarrow f \\in L^p$.',
     'Hölder against the constant function $1$, with exponent $q/p$. Finite measure makes $\\int 1$ finite.'),
    ('Let $1 \\le p < q \\le \\infty$. Prove that $\\ell^p \\subseteq \\ell^q$ and $\\|a\\|_q \\le \\|a\\|_p$ for sequences.',
     'If $\\|a\\|_p = 0$ there\'s nothing to prove; otherwise by homogeneity assume $\\|a\\|_p = 1$. Then $\\sum|a_n|^p = 1$, so $|a_n| \\le 1$ for all $n$, which gives $\\|a\\|_\\infty \\le 1$ and, for $q < \\infty$, $|a_n|^q \\le |a_n|^p$. Summing, $\\sum|a_n|^q \\le \\sum|a_n|^p = 1$, so $\\|a\\|_q \\le 1 = \\|a\\|_p$. For general $a$ apply this to $a/\\|a\\|_p$.',
     'Normalize so that every term is at most $1$; then bigger exponents make terms smaller. (On sequences the inclusions go the opposite way from finite measure spaces.)'),
    ('Let $\\mu(X) < \\infty$ and $f \\in L^\\infty(\\mu)$. Prove that $\\lim_{p \\to \\infty}\\|f\\|_p = \\|f\\|_\\infty$.',
     'Upper bound: $|f| \\le \\|f\\|_\\infty$ a.e., so $\\|f\\|_p \\le \\|f\\|_\\infty\\mu(X)^{1/p} \\to \\|f\\|_\\infty$; hence $\\limsup_p\\|f\\|_p \\le \\|f\\|_\\infty$.\nLower bound: let $0 < t < \\|f\\|_\\infty$ and $E = \\{|f| > t\\}$, which has $\\mu(E) > 0$ by definition of the essential sup. Then $\\|f\\|_p \\ge \\left(\\int_E t^p\\right)^{1/p} = t\\mu(E)^{1/p} \\to t$. So $\\liminf_p\\|f\\|_p \\ge t$ for every such $t$, hence $\\ge \\|f\\|_\\infty$.',
     'Squeeze. Above: replace $|f|$ by its essential sup. Below: the set where $|f| > t$ has positive measure, and $\\mu(E)^{1/p} \\to 1$.'),
    ('Prove that $L^p(\\mu)$ is complete for $1 \\le p < \\infty$ (Riesz–Fischer).',
     'Let $(f_n)$ be Cauchy in $L^p$. Choose $n_1 < n_2 < \\cdots$ with $\\|f_{n_{k+1}} - f_{n_k}\\|_p < 2^{-k}$. Put $G = |f_{n_1}| + \\sum_k|f_{n_{k+1}} - f_{n_k}|$. By Minkowski and monotone convergence, $\\|G\\|_p \\le \\|f_{n_1}\\|_p + \\sum_k 2^{-k} < \\infty$, so $G < \\infty$ a.e. Hence the series $f_{n_1} + \\sum_k(f_{n_{k+1}} - f_{n_k})$ converges absolutely a.e.; its partial sums are $f_{n_k}$, so $f_{n_k} \\to f$ a.e. for some measurable $f$, and $|f_{n_k}| \\le G$, $|f| \\le G$. Then $|f_{n_k} - f|^p \\le (2G)^p$, integrable, so by the DCT $\\|f_{n_k} - f\\|_p \\to 0$. Finally a Cauchy sequence with a convergent subsequence converges: $\\|f_n - f\\|_p \\le \\|f_n - f_{n_k}\\|_p + \\|f_{n_k} - f\\|_p$, and both terms are small for large $n, k$.',
     'Extract a fast Cauchy subsequence so the telescoping series converges absolutely a.e.; the sum of absolute values is an $L^p$ dominating function, and DCT finishes.'),
]


def g_lp(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['norm', 'mem', 'norm'], 'lp1')
        if kind == 'norm':
            form = r.choice(['pow', 'step'])
            p = r.choice([1, 2, 3, 4, R(3, 2)])
            if form == 'pow':
                a = r.choice([1, 2, 3, R(1, 2)])
                v = sp.integrate(x ** (a * p), (x, 0, 1)) ** (1 / sp.nsimplify(p))
                q = 'Compute $\\|f\\|_{%s}$ for $f(x) = x^{%s}$ on $[0, 1]$ (Lebesgue measure).' % (L(p), L(a))
                q = q.replace('x^{1}', 'x')
                sol = '$\\|f\\|_p = \\left(\\int_0^1|x^{%s}|^{p}\\,dx\\right)^{1/p} = \\left(\\int_0^1 x^{%s}\\,dx\\right)^{1/%s} = \\left(\\frac{1}{%s}\\right)^{1/%s} = %s$' % (L(a), L(a * p), L(p), L(a * p + 1), L(p), L(v))
                sol += (' $\\approx %s$' % num_str(float(v), 5)) if not v.is_Rational else ''
            else:
                c1, c2 = rnd(r, 1, 4), rnd(r, -4, 4, (0,))
                a = rnd(r, 1, 3)
                b = a + rnd(r, 1, 3)
                v = (abs(c1) ** p * a + abs(c2) ** p * (b - a)) ** (1 / sp.nsimplify(p))
                q = 'Let $f = %d$ on $[0, %d]$ and $f = %d$ on $(%d, %d]$. Compute $\\|f\\|_{%s}$ on $[0, %d]$.' % (c1, a, c2, a, b, L(p), b)
                sol = '$\\|f\\|_{%s}^{%s} = |%d|^{%s}\\cdot %d + |%d|^{%s}\\cdot %d = %s$, so $\\|f\\|_{%s} = %s$' % (L(p), L(p), c1, L(p), a, c2, L(p), b - a, L(v ** p), L(p), L(v))
                sol += (' $\\approx %s$.' % num_str(float(v), 5)) if not v.is_Rational else '.'
            return P(1, 'lp-norm', q, NUM(v), sol)
        a = R(rnd(r, 1, 5), rnd(r, 2, 6))
        if a >= 1:
            return None
        where = r.choice(['zero', 'inf'])
        v = 1 / a
        if where == 'zero':
            q = 'Let $f(x) = x^{-%s}$ on $(0, 1)$. There is a number $p_0$ such that $f \\in L^p(0, 1)$ exactly when $1 \\le p < p_0$. Find $p_0$.' % L(a)
            sol = '$\\int_0^1 x^{-%sp}\\,dx$ is finite exactly when the exponent $%sp < 1$, i.e. $p < %s$. So $p_0 = %s$. Near $0$, small exponents are what you need: blow-ups get worse as $p$ grows.' % (L(a), L(a), L(v), L(v))
        else:
            q = 'Let $f(x) = x^{-%s}$ on $(1, \\infty)$. There is a number $p_0$ such that $f \\in L^p(1, \\infty)$ exactly when $p > p_0$. Find $p_0$.' % L(a)
            sol = '$\\int_1^\\infty x^{-%sp}\\,dx$ is finite exactly when $%sp > 1$, i.e. $p > %s$. So $p_0 = %s$. At infinity, large exponents help: slow decay gets punished less when you raise to a big power... more precisely, $|f|^p$ decays faster for larger $p$.' % (L(a), L(a), L(v), L(v))
            sol = sol.replace(' slow decay gets punished less when you raise to a big power... more precisely,', '')
        return P(1, 'lp-mem', q, NUM(v), sol)
    kind = kind_of(tier, ['ess', 'incl', 'proof'], 'lp2')
    if kind == 'ess':
        form = r.choice(['rat', 'lim'])
        if form == 'rat':
            lo, hi = sorted(r.sample(range(-3, 5), 2))
            g = r.choice([x ** 2, x ** 2 - 2 * x, 3 - x ** 2, x ** 3])
            M = rnd(r, 50, 500)
            vals = [abs(g.subs(x, t)) for t in [lo, hi]] + [abs(g.subs(x, c)) for c in sp.solve(sp.diff(g, x), x) if lo < c < hi]
            v = max(vals)
            q = 'Let $f(x) = %d$ for rational $x$ and $f(x) = %s$ for irrational $x$, on $[%d, %d]$. Find $\\|f\\|_\\infty$.' % (M, L(g), lo, hi)
            sol = 'The essential supremum ignores null sets, and $\\mathbb{Q}$ is null. So $\\|f\\|_\\infty = \\|%s\\|_\\infty$ on $[%d, %d]$, which for a continuous function is $\\max|%s|$ over the interval. Check the endpoints and critical points: the largest value of $|%s|$ is $%s$. (Not $%d$: that value is only taken on a null set.)' % (L(g), lo, hi, L(g), L(g), L(v), M)
            return P(2, 'lp-ess', q, NUM(v), sol)
        c = rnd(r, 1, 6)
        k = rnd(r, 1, 4)
        Lb = rnd(r, 1, 3)
        v = sp.Integer(c * Lb ** k)
        q = 'Let $f(x) = %sx^{%d}$ on $[0, %d]$. Find $\\displaystyle\\lim_{p \\to \\infty}\\|f\\|_p$.' % ('' if c == 1 else c, k, Lb)
        q = q.replace('x^{1}', 'x')
        pp = sp.Symbol('p', positive=True)
        normp = (sp.Integer(c) ** pp * sp.Integer(Lb) ** (k * pp + 1) / (k * pp + 1)) ** (1 / pp)
        assert sp.limit(normp, pp, oo) == v
        kp = 'p' if k == 1 else '%dp' % k
        sol = 'On a finite measure space $\\|f\\|_p \\to \\|f\\|_\\infty$. Directly: $$\\|f\\|_p = \\left(\\int_0^{%d}%d^{p}x^{%s}\\,dx\\right)^{1/p} = %s\\left(\\frac{%d}{%s + 1}\\right)^{1/p} \\to %s,$$ since $\\left(\\frac{%d}{%s + 1}\\right)^{1/p} \\to 1$. That\'s the maximum of $|f|$ on $[0, %d]$.' % (Lb, c, kp, L(v), Lb, kp, L(v), Lb, kp, Lb)
        sol = sol.replace('1^{p}', '1')
        return P(2, 'lp-ess', q, NUM(v), sol)
    if kind == 'incl':
        Lb = rnd(r, 2, 9)
        p, q_ = sorted(r.sample([1, 2, 3, 4, 6], 2))
        v = sp.Integer(Lb) ** (R(1, p) - R(1, q_))
        q = 'On $[0, %d]$ with Lebesgue measure, find the smallest constant $C$ such that $\\|f\\|_{%d} \\le C\\|f\\|_{%d}$ for every $f$.' % (Lb, p, q_)
        sol = 'Hölder with exponent $\\frac{%d}{%d}$ against the constant $1$ gives $\\|f\\|_{%d} \\le \\lambda([0, %d])^{1/%d - 1/%d}\\|f\\|_{%d} = %d^{%s}\\|f\\|_{%d}$. Equality holds for constant $f$ (Hölder is sharp when $|f|^{%d}$ is proportional to $1$), so this is the best constant: $C = %s \\approx %s$.' % (
            q_, p, p, Lb, p, q_, q_, Lb, L(R(1, p) - R(1, q_)), q_, p, L(v), num_str(float(v), 5))
        return P(2, 'lp-incl', q, NUM(v), sol)
    return proof_problem(r, 2, 'lp-proof', LP_PROOFS)


L_LP = lesson(
    '$L^p$ spaces collect the functions whose $p$th power is integrable. They are the natural complete normed spaces for analysis, and they nest in ways that depend on whether the measure is finite.',
    [('Definitions', 'For $1 \\le p < \\infty$: $\\|f\\|_p = \\left(\\int|f|^p\\,d\\mu\\right)^{1/p}$, and $L^p$ is the set of measurable $f$ with $\\|f\\|_p < \\infty$, where functions equal a.e. are identified.\n$\\|f\\|_\\infty = \\operatorname{ess\\,sup}|f| = \\inf\\{M : |f| \\le M \\text{ a.e.}\\}$.\nWith these norms each $L^p$ is a **Banach space** (Riesz–Fischer), and $L^2$ is a Hilbert space.'),
     ('Worked example', 'For $f(x) = x^{-1/3}$: on $(0, 1)$, $\\int_0^1 x^{-p/3}dx < \\infty$ iff $p < 3$, so $f \\in L^p(0, 1)$ exactly for $p < 3$. On $(1, \\infty)$, $\\int_1^\\infty x^{-p/3}dx < \\infty$ iff $p > 3$.\nNorms: $\\|x\\|_{L^2(0,1)} = \\left(\\int_0^1 x^2\\right)^{1/2} = \\frac{1}{\\sqrt3}$. And if $f = x^2$ except $f = 1000$ on $\\mathbb{Q}$, then $\\|f\\|_{L^\\infty(0, 1)} = 1$.'),
     ('Inclusions', '- Finite measure: $L^q \\subseteq L^p$ for $p < q$, with $\\|f\\|_p \\le \\mu(X)^{1/p - 1/q}\\|f\\|_q$. (Local blow-ups are the obstruction, and big $p$ punishes them more.)\n- Sequences: $\\ell^p \\subseteq \\ell^q$ for $p < q$. (Slow decay is the obstruction, and big $p$ helps.)\n- On $\\mathbb{R}$, neither inclusion holds: $\\frac{1}{1 + |x|}$ is in $L^2$ but not $L^1$; $x^{-1/2}\\mathbf{1}_{(0,1)}$ is in $L^1$ but not $L^2$.\n- Finite measure: $\\|f\\|_p \\to \\|f\\|_\\infty$ as $p \\to \\infty$.')],
    ['Forgetting that elements of $L^p$ are equivalence classes, so changing $f$ on a null set changes nothing (including $\\|f\\|_\\infty$).', 'Assuming $L^q \\subseteq L^p$ on infinite measure spaces.', 'Computing $\\|f\\|_\\infty$ as the plain supremum.'],
    '$\\|f\\|_p = (\\int|f|^p)^{1/p}$; $\\|f\\|_\\infty$ = essential sup.\n$L^p$ is a Banach space; $L^2$ is Hilbert.\nFinite measure: bigger $p$, smaller space.\nSequences: bigger $p$, bigger space.')


# ================================================================== 10. Holder and Minkowski
HM_PROOFS = [
    ('Prove Young\'s inequality: if $a, b \\ge 0$ and $1 < p < \\infty$ with $\\frac1p + \\frac1q = 1$, then $ab \\le \\frac{a^p}{p} + \\frac{b^q}{q}$, with equality iff $a^p = b^q$.',
     'If $a = 0$ or $b = 0$ it is clear. Otherwise write $a^p = e^s$, $b^q = e^t$. Since $\\exp$ is convex and $\\frac1p + \\frac1q = 1$, $$ab = e^{s/p + t/q} \\le \\frac1p e^s + \\frac1q e^t = \\frac{a^p}{p} + \\frac{b^q}{q}.$$ Since $\\exp$ is strictly convex, equality holds iff $s = t$, i.e. $a^p = b^q$.',
     'Take logs: $ab$ is the exponential of a convex combination of $\\ln(a^p)$ and $\\ln(b^q)$; convexity of $\\exp$ does the rest.'),
    ('Prove Hölder\'s inequality: for $1 < p < \\infty$ and $\\frac1p + \\frac1q = 1$, $\\int|fg|\\,d\\mu \\le \\|f\\|_p\\|g\\|_q$.',
     'If $\\|f\\|_p = 0$ then $f = 0$ a.e. and both sides vanish; similarly for $g$. If either norm is infinite there\'s nothing to prove. Otherwise let $F = |f|/\\|f\\|_p$ and $G = |g|/\\|g\\|_q$, so $\\int F^p = \\int G^q = 1$. By Young\'s inequality pointwise, $FG \\le \\frac{F^p}{p} + \\frac{G^q}{q}$. Integrating, $\\int FG \\le \\frac1p + \\frac1q = 1$, i.e. $\\int|fg| \\le \\|f\\|_p\\|g\\|_q$.',
     'Normalize both functions to have norm $1$, apply Young pointwise, integrate.'),
    ('Prove Minkowski\'s inequality: $\\|f + g\\|_p \\le \\|f\\|_p + \\|g\\|_p$ for $1 \\le p < \\infty$.',
     '$p = 1$ is the triangle inequality integrated. Let $p > 1$, $q = \\frac{p}{p - 1}$, and assume $\\|f\\|_p, \\|g\\|_p < \\infty$. Then $f + g \\in L^p$ since $|f + g|^p \\le 2^{p}\\max(|f|, |g|)^p \\le 2^p(|f|^p + |g|^p)$. Now $$\\int|f + g|^p \\le \\int|f||f + g|^{p-1} + \\int|g||f + g|^{p-1}.$$ By Hölder each term is at most $\\|f\\|_p\\left(\\int|f + g|^{(p-1)q}\\right)^{1/q} = \\|f\\|_p\\|f + g\\|_p^{p-1}$ (since $(p - 1)q = p$), and similarly with $g$. So $\\|f + g\\|_p^p \\le (\\|f\\|_p + \\|g\\|_p)\\|f + g\\|_p^{p-1}$. If $\\|f + g\\|_p = 0$ we are done; otherwise divide by $\\|f + g\\|_p^{p-1}$.',
     'Split $|f + g|^p = |f + g|\\cdot|f + g|^{p-1}$, use the pointwise triangle inequality, then Hölder with $(p - 1)q = p$.'),
    ('Let $1 \\le p < r < q \\le \\infty$ and $\\frac1r = \\frac{\\theta}{p} + \\frac{1 - \\theta}{q}$ with $\\theta \\in (0, 1)$. Prove the interpolation inequality $\\|f\\|_r \\le \\|f\\|_p^{\\theta}\\|f\\|_q^{1 - \\theta}$.',
     'Case $q < \\infty$. Write $|f|^r = |f|^{\\theta r}|f|^{(1-\\theta)r}$ and apply Hölder with exponents $s = \\frac{p}{\\theta r}$ and $s\' = \\frac{q}{(1 - \\theta)r}$, which are conjugate because $\\frac{\\theta r}{p} + \\frac{(1 - \\theta)r}{q} = 1$: $$\\int|f|^r \\le \\left(\\int|f|^p\\right)^{\\theta r/p}\\left(\\int|f|^q\\right)^{(1-\\theta)r/q} = \\|f\\|_p^{\\theta r}\\|f\\|_q^{(1-\\theta)r}.$$ Take $r$th roots. Case $q = \\infty$: then $\\frac1r = \\frac{\\theta}{p}$ and $\\int|f|^r \\le \\|f\\|_\\infty^{r - p}\\int|f|^p$, so $\\|f\\|_r \\le \\|f\\|_p^{p/r}\\|f\\|_\\infty^{1 - p/r}$, which is the claim with $\\theta = p/r$.',
     'Split the power $r$ into two pieces matched to $p$ and $q$; the defining relation for $\\theta$ is exactly the condition that the Hölder exponents are conjugate.'),
]


def g_holder(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['conj', 'bound', 'bound'], 'hm1')
        if kind == 'conj':
            p = r.choice([R(3, 2), sp.Integer(3), sp.Integer(4), R(5, 4), R(4, 3), sp.Integer(5), R(5, 2), R(7, 3), sp.Integer(6)])
            v = p / (p - 1)
            assert sp.simplify(1 / p + 1 / v - 1) == 0
            q = 'Find the conjugate exponent $q$ of $p = %s$, meaning $\\frac{1}{p} + \\frac{1}{q} = 1$.' % L(p)
            sol = '$\\frac1q = 1 - \\frac1p = 1 - %s = %s$, so $q = %s$. (Equivalently $q = \\frac{p}{p - 1}$.)' % (L(1 / p), L(1 - 1 / p), L(v))
            return P(1, 'hm-conj', q, NUM(v), sol)
        a, b = r.choice([1, 2, 3, R(1, 2)]), r.choice([1, 2, 3, R(1, 2)])
        p = r.choice([sp.Integer(2), sp.Integer(3), R(3, 2), sp.Integer(4)])
        qq = p / (p - 1)
        nf = (1 / (a * p + 1)) ** (1 / p)
        ng = (1 / (b * qq + 1)) ** (1 / qq)
        v = sp.nsimplify(nf * ng)
        actual = sp.Integer(1) / (a + b + 1)
        assert float(actual) <= float(v) + 1e-12
        q = 'Use Hölder\'s inequality with $p = %s$ to bound $\\displaystyle\\int_0^1 x^{%s}\\cdot x^{%s}\\,dx \\le \\|x^{%s}\\|_{p}\\,\\|x^{%s}\\|_{q}$. Compute the right-hand side.' % (L(p), L(a), L(b), L(a), L(b))
        q = q.replace('x^{1}', 'x')
        sol = 'The conjugate exponent is $q = %s$.\n- $\\|x^{%s}\\|_{%s} = \\left(\\int_0^1 x^{%s}\\,dx\\right)^{1/p} = \\left(%s\\right)^{%s}$\n- $\\|x^{%s}\\|_{%s} = \\left(\\int_0^1 x^{%s}\\,dx\\right)^{1/q} = \\left(%s\\right)^{%s}$\nProduct: $%s \\approx %s$. (The true value is $\\int_0^1 x^{%s}\\,dx = %s \\approx %s$, which is indeed smaller.)' % (
            L(qq), L(a), L(p), L(a * p), L(1 / (a * p + 1)), L(1 / p), L(b), L(qq), L(b * qq), L(1 / (b * qq + 1)), L(1 / qq), L(v), num_str(float(v), 5), L(a + b), L(actual), num_str(float(actual), 5))
        sol = sol.replace('x^{1}', 'x')
        return P(1, 'hm-bound', q, NUM(v), sol)
    kind = kind_of(tier, ['dual', 'mink', 'proof'], 'hm2')
    if kind == 'dual':
        a = r.choice([1, 2, 3, R(1, 2)])
        p = r.choice([sp.Integer(2), sp.Integer(3), R(3, 2), sp.Integer(4)])
        qq = p / (p - 1)
        v = sp.nsimplify((1 / (a * qq + 1)) ** (1 / qq))
        q = 'Find $\\displaystyle\\sup\\left\\{\\int_0^1 x^{%s}f(x)\\,dx : \\|f\\|_{%s} \\le 1\\right\\}$.' % (L(a), L(p))
        q = q.replace('x^{1}', 'x')
        sol = 'By Hölder, $\\int_0^1 x^{%s}f \\le \\|x^{%s}\\|_q\\|f\\|_{%s} \\le \\|x^{%s}\\|_q$ with $q = %s$. Equality is attained by $f = c\\,x^{%s(q - 1)}$ normalized to $\\|f\\|_{%s} = 1$ (Hölder is sharp when $|f|^p$ is proportional to $|g|^q$). So the supremum is $$\\|x^{%s}\\|_{%s} = \\left(\\int_0^1 x^{%s}\\,dx\\right)^{1/%s} = %s \\approx %s$$ This is the duality $(L^p)^* = L^q$ in action: the norm of the functional $f \\mapsto \\int gf$ is $\\|g\\|_q$.' % (
            L(a), L(a), L(p), L(a), L(qq), L(a), L(p), L(a), L(qq), L(a * qq), L(qq), L(v), num_str(float(v), 5))
        sol = sol.replace('x^{1}', 'x')
        return P(2, 'hm-dual', q, NUM(v), sol)
    if kind == 'mink':
        c = rnd(r, 1, 4)
        k = rnd(r, 1, 3)
        g = c * x ** k
        n1 = sp.Integer(1)
        n2 = sp.sqrt(sp.integrate(g ** 2, (x, 0, 1)))
        n12 = sp.sqrt(sp.integrate((1 + g) ** 2, (x, 0, 1)))
        v = sp.nsimplify(sp.simplify(n1 + n2 - n12))
        assert float(v) >= 0
        q = 'On $[0, 1]$ let $f = 1$ and $g(x) = %s$. Compute $\\|f\\|_2 + \\|g\\|_2 - \\|f + g\\|_2$ (Minkowski says it\'s $\\ge 0$).' % L(g)
        sol = '- $\\|f\\|_2 = 1$.\n- $\\|g\\|_2 = \\left(\\int_0^1 %s\\,dx\\right)^{1/2} = %s$.\n- $\\|f + g\\|_2 = \\left(\\int_0^1 (1 + %s)^2\\,dx\\right)^{1/2} = %s$.\nDifference: $%s \\approx %s$. It\'s positive but small, because $f$ and $g$ are both nonnegative and "point in similar directions"; Minkowski is an equality only when one function is a nonnegative multiple of the other.' % (
            L(g ** 2), L(n2), L(g), L(n12), L(v), num_str(float(v), 5))
        return P(2, 'hm-mink', q, NUM(v), sol)
    return proof_problem(r, 2, 'hm-proof', HM_PROOFS)


L_HOLDER = lesson(
    'Hölder\'s inequality is how you bound an integral of a product. Minkowski\'s inequality is the triangle inequality for $L^p$, the fact that makes $\\|\\cdot\\|_p$ a norm.',
    [('Hölder', 'If $1 \\le p, q \\le \\infty$ are **conjugate**, $\\frac1p + \\frac1q = 1$ (so $q = \\frac{p}{p - 1}$), then $$\\int|fg|\\,d\\mu \\le \\|f\\|_p\\,\\|g\\|_q.$$ $p = q = 2$ is Cauchy–Schwarz. Equality (for $1 < p < \\infty$) iff $|f|^p$ and $|g|^q$ are proportional. Proof: normalize and apply Young\'s inequality $ab \\le \\frac{a^p}{p} + \\frac{b^q}{q}$.'),
     ('Minkowski', 'For $1 \\le p \\le \\infty$: $$\\|f + g\\|_p \\le \\|f\\|_p + \\|g\\|_p.$$ Proof: $|f + g|^p \\le |f||f + g|^{p-1} + |g||f + g|^{p-1}$, then Hölder on each term with $(p - 1)q = p$.\nFor $0 < p < 1$ it fails, which is why $L^p$ is only a quasi-normed space there.'),
     ('Worked example', 'Bound $\\int_0^1 x\\cdot x^2\\,dx$ with $p = 2$: $\\|x\\|_2 = \\frac{1}{\\sqrt3}$, $\\|x^2\\|_2 = \\frac{1}{\\sqrt5}$, product $\\frac{1}{\\sqrt{15}} \\approx 0.258$. The true value is $\\frac14$, very close, because $x$ and $x^2$ are nearly proportional.\nDuality: $\\sup\\{\\int_0^1 x f : \\|f\\|_2 \\le 1\\} = \\|x\\|_2 = \\frac{1}{\\sqrt3}$, attained at $f = \\sqrt3\\,x$.'),
     ('Uses', '- $L^q \\subseteq L^p$ on finite measure spaces ($p < q$).\n- Interpolation: $\\|f\\|_r \\le \\|f\\|_p^\\theta\\|f\\|_q^{1 - \\theta}$ when $\\frac1r = \\frac{\\theta}{p} + \\frac{1 - \\theta}{q}$.\n- Norms of functionals: $\\sup_{\\|f\\|_p \\le 1}\\int gf = \\|g\\|_q$.')],
    ['Using exponents that aren\'t conjugate.', 'Forgetting the absolute values: Hölder bounds $\\int|fg|$.', 'Expecting Minkowski for $p < 1$.'],
    '$\\frac1p + \\frac1q = 1$: $\\int|fg| \\le \\|f\\|_p\\|g\\|_q$.\nYoung: $ab \\le a^p/p + b^q/q$.\nMinkowski: $\\|f + g\\|_p \\le \\|f\\|_p + \\|g\\|_p$.\nEquality in Hölder: $|f|^p \\propto |g|^q$.')


# ================================================================== 11. product measures and Fubini-Tonelli
FU_PROOFS = [
    ('Let $f \\ge 0$ be measurable on a $\\sigma$-finite measure space. Prove the layer-cake formula $\\int f\\,d\\mu = \\int_0^\\infty\\mu(\\{f > t\\})\\,dt$.',
     'Write $f(x) = \\int_0^\\infty\\mathbf{1}_{\\{t < f(x)\\}}\\,dt$. The set $\\{(x, t) : 0 < t < f(x)\\}$ is measurable in the product $\\sigma$-algebra (it is $\\{(x, t) : f(x) - t > 0\\}$, and $(x, t) \\mapsto f(x) - t$ is measurable), and the integrand is nonnegative. By Tonelli we may swap the integrals: $$\\int f\\,d\\mu = \\int_X\\int_0^\\infty\\mathbf{1}_{\\{t < f(x)\\}}\\,dt\\,d\\mu(x) = \\int_0^\\infty\\int_X\\mathbf{1}_{\\{f(x) > t\\}}\\,d\\mu(x)\\,dt = \\int_0^\\infty\\mu(\\{f > t\\})\\,dt.$$ (If $\\mu$ is not $\\sigma$-finite, restrict to $\\{f > 0\\}$, which is $\\sigma$-finite whenever the left side is finite.)',
     'Write $f(x)$ as the length of $(0, f(x))$, turning a single integral into a double integral of an indicator, and swap with Tonelli.'),
    ('Let $f, g \\in L^1(\\mathbb{R})$. Prove that $(f * g)(x) = \\int f(x - y)g(y)\\,dy$ is defined for a.e. $x$ and $\\|f * g\\|_1 \\le \\|f\\|_1\\|g\\|_1$.',
     'The function $(x, y) \\mapsto |f(x - y)g(y)|$ is measurable on $\\mathbb{R}^2$ and nonnegative, so by Tonelli $$\\int\\int|f(x - y)||g(y)|\\,dy\\,dx = \\int|g(y)|\\left(\\int|f(x - y)|\\,dx\\right)dy = \\int|g(y)|\\,\\|f\\|_1\\,dy = \\|f\\|_1\\|g\\|_1,$$ using translation invariance of $dx$. Hence the inner integral $\\int|f(x - y)g(y)|\\,dy$ is finite for a.e. $x$, so $(f * g)(x)$ is defined a.e., and $\\|f * g\\|_1 \\le \\int\\int|f(x - y)g(y)|\\,dy\\,dx = \\|f\\|_1\\|g\\|_1$.',
     'Tonelli on the absolute value first; that proves integrability and the bound at once.'),
    ('Let $E \\subseteq \\mathbb{R}^2$ be Lebesgue measurable and suppose the vertical slice $E_x = \\{y : (x, y) \\in E\\}$ has $\\lambda(E_x) = 0$ for almost every $x$. Prove that $\\lambda_2(E) = 0$.',
     'Apply Tonelli to the nonnegative function $\\mathbf{1}_E$ (for the completed product measure, Tonelli holds with "almost every slice is measurable"): $$\\lambda_2(E) = \\int_{\\mathbb{R}^2}\\mathbf{1}_E = \\int_{\\mathbb{R}}\\left(\\int_{\\mathbb{R}}\\mathbf{1}_E(x, y)\\,dy\\right)dx = \\int_{\\mathbb{R}}\\lambda(E_x)\\,dx = 0,$$ since the integrand vanishes for a.e. $x$.',
     'Measure of a set equals the integral of its slice measures (Cavalieri), by Tonelli.'),
    ('Let $f(x, y) = \\frac{x^2 - y^2}{(x^2 + y^2)^2}$ on $(0, 1]^2$. Show that both iterated integrals exist but differ, and explain why this does not contradict Fubini\'s theorem.',
     'For fixed $x$, $\\frac{\\partial}{\\partial y}\\frac{y}{x^2 + y^2} = \\frac{x^2 - y^2}{(x^2 + y^2)^2}$, so $\\int_0^1 f(x, y)\\,dy = \\frac{1}{1 + x^2}$ and $\\int_0^1\\int_0^1 f\\,dy\\,dx = \\arctan 1 = \\frac{\\pi}{4}$. By the antisymmetry $f(y, x) = -f(x, y)$, the other order gives $-\\frac{\\pi}{4}$.\nFubini requires $\\int\\int|f| < \\infty$. In polar coordinates on the quarter disc of radius $1$ (contained in the square), $|f| = \\frac{|\\cos 2\\theta|}{r^2}$, so $$\\int\\int|f| \\ge \\int_0^{\\pi/2}|\\cos 2\\theta|\\,d\\theta\\int_0^1\\frac{1}{r^2}\\,r\\,dr = 1 \\cdot \\int_0^1\\frac{dr}{r} = \\infty.$$ So $f \\notin L^1$, and Fubini does not apply. Tonelli doesn\'t apply either, since $f$ changes sign.',
     'Compute the inner integral with the antiderivative $\\frac{y}{x^2 + y^2}$; then show $f$ is not absolutely integrable using polar coordinates.'),
]


def g_fubini(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['swap', 'prod', 'swap'], 'fu1')
        if kind == 'swap':
            form = r.choice(['exp', 'sin'])
            if form == 'exp':
                m = rnd(r, 1, 3)
                c = rnd(r, 1, 3)
                h = sp.exp(c * x ** (m + 1))
                v = sp.integrate(x ** m * h, (x, 0, 1))
                assert sp.simplify(v - (sp.exp(c) - 1) / (c * (m + 1))) == 0
                inner_lo = 'y' if m == 1 else ('\\sqrt{y}' if m == 2 else 'y^{1/%d}' % m)
                q = 'Compute $\\displaystyle\\int_0^1\\int_{%s}^{1} e^{%sx^{%d}}\\,dx\\,dy$ by changing the order of integration.' % (inner_lo, '' if c == 1 else c, m + 1)
                sol = 'The inner integral has no elementary antiderivative, so swap. The region is $\\{0 \\le y \\le 1, \\ %s \\le x \\le 1\\}$, i.e. $\\{0 \\le x \\le 1, \\ 0 \\le y \\le x^{%d}\\}$. The integrand is nonnegative, so Tonelli allows the swap: $$\\int_0^1\\int_0^{x^{%d}} e^{%sx^{%d}}\\,dy\\,dx = \\int_0^1 x^{%d}e^{%sx^{%d}}\\,dx = \\left[\\frac{e^{%sx^{%d}}}{%d}\\right]_0^1 = %s$$' % (
                    inner_lo, m, m, '' if c == 1 else c, m + 1, m, '' if c == 1 else c, m + 1, '' if c == 1 else c, m + 1, c * (m + 1), L(v))
                sol = sol.replace('x^{1}', 'x').replace(' = %s$$' % L(v), ' = %s$$' % L(sp.factor(v)))
                return P(1, 'fu-swap', q, NUM(v, show='$%s \\approx %s$' % (L(sp.factor(v)), num_str(float(v), 4))), sol)
            else:
                a = r.choice([1, 2, sp.sqrt(sp.pi), sp.sqrt(sp.pi / 2), sp.sqrt(3)])
                h = r.choice([sp.sin, sp.cos])
                v = sp.simplify(sp.integrate(x * h(x ** 2), (x, 0, a)))
                q = 'Compute $\\displaystyle\\int_0^{%s}\\int_y^{\\,%s}\\%s(x^2)\\,dx\\,dy$.' % (L(a), L(a), h.__name__)
                sol = 'Swap the order. The region $\\{0 \\le y \\le x \\le %s\\}$ is also $\\{0 \\le x \\le %s, \\ 0 \\le y \\le x\\}$, and the integrand is bounded on a bounded region (so integrable, and Fubini applies): $$\\int_0^{%s}\\int_0^{x}\\%s(x^2)\\,dy\\,dx = \\int_0^{%s}x\\%s(x^2)\\,dx = %s$$' % (L(a), L(a), L(a), h.__name__, L(a), h.__name__, L(v))
            return P(1, 'fu-swap', q, NUM(v), sol)
        form = r.choice(['rect', 'under', 'disc'])
        if form == 'rect':
            A = sp.Union(*[sp.Interval(s_, s_ + rnd(r, 1, 3)) for s_ in r.sample(range(-5, 5), 2)])
            B = sp.Interval(0, rnd(r, 1, 4))
            v = A.measure * B.measure
            q = 'Find $(\\lambda \\times \\lambda)(A \\times B)$ for $A = %s$ and $B = %s$.' % (L(A), L(B))
            sol = 'Product measure is defined so that measurable rectangles get the product of the measures: $(\\lambda \\times \\lambda)(A \\times B) = \\lambda(A)\\lambda(B) = %s \\cdot %s = %s$.' % (L(A.measure), L(B.measure), L(v))
        elif form == 'under':
            k = rnd(r, 1, 6)
            c = rnd(r, 1, 3)
            v = sp.integrate(c * x ** k, (x, 0, 1))
            q = 'Find $\\lambda_2(\\{(x, y) \\in [0, 1] \\times \\mathbb{R} : 0 \\le y \\le %sx^{%d}\\})$.' % ('' if c == 1 else c, k)
            q = q.replace('x^{1}', 'x')
            sol = 'By Tonelli (Cavalieri), the measure of a set is the integral of the lengths of its vertical slices. The slice at $x$ is $[0, %sx^{%d}]$, of length $%sx^{%d}$. So the measure is $\\int_0^1 %sx^{%d}\\,dx = %s$.' % (('' if c == 1 else c, k) * 3 + (L(v),))
            sol = sol.replace('x^{1}', 'x')
        else:
            rad = rnd(r, 1, 4)
            v = sp.pi * rad ** 2 / 4
            q = 'Use slices to find $\\lambda_2(\\{(x, y) : x, y \\ge 0, \\ x^2 + y^2 \\le %d\\})$.' % (rad ** 2)
            sol = 'The slice at $x \\in [0, %d]$ is $[0, \\sqrt{%d - x^2}]$. By Tonelli the area is $\\int_0^{%d}\\sqrt{%d - x^2}\\,dx = %s$ (a quarter disc of radius $%d$).' % (rad, rad ** 2, rad, rad ** 2, L(v), rad)
            assert sp.simplify(sp.integrate(sp.sqrt(rad ** 2 - x ** 2), (x, 0, rad)) - v) == 0
        return P(1, 'fu-prod', q, NUM(v), sol)
    kind = kind_of(tier, ['counter', 'frullani', 'proof'], 'fu2')
    if kind == 'counter':
        if r.random() < 0.6:
            b = r.choice([sp.Integer(1), sp.Integer(2), R(1, 2), sp.Integer(3), sp.sqrt(3)])
            f = (x ** 2 - yy ** 2) / (x ** 2 + yy ** 2) ** 2
            order = r.choice(['dydx', 'dxdy'])
            if order == 'dydx':
                inner = sp.simplify(sp.integrate(f.subs(x, sp.Symbol('X', positive=True)), (yy, 0, b)).subs(sp.Symbol('X', positive=True), x))
                v = sp.simplify(sp.integrate(inner, (x, 0, 1)))
                assert sp.simplify(v - sp.atan(1 / b)) == 0
                q = 'Compute $\\displaystyle\\int_0^1\\left(\\int_0^{%s}\\frac{x^2 - y^2}{(x^2 + y^2)^2}\\,dy\\right)dx$.' % L(b)
                sol = 'For fixed $x > 0$, $\\frac{\\partial}{\\partial y}\\frac{y}{x^2 + y^2} = \\frac{x^2 - y^2}{(x^2 + y^2)^2}$, so the inner integral is $\\frac{%s}{x^2 + %s}$. Then $\\int_0^1\\frac{%s\\,dx}{x^2 + %s} = \\arctan\\left(%s\\right) = %s$. (The other order gives $-\\arctan\\left(%s\\right)$: the iterated integrals disagree because $\\int\\int|f| = \\infty$, so Fubini doesn\'t apply.)' % (
                    L(b), L(b ** 2), L(b), L(b ** 2), L(1 / b), L(v), L(b))
            else:
                Ysym = sp.Symbol('Y', positive=True)
                inner = sp.simplify(sp.integrate(f.subs(yy, Ysym), (x, 0, 1)))
                v = sp.simplify(sp.integrate(inner.subs(Ysym, yy), (yy, 0, b)))
                assert sp.simplify(v + sp.atan(b)) == 0
                q = 'Compute $\\displaystyle\\int_0^{%s}\\left(\\int_0^{1}\\frac{x^2 - y^2}{(x^2 + y^2)^2}\\,dx\\right)dy$.' % L(b)
                sol = 'For fixed $y > 0$, $\\frac{\\partial}{\\partial x}\\frac{-x}{x^2 + y^2} = \\frac{x^2 - y^2}{(x^2 + y^2)^2}$, so the inner integral is $-\\frac{1}{1 + y^2}$. Then $-\\int_0^{%s}\\frac{dy}{1 + y^2} = %s$. (The other order gives $+\\arctan\\left(%s\\right)$; $f$ is not absolutely integrable near the origin, so Fubini doesn\'t force the two to agree.)' % (L(b), L(v), L(1 / b))
            return P(2, 'fu-counter', q, NUM(v), sol)
        c = rnd(r, 1, 9)
        order = r.choice(['mn', 'nm'])
        v = sp.Integer(0) if order == 'mn' else sp.Integer(c)
        q = 'Let $a_{m,n} = %d$ if $n = m$, $a_{m,n} = -%d$ if $n = m + 1$, and $0$ otherwise ($m, n \\ge 1$). Compute $\\displaystyle\\sum_{%s \\ge 1}\\sum_{%s \\ge 1} a_{m,n}$ (inner sum over $%s$).' % (c, c, 'm' if order == 'mn' else 'n', 'n' if order == 'mn' else 'm', 'n' if order == 'mn' else 'm')
        sol = ('For each fixed $m$, row $m$ contains $%d$ and $-%d$, so $\\sum_n a_{m,n} = 0$ and the double sum is $0$.' % (c, c)) if order == 'mn' else ('For fixed $n$: column $1$ contains only $a_{1,1} = %d$; every column $n \\ge 2$ contains $a_{n,n} = %d$ and $a_{n-1,n} = -%d$, summing to $0$. So the double sum is $%d$.' % (c, c, c, c))
        sol += ' The two orders disagree (counting measure on $\\mathbb{N} \\times \\mathbb{N}$) because $\\sum_{m,n}|a_{m,n}| = \\infty$: Fubini needs absolute summability.'
        return P(2, 'fu-counter', q, NUM(v), sol)
    if kind == 'frullani':
        a, b = sorted(r.sample([1, 2, 3, 4, 5, 6], 2))
        if r.random() < 0.3:
            a, b = b, a
        form = r.choice(['exp', 'atan'])
        tpar = sp.Symbol('t', positive=True)
        if form == 'exp':
            v = sp.log(sp.Rational(b, a))
            inner = sp.integrate(sp.exp(-tpar * x), (x, 0, oo))
            assert sp.simplify(sp.integrate(inner, (tpar, a, b)) - v) == 0
            q = 'Compute $\\displaystyle\\int_0^\\infty\\frac{e^{-%sx} - e^{-%sx}}{x}\\,dx$ by writing the integrand as an integral and using Tonelli.' % ('' if a == 1 else a, '' if b == 1 else b)
            sol = 'Since $\\frac{e^{-ax} - e^{-bx}}{x} = \\int_{a}^{b}e^{-tx}\\,dt$ (here $a = %d$, $b = %d$), the integral is $$\\int_0^\\infty\\int_{%d}^{%d}e^{-tx}\\,dt\\,dx.$$ The integrand $e^{-tx}$ is positive, so Tonelli lets us swap%s: $$\\int_{%d}^{%d}\\int_0^\\infty e^{-tx}\\,dx\\,dt = \\int_{%d}^{%d}\\frac{dt}{t} = \\ln\\frac{%d}{%d}%s$$' % (
                a, b, a, b, '' if a < b else ' (with $a > b$, $\\int_a^b$ just means $-\\int_b^a$)', a, b, a, b, b, a, '')
        else:
            v = sp.pi / 2 * sp.log(sp.Rational(b, a))
            q = 'Compute $\\displaystyle\\int_0^\\infty\\frac{\\arctan(%sx) - \\arctan(%sx)}{x}\\,dx$.' % ('' if b == 1 else b, '' if a == 1 else a)
            sol = 'Write $\\frac{\\arctan(bx) - \\arctan(ax)}{x} = \\int_a^b\\frac{dt}{1 + t^2x^2}$ with $a = %d$, $b = %d$. The integrand has one sign, so Tonelli applies: $$\\int_{a}^{b}\\int_0^\\infty\\frac{dx}{1 + t^2x^2}\\,dt = \\int_a^b\\frac{\\pi}{2t}\\,dt = \\frac{\\pi}{2}\\ln\\frac{%d}{%d}$$' % (a, b, b, a)
            inner = sp.integrate(1 / (1 + tpar ** 2 * x ** 2), (x, 0, oo))
            assert sp.simplify(sp.integrate(inner, (tpar, a, b)) - v) == 0
        lnq = '\\ln %d' % b if a == 1 else '\\ln\\frac{%d}{%d}' % (b, a)
        sol = sol.replace('\\ln\\frac{%d}{1}' % b, '\\ln %d' % b)
        return P(2, 'fu-frullani', q, NUM(v, show='$%s%s \\approx %s$' % ('\\frac{\\pi}{2}' if form == 'atan' else '', lnq, num_str(float(v), 4))), sol)
    return proof_problem(r, 2, 'fu-proof', FU_PROOFS)


L_FUBINI = lesson(
    'Product measures let you measure sets in $X \\times Y$, and the Fubini–Tonelli theorems say when a double integral can be computed as an iterated integral, in either order.',
    [('Product measure', 'Given $\\sigma$-finite $(X, \\mathcal{A}, \\mu)$ and $(Y, \\mathcal{B}, \\nu)$, there is a unique measure $\\mu \\times \\nu$ on $\\mathcal{A} \\otimes \\mathcal{B} = \\sigma(\\{A \\times B\\})$ with $(\\mu \\times \\nu)(A \\times B) = \\mu(A)\\nu(B)$. Lebesgue measure on $\\mathbb{R}^2$ is the completion of $\\lambda \\times \\lambda$. **Cavalieri:** $(\\mu \\times \\nu)(E) = \\int_X\\nu(E_x)\\,d\\mu(x)$.'),
     ('The theorems', '**Tonelli.** If $f \\ge 0$ is measurable on $X \\times Y$ (both $\\sigma$-finite), then $$\\int_{X \\times Y} f = \\int_X\\int_Y f\\,d\\nu\\,d\\mu = \\int_Y\\int_X f\\,d\\mu\\,d\\nu,$$ all possibly infinite.\n**Fubini.** If $\\int\\int|f| < \\infty$, the same equalities hold for signed $f$.\nWorkflow: check $\\int\\int|f| < \\infty$ with Tonelli, then compute with Fubini in whichever order is easier.'),
     ('Worked example', '$\\int_0^1\\int_y^1 e^{x^2}\\,dx\\,dy$: the inner integral is not elementary. The region is $0 \\le y \\le x \\le 1$, and the integrand is positive, so swap: $\\int_0^1\\int_0^x e^{x^2}\\,dy\\,dx = \\int_0^1 xe^{x^2}\\,dx = \\frac{e - 1}{2}$.\nFrullani: $\\int_0^\\infty\\frac{e^{-x} - e^{-3x}}{x}dx = \\int_1^3\\int_0^\\infty e^{-tx}\\,dx\\,dt = \\ln 3$.'),
     ('Counterexamples', '- $f = \\frac{x^2 - y^2}{(x^2 + y^2)^2}$ on $(0, 1]^2$: the iterated integrals are $\\frac{\\pi}{4}$ and $-\\frac{\\pi}{4}$, because $\\int\\int|f| = \\infty$.\n- $a_{m,n} = 1$ if $n = m$, $-1$ if $n = m + 1$: the two iterated sums are $0$ and $1$.\n- Without $\\sigma$-finiteness: Lebesgue $\\times$ counting measure on the diagonal of $[0, 1]^2$ gives iterated integrals $0$ and $1$.')],
    ['Swapping the order for a signed function without checking absolute integrability.', 'Getting the new limits of integration wrong when changing order (sketch the region).', 'Forgetting the $\\sigma$-finiteness hypothesis.'],
    'Tonelli: $f \\ge 0$, swap freely.\nFubini: swap when $\\int\\int|f| < \\infty$.\nCheck with Tonelli on $|f|$, compute with Fubini.\nMeasure of a set = integral of slice measures.')


# ================================================================== 12. Radon-Nikodym
RN_PROOFS = [
    ('Let $\\mu$ be $\\sigma$-finite and $f, g \\ge 0$ measurable with $\\int_E f\\,d\\mu = \\int_E g\\,d\\mu$ for every measurable $E$. Prove that $f = g$ $\\mu$-a.e. (uniqueness of the Radon–Nikodym derivative).',
     'First assume $\\mu(X) < \\infty$ and both integrals are finite on $X$. Let $E = \\{f > g\\}$. Then $\\int_E(f - g)\\,d\\mu = 0$ with $f - g > 0$ on $E$, so $\\mu(E) = 0$. Symmetrically $\\mu(\\{g > f\\}) = 0$.\nGeneral case: write $X = \\bigcup X_n$ with $\\mu(X_n) < \\infty$ and let $X_{n,k} = X_n \\cap \\{f \\le k, \\ g \\le k\\}$; on each $X_{n,k}$ the integrals are finite and the previous argument applies (with $E \\cap X_{n,k}$), giving $f = g$ a.e. on $X_{n,k}$. On $\\{f = \\infty\\} \\cup \\{g = \\infty\\}$: if, say, $\\mu(\\{f = \\infty, g < k\\} \\cap X_n) > 0$, integrating over that set gives $\\infty$ on one side and at most $k\\mu(X_n) < \\infty$ on the other, a contradiction. The countable union of the exceptional null sets is null.',
     'Integrate over the set where one function is bigger. $\\sigma$-finiteness lets you reduce to pieces where everything is finite.'),
    ('Let $\\nu$ be a finite measure with $\\nu \\ll \\mu$. Prove that for every $\\varepsilon > 0$ there is $\\delta > 0$ with $\\mu(E) < \\delta \\Rightarrow \\nu(E) < \\varepsilon$.',
     'Suppose not. Then for some $\\varepsilon > 0$ there are sets $E_n$ with $\\mu(E_n) < 2^{-n}$ but $\\nu(E_n) \\ge \\varepsilon$. Let $F = \\limsup E_n = \\bigcap_k\\bigcup_{n \\ge k}E_n$. Then $\\mu(F) \\le \\mu\\left(\\bigcup_{n \\ge k}E_n\\right) \\le \\sum_{n \\ge k}2^{-n} = 2^{1-k}$ for all $k$, so $\\mu(F) = 0$. On the other hand $\\bigcup_{n \\ge k}E_n$ decrease in $k$ and $\\nu$ is finite, so by continuity from above $\\nu(F) = \\lim_k\\nu\\left(\\bigcup_{n \\ge k}E_n\\right) \\ge \\varepsilon$. This contradicts $\\nu \\ll \\mu$.',
     'Argue by contradiction and build a $\\mu$-null set with positive $\\nu$-measure via $\\limsup E_n$ (Borel–Cantelli for $\\mu$, continuity from above for the finite $\\nu$).'),
    ('Let $\\lambda \\ll \\nu \\ll \\mu$ be $\\sigma$-finite measures. Prove the chain rule $\\frac{d\\lambda}{d\\mu} = \\frac{d\\lambda}{d\\nu}\\cdot\\frac{d\\nu}{d\\mu}$ $\\mu$-a.e.',
     'Let $g = \\frac{d\\nu}{d\\mu}$, so $\\int h\\,d\\nu = \\int hg\\,d\\mu$ for indicators $h = \\mathbf{1}_E$; by linearity for simple $h \\ge 0$, and by the monotone convergence theorem for all measurable $h \\ge 0$. Let $f = \\frac{d\\lambda}{d\\nu}$. For measurable $E$, $$\\lambda(E) = \\int_E f\\,d\\nu = \\int\\mathbf{1}_E f\\,d\\nu = \\int\\mathbf{1}_E fg\\,d\\mu.$$ So $fg$ is a Radon–Nikodym derivative of $\\lambda$ with respect to $\\mu$, and by uniqueness $\\frac{d\\lambda}{d\\mu} = fg$ $\\mu$-a.e.',
     'Upgrade $d\\nu = g\\,d\\mu$ from sets to all nonnegative functions (simple functions + MCT), then use uniqueness.'),
    ('Let $\\nu$ and $\\mu$ be measures with $\\nu \\ll \\mu$ and $\\nu \\perp \\mu$. Prove that $\\nu = 0$.',
     '$\\nu \\perp \\mu$ means there is a measurable $A$ with $\\mu(A) = 0$ and $\\nu(A^c) = 0$. Since $\\mu(A) = 0$ and $\\nu \\ll \\mu$, $\\nu(A) = 0$. So $\\nu(X) = \\nu(A) + \\nu(A^c) = 0$, and $\\nu(E) \\le \\nu(X) = 0$ for every $E$.',
     'Mutual singularity splits $X$ into a $\\mu$-null part and a $\\nu$-null part; absolute continuity kills the first part for $\\nu$ too. (This is why the Lebesgue decomposition is unique.)'),
]


def ac_pool(r):
    """Returns (question, truth, explanation) about absolute continuity."""
    a, b = sorted(r.sample(range(-5, 6), 2))
    c = rnd(r, -5, 5)
    xc = 'x' if c == 0 else ('x - %d' % c if c > 0 else 'x + %d' % -c)
    nu_ll_mu = 'Is $\\nu \\ll \\mu$? '
    opts = [
        (nu_ll_mu + 'Here $\\nu = \\delta_{%d}$ (the point mass at $%d$) and $\\mu = \\lambda$ (Lebesgue measure on $\\mathbb{R}$).' % (c, c), False, '$\\lambda(\\{%d\\}) = 0$ but $\\delta_{%d}(\\{%d\\}) = 1$.' % (c, c, c)),
        (nu_ll_mu + 'Here $\\nu(E) = \\lambda(E \\cap [%d, %d])$ and $\\mu = \\lambda$.' % (a, b), True, 'If $\\lambda(E) = 0$ then $\\lambda(E \\cap [%d, %d]) = 0$. Its density is $\\mathbf{1}_{[%d, %d]}$.' % (a, b, a, b)),
        (nu_ll_mu + 'Here $\\nu(E) = \\int_E e^{%dx}\\,dx$ and $\\mu = \\lambda$.' % c, True, 'Any measure of the form $\\int_E g\\,d\\mu$ is absolutely continuous with respect to $\\mu$: integrals over null sets vanish.'),
        (nu_ll_mu + 'Here $\\nu = \\lambda$ and $\\mu(E) = \\lambda(E \\cap [%d, %d])$ (Lebesgue measure restricted to $[%d, %d]$).' % (a, b, a, b), False, 'The set $E = [%d, %d]$ has $\\mu(E) = 0$ but $\\lambda(E) = 1$.' % (b + 1, b + 2)),
        (nu_ll_mu + 'Here $\\nu = \\lambda$ on $\\mathbb{R}$ and $\\mu$ is counting measure on $\\mathbb{R}$.', True, 'Counting measure is $0$ only on the empty set, and $\\lambda(\\varnothing) = 0$. (But $\\mu$ isn\'t $\\sigma$-finite, so Radon–Nikodym doesn\'t apply: there is no density.)'),
        (nu_ll_mu + 'Here $\\nu$ is counting measure on $\\mathbb{Z}$ (as a measure on $\\mathbb{R}$: $\\nu(E) = |E \\cap \\mathbb{Z}|$) and $\\mu = \\lambda$.', False, '$\\lambda(\\mathbb{Z}) = 0$ but $\\nu(\\mathbb{Z}) = \\infty$. These two are actually mutually singular.'),
        ('Let $\\nu(E) = \\int_E |%s|\\,dx$. Is $\\lambda \\ll \\nu$?' % xc, True, 'The density $|%s|$ vanishes only at one point (a null set). If $\\nu(E) = 0$, then $|%s| = 0$ for a.e. $x \\in E$, so $E \\setminus \\{%d\\}$ is null and $\\lambda(E) = 0$. So $\\lambda \\ll \\nu$ (and also $\\nu \\ll \\lambda$).' % (xc, xc, c)),
        ('Let $\\nu(E) = \\int_E \\mathbf{1}_{[%d, \\infty)}(x)\\,dx$. Is $\\lambda \\ll \\nu$?' % a, False, '$E = [%d, %d)$ has $\\nu(E) = 0$ and $\\lambda(E) = 1$: the density vanishes on a set of positive measure.' % (a - 1, a)),
    ]
    return r.choice(opts)


def g_rn(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['dens', 'ac', 'dens'], 'rn1')
        if kind == 'ac':
            q, truth, why = ac_pool(r)
            return P(1, 'rn-ac', q, CHOICE(['Yes', 'No'], 0 if truth else 1), '**%s.** ' % ('Yes' if truth else 'No') + why + ' Recall: $\\alpha \\ll \\beta$ means $\\beta(E) = 0 \\Rightarrow \\alpha(E) = 0$.')
        form = r.choice(['cdf', 'sum'])
        if form == 'cdf':
            F = r.choice([x ** 2, x ** 3 + x, sp.exp(x) - 1, x ** 2 + 3 * x, sp.log(1 + x), sp.sqrt(x)])
            x0 = sp.Integer(rnd(r, 1, 4))
            v = sp.diff(F, x).subs(x, x0)
            q = 'A measure $\\nu$ on $[0, \\infty)$ satisfies $\\nu([0, t]) = %s$ for all $t \\ge 0$. Find $\\frac{d\\nu}{d\\lambda}(%d)$ (the density at $x = %d$, for the continuous version of the density).' % (L(F.subs(x, sp.Symbol('t'))), x0, x0)
            sol = 'Since $F(t) = %s$ is $C^1$ with $F(0) = 0$, $\\nu([0, t]) = \\int_0^t F\'(x)\\,dx$, so $\\nu$ and $\\int F\'\\,d\\lambda$ agree on intervals, hence on all Borel sets. So $\\frac{d\\nu}{d\\lambda} = F\'(x) = %s$, and at $x = %d$ it is $%s$.' % (L(F.subs(x, sp.Symbol('t'))), L(sp.diff(F, x)), x0, L(v))
            return P(1, 'rn-dens', q, NUM(v), sol)
        g = r.choice([x ** 2, 2 * x + 1, sp.exp(x), 1 + x ** 3])
        c = rnd(r, 1, 6)
        a, b = sorted(r.sample(range(-3, 5), 2))
        x0 = r.choice([R(a + b, 2), sp.Integer(b + 1), sp.Integer(a - 1)])
        inside = a < x0 < b
        v = g.subs(x, x0) + (c if inside else 0)
        q = 'Let $\\nu(E) = \\displaystyle\\int_E %s\\,dx + %d\\,\\lambda(E \\cap [%d, %d])$. Find $\\frac{d\\nu}{d\\lambda}$ at $x = %s$.' % (L(g), c, a, b, L(x0))
        sol = 'Write the second term as an integral too: $%d\\lambda(E \\cap [%d, %d]) = \\int_E %d\\cdot\\mathbf{1}_{[%d, %d]}\\,dx$. So $\\frac{d\\nu}{d\\lambda} = %s + %d\\cdot\\mathbf{1}_{[%d, %d]}(x)$. At $x = %s$ %s the interval, so the value is $%s$.' % (
            c, a, b, c, a, b, L(g), c, a, b, L(x0), 'is inside' if inside else 'is outside', L(v))
        return P(1, 'rn-dens', q, NUM(v), sol)
    kind = kind_of(tier, ['chain', 'disc', 'proof'], 'rn2')
    if kind == 'chain':
        g = r.choice([x ** 2 + 1, sp.exp(x), 2 + sp.sin(x), x + 3])
        h = r.choice([sp.exp(-x), 1 / (1 + x ** 2), x ** 2 + 2, sp.Integer(3)])
        x0 = sp.Integer(rnd(r, 0, 3))
        form = r.choice(['chain', 'inv'])
        if form == 'chain':
            v = (g * h).subs(x, x0)
            q = 'On $\\mathbb{R}$, $d\\mu = %s\\,d\\lambda$ and $d\\nu = %s\\,d\\mu$. Find $\\frac{d\\nu}{d\\lambda}(%d)$.' % (L(h), L(g), x0)
            sol = 'Chain rule: $\\frac{d\\nu}{d\\lambda} = \\frac{d\\nu}{d\\mu}\\cdot\\frac{d\\mu}{d\\lambda} = \\left(%s\\right)\\left(%s\\right)$. At $x = %d$: $%s$.' % (L(g), L(h), x0, L(v))
        else:
            v = (1 / h).subs(x, x0)
            q = 'On $\\mathbb{R}$, $d\\mu = %s\\,d\\lambda$. Find $\\frac{d\\lambda}{d\\mu}(%d)$.' % (L(h), x0)
            sol = 'The density $%s$ is strictly positive, so $\\lambda \\ll \\mu$ as well, and $\\frac{d\\lambda}{d\\mu} = \\left(\\frac{d\\mu}{d\\lambda}\\right)^{-1} = \\frac{1}{%s}$ (chain rule with $\\frac{d\\lambda}{d\\lambda} = 1$). At $x = %d$: $%s$.' % (L(h), L(h), x0, L(v))
        return P(2, 'rn-chain', q, NUM(v), sol)
    if kind == 'disc':
        Nn = rnd(r, 3, 5)
        a = [rnd(r, 1, 6) for _ in range(Nn)]
        b = [rnd(r, 0, 9) for _ in range(Nn)]
        form = r.choice(['point', 'l2', 'set'])
        mus = ', '.join('\\mu(\\{%d\\}) = %d' % (k + 1, a[k]) for k in range(Nn))
        nus = ', '.join('\\nu(\\{%d\\}) = %d' % (k + 1, b[k]) for k in range(Nn))
        q0 = 'On $X = \\{1, \\dots, %d\\}$ let $%s$ and $%s$. ' % (Nn, mus, nus)
        if form == 'point':
            k = rnd(r, 1, Nn)
            v = R(b[k - 1], a[k - 1])
            q = q0 + 'Find $\\frac{d\\nu}{d\\mu}(%d)$.' % k
            sol = 'Every point has positive $\\mu$-mass, so $\\nu \\ll \\mu$ and $\\nu(\\{k\\}) = \\frac{d\\nu}{d\\mu}(k)\\,\\mu(\\{k\\})$. Hence $\\frac{d\\nu}{d\\mu}(%d) = \\frac{%d}{%d}%s$.' % (k, b[k - 1], a[k - 1], '' if v.q == a[k - 1] and v.p == b[k - 1] else ' = %s' % L(v))
        elif form == 'l2':
            v = sum(R(b[k] ** 2, a[k]) for k in range(Nn))
            q = q0 + 'Compute $\\displaystyle\\int_X\\left(\\frac{d\\nu}{d\\mu}\\right)^2 d\\mu$.'
            sol = '$\\frac{d\\nu}{d\\mu}(k) = \\frac{\\nu(\\{k\\})}{\\mu(\\{k\\})}$, so $$\\int\\left(\\frac{d\\nu}{d\\mu}\\right)^2 d\\mu = \\sum_k\\frac{\\nu(\\{k\\})^2}{\\mu(\\{k\\})^2}\\mu(\\{k\\}) = \\sum_k\\frac{\\nu(\\{k\\})^2}{\\mu(\\{k\\})} = %s = %s$$' % (' + '.join('\\frac{%d}{%d}' % (b[k] ** 2, a[k]) for k in range(Nn)), L(v))
        else:
            S = sorted(r.sample(range(1, Nn + 1), rnd(r, 1, Nn - 1)))
            v = sum(R(b[k - 1], a[k - 1]) * a[k - 1] for k in S)
            fsq = rnd(r, 2, 3)
            v = sum(R(b[k - 1], a[k - 1]) ** fsq * a[k - 1] for k in S)
            q = q0 + 'Compute $\\displaystyle\\int_{%s}\\left(\\frac{d\\nu}{d\\mu}\\right)^{%d} d\\mu$.' % (setstr(set(S)), fsq)
            sol = 'With $\\frac{d\\nu}{d\\mu}(k) = \\frac{\\nu(\\{k\\})}{\\mu(\\{k\\})}$, the integral over $%s$ is $\\sum_{k}\\left(\\frac{\\nu(\\{k\\})}{\\mu(\\{k\\})}\\right)^{%d}\\mu(\\{k\\}) = %s = %s$.' % (setstr(set(S)), fsq, ' + '.join('\\left(\\frac{%d}{%d}\\right)^{%d}\\cdot %d' % (b[k - 1], a[k - 1], fsq, a[k - 1]) for k in S), L(v))
        return P(2, 'rn-disc', q, NUM(v), sol)
    return proof_problem(r, 2, 'rn-proof', RN_PROOFS)


L_RN = lesson(
    'The Radon–Nikodym theorem says that whenever one measure can\'t see anything another measure can\'t, it must be given by a density. That density is the Radon–Nikodym derivative.',
    [('Absolute continuity', '$\\nu \\ll \\mu$ ("$\\nu$ is absolutely continuous with respect to $\\mu$") means $\\mu(E) = 0 \\Rightarrow \\nu(E) = 0$. Example: $\\nu(E) = \\int_E g\\,d\\mu$ always satisfies $\\nu \\ll \\mu$. Non-example: $\\delta_0 \\not\\ll \\lambda$.\n$\\nu \\perp \\mu$ (mutually singular) means they live on disjoint sets: $\\mu(A) = 0 = \\nu(A^c)$ for some $A$.\nFor finite $\\nu$: $\\nu \\ll \\mu$ iff for every $\\varepsilon$ there is $\\delta$ with $\\mu(E) < \\delta \\Rightarrow \\nu(E) < \\varepsilon$.'),
     ('The theorem', '**Radon–Nikodym.** If $\\mu, \\nu$ are $\\sigma$-finite and $\\nu \\ll \\mu$, there is a measurable $g \\ge 0$, unique $\\mu$-a.e., with $$\\nu(E) = \\int_E g\\,d\\mu \\quad\\text{for all } E.$$ Write $g = \\frac{d\\nu}{d\\mu}$. Then $\\int h\\,d\\nu = \\int h\\frac{d\\nu}{d\\mu}\\,d\\mu$, and the chain rule $\\frac{d\\lambda}{d\\mu} = \\frac{d\\lambda}{d\\nu}\\frac{d\\nu}{d\\mu}$ holds.\n**Lebesgue decomposition:** any $\\sigma$-finite $\\nu = \\nu_a + \\nu_s$ with $\\nu_a \\ll \\mu$, $\\nu_s \\perp \\mu$.'),
     ('Worked examples', '- If $\\nu([0, t]) = t^3 + t$ on $[0, \\infty)$, then $\\frac{d\\nu}{d\\lambda} = 3x^2 + 1$.\n- On $\\{1, 2, 3\\}$ with $\\mu = (2, 1, 4)$ and $\\nu = (6, 0, 2)$ (point masses), $\\frac{d\\nu}{d\\mu} = \\left(3, 0, \\tfrac12\\right)$.\n- $\\nu = \\lambda + \\delta_0$ is not $\\ll \\lambda$; its decomposition is $\\nu_a = \\lambda$, $\\nu_s = \\delta_0$.\n- $\\sigma$-finiteness matters: $\\lambda \\ll$ counting measure on $\\mathbb{R}$, but no density exists.')],
    ['Mixing up the direction: $\\frac{d\\nu}{d\\mu}$ needs $\\nu \\ll \\mu$, not the reverse.', 'Forgetting that the derivative is only defined up to a.e. equality.', 'Applying the theorem without $\\sigma$-finiteness.'],
    '$\\nu \\ll \\mu$: $\\mu$-null sets are $\\nu$-null.\nThen $d\\nu = g\\,d\\mu$ with $g = d\\nu/d\\mu$ unique a.e.\nChain rule; inverse when the density is positive.\nNeeds $\\sigma$-finite measures.')


# ================================================================== 13. differentiation of integrals
def cantor_fn(xv):
    """Exact value of the Cantor function at a rational point."""
    xv = sp.Rational(xv)
    if xv == 1:
        return sp.Integer(1)
    seen = {}
    digits = []
    cur = xv
    i = 0
    while cur not in seen:
        seen[cur] = i
        d = int(sp.floor(3 * cur))
        cur = 3 * cur - d
        digits.append(d)
        if d == 1:
            val = sum(sp.Rational(dd // 2, 2 ** (j + 1)) for j, dd in enumerate(digits[:-1])) + sp.Rational(1, 2 ** len(digits))
            return val
        i += 1
    start = seen[cur]
    pre = digits[:start]
    cyc = digits[start:]
    val = sum(sp.Rational(dd // 2, 2 ** (j + 1)) for j, dd in enumerate(pre))
    cyc_val = sum(sp.Rational(dd // 2, 2 ** (j + 1)) for j, dd in enumerate(cyc))
    val += sp.Rational(1, 2 ** start) * cyc_val / (1 - sp.Rational(1, 2 ** len(cyc)))
    return val


def ternary_str(xv, nd=8):
    xv = sp.Rational(xv)
    ds = []
    for _ in range(nd):
        d = int(sp.floor(3 * xv))
        xv = 3 * xv - d
        ds.append(str(d))
    return '0.' + ''.join(ds) + '\\ldots'


DI_PROOFS = [
    ('Let $f \\in L^1_{\\mathrm{loc}}(\\mathbb{R})$ with $\\int_a^b f\\,dx = 0$ for all $a < b$. Prove that $f = 0$ almost everywhere.',
     'Let $F(x) = \\int_0^x f$. By hypothesis $F \\equiv 0$. By the Lebesgue differentiation theorem, for a.e. $x$, $$f(x) = \\lim_{h \\to 0}\\frac{1}{h}\\int_x^{x+h}f = \\lim_{h \\to 0}\\frac{F(x + h) - F(x)}{h} = 0.$$ So $f = 0$ a.e. (Alternative without differentiation: the class of sets $E$ with $\\int_E f = 0$ contains intervals and is closed under complements within $[-n, n]$ and countable disjoint unions, so by the $\\pi$-$\\lambda$ theorem it contains all Borel sets; apply it to $E = \\{f > 0\\} \\cap [-n, n]$.)',
     'Integrals over intervals determine $F$, and Lebesgue differentiation recovers $f$ from $F$ almost everywhere.'),
    ('Let $f \\in L^1([a, b])$ and $F(x) = \\int_a^x f\\,dt$. Prove that $F$ is absolutely continuous on $[a, b]$.',
     'Let $\\varepsilon > 0$. By absolute continuity of the integral there is $\\delta > 0$ with $\\lambda(E) < \\delta \\Rightarrow \\int_E|f| < \\varepsilon$. If $(a_i, b_i)$, $i = 1, \\dots, m$, are disjoint subintervals of $[a, b]$ with $\\sum(b_i - a_i) < \\delta$, let $E = \\bigcup(a_i, b_i)$; then $$\\sum_i|F(b_i) - F(a_i)| = \\sum_i\\left|\\int_{a_i}^{b_i}f\\right| \\le \\int_E|f| < \\varepsilon.$$ This is the definition of absolute continuity.',
     'Absolute continuity of $F$ is exactly the $\\varepsilon$-$\\delta$ absolute continuity of the integral, applied to a finite union of intervals.'),
    ('Use the Lebesgue differentiation theorem to prove the Lebesgue density theorem: if $E \\subseteq \\mathbb{R}$ is measurable, then $\\displaystyle\\lim_{h \\to 0}\\frac{\\lambda(E \\cap (x - h, x + h))}{2h} = 1$ for a.e. $x \\in E$ and $= 0$ for a.e. $x \\notin E$.',
     'Fix $n$ and apply the differentiation theorem to $f = \\mathbf{1}_{E \\cap (-n, n)} \\in L^1$: for a.e. $x$, $$\\frac{1}{2h}\\int_{x-h}^{x+h}\\mathbf{1}_{E \\cap (-n, n)} \\to \\mathbf{1}_{E \\cap (-n, n)}(x).$$ For $|x| < n$ and small $h$, $(x - h, x + h) \\subseteq (-n, n)$, so the left side equals $\\frac{\\lambda(E \\cap (x - h, x + h))}{2h}$. Hence the density is $1$ for a.e. $x \\in E \\cap (-n, n)$ and $0$ for a.e. $x \\in (-n, n) \\setminus E$. Taking the union over $n$ of the exceptional null sets proves the claim.',
     'The density of $E$ at $x$ is the average of $\\mathbf{1}_E$ over a shrinking interval; Lebesgue differentiation says those averages converge to $\\mathbf{1}_E(x)$ a.e.'),
    ('Let $f \\in L^1_{\\mathrm{loc}}(\\mathbb{R})$ be continuous at $x_0$. Prove directly (without the Lebesgue differentiation theorem) that $\\displaystyle\\lim_{h \\to 0^+}\\frac{1}{2h}\\int_{x_0-h}^{x_0+h}f = f(x_0)$.',
     'Let $\\varepsilon > 0$ and choose $\\delta > 0$ with $|f(t) - f(x_0)| < \\varepsilon$ for $|t - x_0| < \\delta$. For $0 < h < \\delta$, $$\\left|\\frac{1}{2h}\\int_{x_0-h}^{x_0+h}f(t)\\,dt - f(x_0)\\right| = \\left|\\frac{1}{2h}\\int_{x_0-h}^{x_0+h}(f(t) - f(x_0))\\,dt\\right| \\le \\frac{1}{2h}\\int_{x_0-h}^{x_0+h}|f(t) - f(x_0)|\\,dt \\le \\varepsilon.$$',
     'Subtract the constant $f(x_0)$ inside the average; continuity makes the integrand uniformly small on short intervals.'),
]


def g_diff(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['avg', 'ftc', 'avg'], 'di1')
        if kind == 'avg':
            form = r.choice(['jump', 'cont', 'ae'])
            if form == 'jump':
                a_, b_ = r.sample(range(-6, 7), 2)
                c = rnd(r, -3, 3)
                x0 = r.choice([c, c, c - rnd(r, 1, 3), c + rnd(r, 1, 3)])
                v = R(a_ + b_, 2) if x0 == c else (a_ if x0 < c else b_)
                q = 'Let $f(x) = %d$ for $x < %d$ and $f(x) = %d$ for $x \\ge %d$. Find $\\displaystyle\\lim_{h \\to 0^+}\\frac{1}{2h}\\int_{%d - h}^{%d + h}f(t)\\,dt$.' % (a_, c, b_, c, x0, x0)
                q = q.replace('0 - h', '-h').replace('0 + h', 'h')
                if x0 == c:
                    sol = 'At the jump the interval $(%d - h, %d + h)$ is half on each side, so the average is exactly $\\frac{(%d)h + (%d)h}{2h} = %s$ for every $h$. The limit is $%s$, the average of the one-sided values, not $f(%d) = %d$. (This is allowed: the differentiation theorem only promises $f(x)$ at almost every $x$, and $x = %d$ is one point.)' % (c, c, a_, b_, L(v), L(v), c, b_, c)
                else:
                    sol = '$f$ is constant ($= %d$) near $x = %d$, so for small $h$ the average is exactly $%d$. The limit is $%d$.' % (v, x0, v, v)
                return P(1, 'di-avg', q, NUM(v), sol)
            g = r.choice([x ** 2, x ** 3 - x, sp.exp(x), sp.cos(x)])
            x0 = sp.Integer(rnd(r, -2, 3))
            v = g.subs(x, x0)
            hv = rnd(r, 5, 99)
            if form == 'cont':
                q = 'Find $\\displaystyle\\lim_{h \\to 0^+}\\frac{1}{2h}\\int_{%d - h}^{%d + h}%s\\,dt$.' % (x0, x0, L(g.subs(x, sp.Symbol('t'))))
                sol = 'The integrand is continuous at $t = %d$, so the averages over shrinking intervals converge to its value there: $%s$.' % (x0, L(v))
            else:
                q = 'Let $f(t) = %d$ for rational $t$ and $f(t) = %s$ for irrational $t$. Find $\\displaystyle\\lim_{h \\to 0^+}\\frac{1}{2h}\\int_{%d - h}^{%d + h}f(t)\\,dt$.' % (hv, L(g.subs(x, sp.Symbol('t'))), x0, x0)
                sol = 'Changing $f$ on the null set $\\mathbb{Q}$ doesn\'t change any integral, so the averages are the same as for $%s$, which is continuous. The limit is $%s$, even though $x_0 = %d$ is rational and $f(%d) = %d$.' % (L(g.subs(x, sp.Symbol('t'))), L(v), x0, x0, hv)
            q = q.replace('0 - h', '-h').replace('0 + h', 'h')
            return P(1, 'di-avg', q, NUM(v), sol)
        form = r.choice(['abs', 'ae'])
        x0 = sp.Integer(rnd(r, -3, 4))
        if form == 'abs':
            c = rnd(r, -3, 3)
            v = abs(x0 - c)
            q = 'Let $F(x) = \\displaystyle\\int_0^x|t %s|\\,dt$. Find $F\'(%d)$.' % (('- %d' % c) if c > 0 else ('+ %d' % -c) if c < 0 else '', x0)
            q = q.replace('|t |', '|t|')
            sol = 'The integrand $|t %s|$ is continuous everywhere, so by the fundamental theorem of calculus $F\'(x) = |x %s|$ at every point. $F\'(%d) = %d$.' % ((('- %d' % c) if c > 0 else ('+ %d' % -c) if c < 0 else '',) * 2 + (x0, v))
            sol = sol.replace('|t |', '|t|').replace('|x |', '|x|')
        else:
            g = r.choice([x ** 2, 3 * x, sp.exp(x), x ** 3])
            hv = rnd(r, 5, 99)
            v = g.subs(x, x0)
            q = 'Let $f(t) = %d$ for $t \\in \\mathbb{Q}$ and $f(t) = %s$ otherwise, and $F(x) = \\displaystyle\\int_0^x f(t)\\,dt$. Find $F\'(%d)$.' % (hv, L(g.subs(x, sp.Symbol('t'))), x0)
            sol = '$f = %s$ a.e., so $F(x) = \\int_0^x %s\\,dt$ exactly. That integrand is continuous, so $F\'(x) = %s$ for every $x$, including $x = %d$: $F\'(%d) = %s$. (The Lebesgue differentiation theorem guarantees $F\' = f$ only a.e.; here $F\'(%d) \\ne f(%d) = %d$.)' % (
                L(g.subs(x, sp.Symbol('t'))), L(g.subs(x, sp.Symbol('t'))), L(g), x0, x0, L(v), x0, x0, hv)
        return P(1, 'di-ftc', q, NUM(v), sol)
    kind = kind_of(tier, ['cantor', 'dens', 'proof'], 'di2')
    if kind == 'cantor':
        form = r.choice(['val', 'val', 'int'])
        if form == 'val':
            den = r.choice([3, 9, 27, 4, 10, 8, 13])
            nm = rnd(r, 1, den - 1)
            xv = sp.Rational(nm, den)
            v = cantor_fn(xv)
            q = 'Let $c$ be the Cantor function. Find $c\\left(%s\\right)$.' % L(xv)
            sol = 'Write $x$ in base 3: $%s = %s_3$. Recipe: read digits until the first $1$; change every $2$ before it to a $1$, turn that first $1$ into the last digit, and read the result in base $2$. (If there is no $1$, just replace all $2$s by $1$s.) Here that gives $c\\left(%s\\right) = %s$.' % (L(xv), ternary_str(xv), L(xv), L(v))
            return P(2, 'di-cantor', q, NUM(v), sol)
        ask = r.choice(['deriv', 'mean'])
        if ask == 'deriv':
            v = sp.Integer(0)
            q = 'The Cantor function $c$ is differentiable almost everywhere. Compute $\\displaystyle\\int_0^1 c\'(x)\\,dx$.'
            sol = '$c$ is constant on each removed middle-third interval, so $c\'(x) = 0$ on the complement of the Cantor set, which has measure $1$. So $\\int_0^1 c\' = 0$, even though $c(1) - c(0) = 1$. The fundamental theorem of calculus $\\int_a^b F\' = F(b) - F(a)$ needs $F$ **absolutely continuous**; $c$ is continuous and increasing but not absolutely continuous.'
        else:
            v = R(1, 2)
            q = 'Compute $\\displaystyle\\int_0^1 c(x)\\,dx$, where $c$ is the Cantor function.'
            sol = 'Symmetry: $c(1 - x) = 1 - c(x)$ (reflecting the construction swaps the digits $0$ and $2$). So $\\int_0^1 c(x)\\,dx = \\int_0^1(1 - c(x))\\,dx$, which forces $\\int_0^1 c = \\frac12$.'
        return P(2, 'di-cantor', q, NUM(v), sol)
    if kind == 'dens':
        form = r.choice(['sector', 'cone', 'half'])
        if form == 'sector':
            deg = r.choice([30, 45, 60, 90, 120, 135, 150, 210, 270])
            v = R(deg, 360)
            q = 'In $\\mathbb{R}^2$ let $E$ be the closed sector with vertex at the origin and opening angle $%d^\\circ$. Find the density $\\displaystyle\\lim_{r \\to 0}\\frac{\\lambda_2(E \\cap B(0, r))}{\\lambda_2(B(0, r))}$.' % deg
            sol = '$E \\cap B(0, r)$ is a circular sector of radius $r$ with angle $\\theta = %d^\\circ$, area $\\frac{\\theta}{360^\\circ}\\pi r^2$. The ratio is $\\frac{%d}{360} = %s$ for every $r$. The density theorem says densities are $0$ or $1$ almost everywhere; the origin is just one exceptional point.' % (deg, deg, L(v))
        elif form == 'cone':
            k = r.choice([1, sp.sqrt(3), 1 / sp.sqrt(3)])
            v = sp.simplify((sp.pi - 2 * sp.atan(k)) / (2 * sp.pi))
            q = 'In $\\mathbb{R}^2$ let $E = \\{(x, y) : y > %s|x|\\}$. Find the density of $E$ at the origin, $\\displaystyle\\lim_{r \\to 0}\\frac{\\lambda_2(E \\cap B(0, r))}{\\pi r^2}$.' % (L(k) if k != 1 else '')
            sol = '$E$ is a cone between the rays at angles $\\arctan %s$ and $\\pi - \\arctan %s$ from the positive $x$-axis, an opening angle of $\\pi - 2\\arctan %s = %s$. Its intersection with any ball centered at the origin is a sector, so the density is $\\frac{%s}{2\\pi} = %s$.' % (L(k), L(k), L(k), L(sp.pi - 2 * sp.atan(k)), L(sp.pi - 2 * sp.atan(k)), L(v))
        else:
            a = rnd(r, -4, 4)
            p = R(rnd(r, 1, 3), 4)
            v = R(1, 2) * (1 + p)
            q = 'Let $E = [%d, \\infty) \\cup F$, where $F \\subseteq (-\\infty, %d)$ is a measurable set with $\\lambda(F \\cap (%d - h, %d)) = %s h$ for all small $h > 0$. Find $\\displaystyle\\lim_{h \\to 0^+}\\frac{\\lambda(E \\cap (%d - h, %d + h))}{2h}$.' % (a, a, a, a, L(p), a, a)
            sol = 'The right half $[%d, %d + h)$ is entirely in $E$, contributing $h$; the left half contributes $%s h$. So the ratio is $\\frac{h + %s h}{2h} = %s$.' % (a, a, L(p), L(p), L(v))
        return P(2, 'di-dens', q, NUM(v), sol)
    return proof_problem(r, 2, 'di-proof', DI_PROOFS)


L_DIFF = lesson(
    'Differentiation of integrals is the measure-theoretic fundamental theorem of calculus: averaging an integrable function over smaller and smaller intervals gives back the function, almost everywhere.',
    [('Lebesgue differentiation theorem', 'If $f \\in L^1_{\\mathrm{loc}}(\\mathbb{R}^n)$, then for almost every $x$, $$\\lim_{r \\to 0}\\frac{1}{\\lambda(B(x, r))}\\int_{B(x, r)}|f(y) - f(x)|\\,dy = 0,$$ so in particular the averages of $f$ over $B(x, r)$ converge to $f(x)$. Points where this holds are **Lebesgue points**; every point of continuity is one. The proof uses the Hardy–Littlewood maximal function and the Vitali covering lemma.\nIn one variable: $F(x) = \\int_a^x f$ is differentiable a.e. with $F\' = f$ a.e.'),
     ('Worked examples', '- $f = 2$ for $x < 1$, $f = 6$ for $x \\ge 1$: at $x = 1$ the symmetric averages are always $4$, not $f(1) = 6$. That\'s fine: one point is a null set.\n- $f = 7$ on $\\mathbb{Q}$, $f = t^2$ elsewhere: $F(x) = \\int_0^x f = \\frac{x^3}{3}$, so $F\'(x) = x^2$ everywhere, even where $f = 7$.\n- **Density theorem:** for measurable $E$, $\\frac{\\lambda(E \\cap B(x, r))}{\\lambda(B(x, r))} \\to \\mathbf{1}_E(x)$ a.e. A sector of angle $90^\\circ$ has density $\\frac14$ at its vertex, an allowed exception.'),
     ('Absolute continuity and the Cantor function', '$F$ is **absolutely continuous** if for every $\\varepsilon$ there is $\\delta$ with $\\sum|F(b_i) - F(a_i)| < \\varepsilon$ whenever disjoint intervals have $\\sum(b_i - a_i) < \\delta$. FTC for Lebesgue: $F(b) - F(a) = \\int_a^b F\'$ iff $F$ is absolutely continuous.\nThe Cantor function $c$ is continuous, increasing, $c\' = 0$ a.e., yet $c(1) - c(0) = 1 \\ne 0 = \\int_0^1 c\'$. Values: write $x$ in base 3, stop at the first 1, change 2s to 1s, read in base 2. E.g. $c\\left(\\frac14\\right) = c(0.0202\\ldots_3) = 0.0101\\ldots_2 = \\frac13$.')],
    ['Expecting the averages to equal $f(x)$ at every point.', 'Applying $\\int_a^b F\' = F(b) - F(a)$ to functions that are merely continuous and increasing.', 'Forgetting that $F(x) = \\int_a^x f$ ignores changes of $f$ on null sets.'],
    'Averages over shrinking balls $\\to f(x)$ a.e.\n$F = \\int_a^x f \\Rightarrow F\' = f$ a.e.\nDensity of a measurable set is $0$ or $1$ a.e.\nFTC needs absolute continuity; Cantor function fails it.')


# ================================================================== 14. modes of convergence
MODES = [
    'It converges to $0$ pointwise everywhere, but not in measure and not in $L^1$.',
    'It converges to $0$ almost everywhere and in measure, but not in $L^1$.',
    'It converges to $0$ in $L^1$ and in measure, but at no point of $[0, 1]$ does $f_n(x)$ converge.',
    'It converges to $0$ uniformly, but not in $L^1$.',
]


MC_PROOFS = [
    ('Let $1 \\le p < \\infty$. Prove that if $f_n \\to f$ in $L^p$, then $f_n \\to f$ in measure.',
     'Fix $\\varepsilon > 0$. By Chebyshev\'s inequality applied to $|f_n - f|^p$, $$\\mu(\\{|f_n - f| \\ge \\varepsilon\\}) = \\mu(\\{|f_n - f|^p \\ge \\varepsilon^p\\}) \\le \\frac{1}{\\varepsilon^p}\\int|f_n - f|^p = \\frac{\\|f_n - f\\|_p^p}{\\varepsilon^p} \\to 0.$$',
     'Chebyshev turns a small $L^p$ norm into a small measure of the set where the difference is big.'),
    ('(Riesz) Prove that if $f_n \\to f$ in measure, then some subsequence $f_{n_k} \\to f$ almost everywhere.',
     'Choose $n_1 < n_2 < \\cdots$ with $\\mu(E_k) < 2^{-k}$, where $E_k = \\{|f_{n_k} - f| \\ge 2^{-k}\\}$. Since $\\sum_k\\mu(E_k) < \\infty$, Borel–Cantelli gives $\\mu(\\limsup E_k) = 0$. If $x \\notin \\limsup E_k$, then $x \\notin E_k$ for all $k \\ge K(x)$, i.e. $|f_{n_k}(x) - f(x)| < 2^{-k}$ for $k \\ge K(x)$, so $f_{n_k}(x) \\to f(x)$. Hence $f_{n_k} \\to f$ a.e.',
     'Pick the subsequence fast enough that the bad sets have summable measure, then use Borel–Cantelli.'),
    ('(Egorov) Let $\\mu(X) < \\infty$ and let $f_n \\to f$ a.e., all finite-valued and measurable. Prove that for every $\\varepsilon > 0$ there is $A$ with $\\mu(A) < \\varepsilon$ and $f_n \\to f$ uniformly on $X \\setminus A$.',
     'Discard the null set where convergence fails. For $m, k \\ge 1$ let $E_{m,k} = \\bigcup_{n \\ge k}\\{|f_n - f| \\ge 1/m\\}$. For fixed $m$ these decrease in $k$, and $\\bigcap_k E_{m,k} = \\varnothing$ because $f_n(x) \\to f(x)$. Since $\\mu(X) < \\infty$, continuity from above gives $\\mu(E_{m,k}) \\to 0$; choose $k_m$ with $\\mu(E_{m,k_m}) < \\varepsilon 2^{-m}$. Let $A = \\bigcup_m E_{m,k_m}$, so $\\mu(A) < \\varepsilon$. If $x \\notin A$, then for every $m$ and all $n \\ge k_m$, $|f_n(x) - f(x)| < 1/m$. That is uniform convergence on $X \\setminus A$.',
     'For each accuracy $1/m$, the set where some late $f_n$ is still off by $1/m$ shrinks to nothing; finite measure turns that into small measure. Spend $\\varepsilon 2^{-m}$ on accuracy $1/m$.'),
    ('Let $\\mu(X) < \\infty$. Prove that if $f_n \\to f$ almost everywhere, then $f_n \\to f$ in measure, and show by example that finiteness of $\\mu$ is needed.',
     'Fix $\\varepsilon > 0$ and let $E_n = \\{|f_n - f| \\ge \\varepsilon\\}$, $G_k = \\bigcup_{n \\ge k}E_n$. The sets $G_k$ decrease, and every $x$ where $f_n(x) \\to f(x)$ lies outside $G_k$ for large $k$, so $\\mu\\left(\\bigcap_k G_k\\right) = 0$. Since $\\mu(G_1) \\le \\mu(X) < \\infty$, continuity from above gives $\\mu(G_k) \\to 0$, and $\\mu(E_k) \\le \\mu(G_k) \\to 0$.\nExample on $\\mathbb{R}$: $f_n = \\mathbf{1}_{[n, n + 1]} \\to 0$ everywhere, but $\\lambda(\\{f_n \\ge \\frac12\\}) = 1$ for all $n$.',
     'Continuity from above applied to the tail unions of the bad sets. It needs a set of finite measure to start from.'),
]


def g_modes(r, tier):
    if tier == 1:
        kind = kind_of(tier, ['which', 'pnorm', 'meas'], 'mc1')
        if kind == 'which':
            ex = r.choice([0, 1, 2, 3])
            c = rnd(r, 1, 9)
            if ex == 0:
                Lw = rnd(r, 1, 3)
                desc = 'f_n = %s\\mathbf{1}_{[n, n + %d]} \\text{ on } \\mathbb{R}' % ('' if c == 1 else c, Lw)
                why = 'For each $x$, $f_n(x) = 0$ once $n > x$: pointwise convergence. But $\\lambda(\\{f_n \\ge %s\\}) = %d$ for all $n$ (no convergence in measure), and $\\int f_n = %d$ (no $L^1$ convergence). The mass escapes to infinity.' % (L(R(c, 2)), Lw, c * Lw)
            elif ex == 1:
                desc = 'f_n = %sn\\,\\mathbf{1}_{(0, 1/n)} \\text{ on } [0, 1]' % ('' if c == 1 else c)
                why = '$f_n(x) = 0$ once $\\frac1n < x$, so $f_n \\to 0$ everywhere. $\\lambda(\\{f_n \\ne 0\\}) = \\frac1n \\to 0$, so it converges in measure. But $\\int f_n = %d$ for all $n$: no $L^1$ convergence.' % c
            elif ex == 2:
                desc = '%s\\mathbf{1}_{[j2^{-k}, (j+1)2^{-k}]} \\text{ for } n = 2^k + j, \\ 0 \\le j < 2^k \\text{ (the typewriter sequence)}' % ('' if c == 1 else c)
                desc = 'f_n = ' + desc
                why = '$\\|f_n\\|_1 = %s2^{-k} \\to 0$, so $f_n \\to 0$ in $L^1$ and in measure. But for each $x \\in [0, 1]$ and each $k$, some $j$ has $x$ in the $j$th interval of length $2^{-k}$, so $f_n(x) = %d$ infinitely often while also $f_n(x) = 0$ infinitely often: no pointwise limit anywhere.' % ('' if c == 1 else '%d \\cdot ' % c, c)
            else:
                desc = 'f_n = \\frac{%d}{n}\\mathbf{1}_{[0, n]} \\text{ on } \\mathbb{R}' % c
                why = '$\\sup|f_n| = \\frac{%d}{n} \\to 0$: uniform convergence. But $\\int f_n = %d$ for all $n$, so no $L^1$ convergence. The mass spreads out thinly over a growing interval.' % (c, c)
            order = list(range(4)); r.shuffle(order)
            q = 'Let $%s$. Which statement is true?' % desc
            return P(1, 'mc-which', q, CHOICE([MODES[i] for i in order], order.index(ex)), why)
        if kind == 'pnorm':
            a = r.choice([R(1, 2), R(1, 3), sp.Integer(1), sp.Integer(2), R(1, 4), R(3, 2)])
            p = r.choice([1, 2, 3, 4])
            e = a * p - 1
            v = None if e > 0 else (sp.Integer(1) if e == 0 else sp.Integer(0))
            q = 'Let $f_n = n^{%s}\\mathbf{1}_{[0, 1/n]}$ on $[0, 1]$. Find $\\displaystyle\\lim_{n \\to \\infty}\\|f_n\\|_{%d}$ (type infinity if it diverges).' % (L(a), p)
            sol = '$\\|f_n\\|_{%d}^{%d} = \\int_0^{1/n} n^{%s}\\,dx = n^{%s}$, so $\\|f_n\\|_{%d} = n^{%s}$. ' % (p, p, L(a * p), L(e), p, L(e / p))
            sol += ('The exponent is positive, so the norm $\\to \\infty$.' if e > 0 else 'The exponent is $0$, so the norm is $1$ for every $n$.' if e == 0 else 'The exponent is negative, so the norm $\\to 0$: $f_n \\to 0$ in $L^{%d}$.' % p)
            sol += ' (In every case $f_n \\to 0$ a.e. and in measure; which $L^p$ norms go to $0$ depends on $p$.)'
            return P(1, 'mc-pnorm', q, NUMINF(v), sol)
        Nn = rnd(r, 2, 9)
        eps = R(1, r.choice([2, 3, 4, 10]))
        v = 1 - eps ** R(1, Nn)
        q = 'Let $f_n(x) = x^n$ on $[0, 1]$. Compute $\\lambda(\\{x \\in [0, 1] : f_{%d}(x) > %s\\})$.' % (Nn, L(eps))
        sol = '$x^{%d} > %s \\iff x > \\left(%s\\right)^{1/%d}$, so the set is $\\left(%s, 1\\right]$ with measure $1 - %s \\approx %s$. As $n \\to \\infty$, $\\varepsilon^{1/n} \\to 1$, so these measures go to $0$: $x^n \\to 0$ in measure on $[0, 1]$.' % (Nn, L(eps), L(eps), Nn, L(eps ** R(1, Nn)), L(eps ** R(1, Nn)), num_str(float(v), 5))
        return P(1, 'mc-meas', q, NUM(v, show='$1 - \\left(%s\\right)^{1/%d} \\approx %s$' % (L(eps), Nn, num_str(float(v), 4))), sol)
    kind = kind_of(tier, ['egorov', 'type', 'proof'], 'mc2')
    if kind == 'egorov':
        dlt = R(1, r.choice([2, 4, 5, 10, 20]))
        eps = R(1, r.choice([10, 100, 1000]))
        Nn = 1
        while (1 - dlt) ** Nn >= eps:
            Nn += 1
        assert (1 - dlt) ** Nn < eps <= (1 - dlt) ** (Nn - 1)
        q = '$f_n(x) = x^n$ converges to $0$ uniformly on $[0, 1 - \\delta]$ for each $\\delta > 0$ (Egorov in action: remove a set of measure $\\delta$). With $\\delta = %s$, find the smallest $N$ such that $|f_n(x)| < %s$ for all $x \\in [0, %s]$ and all $n \\ge N$.' % (L(dlt), L(eps), L(1 - dlt))
        sol = 'On $[0, %s]$ the largest value of $x^n$ is $\\left(%s\\right)^n$, and it decreases in $n$. We need $\\left(%s\\right)^N < %s$, i.e. $N > \\frac{\\ln %s}{\\ln %s} \\approx %s$. The smallest integer is $N = %d$.' % (L(1 - dlt), L(1 - dlt), L(1 - dlt), L(eps), L(eps), L(1 - dlt), num_str(float(sp.log(eps) / sp.log(1 - dlt)), 3), Nn)
        return P(2, 'mc-egorov', q, NUM(Nn), sol)
    if kind == 'type':
        k = rnd(r, 2, 6)
        j = rnd(r, 0, 2 ** k - 1)
        Nn = 2 ** k + j
        p = r.choice([1, 2, 3])
        v = sp.Integer(2) ** (R(-k, p))
        q = 'In the typewriter sequence $f_n = \\mathbf{1}_{[j2^{-k}, (j+1)2^{-k}]}$, $n = 2^k + j$ with $0 \\le j < 2^k$, compute $\\|f_{%d}\\|_{%d}$ on $[0, 1]$.' % (Nn, p)
        sol = '$%d = 2^{%d} + %d$, so $k = %d$, $j = %d$, and $f_{%d}$ is the indicator of $\\left[\\frac{%d}{%d}, \\frac{%d}{%d}\\right]$, an interval of length $2^{-%d}$. So $\\|f_{%d}\\|_{%d} = \\left(2^{-%d}\\right)^{1/%d} = %s$.' % (Nn, k, j, k, j, Nn, j, 2 ** k, j + 1, 2 ** k, k, Nn, p, k, p, L(v))
        sol = sol.replace(')^{1/1}', ')')
        return P(2, 'mc-type', q, NUM(v), sol)
    return proof_problem(r, 2, 'mc-proof', MC_PROOFS)


L_MODES = lesson(
    'A sequence of functions can converge in several genuinely different ways. Knowing which modes imply which, and the standard examples that separate them, is most of the subject.',
    [('The modes', '- **Pointwise / a.e.:** $f_n(x) \\to f(x)$ for (almost) every $x$.\n- **Uniform:** $\\sup|f_n - f| \\to 0$.\n- **In $L^p$:** $\\|f_n - f\\|_p \\to 0$.\n- **In measure:** $\\mu(\\{|f_n - f| \\ge \\varepsilon\\}) \\to 0$ for every $\\varepsilon > 0$.\n- **Almost uniform:** uniform off sets of arbitrarily small measure.'),
     ('Implications', '- $L^p$ $\\Rightarrow$ in measure (Chebyshev).\n- In measure $\\Rightarrow$ a subsequence converges a.e. (Riesz).\n- If $\\mu(X) < \\infty$: a.e. $\\Rightarrow$ in measure, and a.e. $\\Rightarrow$ almost uniform (**Egorov**).\n- a.e. + domination $\\Rightarrow$ $L^1$ (DCT).\nExample: $x^n \\to 0$ a.e. on $[0, 1]$ but not uniformly; on $[0, 0.9]$ it is uniform, and $[0.9, 1]$ has measure only $0.1$.'),
     ('The separating examples', '| Sequence | a.e. | in measure | $L^1$ |\n|---|---|---|---|\n| $\\mathbf{1}_{[n, n + 1]}$ on $\\mathbb{R}$ | yes | no | no |\n| $n\\mathbf{1}_{(0, 1/n)}$ on $[0, 1]$ | yes | yes | no |\n| typewriter on $[0, 1]$ | no | yes | yes |\n| $\\frac1n\\mathbf{1}_{[0, n]}$ on $\\mathbb{R}$ | yes (uniform) | yes | no |\nTypewriter: for $n = 2^k + j$, $f_n = \\mathbf{1}_{[j2^{-k}, (j+1)2^{-k}]}$; the bump sweeps across $[0, 1]$ again and again while getting thinner.\nFor $f_n = n^a\\mathbf{1}_{[0, 1/n]}$: $\\|f_n\\|_p = n^{a - 1/p}$, so it goes to $0$ in $L^p$ exactly when $a < \\frac1p$.')],
    ['Thinking a.e. convergence implies convergence in measure on infinite measure spaces.', 'Thinking convergence in measure implies a.e. convergence of the whole sequence (only a subsequence).', 'Mixing up the roles of $p$: big $p$ makes concentrating spikes worse.'],
    '$L^p \\Rightarrow$ measure $\\Rightarrow$ a.e. along a subsequence.\nFinite measure: a.e. $\\Rightarrow$ measure; Egorov.\nCounterexamples: sliding bump, spike, typewriter, spreading.\n$n^a\\mathbf{1}_{[0,1/n]} \\to 0$ in $L^p$ iff $a < 1/p$.')


SKILLS = {
    'algebras': (L_SIGMA, g_sigma),
    'outer-measure-and-caratheodory-s-construction': (L_OUTER, g_outer),
    'lebesgue-measure': (L_LEB, g_lebesgue),
    'measurable-functions': (L_MEASFUN, g_measfun),
    'simple-functions-and-the-lebesgue-integral': (L_SIMPLE, g_simple),
    'monotone-convergence-theorem': (L_MCT, g_mct),
    'fatou-s-lemma': (L_FATOU, g_fatou),
    'dominated-convergence-theorem': (L_DCT, g_dct),
    'lp-spaces': (L_LP, g_lp),
    'holder-and-minkowski-inequalities': (L_HOLDER, g_holder),
    'product-measures-and-fubini-tonelli': (L_FUBINI, g_fubini),
    'radon-nikodym-theorem': (L_RN, g_rn),
    'differentiation-of-integrals': (L_DIFF, g_diff),
    'modes-of-convergence': (L_MODES, g_modes),
}
