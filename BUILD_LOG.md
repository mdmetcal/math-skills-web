# Build log

One entry per build run: what got built, and anything worth knowing.

## 2026-12-03 (set up by hand)
- Calculus 2 content so far: Integrals & FTC (12), Integration techniques (16), Applications of integration (18),
  Differential equations in calculus (8), Sequences & series (16), Power & Taylor series (13). 83 skills, 1,922 problems.
- Added interval and "infinity" answers to the grader, graphs in lessons (`[[graph ...]]`), and a "Lessons built" progress bar.
- Fixed: tiny numeric answers (like 1/40320) used to accept 0. Retries now top up from the same tier when a type runs out.
- Moved generators into `build/`, added `build/check.py`, `build/next.py`, and CLAUDE.md for the nightly builds.
- Next up: Calculus 1 (limits, derivatives, transcendental functions, applications of derivatives), then the last
  14 Calc 2 skills (parametric & polar).

## 2026-12-04 (nightly build)
- Built Calculus 1: Limits & continuity (13), Derivatives (14), Calculus of transcendental functions (8).
  35 skills, 840 problems. Lessons built: 118 of 1848 (6.4%). Calculus 1 is now 47 of 62.
- First modules to use graphs in problems (limits from graphs, discontinuity types, derivatives from graphs).
  The graph check in `check.py` stopped at the first `]]` inside a graph's point arrays and failed every
  graph; it now matches up to the end of the line, like the site's renderer does.
- Grader: "DNE", "does not exist" and "undefined" now count as the "diverges" answer, since limit problems
  ask students to type DNE. Added grader test cases for it.
- Gotcha for later modules: answers with huge values (like 32(4x + 7)^7) fail the "wrong answer is rejected"
  check because adding x^2 is inside the relative tolerance. Keep coefficients and exponents modest.
- Next up: Applications of derivatives (last Calc 1 topic), then Calc 2 parametric & polar.

## 2026-12-04 (manual run: finish Calculus 1)
- Started by hand to finish Calculus 1. Limits, Derivatives and Transcendental functions were already live from
  the nightly run earlier today, so this run built only the last topic: Applications of derivatives (15 skills,
  360 problems). Calculus 1 is now complete (62 of 62). Lessons built: 133 of 1848 (7.2%).
- Graphs used for the extreme value theorem, curve sketching (reading the graph of f') and the sketch model answers.
- Graph convention reminder: open dots mean "not on the graph", so mark extrema and inflection points with filled dots.
- Next up: Calc 2 parametric & polar, then Precalculus.

## 2026-12-04 (nightly build)
- Built Calculus of parametric & polar curves (14), Functions in depth (10) and Transformations of graphs (6).
  30 skills, 720 problems. Calculus 2 is now complete (97 of 97), and Precalculus has started (16 of 123).
  Lessons built: 163 of 1848 (8.8%).
- Gotcha: SymPy's `Integral(...).evalf()` is only accurate to about 3 digits when the integrand has an absolute
  value (like the speed |sin 2t|). `calc2_parametric.py` has a `num_integral` helper that uses mpmath quad split at
  multiples of pi/4 instead. Use it (or something like it) for any numeric integral with a kink.
- Graph problems: domain/range from a segment with open or filled ends, intervals of increase from a polyline,
  cubics with labeled turning points, parent function identification, and equations from transformed graphs
  (asymptotes drawn with `vlines`/`hlines`, which render dashed).
- EXPR answers with square roots, logs or reciprocals pass `pts=` inside the domain (see `domain_pts` in
  `precalc_transforms.py`); the default test points 0.23 to 0.86 can fall outside it.
- Next up: Precalculus polynomial functions, rational expressions, exponentials & logarithms.

## 2026-12-05 (nightly build)
- Built Polynomial functions & theorems (10), Rational expressions & equations (8) and Exponentials & logarithms (11).
  29 skills, 696 problems. Precalculus is at 45 of 123 (Algebra 2 shares these topics and is at 39 of 115).
  Lessons built: 192 of 1848 (10.4%).
- New helpers in `precalc_polynomials.py` that the later precalc modules import: `dpoly` (descending-order polynomial
  LaTeX, also takes a coefficient list and a variable name), `lin`, `fac`, `synth` (synthetic division as a markdown
  table) and `kind_of`, a round-robin chooser for problem types. With plain `r.choice`, a seed sometimes drew one type
  for all 12 problems in a tier; `kind_of` gives every type its turn.
- Gotcha: `TIDY` deletes `\frac{1}{1}`, so a solution that writes "ratio of leading coefficients 1 over 1" as a
  `\frac` loses it. Write such ratios in words or pick values that avoid it.
- Gotcha: the grader reads `log(...)` as the natural log, so typed answers to "find log_b N" questions are numbers
  (decimals or exact `ln` expressions), never `log(...)` expressions. Rounded answers use explicit tolerances
  ("two decimal places" gets 0.006, "nearest cent" 0.011, "nearest whole number" 0.51).
- Polynomial and rational graph problems scale the leading coefficient (powers of 1/2) so the curve fits a
  -10..10 window. Logistic curve in the models lesson uses `grid=100`.
- Next up: Unit circle & trig functions, Trig identities & equations, Law of sines & cosines.

## 2026-12-05 (manual run: graduate real analysis)
- Michael asked for graduate real analysis, so this run skipped ahead in the queue. Built Measure & Lebesgue
  integration (14) and Functional analysis (11): 25 skills, 600 problems. Graduate real analysis is complete
  (25 of 25). Lessons built: 217 of 1848 (11.7%).
- Problem mix: tier 1 is auto-checked computation (measures of sets, Lebesgue integrals, MCT/DCT limits, Lp and
  operator norms, Fourier coefficients, projections, eigenvalues of integral operators) plus true/false checks.
  Tier 2 adds harder parametrized computations and SELF proof problems with full model proofs (about a third of tier 2).
- A few answers are verified numerically with mpmath instead of symbolically (the n times integral of x^n g limits,
  zeta-value integrals, weak limits checked at n = 40). Everything else has SymPy asserts.
- Gotcha: `TIDY` strips `^{1}` after a letter, which breaks an upper limit like `\int_y^{1}`. Write `\int_y^{\,1}`.
- Some true/false and proof types have only 2 or 3 problems per tier; retries fall back to the same tier.
- The regular queue resumes with Unit circle & trig functions.
