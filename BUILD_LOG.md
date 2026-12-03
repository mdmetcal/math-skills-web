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
