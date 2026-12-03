# Math Skill Web: build instructions

This repo is Michael Metcalf's free math-learning site, served by GitHub Pages at
https://mdmetcal.github.io/math-skills-web/ straight from `main`. Anything pushed to `main` is live a minute later.

The site is a map of 1,848 math skills (`skills.json`). Each skill gets a written lesson plus a bank of
auto-checked practice problems. Most skills don't have one yet. The job is to keep building them,
topic by topic, without breaking what's already live.

## Hard rules

- **Never edit or overwrite `config.js`.** It holds Michael's Supabase settings.
- Never commit secrets, tokens, or anything from outside this repo.
- Only push when `python3 build/check.py` passes. A broken push breaks the live site.
- No em dashes anywhere (lessons, problems, commit messages, the build log). Michael doesn't want them.
  `check.py` fails on them.
- Write lessons the way a good tutor talks: casual, clear, human. Not stiff textbook prose, not hype.
- The site must never depend on an AI at runtime. Everything is static JSON + the browser.

## Layout

```
index.html            the whole app (map, lesson pages, practice engine, grader)
skills.json           the map: nodes (topics) with subs (skills), courses, stages
index.json            which skills are built: {topic_id: [skill_key, ...]}
<topic>.json          built content for one topic (generated, don't hand-edit)
math.js, tex-svg-full.js   vendored libraries (grader + MathJax)
build/framework.py    helpers: answer builders, bank(), GRAPH(), latex helpers
build/build.py        python3 build/build.py <module> -> writes <topic>.json + index.json
build/check.py        runs every check; exit 0 = safe to publish
build/next.py         progress + the next topics to build, in queue order
build/topics/*.py     one generator module per topic (the source of truth for content)
BUILD_LOG.md          one short entry per build run
```

Files live flat at the repo root because the site loads `<topic>.json` from the root.

## Each build run

1. `git pull` (or clone fresh). Install tools if missing:
   `pip install --break-system-packages sympy playwright && python3 -m playwright install chromium`
2. `python3 build/next.py` and take topics from the top of the "Next topics" list. Don't skip ahead.
3. For each topic:
   1. Read the topic's skills in `skills.json` (`nodes[].subs`, each has `k` key and `n` name).
      Look at one existing module in `build/topics/` (for example `calc2_series.py`) for the pattern.
   2. Write `build/topics/<course>_<topic>.py` covering **every** skill in the topic. Module name:
      short course prefix + topic, e.g. `calc1_limits.py`, `precalc_functions.py`, `alg1_linear.py`.
   3. `python3 build/build.py <module>`. Every skill should report tier1=12 tier2=12 (at least 8 is OK
      when a skill genuinely has few distinct variants).
   4. `python3 build/check.py <topic>` must say ALL CHECKS PASSED. Fix and rebuild until it does.
   5. Read a random sample of the built problems (q, ans.show, sol) and sanity-check the math and wording
      yourself. Automated checks catch broken formulas, not wrong teaching.
   6. Commit that topic alone and push (see "Committing").
4. Stop after about 3 topics, or earlier if the conversation is getting long. Better to push 2 clean topics
   than leave a half-finished third one. Never leave the repo with a failing check.
5. Append an entry to `BUILD_LOG.md` (date, topics built, skill count, anything odd) and push it.

If a topic can't be made to pass, don't push it: `git checkout -- index.json <topic>.json`, keep the module
on a note in BUILD_LOG.md, and move on to the next topic.

## Committing

Commit straight to `main`, one commit per topic, message like `Add lessons: Limits & continuity (13 skills)`.
End every commit message with the attribution lines from the session's system reminder, if there is one.
Push with `git -c push.negotiate=true push origin main`. If rejected because main moved, `git pull --rebase` and retry.

## Content format

A module defines:

```python
TOPIC = 'limits'                       # topic id from skills.json
SKILLS = {'limit-laws': (LESSON, gen), ...}   # every skill key in that topic
```

**Lesson** (use the `lesson(intro, sections, mistakes, summary)` helper pattern from existing modules):
- `intro`: 1 to 3 sentences on what this is and why it matters.
- `sections`: 2 to 4 `(heading, body)` pairs that actually teach: the idea, the method as steps, a worked
  example with numbers, special cases. Someone who forgot this skill should be able to learn it from the page alone.
- `mistakes`: 2 to 4 common mistakes.
- `summary`: a few short lines, newline-separated.

**Generator** `gen(r, tier)` uses the `random.Random` `r` and returns `P(tier, type, q, ans, sol)` or `None`
(rejected draw). `bank()` calls it until it has 12 unique problems per tier.
- Tier 1 = same difficulty as the lesson's worked example. Tier 2 = harder, exam level ("score 100 on the final").
- `type` groups problems for retries: a miss draws 3 more of the same skill, tier and type. Aim for at least
  4 variants per (tier, type); parametrize numbers so there are many.
- `sol` is a real step-by-step explanation, shown after the student answers. Every problem needs one.
- **Compute answers with SymPy, don't hand-type them.** Use asserts to cross-check formulas
  (e.g. `assert sp.simplify(sp.limit(f, x, a) - ans) == 0`). Wrong answer keys are the worst possible bug.

**Answer builders** (in `framework.py`):
- `NUM(v)`: a number. Student can type `3/4`, `pi/2`, `ln(2)`, decimals. Default tolerance is relative for small values.
- `NUMDIV(v_or_None)`: number or "diverges"/"DNE". Use None for diverges / does not exist / infinite limit.
- `NUMINF(v_or_None)`: number or "infinity".
- `EXPR(expr)`: expression in **x only** (the grader substitutes x). For other variables, ask for a number instead.
  Pass `pts=` near the center for Taylor-style answers, `show=` for nicer display (`tpoly`, `asc`).
- `ANTI(F, f)`: antiderivative, checked up to a constant (verifies F' = f at build time).
- `INTERVAL(lo, hi, lc, rc)`: interval answers; None = infinite end.
- `CHOICE(options, correct_index)`: multiple choice (options may contain $math$).
- `SELF(show)`: self-checked (student compares with the shown answer). Use for proofs, sketches, explanations.
  Put a complete model answer in `show` and the reasoning in `sol`.

**Text format** (lessons, questions, solutions): `$...$` inline math, `$$...$$` display math (LaTeX via MathJax),
`**bold**`, lines starting `- ` or `1. ` for lists, `| a | b |` markdown tables, and graphs:
`GRAPH(xrange, yrange, curves=[(sympy_expr, a, b) or [[x,y],...]], dots=[(x, y, open?)], vlines=[...], hlines=[...], labels=[(x, y, 'text')], grid=1)`
returns a line you can concatenate into any text. Use graphs for "from a graph" skills, geometry, and anywhere
a picture teaches better.

**Gotchas we already hit:**
- Use `L(expr)` for LaTeX (ln notation, arcsin). `TIDY` strips `^{1}`, so write `\tan x` with a space, never `\tanx`.
- Polynomials from SymPy print in odd orders. Use `tpoly(coeffs, a)` or `asc(expr)` for display.
- Don't write money with a dollar sign (it starts math mode). Write "5 dollars" or "75 cents".
- Use `\\displaystyle` for sums/limits/integrals inside inline math in questions.
- Proof-based courses: write `SELF` problems with full model proofs. Banks can lean on parametrized statements
  (different numbers, sets, functions) so there are still 12 per tier.

## Queue

`build/next.py` holds the order: Calculus 1, the rest of Calculus 2, Precalculus, Algebra 2, Algebra 1,
Geometry, Pre-algebra, Middle school, Elementary, intro Statistics, then Calculus 3, Linear algebra,
Differential equations, Probability, Mathematical statistics, Discrete math, Intro to proofs, Number theory,
the proof-based undergrad courses, and the graduate courses, then any topic not in a course.
Topics shared between courses only need building once.
