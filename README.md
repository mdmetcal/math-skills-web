# Math Skill Web

**A map of all of math, from counting to grad school, that you can actually work through.**

**[Open the site](https://mdmetcal.github.io/math-skills-web/)**

I have a math degree and realized I'd forgotten a lot of it. I wanted a way to relearn it properly: see how everything connects, know what to study next, and practice until I could ace the exam again. So I built this.

## What it is

The whole subject laid out as a skill tree, like the ones in video games. Seven branches grow outward from counting in the center: number theory, algebra, geometry and topology, calculus and analysis, applied math, probability and statistics, and logic and discrete math. Each ring is a level, from early elementary school out to graduate courses.

- **208 topics and 1,848 specific skills.** Every topic is broken down into the things an exam actually tests. Calculus 2 alone has 97.
- **Prerequisites drawn as lines**, so you can see what every topic builds on and what it unlocks.
- **34 courses**, from Algebra 1 to graduate algebra, each showing what percent of its skills you've proven you know.
- **Recommended books and free resources** for every topic.
- **Goals.** Pick a destination (say, Galois theory) and the map lights up every topic on the way there, in order.

## How you learn

Every skill has its own page with a **lesson**: the idea behind it, the precise rule, the method step by step, worked examples from easy to exam-level, common mistakes, and a summary to remember.

## How the practice works

Then comes the skill's **checkpoint**:

1. A problem at the same level as the lesson's examples
2. Three harder problems
3. **Every problem you miss gives you 3 more of the same kind**, until you get it

Answers and explanations stay hidden until you check your work. Numbers and expressions are graded automatically (antiderivatives are accepted with or without + C, in any equivalent form). Written answers you compare against the solution yourself. There's also unlimited extra practice on every skill, a mixed checkpoint for each topic, and a **practice final** for each course: 10 problems at final-exam difficulty with a score at the end.

Everything runs in your browser. No AI and no outside services are involved in lessons, problems or grading. Every problem and answer is generated ahead of time and checked by a computer algebra system.

## What's done so far

Lessons and problem banks are being written course by course, starting with Calculus 2. Skills without a lesson yet say "Lesson coming soon."

## Your progress

Progress saves in your browser automatically. If accounts are turned on, you can sign in with an emailed link and your progress follows you to any device. You can also download your progress as a file anytime. See the [privacy policy](privacy.html) for exactly what's stored.

## Built with

Plain HTML and JavaScript, hosted free on GitHub Pages. Math is rendered with [MathJax](https://www.mathjax.org/), answers are checked with [math.js](https://mathjs.org/), problems are generated and verified with [SymPy](https://www.sympy.org/) (see `content-src/`), and accounts run on [Supabase](https://supabase.com/).

Running your own copy? See [SETUP.md](SETUP.md).

## Feedback

Spotted a missing skill, a wrong prerequisite, or a better book? [Open an issue](../../issues) or email stockfishdevil@gmail.com.
