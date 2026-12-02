# Math Skill Web

**A map of all of math, from counting to grad school, that you can actually work through.**

**[Open the site](https://YOUR-USERNAME.github.io/math-skill-web/)**

I have a math degree and realized I'd forgotten a lot of it. I wanted a way to relearn it properly: see how everything connects, know what to study next, and practice until I could ace the exam again. So I built this.

## What it is

The whole subject laid out as a skill tree, like the ones in video games. Seven branches grow outward from counting in the center: number theory, algebra, geometry and topology, calculus and analysis, applied math, probability and statistics, and logic and discrete math. Each ring is a level, from early elementary school out to graduate courses.

- **208 topics and 1,848 specific skills.** Every topic is broken down into the things an exam actually tests. Calculus 2 alone has 97.
- **Prerequisites drawn as lines**, so you can see what every topic builds on and what it unlocks.
- **34 courses**, from Algebra 1 to graduate algebra, each showing what percent of its skills you've proven you know.
- **Recommended books and free resources** for every topic.
- **Goals.** Pick a destination (say, Galois theory) and the map lights up every topic on the way there, in order.

## How the practice works

Every skill has a checkpoint:

1. A quick refresher and a worked example
2. One problem of the same type and difficulty, then the solution
3. Three harder problems, then the solutions
4. **Every problem you miss gives you 3 more of the same kind**, until you get it

The point is to fix what you don't know, not just score you. Each course also has a **practice final**: 10 problems at real final-exam difficulty, aimed at the skills you haven't proven yet, with the same 3-more-per-miss rule and a score at the end.

Problems are written and graded by Claude. You can either add your own Anthropic API key in Settings (it stays in your browser and only goes to Anthropic), or copy any checkpoint as a prompt and work through it on Claude.ai for free.

## Your progress

Progress saves in your browser automatically. If accounts are turned on, you can sign in with an emailed link and your progress follows you to any device. You can also download your progress as a file anytime. See the [privacy policy](privacy.html) for exactly what's stored.

## Built with

Plain HTML and JavaScript, hosted free on GitHub Pages. Math is rendered with [MathJax](https://www.mathjax.org/), accounts run on [Supabase](https://supabase.com/), and problems come from [Claude](https://www.anthropic.com/).

Running your own copy? See [SETUP.md](SETUP.md).

## Feedback

Spotted a missing skill, a wrong prerequisite, or a better book? [Open an issue](../../issues) or email stockfishdevil@gmail.com.
