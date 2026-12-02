# Math Skill Web

An interactive map of mathematics: 208 topics and 1,848 exam-level skills from counting to graduate math, with courses, recommended books, checkpoints and practice finals.

## What's in this folder

| File | What it is |
| --- | --- |
| `index.html` | The whole site |
| `skills.json` | The map: topics, skills, prerequisites, books, courses |
| `config.js` | Where you paste your Supabase values to turn on accounts (optional) |
| `privacy.html` | Privacy policy |
| `supabase.sql` | Database setup for accounts (optional) |

---

## Part 1: Put the site online (about 10 minutes, free)

1. Make a free account at github.com.
2. Click **+** (top right) → **New repository**. Name it something like `math-skill-web`, set it to **Public**, and click **Create repository**.
3. On the next page, click **uploading an existing file**. Drag in every file from this folder and click **Commit changes**.
4. Go to the repository's **Settings** → **Pages**. Under "Build and deployment", set Source to **Deploy from a branch**, Branch to **main** and folder **/ (root)**, then **Save**.
5. Wait a minute or two and refresh. The page shows your address, which looks like `https://YOUR-USERNAME.github.io/math-skill-web/`.

That's a working site. Progress saves in each visitor's browser, and anyone can download or upload their progress file in Settings.

**To change a file later:** open it on GitHub, click the pencil icon, edit, and click **Commit changes**. The site updates within a minute or two.

---

## Part 2: Turn on accounts (optional, about 15 minutes, free)

1. Make a free account at supabase.com and create a **New project**. Pick any name and a strong database password, and wait for it to finish setting up.
2. Open **SQL Editor** → **New query**, paste everything in `supabase.sql`, and click **Run**.
3. Open **Project Settings** → **API** (sometimes called **API Keys**). Copy:
   - the **Project URL**
   - the public **anon** or **publishable** key. **Never** use the `service_role` or secret key; it would give anyone full access.
4. On GitHub, edit `config.js` and paste those two values between the quotes. Commit.
5. Back in Supabase, open **Authentication** → **URL Configuration**. Set **Site URL** to your GitHub Pages address from Part 1, and add the same address under **Redirect URLs**. Save.
6. Visit your site, click **Sign in**, enter your email, and click the link you receive. You're in.

**Good to know:**
- Sign-in uses one-time email links, so there are no passwords to store or leak.
- Supabase's built-in email sender is limited and meant for small projects. If lots of people sign up, connect your own email service under **Authentication** → **SMTP Settings**.
- Supabase pauses free projects that get too little database activity for a week. A site people use won't pause. If yours does, open the project in the Supabase dashboard and restore it; no data is lost.

---

## Practice problems

Checkpoints and practice finals are written and graded by Claude. Visitors can either:
- add **their own Anthropic API key** in Settings (stored only in their browser and sent only to Anthropic, so they pay for their own use), or
- click **Copy the prompt** on any checkpoint and paste it into claude.ai to work through it there for free.

**Never put your own API key into these files.** Anything in them is public, and anyone could use your key.

## Before you launch

- `privacy.html` is filled in with your name, contact email and an effective date of December 2, 2026. If you launch on a later day, update the date.
- GitHub Pages is for non-commercial sites. If you ever charge for this, move to different hosting.
