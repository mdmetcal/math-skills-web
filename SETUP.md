# Setup guide

How to put Math Skill Web online and turn on accounts. (This file is for whoever runs the site; visitors can ignore it.)

## What's in this folder

| File | What it is |
| --- | --- |
| `index.html` | The whole site |
| `skills.json` | The map: topics, skills, prerequisites, books, courses |
| `README.md` | The project's front page on GitHub |
| `SETUP.md` | This guide |
| `config.js` | Where you paste your Supabase values to turn on accounts (optional) |
| `privacy.html` | Privacy policy |
| `supabase.sql` | Database setup for accounts (optional) |
| `index.json` | List of skills that have lessons |
| `integration-techniques.json` (and more like it) | Lessons and problem banks, one file per topic |
| `math.js`, `tex-svg-full.js` | Bundled math libraries: answer checking and formula display |
| `build.py`, `framework.py`, `calc2_*.py` | The scripts that generate the lesson files |

---

## Part 1: Put the site online (about 10 minutes, free)

1. Make a free account at github.com.
2. Click **+** (top right) → **New repository**. Name it something like `math-skill-web`, set it to **Public**, and click **Create repository**.
3. On the next page, click **uploading an existing file**. Drag in every file from this folder and click **Commit changes**. All files go at the top level; there are no folders.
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

## Part 3: Use your own domain (optional, costs a small yearly fee for the domain)

Do these in order. Adding the domain on GitHub before you touch DNS matters, because it stops anyone else from claiming your domain for their site.

1. **Buy a domain** from any registrar (Cloudflare, Porkbun, Namecheap, Squarespace Domains and so on).
2. **Verify it with GitHub.** Click your profile picture → **Settings** → **Pages** → **Add a domain**. GitHub shows a TXT record named like `_github-pages-challenge-YOUR-USERNAME.yourdomain.com`. Add that TXT record at your registrar, come back, and click **Verify**. Leave the TXT record in place for good.
3. **Add it to the repo.** Repository → **Settings** → **Pages** → **Custom domain**. Enter your domain (for example `yourdomain.com`) and click **Save**. GitHub adds a file called `CNAME` to your repo automatically. Leave it there.
4. **Point the domain at GitHub.** At your registrar's DNS settings:
   - Delete any default records the registrar created for `@` and `www` (parking pages and so on).
   - Add four **A** records for `@`: `185.199.108.153`, `185.199.109.153`, `185.199.110.153`, `185.199.111.153`
   - Optionally add four **AAAA** records for `@`: `2606:50c0:8000::153`, `2606:50c0:8001::153`, `2606:50c0:8002::153`, `2606:50c0:8003::153`
   - Add a **CNAME** record for `www` pointing to `YOUR-USERNAME.github.io` (just that, no repository name).
   - Don't add any wildcard (`*`) records.
5. **Wait.** DNS changes can take up to 24 hours.
6. **Turn on HTTPS.** Back in repository → **Settings** → **Pages**, check **Enforce HTTPS**. The checkbox can take up to a day to become available.
7. **If you turned on accounts,** go to Supabase → **Authentication** → **URL Configuration** and change the Site URL and Redirect URL to your new domain (for example `https://yourdomain.com/`), or sign-in links will send people to the old address.
8. **Update the "Open the site" link** at the top of `README.md` to your new domain.

If something isn't working, GitHub's guide is here: https://docs.github.com/en/pages/configuring-a-custom-domain-for-your-github-pages-site

---

## How lessons and problems are made

Every file sits at the top level of the repo, no folders needed. Each topic's lessons and problems are one file named after the topic (like `integration-techniques.json`), and `index.json` lists which skills have lessons. They're generated by the Python scripts, which use SymPy to build each problem and check its answer. When new topics are added, you upload the new topic file and the updated `index.json`.

## Before you launch

- `privacy.html` is filled in with your name, contact email and an effective date of December 2, 2026. If you launch on a later day, update the date.
- GitHub Pages is for non-commercial sites. If you ever charge for this, move to different hosting.
