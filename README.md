# ATLab website (Hugo)

Static website for the Aerodynamics and Turbomachinery Laboratory, DIME - University of Genova.
Its layout follows the ERCOFTAC site: a white header, a blue title band, breadcrumbs, white content cards, warm-grey quick links and a dark footer.
There's no external theme and nothing to install apart from Hugo.

## Preview on your computer

1. Install Hugo (extended): https://gohugo.io/installation/
   - macOS: `brew install hugo` - Windows: `winget install Hugo.Hugo.Extended` - Linux: `sudo snap install hugo`
2. In this folder run:
   ```
   hugo server
   ```
3. Open http://localhost:1313. The page reloads every time you save a file.

## Publish on GitHub Pages (free)

1. Create a new repository on GitHub (e.g. `atlab-site`) and push this folder to the `main` branch:
   ```
   git init && git add . && git commit -m "First version"
   git branch -M main
   git remote add origin https://github.com/<user-or-org>/atlab-site.git
   git push -u origin main
   ```
2. On GitHub: **Settings > Pages > Build and deployment > Source: GitHub Actions**.
3. After every push, the workflow in `.github/workflows/hugo.yml` builds and publishes the site at
   `https://<user-or-org>.github.io/atlab-site/`. Progress shows in the **Actions** tab.

Custom domain (e.g. `atlab.dime.unige.it`): add it under Settings > Pages and ask the university IT office for a CNAME record that points to `<user-or-org>.github.io`.

## Where to edit things

| What | File |
|---|---|
| Site name, contact email, address, quick-link tiles | `hugo.toml` |
| Top menu | `hugo.toml` -> `[menus]` |
| Home page text and the "Research highlights" tiles | `content/_index.md` |
| Research / Facilities / Contact pages | `content/*.md` (Markdown) |
| People | `data/people.yaml` (add `photo: images/people/name.jpg` and put the image in `static/images/people/`) |
| Publications | `data/publications.yaml` |
| News | add a new file to `content/news/` (copy an existing one) |
| Colours and fonts | `themes/atlab/static/css/site.css` (variables at the top) |
| Logo / favicon | `static/images/logo.svg` (full), `logo-short.svg` (mobile), `favicon.svg` |
| Page layout (HTML) | `themes/atlab/layouts/` |

To add a new page, create `content/<name>.md` with a `title:` front matter and add it to the menu in `hugo.toml`.

Places that still need real information are marked `TODO` (search the project for it).
