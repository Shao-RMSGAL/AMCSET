# The AMCSET website

https://accelerator.engr.tamu.edu/amcset/ (WordPress) is built from this
repository: **the repository is the source of the site**. Change a page or a
document, push it to `main`, and the workflow `.github/workflows/website.yml`
uploads the pages. Nothing is edited on the site by hand (a hand edit is
overwritten by the next upload). State of this note: 2026-12-05.

## Files

| Path | Contents |
|---|---|
| `pages/*.md` | One Markdown file per page (home, download, getting-started, features, validation, performance, about) |
| `style.css` | Style included in every page, scoped to `.amc` |
| `build.py` | `check` (build every page offline), `preview DIR` (local pages in the site's look), `upload` (media and pages); its docstring has the page syntax |
| `requirements.txt` | Python packages of `build.py` (Markdown) |
| `wp_credential.py` | The WordPress application password: the secrets in the workflow, the Windows Credential Manager on the workstation |
| `media/`, `prepare_media.py` | Screenshots and videos of the GUI, and how they are made |
| `scenarios/` | The calculations shown in the screenshots (`fe`, `layers`, `poly`, `live`) |

## Where the content comes from

The pages hold the site's own prose. Everything that is also stated in the
documents is taken from them, so it is written once:

| On the site | From |
|---|---|
| Notices: the electron-photon transport's validation and limits, crystal transport experimental | `README.md`, regions `electron-note`, `crystal-note` |
| Electron, positron and photon validation (validation page) | `docs/VALIDATION.md` "In brief", region `electrons`; figure `docs/electron/validation_summary.svg` |
| Physics figures on the features page | `docs/overview/particles.svg`, `docs/ion/delta_electrons.svg`, `docs/ion/scattering_angle.svg` |
| TRIM comparison, how the TRIM runs were made, comparisons with measurements | `docs/VALIDATION.md` §1 "In brief", regions `trim-headline`, `trim-summary`, `trim-runs`, `measurements` |
| The three validation figures with their descriptions | `docs/validation/README.md` `overview-figure`, `01-trim.md` `trim-z-figure`, `04-ranges.md` `ranges-figure` |
| GPU summary and speed | `docs/GPU.md` "Which to choose", region `summary` |
| "New in version" | `CHANGELOG.md`, region `highlights` of the version's section (`docs/RELEASING.md` §2) |
| The version (download file names, button, citation) | `CMakeLists.txt` |
| Figures | the documents' SVGs, drawn as PNG by Edge at upload |

A region is the text between `<!-- website:NAME -->` and
`<!-- /website:NAME -->` (invisible on GitHub). Edit it like the rest of the
document; keep links relative (they are turned into links to GitHub, or to a
site page). Removing or renaming a region, or a link to a missing file, makes
`build.py check` fail, and with it the workflow.

## The workflow

- **check**, on every push and pull request that touches `website/`, `docs/`,
  `README.md`, `CHANGELOG.md` or `CMakeLists.txt`: builds every page.
- **deploy**, on a push to `main`, a published release, or *Actions > Website
  > Run workflow* on `main`: uploads. It **holds back while `CMakeLists.txt`
  names a version that is not the latest published release**, so the site
  never describes files that cannot be downloaded yet; publishing the release
  then starts it. *Run workflow* with *force* uploads anyway.
- Media are uploaded under names that end in a digest of their source
  (`amcset-gui-tables-9190ab71.png`), so a changed screenshot or figure is a
  new file; the old one is deleted after the pages point to the new one. Other
  media of the site are never touched.
- Pages: home is WordPress page 369 (slug `amcset`); its children download
  541, getting-started 545, features 553, validation 561, performance 564,
  about 565. Existing pages keep their status; a page that does not exist yet
  is created as a draft.
- It runs on GitHub's Windows runner (Edge and Segoe UI draw the figures as on
  the workstation). If the site refuses GitHub's runners, set the repository
  variable `WEBSITE_RUNNER` to `self-hosted` (the workstation's runner, which
  has Python and Edge).

### One-time set-up (maintainer; done 2026-12-05)

1. WordPress: *Users > Profile > Application Passwords*, a new one named
   `github-actions` (best on an account with Editor rights, not an
   administrator's).
2. GitHub: *Settings > Environments > New environment* `website`; under
   *Deployment branches and tags* allow only `main`; add the environment
   secrets `WP_USER` (the WordPress user name) and `WP_APP_PASSWORD`.
3. The next published release (or *Run workflow* with *force*) uploads.

Done on 2026-12-05: environment `website` (deployment rules: branch `main`,
tags `v*`, since a published release runs on its tag), secrets `WP_USER` and
`WP_APP_PASSWORD` (application password `github-actions` of user
`nathaniel`).
   Without the secrets the workflow uploads nothing and says so.

Never put the password in chat, a file or a log. The site has a
login-attempt limiter: a refused password stops the upload at the first
request; fix the secret before running it again. To stop automatic uploads,
delete the secrets or the application password.

## Working locally

```bat
python -m pip install -r website\requirements.txt
python website\build.py check
python website\build.py preview %TEMP%\amcset-site
```

`preview` downloads the live home page for the frame, draws the figures
(Edge) and writes static pages; open them in a browser. It needs no password.
`python website\build.py upload` does what the workflow does, with the
password saved by `python website\wp_credential.py store` (hidden prompt,
Windows Credential Manager entry `amcset-website-wp`; `check` signs in and
lists the rights, `delete` removes it). The site refuses Python's default
user agent; the scripts send `amcset-website-script`.

## State

First automatic upload: 2026-12-05 (Website run #3, started by hand after
1.1.2 was published), from GitHub's Windows runner: the seven pages with 1.1.2
and the December 2026 validation, 19 media under their new names. Lab menu
item 416 (menu 2) points to page 369; the old /amcset-2/ page (398) is in the
WordPress Trash. The media of the hand upload of 2026-12-03 (names without a
digest, such as `amcset-gui-tables.png` and
`amcset-validation-overview-2026-12.png`) are unused now and can be deleted in
the Media Library.

A published release runs the workflow file of its tag's commit. The tag
v1.1.2 predates website.yml, so publishing 1.1.2 started nothing; later tags
include it.

Open, for the maintainer:

1. The validation page says the TRIM runs were made by a rebuild of TRIM
   (trimc) that is not distributed. Confirm that this may be said publicly.
2. The name is given as "Aggie Monte Carlo Simulation for Electron and Ion
   Transport"; Shao's paper (Sci. Rep. 14, 13898) writes "Simulations of
   Electron and Ion Transport". Not decided.
3. Defaults not confirmed: GitHub Issues as the only contact, the software
   citation text.

Dropped by the maintainer: a video of the Plots tab.

## Remaking the screenshots and videos

1. Rebuild AMCSET, then for `fe`, `layers` and `poly` run
   `amcset-gui --screenshots CAPTURE\shots_<name> --quit scenarios\<name>.json`.
   `live.mp4` and `frame8.png` are a recording of the window during
   `amcset-gui --run scenarios\live.json` (and one frame of it); the recording
   script was a temporary one and is not here. Ask before opening the GUI.
2. `python website\prepare_media.py CAPTURE` (Pillow, imageio-ffmpeg). Keep
   `media/` as the master copy: the captures are temporary.
3. Preview, look at every image, commit; the upload takes the new files.
