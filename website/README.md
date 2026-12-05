# The AMCSET website

Sources of https://accelerator.engr.tamu.edu/amcset (WordPress). State of
this note: 2026-12-05.

**Do not upload until the release with the December 2026 validation results
is out** (maintainer's decision, 2026-12-05). `build.py upload` changes the
published pages at once.

## Files

| Path | Contents |
|---|---|
| `pages/` | One HTML fragment per page; the comment on top of most names the sources of its numbers |
| `style.css` | Style included in every page, scoped to `.amc` |
| `build.py` | `preview DIR` (local files) or `upload` (media and pages) |
| `wp_credential.py` | The WordPress application password in the Windows Credential Manager |
| `prepare_media.py`, `media/` | Images and videos, and how they are made |
| `scenarios/` | The calculations shown in the screenshots (`fe`, `layers`, `poly`, `live`) |

## Building and uploading

- Preview: `python website\build.py preview DIR` writes static pages in the
  look of the live site (it downloads https://accelerator.engr.tamu.edu/amcset/
  for the frame; use a folder outside the repository). It needs no password.
- Upload: `python website\build.py upload`. Pages: home is WordPress page 369
  (slug `amcset`); children download 541, getting-started 545, features 553,
  validation 561, performance 564, about 565. Existing pages keep their
  status (they are published, so the change is live); a page that does not
  exist yet is created as a draft.
- Media are found by slug (the file name; videos get `-video`). An existing
  file is **not** replaced: give a changed file a new name (as the
  `-2026-12` validation figures) or delete the old one in the Media Library.
- The site refuses Python's default user agent; the scripts send
  `amcset-website-script`. A login-attempt limiter is active: do not retry a
  refused password.

## The password

`python website\wp_credential.py store` asks for the WordPress user name and
an application password (Users > Profile > Application Passwords) at a hidden
prompt and keeps them in the Windows Credential Manager, entry
`amcset-website-wp`. `check` signs in and lists the rights; `delete` removes
the entry. Nothing secret is in this folder. Never put the password in chat, a
file or a log. Revoke it in WordPress when the work is done. On 2026-12-05 it
was still saved and working.

## On the site now and staged

Published 2026-12-03: the seven pages with 1.1.0, the old validation figures
and numbers ("1031 of 1032"), Dr. Lin Shao's credit, and the notes that
electron transport is unverified and crystal transport experimental. Lab menu
item 416 (menu 2) points to page 369. The old /amcset-2/ page (398) is in the
WordPress Trash; its private child pages were not touched.

Staged here, **not uploaded**:

- `pages/home.html`: new TRIM summary (1745 runs, 174 inputs, 99.25 % of 2549).
- `pages/validation.html`: new TRIM paragraph and follow-up sentence, note on
  trimc, sputtering median 1.04, the three new figures.
- `media/amcset-validation-{overview,trim-z,ranges}-2026-12.png`, rendered
  2026-12-05 from `docs/validation/figures/`.

## Open items before the upload

1. Done 2026-12-05: the TRIM figure's footnote says "19 of 2549 beyond 3"
   and names the largest (SVG redrawn, PNG re-rendered); the overview's alt
   text says sputtering 1.04.
2. (merged into 1)
3. Check the staged numbers against `docs/VALIDATION.md` §2.0 again, and that
   the GitHub documents the pages link to (branch `main`) hold them.
4. Update versions to the release (1.1.2, prepared 2026-12-05): download file
   names (13 in `download.html`), the "Download AMCSET 1.1.0" button, "New in
   version", the citation line in `about.html`.
5. The validation page says the TRIM runs were made by a rebuild of TRIM
   (trimc) that is not distributed. Confirm that this may be said publicly.
6. The name is given as "Aggie Monte Carlo Simulation for Electron and Ion
   Transport"; Shao's paper (Sci. Rep. 14, 13898) writes "Simulations of
   Electron and Ion Transport". Not decided.
7. Defaults the maintainer has not confirmed: GitHub Issues as the only
   contact, the software citation text.
8. Done 2026-12-05: `docs/CLI.md` (the GUI edits polycrystals),
   `docs/INSTALL.md` and the README no longer say "1.0".

Dropped by the maintainer: a video of the Plots tab.

## Remaking media for a release

1. Rebuild AMCSET, then for `fe`, `layers` and `poly` run
   `amcset-gui --screenshots CAPTURE\shots_<name> --quit scenarios\<name>.json`.
   `live.mp4` and `frame8.png` are a recording of the window during
   `amcset-gui --run scenarios\live.json` (and one frame of it); the recording
   script was a temporary one and is not here. Ask before opening the GUI.
2. `python website\prepare_media.py CAPTURE` (Pillow, imageio-ffmpeg,
   Microsoft Edge). It needs the captures; to redo only figures from SVGs,
   call its `render_svg`. The captures of 2026-12-03 were in a temporary
   folder, so keep `media/` as the master copy of the screenshots and videos.
3. Preview, look at every image, then upload (see above).
