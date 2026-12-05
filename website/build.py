#!/usr/bin/env python3
# Copyright 2025, Texas A&M University
#
# This file is part of AMCSET.
#
# AMCSET is free software: you can redistribute it and/or modify it under the
# terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later
# version.
#
# AMCSET is distributed in the hope that it will be useful, but WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
# A PARTICULAR PURPOSE. See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# AMCSET. If not, see <https://www.gnu.org/licenses/>.

"""Build the AMCSET website from the repository and send it to WordPress.

The repository is the source of the site. Each page is a Markdown file,
website/pages/<name>.md; the numbers, notices and figures it shows come from
the documents themselves (regions marked in them, figures drawn for them),
so a change to a document reaches the site with the next upload. The
GitHub workflow .github/workflows/website.yml checks every push and uploads
from main (website/README.md).

Usage:
  python website/build.py check            build every page offline; fail on
                                            a broken include, link or figure
  python website/build.py preview DIR      write local previews (nothing sent)
  python website/build.py upload [--force] upload media, create or update the
                                            pages, delete superseded media

upload waits for the release: it does nothing while the version in
CMakeLists.txt is not the latest published GitHub release (--force uploads
anyway). It changes only this site's pages and the media it made, never the
status of an existing page, a menu or a setting.

Page syntax, besides Markdown (tables, fenced code, attribute lists,
markdown="1" inside HTML blocks):
  {{version}}             the version in CMakeLists.txt
  {{include PATH#NAME}}   region NAME of the repository file PATH, which lies
                          between <!-- website:NAME --> and
                          <!-- /website:NAME -->; its relative links still
                          point where they did in PATH
  {{highlights}}          region "highlights" of CHANGELOG.md's section for
                          {{version}}
  ![alt](file "caption")  alone in a paragraph: a figure with a caption
  links, src, poster      a page file (website/pages/x.md) becomes the page's
                          address; an image or video becomes an uploaded
                          media file (an SVG is drawn as a PNG first); any
                          other repository file or folder its page on GitHub
                          (branch main). A path is relative to the file it is
                          written in, or to the repository with a leading /.
                          A missing file is an error.
"""

import hashlib
import html
import json
import mimetypes
import os
import posixpath
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request

import markdown

import wp_credential as wp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
REPOSITORY = "Shao-RMSGAL/AMCSET"
REPOSITORY_URL = "https://github.com/" + REPOSITORY
BRANCH = "main"
HOME_ID = 369  # the original AMCSET page, slug "amcset"
CACHE = os.path.join(ROOT, "build", "website")  # rendered figures

# slug, file in pages/, title, label in the page navigation
PAGES = [
    ("amcset", "home", "AMCSET", "Home"),
    ("download", "download", "Download and install AMCSET", "Download"),
    ("getting-started", "getting-started", "Getting started with AMCSET",
     "Getting started"),
    ("features", "features", "AMCSET features", "Features"),
    ("validation", "validation", "AMCSET validation and limitations",
     "Validation"),
    ("performance", "performance", "AMCSET GPUs and statistics",
     "GPUs and statistics"),
    ("about", "about", "About AMCSET: credits, citing, license", "About"),
]
PAGE_FILES = {f"website/pages/{name}.md": slug for slug, name, _, _ in PAGES}
MEDIA_TYPES = {".png", ".jpg", ".jpeg", ".gif", ".svg", ".mp4", ".webm"}
# Media this script made: <name>-<8 hex digits of the source's SHA-256>.
MADE_MEDIA = re.compile(r"^(amcset-[a-z0-9-]+?)-([0-9a-f]{8})(-video)?$")


class BuildError(Exception):
  pass


def repo_path(path):
  return os.path.join(ROOT, *path.split("/"))


def repo_read(path):
  try:
    with open(repo_path(path), encoding="utf-8") as f:
      return f.read()
  except OSError as error:
    raise BuildError(f"cannot read {path}: {error.strerror}") from None


def version():
  found = re.search(r"project\(\s*amcset\s+VERSION\s+([0-9.]+)",
                    repo_read("CMakeLists.txt"))
  if not found:
    raise BuildError("CMakeLists.txt: no 'project(amcset VERSION x.y.z'")
  return found.group(1)


# ---------------------------------------------------------------- sources

REGION = re.compile(r"<!-- website:([\w-]+) -->(.*?)<!-- /website:\1 -->",
                    re.S)
MARKER = re.compile(r"<!-- /?website:[\w-]+ -->\n?")
MD_LINK = re.compile(r"(!?\[[^\]]*\]\(\s*<?)([^)\s>]+)")
ATTRIBUTE = re.compile(r'\b(src|href|poster)="([^"]*)"')
SCHEME = re.compile(r"[a-z][a-z0-9+.-]*:", re.I)


def rebase(text, path):
  """Makes the relative links of text, taken from the repository file path,
  relative to the repository (leading /), so they work anywhere."""
  base = posixpath.dirname(path)

  def fix(target):
    if SCHEME.match(target) or target.startswith(("/", "{{")):
      return target
    if target.startswith("#"):
      return "/" + path + target
    return "/" + posixpath.normpath(posixpath.join(base, target))

  text = MD_LINK.sub(lambda m: m.group(1) + fix(m.group(2)), text)
  return ATTRIBUTE.sub(lambda m: f'{m.group(1)}="{fix(m.group(2))}"', text)


def region(path, name, text=None):
  if text is None:
    text = repo_read(path)
  found = [m.group(2) for m in REGION.finditer(text) if m.group(1) == name]
  if len(found) != 1:
    raise BuildError(f"{path}: region '{name}' found {len(found)} times "
                     "(<!-- website:NAME --> ... <!-- /website:NAME -->)")
  return rebase(MARKER.sub("", found[0]).strip(), path)


def highlights(ver):
  text = repo_read("CHANGELOG.md")
  section = re.search(rf"^## {re.escape(ver)}\b.*?(?=^## |\Z)", text,
                      re.S | re.M)
  if not section:
    raise BuildError(f"CHANGELOG.md: no section '## {ver}'")
  return region("CHANGELOG.md", "highlights", section.group(0))


def expand(text, path, ver):
  text = re.sub(r"\{\{include ([^#}\s]+)#([\w-]+)\}\}",
                lambda m: region(m.group(1), m.group(2)), text)
  if "{{highlights}}" in text:
    text = text.replace("{{highlights}}", highlights(ver))
  text = text.replace("{{version}}", ver)
  left = re.search(r"\{\{[^}]*\}\}", text)
  if left:
    raise BuildError(f"{path}: unknown directive {left.group(0)}")
  return text


# ------------------------------------------------------------------ pages


def figure(match):
  """<p><img ...></p> (an image alone in a paragraph) -> a figure."""
  attrs = dict(re.findall(r'(\w+)="([^"]*)"', match.group(1)))
  src = attrs["src"]
  out = (f'<figure><a href="{src}"><img src="{src}" '
         f'alt="{attrs.get("alt", "")}"></a>')
  if attrs.get("title"):
    out += f"<figcaption>{attrs['title']}</figcaption>"
  return out + "</figure>"


class Site:
  """Turns the page sources into HTML. media(repo path) and link(slug) give
  the addresses of media files and pages for the target (preview, upload)."""

  def __init__(self, media, link):
    self.media = media
    self.link = link
    self.version = version()
    self.converter = markdown.Markdown(
        extensions=["tables", "fenced_code", "attr_list", "md_in_html",
                    "sane_lists"],
        output_format="html")

  def resolve(self, target, path):
    target = html.unescape(target)
    if not target or SCHEME.match(target) or target.startswith("#"):
      return target
    file, _, fragment = target.partition("#")
    if file.startswith("/"):
      repo = posixpath.normpath(file.lstrip("/"))
    else:
      repo = posixpath.normpath(posixpath.join(posixpath.dirname(path), file))
    if repo.startswith("..") or not os.path.exists(repo_path(repo)):
      raise BuildError(f"{path}: '{target}' is not a file of the repository")
    anchor = "#" + fragment if fragment else ""
    if repo in PAGE_FILES:
      return self.link(PAGE_FILES[repo]) + anchor
    if os.path.splitext(repo)[1].lower() in MEDIA_TYPES:
      return self.media(repo)
    kind = "tree" if os.path.isdir(repo_path(repo)) else "blob"
    return f"{REPOSITORY_URL}/{kind}/{BRANCH}/{repo}{anchor}"

  def body(self, name):
    path = f"website/pages/{name}.md"
    text = expand(repo_read(path), path, self.version)
    body = self.converter.reset().convert(text)
    body = re.sub(r"<!--.*?-->\n?", "", body, flags=re.S)
    body = re.sub(r"<p>(<img\b[^>]*>)</p>", figure, body)
    body = body.replace("<table>", '<div class="amc-scroll"><table>')
    body = body.replace("</table>", "</table></div>")
    # Lines wrapped in the source become one line (outside <pre>), so that
    # nothing on the site can turn them into line breaks.
    parts = re.split(r"(<pre>.*?</pre>)", body, flags=re.S)
    body = "".join(part if part.startswith("<pre>") else
                   re.sub(r"(?<=[^>\n])\n\s*(?=[^<\n])", " ", part)
                   for part in parts)
    return ATTRIBUTE.sub(
        lambda m: f'{m.group(1)}="'
        f'{html.escape(self.resolve(m.group(2), path))}"', body)

  def render(self, slug, name):
    """The page's content: shared style, navigation, then the page itself."""
    items = []
    for other, _, _, label in PAGES:
      current = ' aria-current="page"' if other == slug else ""
      items.append(f'<li><a href="{self.link(other)}"{current}>{label}</a>'
                   "</li>")
    nav = ('<nav class="amc-nav" aria-label="AMCSET pages"><ul>'
           + "".join(items) + "</ul></nav>")
    # One custom HTML block, so that WordPress adds no paragraphs of its own.
    return ("<!-- wp:html -->\n<style>\n" + repo_read("website/style.css")
            + "</style>\n" + '<div class="amc">\n' + nav + "\n"
            + self.body(name) + "</div>\n" + "<!-- /wp:html -->")

  def render_all(self):
    return [(slug, title, self.render(slug, name))
            for slug, name, title, _ in PAGES]


# ------------------------------------------------------------------ media


def media_name(repo):
  """The uploaded file's name: readable, plus a digest of the source, so that
  a changed source is a new file (WordPress does not replace media)."""
  with open(repo_path(repo), "rb") as f:
    data = f.read()
  if repo.lower().endswith(".svg"):  # text: the same on every checkout
    data = data.replace(b"\r\n", b"\n")
  digest = hashlib.sha256(data).hexdigest()[:8]
  parts = repo.split("/")
  stem, ext = os.path.splitext(parts[-1])
  if len(parts) >= 3 and parts[-2] == "figures":
    stem = parts[-3] + "-" + stem  # docs/gpu/figures/speed.svg: gpu-speed
  stem = re.sub(r"[^a-z0-9]+", "-", stem.lower()).strip("-")
  if not stem.startswith("amcset-"):
    stem = "amcset-" + stem
  ext = ".png" if ext.lower() == ".svg" else ext.lower()
  return f"{stem}-{digest}{ext}"


def media_slug(name):
  slug, ext = os.path.splitext(name)
  return slug + "-video" if ext == ".mp4" else slug


def browser():
  """Microsoft Edge or Chromium, to draw SVG figures as PNG."""
  candidates = [os.environ.get("WEBSITE_BROWSER", "")]
  for base in (os.environ.get("ProgramFiles(x86)"),
               os.environ.get("ProgramFiles")):
    if base:
      candidates.append(os.path.join(base, "Microsoft", "Edge", "Application",
                                     "msedge.exe"))
  candidates += [shutil.which(name) or "" for name in (
      "msedge", "microsoft-edge", "chromium", "chromium-browser",
      "google-chrome")]
  for candidate in candidates:
    if candidate and os.path.isfile(candidate):
      return candidate
  raise BuildError("no Edge or Chromium to draw the SVG figures "
                   "(set WEBSITE_BROWSER)")


def render_svg(source, out, width=1400):
  """Draws the SVG at the given width, in a browser as a reader's would (the
  figures name Segoe UI first, so Windows draws them as they were made)."""
  text = open(source, encoding="utf-8").read()
  box = re.search(r'viewBox="[-\d.]+ [-\d.]+ ([\d.]+) ([\d.]+)"', text)
  height = round(float(box.group(2)) * width / float(box.group(1)))
  with tempfile.TemporaryDirectory() as tmp:
    page = os.path.join(tmp, "page.html")
    with open(page, "w", encoding="utf-8") as f:
      f.write('<body style="margin:0;background:#fff"><img style="width:'
              f'{width}px;display:block" src="file:///'
              f'{source.replace(os.sep, "/")}"></body>')
    shot = os.path.join(tmp, "shot.png")
    subprocess.run([
        browser(), "--headless", "--disable-gpu", "--hide-scrollbars",
        f"--user-data-dir={os.path.join(tmp, 'profile')}",
        "--force-device-scale-factor=1", f"--window-size={width},{height}",
        f"--screenshot={shot}", "file:///" + page.replace(os.sep, "/")
    ], check=True, capture_output=True, timeout=180)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    shutil.move(shot, out)


def media_file(repo):
  """A local file with the content to upload: the source itself, or the PNG
  drawn from an SVG (kept in build/website/ by name)."""
  if not repo.lower().endswith(".svg"):
    return repo_path(repo)
  out = os.path.join(CACHE, media_name(repo))
  if not os.path.exists(out):
    print("  drawing", repo)
    render_svg(repo_path(repo), out)
  return out


# --------------------------------------------------------------- commands


def check():
  """Builds every page without network; any problem is an error."""
  used = set()

  def media(repo):
    used.add(repo)
    return "media/" + media_name(repo)

  site = Site(media, lambda slug: slug + ".html")
  for slug, _, content in site.render_all():
    print(f"  {slug:<16} {len(content):>7} characters")
  print(f"Version {site.version}; {len(used)} media files:")
  for repo in sorted(used):
    print("  ", media_name(repo), "<-", repo)


def preview(out):
  """Static pages inside the saved look of a live page of the same site."""
  os.makedirs(os.path.join(out, "media"), exist_ok=True)

  def media(repo):
    name = media_name(repo)
    target = os.path.join(out, "media", name)
    if not os.path.exists(target):
      shutil.copyfile(media_file(repo), target)
    return "media/" + name

  pages = Site(media, lambda slug: slug + ".html").render_all()
  request = urllib.request.Request(wp.SITE + "/amcset/",
                                   headers={"User-Agent": wp.USER_AGENT})
  shell = urllib.request.urlopen(request, timeout=60).read().decode("utf-8")
  shell = re.sub(r"<script.*?</script>", "", shell, flags=re.S)
  shell = shell.replace("content-sidebar", "full-width-content")
  shell = re.sub(r'<aside class="sidebar.*?</aside>', "", shell, flags=re.S)
  for slug, title, content in pages:
    article = (f'<h1 class="entry-title">{html.escape(title)}</h1></header>'
               f'<div class="entry-content">{content}</div></article>')
    page = re.sub(r'<h1 class="entry-title".*?</article>',
                  lambda m: article, shell, count=1, flags=re.S)
    with open(os.path.join(out, slug + ".html"), "w", encoding="utf-8") as f:
      f.write(page)
  print("Previews written to", out)


def page_url(slug):
  base = wp.SITE + "/amcset/"
  return base if slug == "amcset" else base + slug + "/"


def published_version():
  """The version of the latest published (not draft) GitHub release."""
  headers = {"User-Agent": wp.USER_AGENT,
             "Accept": "application/vnd.github+json"}
  if os.environ.get("GITHUB_TOKEN"):
    headers["Authorization"] = "Bearer " + os.environ["GITHUB_TOKEN"]
  request = urllib.request.Request(
      f"https://api.github.com/repos/{REPOSITORY}/releases/latest",
      headers=headers)
  with urllib.request.urlopen(request, timeout=60) as response:
    return json.load(response)["tag_name"].lstrip("v")


def send(method, path, body):
  """wp.call, repeated when the connection itself fails (not on HTTP errors,
  which wp.call turns into an exit). Only for requests safe to repeat."""
  for attempt in range(4):
    try:
      return wp.call(method, path, body)
    except OSError as error:
      if attempt == 3:
        raise
      print("  connection failed, trying again:", error)
      time.sleep(5)


def find_media(slug):
  found = send("GET", f"/wp-json/wp/v2/media?slug={slug}&context=edit", None)
  return found[0] if found else None


def upload_media(repo):
  """Returns the address of the uploaded copy of repo, uploading it if the
  site does not have it yet."""
  name = media_name(repo)
  slug = media_slug(name)
  found = find_media(slug)
  if found:
    return found["source_url"]
  with open(media_file(repo), "rb") as f:
    data = f.read()
  headers = {
      "Content-Type": mimetypes.guess_type(name)[0],
      "Content-Disposition": f'attachment; filename="{name}"'
  }
  for attempt in range(4):
    try:
      item = wp.call("POST", "/wp-json/wp/v2/media", data, headers)
      break
    except OSError as error:
      # The file may have arrived although the answer did not.
      print("  connection failed:", error)
      time.sleep(5)
      found = find_media(slug)
      if found:
        return found["source_url"]
      if attempt == 3:
        raise
  send("POST", f"/wp-json/wp/v2/media/{item['id']}", {"slug": slug})
  print("  uploaded", name, "<-", repo)
  return item["source_url"]


def prune_media(kept):
  """Deletes media this script made that an upload has replaced: same name,
  another digest. Media of other names are never touched."""
  bases = {MADE_MEDIA.match(s).group(1) for s in kept if MADE_MEDIA.match(s)}
  page = 1
  stale = []
  while True:
    items = send("GET", "/wp-json/wp/v2/media?search=amcset&per_page=100"
                 f"&page={page}&context=edit", None)
    for item in items:
      made = MADE_MEDIA.match(item["slug"])
      if made and made.group(1) in bases and item["slug"] not in kept:
        stale.append(item)
    if len(items) < 100:
      break
    page += 1
  for item in stale:
    send("DELETE", f"/wp-json/wp/v2/media/{item['id']}?force=true", None)
    print("  deleted superseded", item["slug"])


def upload(force):
  ver = version()
  released = published_version()
  if ver != released and not force:
    print(f"::notice::The repository is at {ver}, the latest published "
          f"release is {released}: the site waits for the release "
          "(--force uploads anyway).")
    return
  if not wp.have_credential():
    print("::warning::No WordPress credential (WP_USER and WP_APP_PASSWORD, "
          "or the saved one): nothing uploaded.")
    return
  check()  # every page builds before anything is sent
  wp.get_json("/wp-json/wp/v2/users/me")  # one sign-in; an error stops here

  urls = {}
  kept = set()

  def media(repo):
    if repo not in urls:
      urls[repo] = upload_media(repo)
      kept.add(media_slug(media_name(repo)))
    return urls[repo]

  site = Site(media, page_url)
  state = "publish,private,draft,pending,future"
  for order, (slug, name, title, _) in enumerate(PAGES):
    body = {
        "title": title,
        "content": site.render(slug, name),
        "meta": {"_genesis_layout": "full-width-content"},
        "comment_status": "closed",
        "ping_status": "closed",
    }
    if slug == "amcset":
      page = wp.get_json(f"/wp-json/wp/v2/pages/{HOME_ID}?context=edit")
      if page["slug"] != "amcset":
        sys.exit(f"Page {HOME_ID} is no longer the /amcset page.")
      path = f"/wp-json/wp/v2/pages/{HOME_ID}"
    else:
      body.update(slug=slug, parent=HOME_ID, menu_order=order)
      found = wp.get_json(f"/wp-json/wp/v2/pages?slug={slug}&parent={HOME_ID}"
                          f"&status={state}&context=edit")
      path = "/wp-json/wp/v2/pages"
      if found:
        path += f"/{found[0]['id']}"
      else:
        body["status"] = "draft"
    # Creating a page is not repeated: it could make a second copy.
    # Running upload again finds the page by its slug.
    if path.endswith("/pages"):
      page = wp.call("POST", path, body)
    else:
      page = send("POST", path, body)
    print(f"{page['id']:>5} {page['status']:<8} {slug:<16} {page_url(slug)}")
  prune_media(kept)


def main():
  arguments = sys.argv[1:]
  try:
    if arguments == ["check"]:
      check()
    elif len(arguments) == 2 and arguments[0] == "preview":
      preview(arguments[1])
    elif arguments in (["upload"], ["upload", "--force"]):
      upload("--force" in arguments)
    else:
      sys.exit(__doc__)
  except BuildError as error:
    sys.exit("website: " + str(error))


if __name__ == "__main__":
  main()
