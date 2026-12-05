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

"""Build the AMCSET pages and send them to WordPress.

Usage:
  python website/build.py preview DIR   write local previews (nothing is sent)
  python website/build.py upload        upload media, create or update pages

upload is idempotent: media and pages are found by slug. It never changes the
status of a page that exists (the home page stays private, new pages stay
drafts) and touches no other page, menu or setting.
"""

import html
import json
import mimetypes
import os
import re
import sys
import time
import urllib.request

import wp_credential as wp

HERE = os.path.dirname(os.path.abspath(__file__))
HOME_ID = 369  # the original AMCSET page, slug "amcset"

# slug, file in pages/, title, label in the page navigation
PAGES = [
    ("amcset", "home", "AMCSET", "Home"),
    ("download", "download", "Download and install AMCSET", "Download"),
    ("getting-started", "getting-started", "Getting started with AMCSET",
     "Getting started"),
    ("features", "features", "AMCSET features",
     "Features"),
    ("validation", "validation", "AMCSET validation and limitations",
     "Validation"),
    ("performance", "performance", "AMCSET GPUs and statistics",
     "GPUs and statistics"),
    ("about", "about", "About AMCSET: credits, citing, license", "About"),
]


def read(*parts):
  with open(os.path.join(HERE, *parts), encoding="utf-8") as f:
    return f.read()


def page_url(slug):
  base = wp.SITE + "/amcset/"
  return base if slug == "amcset" else base + slug + "/"


def render(slug, name, media_url, link):
  """The page's content: shared style, navigation, then the page itself."""
  items = []
  for other, _, _, label in PAGES:
    current = ' aria-current="page"' if other == slug else ""
    items.append(f'<li><a href="{link(other)}"{current}>{label}</a></li>')
  nav = ('<nav class="amc-nav" aria-label="AMCSET pages"><ul>'
         + "".join(items) + "</ul></nav>")
  body = read("pages", name + ".html")
  body = re.sub(r"\{\{media:([\w.-]+)\}\}",
                lambda m: media_url(m.group(1)), body)
  body = re.sub(r"\{\{page:([\w-]+)\}\}", lambda m: link(m.group(1)), body)
  # One custom HTML block, so that WordPress adds no paragraphs of its own.
  return ("<!-- wp:html -->\n<style>\n" + read("style.css") + "</style>\n"
          + '<div class="amc">\n' + nav + "\n" + body + "</div>\n"
          + "<!-- /wp:html -->")


def preview(out):
  """Static pages inside the saved look of a live page of the same site."""
  os.makedirs(out, exist_ok=True)
  request = urllib.request.Request(wp.SITE + "/amcset/",
                                   headers={"User-Agent": wp.USER_AGENT})
  shell = urllib.request.urlopen(request, timeout=60).read().decode("utf-8")
  shell = re.sub(r"<script.*?</script>", "", shell, flags=re.S)
  shell = shell.replace("content-sidebar", "full-width-content")
  shell = re.sub(r'<aside class="sidebar.*?</aside>', "", shell, flags=re.S)
  media = "file:///" + os.path.join(HERE, "media").replace(os.sep, "/") + "/"
  for slug, name, title, _ in PAGES:
    content = render(slug, name, lambda f: media + f, lambda s: s + ".html")
    article = (f'<h1 class="entry-title">{html.escape(title)}</h1></header>'
               f'<div class="entry-content">{content}</div></article>')
    page = re.sub(r'<h1 class="entry-title".*?</article>',
                  lambda m: article, shell, count=1, flags=re.S)
    with open(os.path.join(out, slug + ".html"), "w", encoding="utf-8") as f:
      f.write(page)
  print("Previews written to", out)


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


def upload_media(name):
  """Returns the URL of website/media/<name>, uploading it if needed."""
  slug = os.path.splitext(name)[0]
  if name.endswith(".mp4"):
    slug += "-video"
  path = os.path.join(HERE, "media", name)
  size = os.path.getsize(path)
  found = send("GET", f"/wp-json/wp/v2/media?slug={slug}&context=edit",
               None)
  if found:
    if found[0].get("media_details", {}).get("filesize") != size:
      print(f"  note: {name} differs from the copy on the site; delete the "
            "old one in the Media Library to replace it")
    return found[0]["source_url"]
  with open(path, "rb") as f:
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
      found = send("GET", f"/wp-json/wp/v2/media?slug={slug}&context=edit",
                   None)
      if found:
        return found[0]["source_url"]
      if attempt == 3:
        raise
  send("POST", f"/wp-json/wp/v2/media/{item['id']}", {"slug": slug})
  print("  uploaded", name)
  return item["source_url"]


def upload():
  urls = {}

  def media_url(name):
    if name not in urls:
      urls[name] = upload_media(name)
    return urls[name]

  state = "publish,private,draft,pending,future"
  for order, (slug, name, title, _) in enumerate(PAGES):
    body = {
        "title": title,
        "content": render(slug, name, media_url, page_url),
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
    print(f"{page['id']:>5} {page['status']:<8} {slug:<16} "
          f"{wp.SITE}/?page_id={page['id']}&preview=true")


def main():
  if len(sys.argv) == 3 and sys.argv[1] == "preview":
    preview(sys.argv[2])
  elif sys.argv[1:] == ["upload"]:
    upload()
  else:
    sys.exit(__doc__)


if __name__ == "__main__":
  main()
