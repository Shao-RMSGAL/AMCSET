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

"""Fill website/media/ from GUI captures and the repository's figures.

Usage: python website/prepare_media.py CAPTURE_DIR
CAPTURE_DIR holds shots_fe/, shots_layers/, shots_poly/ (amcset-gui
--screenshots of the scenarios in website/scenarios/), live.mp4 and
frame8.png. Needs Pillow, imageio-ffmpeg and Microsoft Edge (for the SVGs).
"""

import os
import re
import subprocess
import sys
import tempfile

import imageio_ffmpeg
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MEDIA = os.path.join(HERE, "media")
EDGE = r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"

SHOTS = {
    "gui-paths-fe": "shots_fe/window.png",
    "gui-paths-layers": "shots_layers/window.png",
    "gui-plot-ions": "shots_fe/plot_ions.png",
    "gui-plot-recoils-layers": "shots_layers/plot_ions_recoils.png",
    "gui-plot-vacancies": "shots_fe/plot_vacancies.png",
    "gui-plot-dpa": "shots_fe/plot_dpa.png",
    "gui-tables": "shots_fe/tab2.png",
    "gui-unit-cell": "shots_poly/crystal_cell.png",
    "gui-spot-3d": "shots_poly/paths_spot_3d.png",
    "gui-spot-views": "shots_poly/paths_spot.png",
    "gui-live-poster": "frame8.png",
}
SVGS = {
    "validation-overview-2026-12": "docs/validation/figures/overview.svg",
    "validation-trim-z-2026-12": "docs/validation/figures/trim_z.svg",
    "validation-ranges-2026-12": "docs/validation/figures/ranges_parity.svg",
    "gpu-speed": "docs/gpu/figures/speed.svg",
    "statistics-convergence": "docs/statistics/figures/convergence.svg",
}


def save(image, name, width=1600):
  image = image.convert("RGB")
  if image.width > width:
    image = image.resize((width, round(image.height * width / image.width)),
                         Image.LANCZOS)
  image.save(os.path.join(MEDIA, f"amcset-{name}.png"), optimize=True)


def render_svg(source, name):
  text = open(source, encoding="utf-8").read()
  box = re.search(r'viewBox="[\d.]+ [\d.]+ ([\d.]+) ([\d.]+)"', text)
  width, height = float(box.group(1)), float(box.group(2))
  out_w = 1400
  out_h = round(height * out_w / width)
  with tempfile.TemporaryDirectory() as tmp:
    page = os.path.join(tmp, "p.html")
    with open(page, "w", encoding="utf-8") as f:
      f.write('<body style="margin:0;background:#fff"><img style="width:'
              f'{out_w}px;display:block" src="file:///'
              f'{source.replace(os.sep, "/")}"></body>')
    shot = os.path.join(tmp, "s.png")
    subprocess.run([
        EDGE, "--headless", "--disable-gpu", f"--user-data-dir={tmp}/profile",
        "--hide-scrollbars", f"--window-size={out_w},{out_h}",
        f"--screenshot={shot}", "file:///" + page.replace(os.sep, "/")
    ], check=True, capture_output=True, timeout=120)
    save(Image.open(shot), name)


def ffmpeg(*arguments):
  subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(), "-y", "-loglevel", "error",
                  *arguments], check=True)


def main():
  capture = sys.argv[1]
  os.makedirs(MEDIA, exist_ok=True)
  for name, source in SHOTS.items():
    save(Image.open(os.path.join(capture, source)), name)
  for name, source in SVGS.items():
    render_svg(os.path.join(ROOT, source), name)
  encode = ["-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "26",
            "-movflags", "+faststart", "-an"]
  ffmpeg("-i", os.path.join(capture, "live.mp4"), "-t", "30", *encode,
         os.path.join(MEDIA, "amcset-live-run.mp4"))
  # The GIF has 15 frames; show each for 0.6 s and hold the last.
  gif = os.path.join(ROOT, "docs/gpu/figures/live_plots.gif")
  ffmpeg("-i", gif, "-vf",
         "setpts=N*0.6/TB,fps=10,tpad=stop_mode=clone:stop_duration=2,"
         "pad=ceil(iw/2)*2:ceil(ih/2)*2:color=white", *encode,
         os.path.join(MEDIA, "amcset-live-plots.mp4"))
  with Image.open(gif) as image:
    image.seek(image.n_frames - 1)
    save(image, "live-plots-poster")
  save(Image.open(os.path.join(ROOT, "resources/icons/amcset-256.png")), "logo")


if __name__ == "__main__":
  main()
