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

"""Fill website/media/ from GUI captures (screenshots and videos).

Usage: python website/prepare_media.py CAPTURE_DIR
CAPTURE_DIR holds shots_fe/, shots_layers/, shots_poly/ (amcset-gui
--screenshots of the scenarios in website/scenarios/), live.mp4 and
frame8.png. Needs Pillow and imageio-ffmpeg. The figures of the documents
are not copied here: build.py draws them from their SVGs when it uploads.
"""

import os
import subprocess
import sys

import imageio_ffmpeg
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
MEDIA = os.path.join(HERE, "media")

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


def save(image, name, width=1600):
  image = image.convert("RGB")
  if image.width > width:
    image = image.resize((width, round(image.height * width / image.width)),
                         Image.LANCZOS)
  image.save(os.path.join(MEDIA, f"amcset-{name}.png"), optimize=True)


def ffmpeg(*arguments):
  subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(), "-y", "-loglevel", "error",
                  *arguments], check=True)


def main():
  capture = sys.argv[1]
  os.makedirs(MEDIA, exist_ok=True)
  for name, source in SHOTS.items():
    save(Image.open(os.path.join(capture, source)), name)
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
