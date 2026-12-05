<!-- Download page. Sources: docs/INSTALL.md; the release's file list (the
     names follow {{version}}, CMakeLists.txt); data/srim2013/README.md. -->

AMCSET {{version}} is distributed through GitHub.

[Get the latest release on GitHub](https://github.com/Shao-RMSGAL/AMCSET/releases/latest){: .amc-button}

<div class="amc-note" markdown="1">
**Non-commercial terms of the bundled tables.** AMCSET itself is GPL-3.0-or-later. The SRIM-2013 stopping tables that come with it are derived from SRIM (© James F. Ziegler, [srim.org](http://www.srim.org)) and are free for **non-commercial use only**.
</div>

## Which file

- **Windows 10/11 x64:** `AMCSET-{{version}}-windows-x64.msi` (recommended). Desktop and command-line programs, Start menu entry.
- **Windows 10/11 x64:** `AMCSET-{{version}}-windows-x64.zip`. The same, portable.
- **Linux x86-64:** `AMCSET-{{version}}-x86_64.AppImage`. Both programs in one file.
- **Debian 13, Ubuntu 25.04 and later:** `amcset_{{version}}_debian13_amd64.deb`. Both programs, using the system's Qt.
- **Fedora 42 and later:** `amcset-{{version}}-1.fc42.x86_64.rpm`. Both programs, using the system's Qt.
- **Linux clusters and servers:** `amcset-cli-{{version}}-linux-x86_64.tar.gz`. Command-line program only (glibc 2.35 or later).

## Windows

Run the MSI, or unzip the ZIP and start `bin\amcset-gui.exe`.

### The Windows files are not signed

Windows will question or block them. Check the download first (below).

- **“Windows protected your PC”** (SmartScreen): choose *More info*, then *Run anyway*. To avoid the question, right-click the downloaded file, open *Properties* and tick *Unblock* before installing or unzipping.
- **Smart App Control** (Windows 11) blocks unsigned programs and has no exception for a single program. The choices are to turn it off, which affects the whole PC; to run the Linux package under the Windows Subsystem for Linux; or to wait for a signed release.
- **Work and university computers** may forbid unsigned programs by policy. Ask your administrator.

[Full installation guide](/docs/INSTALL.md)

## Linux

```
chmod +x AMCSET-{{version}}-x86_64.AppImage && ./AMCSET-{{version}}-x86_64.AppImage
sudo apt install ./amcset_{{version}}_debian13_amd64.deb
sudo dnf install ./amcset-{{version}}-1.fc42.x86_64.rpm
```

The AppImage needs FUSE 2, or run it with `--appimage-extract-and-run`. For the command-line tarball, unpack it and run `bin/amcset`.

## Check your download

Each release lists the SHA-256 of every file in `SHA256SUMS.txt`.

```
Get-FileHash AMCSET-{{version}}-windows-x64.msi -Algorithm SHA256
sha256sum -c SHA256SUMS.txt --ignore-missing
gh attestation verify AMCSET-{{version}}-x86_64.AppImage --repo Shao-RMSGAL/AMCSET
```

The first line is for Windows PowerShell, the second for Linux, the third checks the build attestation with the GitHub CLI.

## Build from source

See the [development guide](/docs/DEVELOPMENT.md). Next: [getting started](getting-started.md).
