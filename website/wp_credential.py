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

"""WordPress application password: GitHub secrets, or the Windows Credential
Manager.

The website workflow passes the secrets WP_USER and WP_APP_PASSWORD as
environment variables of the same names; when both are set they are used.
Otherwise the password is typed at a hidden prompt (store) and kept in the
generic credential "amcset-website-wp" of the current Windows user. It is
never printed, logged or written to a file.

Usage:
  python website/wp_credential.py store    save the user name and password
  python website/wp_credential.py check    sign in once (read only), show rights
  python website/wp_credential.py delete   remove the saved credential
"""

import base64
import ctypes
import getpass
import json
import os
import re
import sys
import urllib.error
import urllib.request

SITE = "https://accelerator.engr.tamu.edu"
TARGET = "amcset-website-wp"
USER_AGENT = "amcset-website-script"

_CRED_TYPE_GENERIC = 1
_CRED_PERSIST_LOCAL_MACHINE = 2
_ERROR_NOT_FOUND = 1168


if sys.platform == "win32":
  from ctypes import wintypes

  class _Credential(ctypes.Structure):
    _fields_ = [
        ("Flags", wintypes.DWORD),
        ("Type", wintypes.DWORD),
        ("TargetName", wintypes.LPWSTR),
        ("Comment", wintypes.LPWSTR),
        ("LastWritten", wintypes.FILETIME),
        ("CredentialBlobSize", wintypes.DWORD),
        ("CredentialBlob", ctypes.POINTER(ctypes.c_ubyte)),
        ("Persist", wintypes.DWORD),
        ("AttributeCount", wintypes.DWORD),
        ("Attributes", ctypes.c_void_p),
        ("TargetAlias", wintypes.LPWSTR),
        ("UserName", wintypes.LPWSTR),
    ]


  def _advapi():
    lib = ctypes.WinDLL("advapi32", use_last_error=True)
    lib.CredWriteW.argtypes = [ctypes.POINTER(_Credential), wintypes.DWORD]
    lib.CredWriteW.restype = wintypes.BOOL
    lib.CredReadW.argtypes = [
        wintypes.LPCWSTR, wintypes.DWORD, wintypes.DWORD,
        ctypes.POINTER(ctypes.POINTER(_Credential))
    ]
    lib.CredReadW.restype = wintypes.BOOL
    lib.CredDeleteW.argtypes = [wintypes.LPCWSTR, wintypes.DWORD, wintypes.DWORD]
    lib.CredDeleteW.restype = wintypes.BOOL
    lib.CredFree.argtypes = [ctypes.c_void_p]
    return lib


def write_credential(user, password, target=TARGET):
  blob = password.encode("utf-16-le")
  buffer = (ctypes.c_ubyte * len(blob)).from_buffer_copy(blob)
  cred = _Credential()
  cred.Type = _CRED_TYPE_GENERIC
  cred.TargetName = target
  cred.UserName = user
  cred.CredentialBlobSize = len(blob)
  cred.CredentialBlob = ctypes.cast(buffer, ctypes.POINTER(ctypes.c_ubyte))
  cred.Persist = _CRED_PERSIST_LOCAL_MACHINE
  if not _advapi().CredWriteW(ctypes.byref(cred), 0):
    raise ctypes.WinError(ctypes.get_last_error())


def read_credential(target=TARGET):
  """Returns (user, password), or None if nothing is saved."""
  lib = _advapi()
  pointer = ctypes.POINTER(_Credential)()
  if not lib.CredReadW(target, _CRED_TYPE_GENERIC, 0, ctypes.byref(pointer)):
    error = ctypes.get_last_error()
    if error == _ERROR_NOT_FOUND:
      return None
    raise ctypes.WinError(error)
  try:
    cred = pointer.contents
    blob = ctypes.string_at(cred.CredentialBlob, cred.CredentialBlobSize)
    return cred.UserName, blob.decode("utf-16-le")
  finally:
    lib.CredFree(pointer)


def delete_credential(target=TARGET):
  if not _advapi().CredDeleteW(target, _CRED_TYPE_GENERIC, 0):
    error = ctypes.get_last_error()
    if error != _ERROR_NOT_FOUND:
      raise ctypes.WinError(error)


class _NoRedirect(urllib.request.HTTPRedirectHandler):
  """A redirect must not carry the Authorization header elsewhere."""

  def redirect_request(self, req, fp, code, msg, headers, newurl):
    return None


def credential():
  """(user, password) from the environment or the Credential Manager, or
  None."""
  user = os.environ.get("WP_USER", "").strip()
  password = re.sub(r"\s", "", os.environ.get("WP_APP_PASSWORD", ""))
  if user and password:
    return user, password
  if sys.platform == "win32":
    return read_credential()
  return None


def have_credential():
  return credential() is not None


def authorization_header():
  saved = credential()
  if saved is None:
    sys.exit("No credential: set WP_USER and WP_APP_PASSWORD, or run "
             "python website/wp_credential.py store")
  token = base64.b64encode(f"{saved[0]}:{saved[1]}".encode()).decode()
  return "Basic " + token


def call(method, path, body=None, headers=None):
  """One authenticated request. No retries: the site limits failed sign-ins.

  A dict is sent as JSON; bytes are sent as they are (media uploads)."""
  all_headers = {
      "Authorization": authorization_header(),
      "User-Agent": USER_AGENT,
      "Accept": "application/json",
  }
  if isinstance(body, dict):
    body = json.dumps(body).encode("utf-8")
    all_headers["Content-Type"] = "application/json; charset=utf-8"
  all_headers.update(headers or {})
  request = urllib.request.Request(
      SITE + path, data=body, headers=all_headers, method=method)
  opener = urllib.request.build_opener(_NoRedirect)
  try:
    with opener.open(request, timeout=120) as response:
      return json.load(response)
  except urllib.error.HTTPError as error:
    text = error.read(500).decode("utf-8", "replace")
    sys.exit(f"HTTP {error.code} for {method} {path}\n{text}")


def get_json(path):
  return call("GET", path)


def store():
  user = input("WordPress user name (Profile page, 'Username'): ").strip()
  typed = getpass.getpass("Application password (input stays hidden): ")
  password = re.sub(r"\s", "", typed)
  # WordPress application passwords are 24 letters and digits. Anything else
  # is probably the account's real password, which must not be saved.
  if not re.fullmatch(r"[A-Za-z0-9]{24}", password):
    sys.exit("Not saved: that is not a WordPress application password "
             "(24 letters and digits, shown in groups of four).")
  if not user:
    sys.exit("Not saved: the user name is empty.")
  write_credential(user, password)
  print(f"Saved as '{TARGET}' in the Windows Credential Manager.")


def check():
  me = get_json("/wp-json/wp/v2/users/me?context=edit")
  rights = me.get("capabilities", {})
  print("Signed in. User id:", me.get("id"))
  print("Roles on this site:", ", ".join(me.get("roles", [])) or "none")
  for name in ("edit_pages", "publish_pages", "edit_others_pages",
               "edit_published_pages", "upload_files", "unfiltered_html",
               "edit_theme_options", "manage_options"):
    print(f"  {name}: {'yes' if rights.get(name) else 'no'}")
  pages = get_json("/wp-json/wp/v2/pages?slug=amcset&context=edit"
                   "&status=publish,draft,private,pending,future,trash")
  print("Pages holding the address /amcset:",
        [(p["id"], p["status"]) for p in pages] or "none")
  media = get_json("/wp-json/wp/v2/media?slug=amcset&context=edit")
  print("Media holding the address /amcset:",
        [m["id"] for m in media] or "none")


def main():
  command = sys.argv[1] if len(sys.argv) == 2 else ""
  if command == "store":
    store()
  elif command == "check":
    check()
  elif command == "delete":
    delete_credential()
    print("Removed.")
  else:
    sys.exit(__doc__)


if __name__ == "__main__":
  main()
