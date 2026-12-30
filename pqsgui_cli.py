"""
pqsgui_cli.py - the 'pqsgui' command.

    pqsgui --setup      once after installing: pqsfinder, example files, desktop icon
    pqsgui              start the program
    pqsgui --help       all options

The desktop icon runs this same file. It does what 'conda activate' does for the search path
(so that R is found), then starts pqs_app.py. In the program's own window, what would be seen
in the terminal is written to pqsgui.log in the working folder.
"""
import argparse
import os
import platform
import shutil
import socket
import subprocess
import sys
import time
import webbrowser
from pathlib import Path

VERSION = "0.1.0"
CODE = Path(__file__).resolve().parent              # the installed program files
SETTING = Path.home() / ".pqsgui_folder"            # remembers the working folder
WINDOWS = sys.platform == "win32"
MAC = sys.platform == "darwin"
PORT = 8080                                         # the port in the last lines of pqs_app.py
PQSFINDER = "2.26.0"

HELP = """\
pqsgui: find G-quadruplex candidates with pqsfinder / pqsfinder ile G4 adayı bulma

  pqsgui --setup          first use: installs pqsfinder, copies the examples, makes the icon
                          ilk kullanım: pqsfinder'ı kurar, örnekleri kopyalar, simge oluşturur
  pqsgui                  start the program / programı başlat
  pqsgui --browser        open in the web browser / tarayıcıda aç   (Linux, macOS: default)
  pqsgui --window         open in its own window / kendi penceresinde aç   (Windows: default)
  pqsgui --folder PATH    working folder for genome files and results (remembered)
                          genom dosyaları ve sonuçlar için çalışma klasörü (hatırlanır)
  pqsgui --shortcut       only make the desktop icon / yalnızca masaüstü simgesi oluştur
  pqsgui --version
  pqsgui --help

In the browser, stop the program with the Exit button or Ctrl+C.
On a remote server, run on your own computer:  ssh -L 8080:localhost:8080 user@server
"""


def message(text):
    """Tell the user something: in a small window when there is no terminal, otherwise in the terminal."""
    if WINDOWS and sys.stdout is None:
        import ctypes
        ctypes.windll.user32.MessageBoxW(None, text, "pqsgui", 0x40)
    else:
        print(text, flush=True)


def working_folder(given=None):
    """The folder for data/ and results: --folder (remembered), else the remembered one, else ~/pqsgui."""
    if given:
        folder = Path(given).expanduser().resolve()
        folder.mkdir(parents=True, exist_ok=True)
        SETTING.write_text(str(folder), encoding="utf-8")
    elif SETTING.is_file():
        folder = Path(SETTING.read_text(encoding="utf-8").strip())
    else:
        folder = Path.home() / "pqsgui"
    folder.mkdir(parents=True, exist_ok=True)
    return folder


def environment(folder):
    """The variables of the program, with the folders of this conda environment first in PATH."""
    root = Path(sys.prefix)
    folders = [root, root / "Library/mingw-w64/bin", root / "Library/usr/bin", root / "Library/bin",
               root / "Scripts", root / "bin"] if WINDOWS else [root / "bin"]
    path = os.pathsep.join([str(f) for f in folders] + [os.environ.get("PATH", "")])
    return {**os.environ, "PATH": path, "CONDA_PREFIX": str(root), "PYTHONIOENCODING": "utf-8",
            "PQSGUI_HOME": str(folder)}


def pqsfinder_version(env):
    """The installed version of pqsfinder, or None."""
    rscript = shutil.which("Rscript", path=env["PATH"])
    if not rscript:
        sys.exit("R was not found. Activate the environment first: conda activate pqsgui")
    done = subprocess.run([rscript, "-e", "cat(as.character(packageVersion('pqsfinder')))"],
                          env=env, capture_output=True, text=True)
    return done.stdout.strip() if done.returncode == 0 else None


def install_pqsfinder(env):
    """conda (bioconda) where it has the package, otherwise R's own installer."""
    if pqsfinder_version(env) == PQSFINDER:
        print("pqsfinder is already installed.")
        return
    print("Installing pqsfinder, this can take several minutes...", flush=True)
    if not WINDOWS and platform.machine() == "x86_64":
        command = [os.environ.get("CONDA_EXE", "conda"), "install", "-y", "-p", sys.prefix, "-c", "conda-forge",
                   "-c", "bioconda", f"bioconductor-pqsfinder={PQSFINDER}"]
    else:
        if MAC:
            print("On this Mac pqsfinder is built from source; if it fails, run: xcode-select --install")
        command = [shutil.which("Rscript", path=env["PATH"]), "-e",
                   "options(repos=c(CRAN='https://cloud.r-project.org')); "
                   "BiocManager::install(version='3.22', update=FALSE, ask=FALSE); "
                   "BiocManager::install('pqsfinder', update=FALSE, ask=FALSE)"]
    subprocess.run(command, env=env)
    if pqsfinder_version(env) != PQSFINDER:
        sys.exit(f"pqsfinder {PQSFINDER} could not be installed. See the messages above.")


def copy_examples(folder):
    """Put the example files into the working folder (files that are there already are kept)."""
    target = folder / "examples"
    target.mkdir(exist_ok=True)
    for source in (CODE / "examples").glob("*"):
        if not (target / source.name).exists():
            shutil.copy(source, target / source.name)


def desktop():
    """The user's desktop folder on Linux and macOS."""
    if not MAC and shutil.which("xdg-user-dir"):
        found = subprocess.run(["xdg-user-dir", "DESKTOP"], capture_output=True, text=True).stdout.strip()
        if found:
            return Path(found)
    return Path.home() / "Desktop"


def make_shortcut(folder):
    """Put a pqsgui icon on the desktop."""
    script_file = Path(__file__).resolve()
    if WINDOWS:
        script = ("$s = (New-Object -ComObject WScript.Shell).CreateShortcut("
                  "[IO.Path]::Combine([Environment]::GetFolderPath('Desktop'), 'pqsgui.lnk'));"
                  "$s.TargetPath = $env:PQS_PYTHON; $s.Arguments = '\"' + $env:PQS_FILE + '\"';"
                  "$s.WorkingDirectory = $env:PQS_HOME; $s.IconLocation = $env:PQS_ICON; $s.Save()")
        done = subprocess.run(["powershell", "-NoProfile", "-Command", script],
                              env={**os.environ, "PQS_PYTHON": str(Path(sys.prefix) / "pythonw.exe"),
                                   "PQS_FILE": str(script_file), "PQS_HOME": str(folder),
                                   "PQS_ICON": str(CODE / "pqs.ico")})
        print("The pqsgui icon is on your desktop." if done.returncode == 0 else "The icon could not be made.")
        return
    target = desktop() / ("pqsgui.command" if MAC else "pqsgui.desktop")
    target.parent.mkdir(parents=True, exist_ok=True)
    if MAC:
        text = f'#!/bin/sh\nexec "{sys.executable}" "{script_file}"\n'
    else:
        text = ("[Desktop Entry]\nType=Application\nName=pqsgui\nTerminal=true\n"
                f'Exec="{sys.executable}" "{script_file}"\nIcon={CODE / "pqs.ico"}\n')
    target.write_text(text, encoding="utf-8")
    target.chmod(0o755)
    print(f"The pqsgui icon is on your desktop: {target}")


def answering():
    """Is a program answering on pqsgui's port?"""
    with socket.socket() as s:
        s.settimeout(0.3)
        return s.connect_ex(("127.0.0.1", PORT)) == 0


def start(folder, window):
    """Start the program. In its own window: wait until the screen answers, and if it ends before
    that, show why. In the browser: stay in the terminal until the program is closed."""
    for _ in range(12):                              # a pqsgui that was just closed needs a moment
        if not answering():
            break
        time.sleep(0.5)
    else:
        if window:
            message("pqsgui is already open. Use that window.")
        else:
            message(f"pqsgui is already running: http://127.0.0.1:{PORT}")
            webbrowser.open(f"http://127.0.0.1:{PORT}")
        return
    python = Path(sys.prefix) / "python.exe" if WINDOWS else sys.executable
    command = [str(python), str(CODE / "pqs_app.py")]
    if not window:
        print(f"pqsgui: http://127.0.0.1:{PORT}   working folder: {folder}", flush=True)
        try:
            subprocess.run(command, cwd=folder, env=environment(folder))
        except KeyboardInterrupt:
            pass
        return
    log_file = folder / "pqsgui.log"
    with open(log_file, "w", encoding="utf-8") as log:
        program = subprocess.Popen([*command, "--window"], cwd=folder, env=environment(folder),
                                   stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                                   creationflags=subprocess.CREATE_NO_WINDOW if WINDOWS else 0)
    for _ in range(240):                             # the first start on a slow computer can take long
        if answering():
            return
        if program.poll() is not None:
            text = log_file.read_text(encoding="utf-8", errors="replace").strip()
            message("pqsgui could not be opened.\n\n" + text[-600:])
            return
        time.sleep(0.25)


def main():
    for stream in (sys.stdout, sys.stderr):          # Turkish letters in any terminal
        if stream is not None:
            stream.reconfigure(errors="replace")
    parser = argparse.ArgumentParser(prog="pqsgui", add_help=False)
    parser.add_argument("-h", "-help", "--help", action="store_true")
    parser.add_argument("--version", action="store_true")
    parser.add_argument("--setup", action="store_true")
    parser.add_argument("--shortcut", action="store_true")
    parser.add_argument("--folder")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--window", action="store_true")
    group.add_argument("--browser", action="store_true")
    args = parser.parse_args()
    if args.help:
        print(HELP)
        return
    if args.version:
        print(f"pqsgui {VERSION}")
        return
    folder = working_folder(args.folder)
    if args.setup:
        install_pqsfinder(environment(folder))
        copy_examples(folder)
        make_shortcut(folder)
        print(f"Ready. Working folder: {folder}")
    elif args.shortcut:
        make_shortcut(folder)
    else:
        start(folder, args.window or (WINDOWS and not args.browser))


if __name__ == "__main__":
    main()
