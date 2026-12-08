#!/usr/bin/env python3
"""Fusion à trois voies entre report/ et la local replica Overleaf Workshop.

Base = contenu au dernier sync (.overleaf-base/, initialisée depuis le dernier commit).
Les suppressions de fichiers ne sont pas propagées.
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LOCAL = ROOT / "report"
REMOTE = Path(os.environ.get("OVERLEAF_DIR", "~/Documents/overleaf")).expanduser()
BASE = ROOT / ".overleaf-base"
ITEMS = ["main.tex", "preamble.tex", "references.bib", "generated/metrics.tex",
         "assets", "frontmatter", "sections", "tables", "figures"]
TEXT = {".tex", ".bib"}
DRY = "--dry-run" in sys.argv
SEEDED = BASE.is_dir()  # figé au lancement : le script crée BASE en cours de route


def files(root):
    out = set()
    for item in ITEMS:
        p = root / item
        for f in ([p] if p.is_file() else p.rglob("*")):
            if f.is_file() and not f.name.startswith("."):
                out.add(f.relative_to(root).as_posix())
    return out


def read(p):
    return p.read_bytes() if p.is_file() else None


def write(p, data):
    if not DRY:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(data)


def base_content(rel):
    if SEEDED:
        return read(BASE / rel)
    r = subprocess.run(["git", "show", f"HEAD:report/{rel}"], cwd=ROOT, capture_output=True)
    return r.stdout if r.returncode == 0 else None


def merge(rel, base):
    tmp = ROOT / ".overleaf-merge-base"
    tmp.write_bytes(base or b"")
    try:
        r = subprocess.run(["git", "merge-file", "-p", "-L", "local", "-L", "base", "-L", "overleaf",
                            str(LOCAL / rel), str(tmp), str(REMOTE / rel)], capture_output=True)
    finally:
        tmp.unlink()
    return r.stdout, r.returncode == 0


def main():
    if not (REMOTE / ".overleaf" / "settings.json").is_file():
        sys.exit(f"Replica introuvable dans {REMOTE}")
    marked = [f for f in sorted(files(LOCAL)) if Path(f).suffix in TEXT
              and b"\n<<<<<<< local" in b"\n" + (LOCAL / f).read_bytes()]
    if marked:
        sys.exit("Conflits non résolus : " + ", ".join(marked))

    conflicts = []
    for rel in sorted(files(LOCAL) | files(REMOTE)):
        loc, rem, base = read(LOCAL / rel), read(REMOTE / rel), base_content(rel)
        if loc == rem:
            new_base = loc
        elif rem is None or (loc is not None and rem == base):
            print("local -> overleaf ", rel)
            write(REMOTE / rel, loc)
            new_base = loc
        elif loc is None or loc == base:
            print("overleaf -> local ", rel)
            write(LOCAL / rel, rem)
            new_base = rem
        elif Path(rel).suffix in TEXT:
            merged, ok = merge(rel, base)
            write(LOCAL / rel, merged)
            if ok:
                print("fusion            ", rel)
                write(REMOTE / rel, merged)
                new_base = merged
            else:
                print("CONFLIT           ", rel, "(à résoudre dans report/)")
                conflicts.append(rel)
                new_base = rem  # une fois résolu, le prochain sync enverra la version locale
        else:
            print("CONFLIT binaire   ", rel, "(les deux versions sont conservées)")
            conflicts.append(rel)
            new_base = base
        if new_base is not None:
            write(BASE / rel, new_base)

    if DRY:
        print("(essai à blanc : rien n'a été modifié)")
    if conflicts:
        sys.exit(1)


main()
