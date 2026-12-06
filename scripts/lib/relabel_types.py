#!/usr/bin/env python3
"""
relabel_types.py
================
Rewrite the atom-type names in the Masses section of LAMMPS data files.

The names are the trailing comments of the Masses lines:

    Masses

    1 1.0  # crosslinks
    2 1.0  # polymer
    3 1.0  # solvent

LAMMPS ignores them.  OVITO shows a comment as the type name when it is a single
word, so every name here is one word.  The builders in this folder write these
names themselves; this script brings older files, and files written by LAMMPS
`write_data` (which drops the comments), in line with them.

Names
-----
  1 crosslinks   2 polymer   3 solvent
  one-piston generator files : 4 support   5 piston
  two-piston files           : 4 support   5 feed_pist   6 perm_pist   7 load_plate
  plate files                : 4 plate_zlo 5 feed_pist   6 perm_pist   7 plate_zhi
                               8 plate_xlo 9 plate_xhi  10 plate_ylo  11 plate_yhi
  periodic with_plates files : 4 plate
  split solvent_only files   : 1 solvent   2 support     3 piston

A line that already has a comment is renamed from that comment.  A file with no
comments at all is named from its number of atom types (2, 3 or 5; 4 only for a
`with_plates` file); anything else is left as it is and reported.

Only the Masses lines change.  The file is rewritten through a temporary file in
the same folder and swapped in with one rename, so a job reading the old file at
that moment still gets a complete file.  The modification time is kept.

Usage
-----
  python relabel_types.py <file-or-folder> [...] [--dry-run] [--no-add]

Folders are searched recursively for *.data.
"""

import argparse
import os
import re
import shutil
import sys

OLD_TO_NEW = {
    'crosslink': 'crosslinks', 'crosslinks': 'crosslinks', 'crosslinker': 'crosslinks',
    'chain bead': 'polymer', 'polymer': 'polymer',
    'solvent': 'solvent',
    'support': 'support', 'bottom support': 'support', 'graphene support': 'support',
    'piston': 'piston', 'top piston': 'piston',
    'feed piston': 'feed_pist', 'feed_pist': 'feed_pist',
    'permeate piston': 'perm_pist', 'perm_pist': 'perm_pist',
    'load piston': 'load_plate', 'load_plate': 'load_plate',
    'plate': 'plate',
}
for _ax in 'xyz':
    for _s in ('lo', 'hi'):
        OLD_TO_NEW[f'plate {_ax}-{_s}'] = OLD_TO_NEW[f'plate_{_ax}{_s}'] = f'plate_{_ax}{_s}'

BASE = ['crosslinks', 'polymer', 'solvent']
BY_COUNT = {2: BASE[:2], 3: BASE, 5: BASE + ['support', 'piston']}
HEAD_LIMIT = 2000          # the Masses section sits in the first few dozen lines


def new_name(comment):
    """Old comment text -> new one-word name, or None when it is not recognised."""
    key = re.split(r'\(|—|--', comment)[0].strip().lower()      # drop "(frozen)", "— mobile (was type 5)", ...
    return OLD_TO_NEW.get(key)


def relabel_head(lines, fname, add=True):
    """lines: the head of the file up to and including the Masses section (list of bytes).
    Returns (new lines, note).  note is '' when nothing changed."""
    start = next((i for i, l in enumerate(lines) if l.split(b'#')[0].strip() == b'Masses'), None)
    if start is None:
        return lines, 'no Masses section in the head of the file'
    idx = []
    for i in range(start + 1, len(lines)):
        s = lines[i].strip()
        if not s:
            if idx:
                break
            continue
        if not s[:1].isdigit():
            break
        idx.append(i)
    body = [lines[i].decode('utf-8', 'replace').rstrip('\n') for i in idx]
    parsed = [(b.split('#', 1)[0].rstrip(), b.split('#', 1)[1].strip() if '#' in b else None) for b in body]
    names = [None] * len(parsed)
    unknown = []
    if all(c is None for _, c in parsed):
        if not add:
            return lines, ''
        n = len(parsed)
        if n in BY_COUNT:
            names = list(BY_COUNT[n])
        elif n == 4 and 'with_plates' in fname:
            names = BASE + ['plate']
        else:
            return lines, f'{n} unnamed types, layout not known: left as it is'
    else:
        for k, (_, c) in enumerate(parsed):
            if c is None:
                continue
            names[k] = new_name(c)
            if names[k] is None:
                unknown.append(c)
    out = list(lines)
    changed = False
    for k, i in enumerate(idx):
        if names[k] is None:
            continue
        new = f'{parsed[k][0]}  # {names[k]}\n'.encode()
        changed |= new != lines[i]
        out[i] = new
    note = ('renamed' if changed else '') + (f' (not recognised, kept: {unknown})' if unknown else '')
    return out, note.strip()


def relabel_file(path, dry_run=False, add=True):
    with open(path, 'rb') as f:
        head, in_masses, seen = [], False, 0
        for line in f:
            head.append(line)
            s = line.strip()
            if not in_masses:
                in_masses = s.split(b'#')[0].strip() == b'Masses'
            elif s:
                if not s[:1].isdigit():
                    break                         # first section header after Masses
                seen += 1
            if len(head) >= HEAD_LIMIT:
                break
        new_head, note = relabel_head(head, os.path.basename(path), add=add)
        if new_head == head or dry_run:
            return note if new_head != head or 'renamed' not in note else ''
        st = os.stat(path)
        tmp = path + '.relabel_tmp'
        with open(tmp, 'wb') as g:
            g.writelines(new_head)
            shutil.copyfileobj(f, g, 16 * 1024 * 1024)
    os.chmod(tmp, st.st_mode)
    os.replace(tmp, path)
    os.utime(path, ns=(st.st_atime_ns, st.st_mtime_ns))
    return note


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0].strip().splitlines()[-1])
    ap.add_argument('paths', nargs='+', help='data files or folders (searched recursively for *.data)')
    ap.add_argument('--dry-run', action='store_true', help='report what would change, write nothing')
    ap.add_argument('--no-add', action='store_true', help='do not name files that have no comments at all')
    a = ap.parse_args()
    files = []
    for p in a.paths:
        if os.path.isdir(p):
            for dp, _, fn in os.walk(p):
                files += [os.path.join(dp, f) for f in sorted(fn) if f.endswith('.data')]
        else:
            files.append(p)
    n = 0
    for p in sorted(files):
        note = relabel_file(p, dry_run=a.dry_run, add=not a.no_add)
        if note:
            n += note.startswith('renamed')
            print(f'{note:>10s}  {p}' if note == 'renamed' else f'{p}\n    {note}')
    print(f"{n} of {len(files)} files {'would be ' if a.dry_run else ''}relabelled")


if __name__ == '__main__':
    sys.exit(main())
