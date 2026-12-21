"""Write ABINIT-MP input files (``.inp``) for a given program version.

ABINIT-MP reads its namelist groups one by one, in a fixed order that
depends on the version.  If a group it reads is missing or out of order,
it stops reading there and still ends with exit status 0 and
``ABINIT-MP DONE``, but without any FMO energy.  An ``.ajf`` file is
version-neutral; this module writes it out as a ``.inp`` that has every
group of the target version, in the target's order.

Differences from the ``mkinp_*.py`` converters shipped with ABINIT-MP:

* a group the target does not read is never dropped silently when it has
  content: the conversion stops and names the group;
* ``&TYPEFRAG`` is written as ``&TYPFRAG`` (the name ABINIT-MP reads);
* lines after the last group are not copied into ``&FRAGPAIR``.

Usage::

    python -m abmptools.ajf2inp --target v1dd2026 a.ajf [b.ajf ...]
    python -m abmptools.ajf2inp --like run.log a.ajf     # target from a log
    python -m abmptools.ajf2inp --list
"""
from __future__ import annotations

import argparse
import os
import re
import sys
from typing import Dict, List, Optional, Sequence, Tuple

_OPEN1 = [
    'CNTRL', 'FMOCNTRL', 'SCF', 'BASIS', 'OPTCNTRL', 'MFMO', 'SCZV', 'XUFF',
    'MP2', 'MP2DNS', 'MP2GRD', 'MP3', 'LMP2', 'LRD', 'DFT', 'ANALYSIS', 'BSSE',
    'FRAGPAIR', 'SOLVATION', 'PBEQ', 'POP', 'GRIDCNTRL', 'MCP', 'CIS',
    'CISGRD', 'CAFI', 'POL', 'GF2', 'CCPT', 'XYZ', 'FRAGMENT', 'MDCNTRL',
    'VEL', 'NHC', 'TYPFRAG',
]
_V1DD2026 = _OPEN1[:_OPEN1.index('MCP') + 1] + ['RELPOT'] \
    + _OPEN1[_OPEN1.index('MCP') + 1:]
_V2 = list(_OPEN1)
_V2.insert(_V2.index('MFMO') + 1, 'EXPROP')
_V2.insert(_V2.index('POP') + 1, 'COUPLING')

#: Target versions.  ``groups``: the groups the program reads, in order.
#: ``ajfv``: the ``-ajfv`` content generateajf writes for this target.
#: ``pointcharge``: whether the target reads ``PointCharge`` (&FMOCNTRL).
#: ``mcp_to_relpot``: copy a non-empty &MCP into &RELPOT when &RELPOT is
#: absent (the target reads &RELPOT, older versions read &MCP).
TARGETS: Dict[str, dict] = {
    'rev22': dict(groups=_OPEN1, ajfv='rev22', pointcharge=False,
                  mcp_to_relpot=False,
                  label='Open Ver.1 Rev.22'),
    'rev23': dict(groups=_OPEN1, ajfv='rev23', pointcharge=False,
                  mcp_to_relpot=False,
                  label='Open Ver.1 Rev.23 / BINDS V1'),
    'v1dd2024': dict(groups=_OPEN1, ajfv='rev23', pointcharge=False,
                     mcp_to_relpot=False,
                     label='V1DD2024'),
    'v1dd2024pc': dict(groups=_OPEN1, ajfv='rev23', pointcharge=True,
                       mcp_to_relpot=False,
                       label='point-charge builds before V1DD2026 '
                             '(read &MCP)'),
    'v1dd2026': dict(groups=_V1DD2026, ajfv='rev23', pointcharge=True,
                     mcp_to_relpot=True,
                     label='V1DD2026 (reads &RELPOT; PointCharge)'),
    'v2rev8': dict(groups=_V2, ajfv='v2rev8', pointcharge=False,
                   mcp_to_relpot=False,
                   label='Ver.2 Rev.8'),
}

#: Groups whose body is data lines, copied as they are.
DATA_GROUPS = {'XYZ', 'FRAGMENT', 'FRAGPAIR', 'VEL', 'NHC', 'TYPFRAG'}

#: Names written by older tools for a group the program reads under
#: another name.
RENAMES = {'TYPEFRAG': 'TYPFRAG'}

_HEAD = re.compile(r'^&([A-Za-z][A-Za-z0-9_]*)\s*(.*)$')
_READ_NL = re.compile(r'READ NAMELIST\s+"([A-Za-z0-9_]+)"\s*:\s*IOSTAT\s*=\s*(-?\d+)')


class Ajf2InpError(ValueError):
    """The input cannot be written for the target without losing content."""


def _is_end(stripped: str) -> bool:
    return stripped == '/' or stripped.upper().startswith('&END')


def _key_line(line: str) -> Optional[str]:
    """Normalise one ``key=value`` line; None for a line to leave out."""
    s = line.strip()
    if not s or s.startswith('!'):
        return None
    if '=' not in s:
        raise Ajf2InpError('not a key=value line: %r' % s)
    key, value = s.split('=', 1)
    key, value = key.strip(), value.strip()
    if value[:1] in ("'", '"'):
        end = value.find(value[0], 1)
        if end > 0:
            value = value[:end + 1]          # drop a trailing ! comment
    elif '!' in value:
        value = value.split('!', 1)[0].rstrip()
    return '%s=%s' % (key, value)


def parse_ajf(text: str,
              notes: Optional[List[str]] = None) -> List[Tuple[str, List[str]]]:
    """Split an ajf into ``[(GROUP, body_lines)]`` in file order.

    Key groups give normalised ``key=value`` lines; data groups give their
    lines with trailing spaces removed.  Text outside groups (blank lines,
    comments) is left out.
    """
    groups: List[Tuple[str, List[str]]] = []
    cur: Optional[str] = None
    body: List[str] = []
    for n, raw in enumerate(text.splitlines(), 1):
        s = raw.strip()
        if cur is None:
            if not s or s.startswith(('!', '#', '*')):
                continue
            m = _HEAD.match(s)
            if not m:
                raise Ajf2InpError('line %d: text outside a group: %r' % (n, s))
            name = m.group(1).upper()
            rest = m.group(2).strip()
            if rest == '/':                    # "&GROUP /" on one line
                groups.append((name, []))
                continue
            if rest:
                raise Ajf2InpError('line %d: unsupported text after &%s: %r'
                                   % (n, name, rest))
            cur, body = name, []
            continue
        if _is_end(s):
            groups.append((cur, body))
            cur = None
            continue
        if RENAMES.get(cur, cur) in DATA_GROUPS:
            if s.startswith('&'):
                if cur == 'FRAGPAIR' and s.upper() in ('&TYPEFRAG', '&TYPFRAG'):
                    # left in &FRAGPAIR by an earlier mkinp run
                    if notes is not None:
                        notes.append('stray %s line in &FRAGPAIR left out' % s)
                    continue
                raise Ajf2InpError('line %d: %s inside &%s (is &%s closed '
                                   'with "/"?)' % (n, s, cur, cur))
            if s:
                body.append(raw.rstrip())
            continue
        closes = s.endswith('/') and not s.endswith(("'/", '"/')) \
            and s.count("'") % 2 == 0
        if closes:
            s = s[:-1].rstrip()
        kl = _key_line(s)
        if kl is not None:
            body.append(kl)
        if closes:
            groups.append((cur, body))
            cur = None
    if cur is not None:
        raise Ajf2InpError('&%s is not closed with "/"' % cur)
    return groups


def pointcharge_warning(pairs) -> Optional[str]:
    """The warning for a ``PointCharge`` list, or None.

    ``pairs`` is ``[(residue, charge), ...]``.  One residue, or two residues
    whose charges have the same sign, has been checked; charges of both signs,
    or three residues or more, have not.
    """
    kinds = {}
    for res, q in pairs:
        kinds.setdefault(res, q)
    signs = set()
    for q in kinds.values():
        try:
            signs.add(float(q) > 0)
        except ValueError:
            signs.add(None)
    if len(kinds) >= 3 or len(signs) > 1:
        return ('PointCharge lists %d residues (%s); %s has not been checked. '
                'Check that the "## Point Charge Approximation" section of '
                'the log lists every ion with its charge'
                % (len(kinds), ','.join('%s=%s' % kv for kv in kinds.items()),
                   'listing three residues or more' if len(kinds) >= 3
                   else 'mixing charges of both signs'))
    return None


def convert(text: str, target: str,
            notes: Optional[List[str]] = None) -> str:
    """Return the ``.inp`` text of an ajf for ``target``.

    Raises :class:`Ajf2InpError` when a group with content cannot be
    written for the target, when a group appears twice, or when the
    input is not an ajf.  ``notes`` collects messages about renamed or
    copied groups.
    """
    if target not in TARGETS:
        raise Ajf2InpError('unknown target %r (choose from %s)'
                           % (target, ', '.join(TARGETS)))
    spec = TARGETS[target]
    order: List[str] = spec['groups']
    notes = notes if notes is not None else []
    found: Dict[str, List[str]] = {}
    lost: List[str] = []
    for name, body in parse_ajf(text, notes):
        new = RENAMES.get(name, name)
        if new != name:
            notes.append('&%s written as &%s' % (name, new))
            name = new
        if name in found:
            raise Ajf2InpError('&%s appears twice' % name)
        if name not in order:
            if body:
                lost.append('&%s (%d line%s)' % (name, len(body),
                                                 '' if len(body) == 1 else 's'))
            continue
        found[name] = body
    if spec['mcp_to_relpot'] and found.get('MCP') and 'RELPOT' not in found:
        found['RELPOT'] = list(found['MCP'])
        notes.append('&MCP copied to &RELPOT (%s reads &RELPOT)' % target)
    if lost:
        hint = [t for t, s in TARGETS.items()
                if all(g.split()[0][1:] in s['groups'] for g in lost)]
        raise Ajf2InpError(
            '%s does not read %s; its content would be lost%s'
            % (target, ', '.join(lost),
               ' (targets that read it: %s)' % ', '.join(hint) if hint else ''))
    if not spec['pointcharge']:
        for line in found.get('FMOCNTRL', []):
            if line.split('=', 1)[0].strip().upper() == 'POINTCHARGE':
                raise Ajf2InpError(
                    '%s has no point-charge approximation (PointCharge); '
                    'use a target that has it: %s'
                    % (target, ', '.join(t for t, s in TARGETS.items()
                                         if s['pointcharge'])))
    for line in found.get('FMOCNTRL', []):
        key, _, val = line.partition('=')
        if key.strip().upper() == 'POINTCHARGE':
            pairs = []
            for item in val.strip().strip("'\"").split(','):
                res, _, q = item.partition('=')
                if res.strip():
                    pairs.append((res.strip(), q.strip()))
            msg = pointcharge_warning(pairs)
            if msg:
                notes.append('WARNING: ' + msg)
    out: List[str] = []
    for name in order:
        out.append('&' + name)
        for line in found.get(name, []):
            out.append(line if name in DATA_GROUPS else '  ' + line)
        out.append('/')
    return '\n'.join(out) + '\n'


def groups_from_log(path: str) -> List[str]:
    """Groups an ABINIT-MP log says it read (``READ NAMELIST``), in order."""
    seen: List[str] = []
    with open(path, errors='replace') as f:
        for line in f:
            m = _READ_NL.search(line)
            if m and (not seen or seen[-1] != m.group(1).upper()):
                seen.append(m.group(1).upper())
    return seen


def _in_order(sub: Sequence[str], full: Sequence[str]) -> bool:
    it = iter(full)
    return all(g in it for g in sub)


def targets_for_log(path: str) -> List[str]:
    """Targets whose group order matches what the log's program read."""
    read = groups_from_log(path)
    if not read:
        raise Ajf2InpError('%s has no "READ NAMELIST" lines' % path)
    hits = [t for t, s in TARGETS.items() if _in_order(read, s['groups'])]
    # the smallest table that holds the log's groups first; rev23 on ties
    return sorted(hits, key=lambda t: (len(TARGETS[t]['groups']), t != 'rev23'))


def write_inp(ajf_path: str, target: str, out_path: Optional[str] = None,
              notes: Optional[List[str]] = None) -> str:
    """Convert one ajf file; return the path written."""
    with open(ajf_path) as f:
        text = f.read()
    inp = convert(text, target, notes)
    if out_path is None:
        out_path = os.path.splitext(ajf_path)[0] + '.inp'
    with open(out_path, 'w') as f:
        f.write(inp)
    return out_path


def _list() -> None:
    for t, s in TARGETS.items():
        extra = [g for g in s['groups'] if g not in _OPEN1]
        print('%-9s %s%s' % (t, s['label'],
                             ('  [+%s]' % ' '.join(extra)) if extra else ''))


def main(argv: Optional[Sequence[str]] = None) -> int:
    p = argparse.ArgumentParser(
        prog='python -m abmptools.ajf2inp',
        description='Write ABINIT-MP .inp files from .ajf for one program '
                    'version (replaces the mkinp step).')
    p.add_argument('ajf', nargs='*', help='ajf files')
    g = p.add_mutually_exclusive_group()
    g.add_argument('-t', '--target', choices=list(TARGETS),
                   help='program version')
    g.add_argument('--like', metavar='LOG',
                   help='take the version from a log of the program to run '
                        '(its "READ NAMELIST" lines)')
    p.add_argument('-o', '--out', help='output file (one ajf only)')
    p.add_argument('--list', action='store_true', help='list the targets')
    a = p.parse_args(argv)
    if a.list:
        _list()
        return 0
    if not a.ajf or not (a.target or a.like):
        p.error('give ajf files and --target or --like')
    if a.out and len(a.ajf) > 1:
        p.error('-o takes one ajf only')
    target = a.target
    try:
        if a.like:
            cands = targets_for_log(a.like)
            if not cands:
                raise Ajf2InpError(
                    'no target reads the groups in %s in that order: %s'
                    % (a.like, ' '.join(groups_from_log(a.like))))
            target = cands[0]
            same = [c for c in cands[1:]
                    if TARGETS[c]['groups'] == TARGETS[target]['groups']]
            print('target from %s: %s%s' % (a.like, target,
                  ' (same group order: %s)' % ', '.join(same) if same else ''))
        for path in a.ajf:
            notes: List[str] = []
            out = write_inp(path, target, a.out, notes)
            print('%s -> %s (%s)' % (path, out, target))
            for n in notes:
                print('  note: ' + n)
    except (Ajf2InpError, OSError) as e:
        print('ajf2inp: error: %s' % e, file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
