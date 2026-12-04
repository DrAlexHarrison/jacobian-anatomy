#!/usr/bin/env python3
# The totals of LEDGER.md, recomputed from the raw outputs:
#   results/fNNNN.out                  monolithic certificates,
#   hardfamily/aNNNN.out, bNNNN.out    decomposed certificates.
# Classes are those of class_fold.py. Run: python3 ledger.py
import contextlib, glob, io, os, re
with contextlib.redirect_stdout(io.StringIO()):
    from class_fold import classes
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')

def certified(pattern, verdict):
    found, nonunit = set(), 0
    for p in glob.glob(os.path.join(ROOT, pattern)):
        txt = open(p, errors='replace').read()
        nonunit += txt.count('NONUNIT')
        m = re.search(verdict + r' system (\d+): EMPTY', txt)
        if m:
            found.add(int(m.group(1)))
    return found, nonunit

mono, n1 = certified('results/f*.out', 'VERDICT')
dec_a, n2 = certified('hardfamily/a0*.out', 'VERDICT-DECOMPOSED')
dec_b, n3 = certified('hardfamily/b0*.out', 'VERDICT-FACSTD')
dec = dec_a | dec_b
cert = mono | dec
members = sorted(sorted(m) for m in classes.values())
full = [m for m in members if set(m) <= cert]
none = [m for m in members if not set(m) & cert]

def weight(fid):
    head = open(os.path.join(ROOT, 'jobs', f'f{fid:04d}.sing')).readline()
    return '(' + re.search(r'w=\[(.*?)\]', head).group(1).replace(' ', '') + ')'

print(f'systems: {sum(map(len, members))}   classes: {len(members)} '
      f'({sum(len(m) == 2 for m in members)} pairs, {sum(len(m) == 1 for m in members)} single)')
print(f'certified systems: {len(cert)}   monolithic only: {len(mono - dec)}   '
      f'decomposed only: {len(dec - mono)}   both: {len(mono & dec)} {sorted(mono & dec)}')
print(f'decomposed: minAssGTZ {len(dec_a)}, facstd {len(dec_b)}, either {len(dec)}')
print(f'classes with every member certified: {len(full)}')
print(f'classes with some but not all members certified: {len(members) - len(full) - len(none)}')
print(f'NONUNIT lines in these outputs: {n1 + n2 + n3}')
print(f'classes with no certified member: {len(none)}')
for m in none:
    print('  ' + '  '.join(f'f{i:04d} w={weight(i)}' for i in m))
