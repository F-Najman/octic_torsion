#!/usr/bin/env python3
"""C54/h5_supports_d78.py: the H_5-supports of degree at most 8 for Z/54, read from the octic exports.

Certificate for the paper "Torsion of elliptic curves over number fields of degree 6, 7, 8 and 9",
Section 10 (the group Z/54): the proof for degrees 7 and 8 at the prime 5.

Notation of Section 10: Y = X_1(27), c_* a rational cusp, and H_5 the reduction modulo 5 of J_Y(Q) in
J_Y(F_5). For every possible non-cuspidal part D' of degree e <= 8 of the reduction at 5 (the types
P_3, ..., P_8, 3P_2, P_3+P_3', P_3+P_4, P_3+P_5, P_4+P_4' of the table of the paper, the first point
reduced by the diamond operators) and every effective cuspidal divisor C' of degree 8 - e on Y_F5,
C54/C54_lower_reproduce.m (all types except P_8) and C54/C54_good8_class_shard.m (P_8) wrote the
class [D' + C' - 8 c_*] and whether it lies in H_5 to C54/data/C54_lower_classes.txt and
C54/data/C54_good8_classes_shard{0,1,2,3}.py. This script reads only these exports. It uses only the
H_5 flag (not the comparison with the prime 2, which the exports also record). As H_5 contains the
classes of all cuspidal divisors of degree 0, the flag depends only on D': the script checks that it
is the same for all the complements of a support, and lists the supports whose classes lie in H_5.

The section layout is that of the loops of C54/C54_lower_reproduce.m: the single points of degree
3, 4, 5, 6 (their diamond representatives), 3P_2, the pairs (3,3), (3,4), (3,5), (4,4) (a diamond
representative of the first point and every point for the second one), and the 828 records of
C54/data/F5_degree7_pointdata.txt, each with all the classes of cuspidal complements. The counts
below are those printed by that script and in the table of the paper. The layout is checked on the
data: the classes of the tests of a support are distinct, and their differences from the first class
of the support are the same for all supports with cuspidal complements of the same degree.

Labels: (i,) is the i-th diamond representative of a single point (for P_7, the record i of
C54/data/F5_degree7_pointdata.txt; for P_8, the record i of C54/data/C54_good8_pointdata.txt), and
(i, j) for P_d+P_e is the i-th diamond representative of the closed points of degree d with a
rational point of order 2, plus the j-th closed point of degree e with a rational point of order 2.

Expected result (asserted): exactly three supports of degree 6, of type P_3+P_3', namely (3, 1),
(3, 12) and (3, 19), one support of degree 7, the record 393 of the census of degree 7, and none of
degree 3, 4, 5 or 8; together 3*48 + 1*9 = 153 of the 65880 tests. C54/phi2_certificate54.m
computes the j-invariants of these points.

Run from the repository root:
    python3 C54/h5_supports_d78.py > C54/logs/h5_supports_d78.log
Every check raises SystemExit on failure, so the closing marker OCTIC54_H5_SUPPORTS_DONE is printed
only if all of them pass.
"""
import ast
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / 'C54' / 'data'

# Counts printed by C54/C54_lower_reproduce.m and in the table of the paper.
COMPS = {0: 1, 1: 9, 2: 48, 3: 192, 4: 636, 5: 1836}  # classes of cuspidal divisors of degree k
REPS = {3: 4, 4: 19, 5: 44, 6: 212}                    # diamond representatives of the P_d
GOOD = {3: 30, 4: 171, 5: 396, 6: 1890}                # points of degree d with rational 2-torsion
N7, N8 = 828, 3579                                     # records of degree 7 and 8
INVARIANTS = [3, 3, 342175446]                         # J_Y(F_5), without the free factor (degree)
EXPECTED = {"P3+P3'": [(3, 1), (3, 12), (3, 19)], 'P7': [(393,)]}


def check(condition, what):
    if not condition:
        raise SystemExit('CHECK_FAILED ' + str(what))


def read_input(path):
    data = path.read_bytes()
    print('INPUT', path.relative_to(ROOT).as_posix(), 'sha256', hashlib.sha256(data).hexdigest())
    return data.decode()


def load_assignments(text):
    """The assignments name = literal of an exported .py file (as in C54/replay_C54_classes.py)."""
    out = {}
    for statement in ast.parse(text).body:
        check(isinstance(statement, ast.Assign) and len(statement.targets) == 1, 'assignment')
        name = statement.targets[0].id
        check(name not in out, ('duplicate', name))
        out[name] = ast.literal_eval(statement.value)
    return out


def is_class(v):
    return (isinstance(v, list) and len(v) == 4 and all(type(z) is int for z in v)
            and v[3] == 0 and all(0 <= z < n for z, n in zip(v, INVARIANTS)))


def difference(u, v):
    return tuple((a - b) % n for a, b, n in zip(u, v, INVARIANTS))


# The degree-8 shards also record the relations of J_Y(F_5).
shards = []
for s in range(4):
    ns = load_assignments(read_input(DATA / f'C54_good8_classes_shard{s}.py'))
    check(ns['shard'] == s and ns['complete'] is True, ('shard', s))
    check(ns['relations5'] == [[3, 0, 0, 0], [0, 3, 0, 0], [0, 0, 342175446, 0]], ('relations5', s))
    shards.append(ns)

rows = [ast.literal_eval(line) for line in read_input(DATA / 'C54_lower_classes.txt').splitlines()
        if line.strip()]
print('ROWS', len(rows))
check(len(rows) == 62301, 'number of rows')
for r in rows:
    check(isinstance(r, list) and len(r) == 6 and is_class(r[:4]) and r[4] in (0, 1) and r[5] in (0, 1),
          ('row format', r))

sections = []  # (name, degree of D', labels)
for d in (3, 4, 5, 6):
    sections.append((f'P{d}', d, [(i,) for i in range(1, REPS[d] + 1)]))
sections.append(('3P2', 6, [(1,)]))
for d, e in ((3, 3), (3, 4), (3, 5), (4, 4)):
    name = f"P{d}+P{e}'" if d == e else f'P{d}+P{e}'
    sections.append((name, d + e, [(i, j) for i in range(1, REPS[d] + 1) for j in range(1, GOOD[e] + 1)]))
sections.append(('P7', 7, [(i,) for i in range(1, N7 + 1)]))

found = {}
patterns = {}
pos = tests = member_tests = 0
for name, degree, labels in sections:
    k = 8 - degree
    ncomp = COMPS[k]
    supports = []
    for n, label in enumerate(labels):
        block = rows[pos + n * ncomp: pos + (n + 1) * ncomp]
        check(len(block) == ncomp, (name, label, 'block length'))
        flags = {r[4] for r in block}
        check(len(flags) == 1, (name, label, 'H5 flag depends on the complement'))
        pattern = tuple(difference(r[:3], block[0][:3]) for r in block)
        check(len(set(pattern)) == ncomp, (name, label, 'complement classes not distinct'))
        check(patterns.setdefault(k, pattern) == pattern, (name, label, 'complement classes differ'))
        if flags == {1}:
            supports.append(label)
    pos += len(labels) * ncomp
    tests += len(labels) * ncomp
    member_tests += len(supports) * ncomp
    found[name] = (degree, supports)
    print(f'SECTION {name} degree={degree} supports={len(labels)} complements={ncomp} '
          f'tests={len(labels) * ncomp} H5_supports={len(supports)} {supports}')
check(pos == len(rows), 'sections do not cover the export')
print('LAYOUT complement_classes_by_degree', {k: len(set(p)) for k, p in sorted(patterns.items())},
      'same_differences_in_every_support=true')

supports8 = []
indices8 = []
for s, ns in enumerate(shards):
    idx = []
    for t in ns['tests']:
        check(isinstance(t, list) and len(t) == 6 and type(t[0]) is int and is_class(t[1])
              and t[2] in (0, 1) and t[3] in (0, 1), ('shard row format', s, t))
        idx.append(t[0])
        if t[2] == 1:
            supports8.append((t[0],))
    check(idx == list(range(s + 1, N8 + 1, 4)), ('shard indices', s))
    indices8 += idx
    print(f'SHARD {s} tests={len(idx)} H5_members={sum(t[2] for t in ns["tests"])}')
check(sorted(indices8) == list(range(1, N8 + 1)), 'degree-8 records')
found['P8'] = (8, sorted(supports8))
tests += N8
member_tests += len(supports8)
print(f'SECTION P8 degree=8 supports={N8} complements=1 tests={N8} H5_supports={len(supports8)} '
      f'{sorted(supports8)}')

by_degree = {e: [(name, label) for name, (degree, sup) in found.items() if degree == e for label in sup]
             for e in range(3, 9)}
for e in range(3, 9):
    print(f'H5_SUPPORTS degree={e} count={len(by_degree[e])} {by_degree[e]}')
print('H5_TESTS', member_tests, 'of', tests)
for name, (degree, sup) in found.items():
    check(sup == EXPECTED.get(name, []), ('unexpected H5 supports', name, sup))
check(tests == 65880 and member_tests == 3 * 48 + 9, 'test counts')
lower = sum(len(by_degree[e]) for e in (3, 4, 5))
check(lower == 0, 'supports of degree 3, 4, 5')
print(f'OCTIC54_H5_SUPPORTS_DONE degree6={len(by_degree[6])} degree7={len(by_degree[7])} '
      f'degree8={len(by_degree[8])} degree3to5={lower} member_tests={member_tests} tests={tests} complete=true')
