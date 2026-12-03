"""Print build progress and the next topics to write, in queue order.

Usage: python3 build/next.py [N]    (N = how many upcoming topics to list, default 5)
Queue order: finish the courses in COURSE_ORDER, then any topics not in a course, by stage.
"""
import json, os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
S = json.load(open(os.path.join(ROOT, 'skills.json')))
IDX = json.load(open(os.path.join(ROOT, 'index.json')))
by = {n['id']: n for n in S['nodes']}
cname = {c['name']: c for c in S['courses']}

COURSE_ORDER = [
    'Calculus 1', 'Calculus 2', 'Precalculus', 'Algebra 2', 'Algebra 1', 'Geometry', 'Pre-algebra',
    'Middle school math (6–8)', 'Elementary arithmetic (K–5)', 'Statistics (intro / AP)',
    'Calculus 3 (multivariable)', 'Linear algebra', 'Differential equations', 'Probability (calculus-based)',
    'Mathematical statistics', 'Discrete mathematics', 'Intro to proofs', 'Number theory', 'Numerical analysis',
    'Real analysis', 'Abstract algebra', 'Advanced linear algebra', 'Complex analysis', 'Advanced calculus (analysis in ℝⁿ)',
    'Partial differential equations', 'Topology', 'Differential geometry', 'Mathematical logic',
    'Graduate real analysis', 'Graduate algebra', 'Graduate probability', 'Manifolds & differential geometry',
    'Algebraic topology', 'Set theory & model theory',
]
missing = [c['name'] for c in S['courses'] if c['name'] not in COURSE_ORDER]
assert not missing, 'add these courses to COURSE_ORDER: %s' % missing


def built(t):
    return len(IDX.get(t, []))


queue, seen = [], set()
for cn in COURSE_ORDER:
    for t in cname[cn]['topics']:
        if t not in seen:
            seen.add(t); queue.append((cn, t))
for n in sorted(S['nodes'], key=lambda n: (n['stage'], n['id'])):
    if n['id'] not in seen:
        seen.add(n['id']); queue.append(('(no course)', n['id']))

tot = sum(len(n['subs']) for n in S['nodes'])
done = sum(min(built(n['id']), len(n['subs'])) for n in S['nodes'])
print('Lessons built: %d of %d skills (%.1f%%)' % (done, tot, 100 * done / tot))
for cn in COURSE_ORDER:
    ts = cname[cn]['topics']
    b = sum(min(built(t), len(by[t]['subs'])) for t in ts); a = sum(len(by[t]['subs']) for t in ts)
    if 0 < b < a or cn == COURSE_ORDER[0]:
        print('  %-40s %4d / %4d' % (cn, b, a))
N = int(sys.argv[1]) if len(sys.argv) > 1 else 5
print('\nNext topics:')
k = 0
for cn, t in queue:
    n = by[t]
    if built(t) < len(n['subs']):
        print('  %-28s %-45s %2d/%2d skills  [%s]' % (t, n['name'], built(t), len(n['subs']), cn))
        if built(t):
            print('      missing:', ', '.join(s['k'] for s in n['subs'] if s['k'] not in IDX.get(t, [])))
        k += 1
        if k >= N:
            break
