"""Build <topic>.json files at the repo root from the generator modules in build/topics/.

Usage (from anywhere):  python3 build/build.py calc1_limits [more modules...]
Each module defines TOPIC (a topic id from skills.json) and
SKILLS = {skill_key: (lesson_dict, generator)}. See CLAUDE.md for the format.
"""
import json, os, sys, time, importlib, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'topics'))
from framework import bank

ROOT = os.path.dirname(HERE)
MODULES = sys.argv[1:]
if not MODULES:
    sys.exit('usage: python3 build/build.py <module> [module ...]')
skills = json.load(open(os.path.join(ROOT, 'skills.json')))
by = {n['id']: n for n in skills['nodes']}
idx_path = os.path.join(ROOT, 'index.json')
index = json.load(open(idx_path)) if os.path.exists(idx_path) else {}

for modname in MODULES:
    modname = modname[:-3] if modname.endswith('.py') else modname
    mod = importlib.import_module(modname)
    topic = mod.TOPIC
    assert topic in by, 'unknown topic id %s' % topic
    keys = {s['k'] for s in by[topic]['subs']}
    out = {'topic': topic, 'skills': {}}
    for k, (lesson, gen) in mod.SKILLS.items():
        assert k in keys, 'unknown skill %s in %s' % (k, topic)
        t0 = time.time()
        probs = bank(gen, k, per_tier=12)
        r = random.Random('example-' + k)
        ex = []
        for tier in (1, 2):
            for _ in range(50):
                p = gen(r, tier)
                if p and all(p['q'] != q['q'] for q in probs):
                    ex.append({'q': p['q'], 'sol': p['sol']}); break
        tiers = [sum(1 for p in probs if p['tier'] == t) for t in (1, 2)]
        out['skills'][k] = {'lesson': lesson, 'examples': ex, 'problems': probs}
        print('  %-52s tier1=%2d tier2=%2d types=%d  %.1fs' % (k, tiers[0], tiers[1], len({p['type'] for p in probs}), time.time() - t0))
    missing = sorted(keys - set(mod.SKILLS))
    if missing:
        print('  (not yet written: %s)' % ', '.join(missing))
    path = os.path.join(ROOT, topic + '.json')
    with open(path, 'w') as fh:
        json.dump(out, fh, ensure_ascii=False, separators=(',', ':'))
    index[topic] = sorted(mod.SKILLS)
    print(topic, 'written,', os.path.getsize(path) // 1024, 'KB')

with open(idx_path, 'w') as fh:
    json.dump(index, fh, separators=(',', ':'))
print('index:', {k: len(v) for k, v in index.items()})
