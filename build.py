"""Build content/<topic>.json from the content-src modules and update content/index.json."""
import json, os, sys, time, importlib, random
sys.path.insert(0, os.path.dirname(__file__))
from framework import bank

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MODULES = [m for m in sys.argv[1:]] or ['calc2_integration_techniques']
skills = json.load(open(os.path.join(ROOT, 'skills.json')))
by = {n['id']: n for n in skills['nodes']}
idx_path = os.path.join(ROOT, 'content', 'index.json')
index = json.load(open(idx_path)) if os.path.exists(idx_path) else {}

for modname in MODULES:
    mod = importlib.import_module(modname)
    topic = mod.TOPIC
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
    with open(os.path.join(ROOT, 'content', topic + '.json'), 'w') as fh:
        json.dump(out, fh, ensure_ascii=False, separators=(',', ':'))
    index[topic] = sorted(mod.SKILLS)
    print(topic, 'written,', os.path.getsize(os.path.join(ROOT, 'content', topic + '.json')) // 1024, 'KB')

with open(idx_path, 'w') as fh:
    json.dump(index, fh, separators=(',', ':'))
print('index:', {k: len(v) for k, v in index.items()})
