"""Run every check on the site. Exit code 0 = safe to publish.

Usage: python3 build/check.py            (all topics in index.json)
       python3 build/check.py limits     (only these topics, plus the grader and page checks)

Checks:
  1. grader unit cases (typed answers accepted/rejected correctly)
  2. every problem: its own reference answer is accepted, a wrong answer is rejected
  3. every $math$ snippet in lessons, examples, questions, solutions and choices compiles in MathJax
  4. every [[graph ...]] line is valid JSON with x/y ranges
  5. content rules: no em dashes, required fields, unique problem ids, lesson shape
  6. page smoke test: home + one skill page per topic load with no JavaScript errors
Needs: pip install playwright sympy && python3 -m playwright install chromium
"""
import asyncio, json, os, re, sys, threading, functools, http.server, socketserver, collections
from playwright.async_api import async_playwright
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IDX = json.load(open(os.path.join(ROOT, 'index.json')))
TOPICS = sys.argv[1:] or list(IDX)
FAIL = []

CASES = [
 # (ans, input, expected)
 ({'kind':'antideriv','expr':'x*exp(x) - exp(x)'}, 'x*e^x - e^x + C', True),
 ({'kind':'antideriv','expr':'x*exp(x) - exp(x)'}, 'x e^x - e^x', True),
 ({'kind':'antideriv','expr':'x*exp(x) - exp(x)'}, '(x-1)e^x + 7', True),
 ({'kind':'antideriv','expr':'x*exp(x) - exp(x)'}, 'x e^x + e^x', False),
 ({'kind':'antideriv','expr':'3*log(abs(x - 4)) - 2*log(abs(x - 2))'}, '3ln|x-4| - 2ln|x-2|', True),
 ({'kind':'antideriv','expr':'3*log(abs(x - 4)) - 2*log(abs(x - 2))'}, 'ln((x-4)^3/(x-2)^2)', True),
 ({'kind':'antideriv','expr':'x/2 - sin(2*x)/4'}, 'x/2 - sin(x)cos(x)/2', True),
 ({'kind':'antideriv','expr':'((tan(x))^(3))/3'}, 'tan^3(x)/3', True),
 ({'kind':'antideriv','expr':'atan(x/3 + (1/3))'}, 'arctan((x+1)/3)', True),
 ({'kind':'antideriv','expr':'-sqrt(((x)^(2)) + 9)/(9*x)'}, '-sqrt(x^2+9)/(9x)', True),
 ({'kind':'num','value':0.7853981,'tol':5e-4}, 'pi/4', True),
 ({'kind':'num','value':0.7853981,'tol':5e-4}, '0.7854', True),
 ({'kind':'num','value':0.7853981,'tol':5e-4}, '0.79', False),
 ({'kind':'numdiv','value':None}, 'diverges', True),
 ({'kind':'numdiv','value':None}, '2', False),
 ({'kind':'numdiv','value':0.5,'tol':5e-4}, '1/2', True),
 ({'kind':'numdiv','value':0.5,'tol':5e-4}, 'Diverges', False),
 ({'kind':'num','value':1.0986,'tol':5e-4}, 'ln(3)', True),
 ({'kind':'antideriv','expr':'x*atan(2*x) - log(1+4*x^2)/4'}, 'x arctan(2x) - (1/4)ln(1+4x^2)', True),
 ({'kind':'antideriv','expr':'(sin(x))^3/3 - (sin(x))^5/5'}, 'sin^3(x)/3 - sin^5(x)/5', True),
 ({'kind':'antideriv','expr':'(sin(x))^3/3 - (sin(x))^5/5'}, '(1/3)sin(x)^3 - (1/5)sin(x)^5', True),
 ({'kind':'antideriv','expr':'2*asin(x/2)'}, '2arcsin(x/2)', True),
 ({'kind':'antideriv','expr':'2*asin(x/2)'}, '2 sin^-1(x/2)', True),
 ({'kind':'antideriv','expr':'log(x + sqrt(x^2+4))'}, 'ln(x+sqrt(x^2+4))', True),
 ({'kind':'antideriv','expr':'-cos(x)'}, '-cos x', True),
]

INTERVAL_CASES=[({'kind':'interval','lo':-1,'hi':3,'lc':True,'rc':False},['[-1,3)','x in [-1, 3)','-1<=x<3','-1 ≤ x < 3'],['(-1,3)','[-1,3]','[-1,4)','junk']),
   ({'kind':'interval','lo':None,'hi':None,'lc':False,'rc':False},['(-inf, inf)','all reals','(-∞,∞)','R'],['[0,1]']),
   ({'kind':'interval','lo':2,'hi':2,'lc':True,'rc':True},['2','{2}','[2,2]','x=2'],['(1,3)']),
   ({'kind':'interval','lo':0.5,'hi':1.5,'lc':False,'rc':True},['(1/2, 3/2]'],['(0.5,1.5)']),
   ({'kind':'num','value':None,'inf':True},['infinity','∞','inf','oo'],['5']),
   ({'kind':'num','value':2,'inf':False},['2','4/2'],['infinity','3']),
   ({'kind':'numdiv','value':None},['diverges','DNE','dne','does not exist','D.N.E.'],['3']),
   ({'kind':'numdiv','value':2,'tol':5e-4},['2'],['DNE','does not exist'])]

JS = r"""async(t)=>{const c=await (await fetch('content/'+t+'.json')).json();let n=0,bad=[],tex=0,texbad=[];
 const seg=s=>{const out=[];if(!s)return out;const re=/\$\$([\s\S]+?)\$\$|\$([^$]+?)\$/g;let m;while((m=re.exec(s)))out.push(m[1]||m[2]);return out};
 const chk=(where,s)=>{for(const e of seg(s)){tex++;let node;try{node=MathJax.tex2svg(e,{display:false})}catch(err){texbad.push([where,e,String(err)]);continue}
   if(node.querySelector('[data-mml-node="merror"],[fill="red"]')){texbad.push([where,e,'merror/undefined'])}}};
 for(const [k,v] of Object.entries(c.skills)){
  const Ls=v.lesson;chk(k+':intro',Ls.intro);(Ls.sections||[]).forEach((s,i)=>chk(k+':sec'+i,s.body));(Ls.mistakes||[]).forEach(m=>chk(k+':mist',m));chk(k+':sum',Ls.summary);
  for(const p of [...v.examples,...v.problems]){chk(p.id+':q',p.q);chk(p.id+':sol',p.sol);if(p.ans&&p.ans.options)p.ans.options.forEach(o=>chk(p.id+':opt',o));if(p.ans&&p.ans.show)chk(p.id+':show','$'+p.ans.show+'$')}
  for(const p of v.problems){n++;const a=p.ans;
   if(a.kind==='antideriv'||a.kind==='expr'){const g1=grade(a,a.expr,null),g2=grade(a,a.expr+' + x^2',null);if(!g1.ok||g2.ok)bad.push([k,p.id,a.expr,JSON.stringify(g1),JSON.stringify(g2)])}
   else if(a.kind==='num'||(a.kind==='numdiv'&&a.value!=null)){if(a.inf){if(!grade(a,'infinity',null).ok||grade(a,'5',null).ok)bad.push([k,p.id,'inf'])}else{const g1=grade(a,String(a.value),null),g2=grade(a,String(a.value*1.05+0.01+(a.tol||0)*3),null);if(!g1.ok||g2.ok)bad.push([k,p.id,'num',a.value])}}
   else if(a.kind==='numdiv'){if(!grade(a,'diverges',null).ok||grade(a,'1',null).ok)bad.push([k,p.id,'div'])}
   else if(a.kind==='interval'){const txt=(a.lc?'[':'(')+(a.lo==null?'-inf':a.lo)+', '+(a.hi==null?'inf':a.hi)+(a.rc?']':')');const g1=grade(a,txt,null),g2=grade(a,'[-7.3, 9.1]',null);if(!g1.ok||g2.ok)bad.push([k,p.id,'interval',txt,JSON.stringify(g1)])}
   else if(a.kind==='choice'){if(!grade(a,'',a.correct).ok||grade(a,'',(a.correct+1)%a.options.length).ok)bad.push([k,p.id,'choice'])}
   else if(a.kind!=='self')bad.push([k,p.id,'unknown kind '+a.kind])}}
 return {n,bad,tex,texbad}}"""


def static_checks():
    ids = set()
    for t in IDX:
        d = json.load(open(os.path.join(ROOT, t + '.json')))
        assert d['topic'] == t
        for k, v in d['skills'].items():
            L = v['lesson']
            for f in ('intro', 'sections', 'mistakes', 'summary'):
                if not L.get(f):
                    FAIL.append('%s/%s lesson missing %s' % (t, k, f))
            if len(v['problems']) < 12:
                FAIL.append('%s/%s has only %d problems' % (t, k, len(v['problems'])))
            for tier in (1, 2):
                if not any(p['tier'] == tier for p in v['problems']):
                    FAIL.append('%s/%s has no tier-%d problems' % (t, k, tier))
            blob = json.dumps(v, ensure_ascii=False)
            if '\u2014' in blob:
                FAIL.append('%s/%s contains an em dash' % (t, k))
            for m in re.finditer(r'\[\[graph (.*?)\]\](?=\\n|"|$)', blob):
                try:
                    g = json.loads(json.loads('"' + m.group(1) + '"'))
                    assert len(g['x']) == 2 and len(g['y']) == 2
                except Exception as e:
                    FAIL.append('%s/%s bad graph: %s' % (t, k, e))
            for p in v['problems']:
                for f in ('tier', 'type', 'q', 'ans', 'sol', 'id'):
                    if f not in p or p[f] in ('', None):
                        FAIL.append('%s/%s problem missing %s' % (t, k, f))
                if p['id'] in ids:
                    FAIL.append('duplicate problem id %s' % p['id'])
                ids.add(p['id'])
            c = collections.Counter((p['tier'], p['type']) for p in v['problems'])
            small = [kk for kk, nn in c.items() if nn < 2]
            if len(small) > 3:
                print('  note: %s/%s has %d single-problem types (retries fall back to the same tier)' % (t, k, len(small)))


class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a):
        pass


async def browser_checks(port):
    base = 'http://127.0.0.1:%d/' % port
    async with async_playwright() as p:
        b = await p.chromium.launch(); pg = await b.new_page(); errs = []
        pg.on('pageerror', lambda e: errs.append(str(e)))
        await pg.goto(base + 'index.html')
        await pg.wait_for_function('!!(window.MathJax&&MathJax.tex2svg)', timeout=30000)
        await pg.evaluate('MathJax.startup.promise')
        bad = 0
        for a, inp, exp in CASES:
            r = await pg.evaluate('([a,s])=>grade(a,s,null)', [a, inp])
            if bool(r.get('ok')) != exp:
                bad += 1; FAIL.append('grader: %r with %r gave %r' % (a, inp, r))
        for a, good, wrong in INTERVAL_CASES:
            for g in good:
                if not (await pg.evaluate('([a,s])=>grade(a,s,null)', [a, g])).get('ok'):
                    FAIL.append('grader should accept %r for %r' % (g, a))
            for w in wrong:
                if (await pg.evaluate('([a,s])=>grade(a,s,null)', [a, w])).get('ok'):
                    FAIL.append('grader should reject %r for %r' % (w, a))
        print('grader cases checked')
        for t in TOPICS:
            r = await pg.evaluate(JS.replace("'content/'+t+'.json'", "t+'.json'"), t)
            print('%-28s problems=%4d grade-bad=%d  tex=%5d tex-bad=%d' % (t, r['n'], len(r['bad']), r['tex'], len(r['texbad'])))
            for x in r['bad'][:10]:
                FAIL.append('grade %s: %s' % (t, x))
            for x in r['texbad'][:10]:
                FAIL.append('tex %s: %s' % (t, x))
        for t in TOPICS:
            k = IDX[t][0]
            await pg.goto(base + 'index.html#/skill/%s/%s' % (t, k)); await pg.wait_for_timeout(700)
            txt = await pg.inner_text('#page')
            if "hasn't been written" in txt:
                FAIL.append('page %s/%s shows the not-written message' % (t, k))
        await pg.goto(base + 'index.html#/'); await pg.wait_for_timeout(500)
        for e in errs:
            FAIL.append('page error: ' + e)
        await b.close()


def main():
    static_checks()
    handler = functools.partial(Quiet, directory=ROOT)
    with socketserver.TCPServer(('127.0.0.1', 0), handler) as srv:
        port = srv.server_address[1]
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        asyncio.run(browser_checks(port))
        srv.shutdown()
    if FAIL:
        print('\nFAILED (%d):' % len(FAIL))
        for f in FAIL[:60]:
            print('  -', f)
        sys.exit(1)
    print('\nALL CHECKS PASSED')


if __name__ == '__main__':
    main()
