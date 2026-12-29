"""python3 -B challenge.py <path-to-seven-directory>"""
from copy import deepcopy
from pathlib import Path
from audit import check, coverage, events, ensure, F
import json
import sys

def prior(folder):
    for small in (False,True):
        lo,hi = ('3/7','3000007/7000000') if small else ('6999999/10000000','7/10')
        names = ['high','low','coarse','fine'] if small else ['high','low','res','sub','tiny']
        for name in names:
            path = folder/('terminal/witnesses' if not small else
                          'thirds/witnesses' if name in ('high','low') else 'smaller')
            weights = json.loads((path/(name+'.json')).read_text())
            yield dict(name=name,lo=lo,hi=hi,w=[weights],D=10**12)
    weights = json.loads((folder/'regular/reg428.json').read_text())
    yield dict(name='reg',lo='.428',hi='.431',w=weights,D=10**12)

def reject(label, test):
    try:
        test()
    except ValueError:
        print('Rejected',label)
    else:
        raise RuntimeError(label+' escaped the check')

if __name__=='__main__':
    folder = Path(sys.argv[1])
    data = events()
    cases = list(prior(folder))
    results = [check(data,c) for c in cases]
    ensure(sum(t[3] for t in results[:-1])==208494,'old controls')
    for large in (True,False):
        file = (folder/'nearby/audit.txt').read_text()
        import ast
        old = [ast.literal_eval(t[len('Floored scaled surplus x 10^12 '):])
               for t in file.splitlines() if t.startswith('Floored scaled surplus x 10^12 ')]
        new = sorted((key,floor) for key,l,_,_,floor in results[:-1] if (l>F(1,2))==large)
        ensure(old[0 if large else 1]==new, 'older minima')
    print('PASS nine previous variable-ratio minima and regular certificate')
    reject('partial coverage', lambda: coverage(results))
    for label,pos in [('negative degree',0), ('negative cap',10804), ('negative rectangle',-1)]:
        case = deepcopy(cases[0])
        case['w'][0][pos] = -1
        reject(label,lambda: check(data,case))
    reject('wrong divisor',lambda: check(data,dict(cases[1],D=10**18)))
    reject('unwarranted interval extension', lambda: check(data,dict(cases[3],lo='9/13')))
    case = deepcopy(cases[0])
    u = case['w'][0]
    u[:5402] = u[2701:5402]+u[:2701]
    reject('swapped high corners', lambda: check(data,case))
    print('PASS 7 negative tests')
