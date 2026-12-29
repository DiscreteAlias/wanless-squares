"""Adversarial checks on the new integer arrays. No input file is changed."""
from pathlib import Path
from copy import deepcopy
import audit, verify, json
from contextlib import redirect_stdout
from io import StringIO
if not __debug__:raise RuntimeError('Use Python without -O')
def reject(label,call,exc):
    try:
        with redirect_stdout(StringIO()):
            call()
    except exc:
        return
    raise RuntimeError('Accepted invalid case '+label)
if __name__=='__main__':
    c=json.loads(Path('cases.json').read_text())
    large=next(x for x in c if x['name']=='high' and x['lo']=='9/13')
    small=next(x for x in c if x['name']=='fine' and x['lo']=='4/9')
    dense=next(x for x in c if x['name']=='dense')
    a=verify.law.build()
    b=audit.events()
    def both(tag,t):
        reject(tag,lambda:verify.test(a,t),AssertionError)
        reject(tag,lambda:audit.check(b,t),ValueError)
        print('Both rejected',tag,flush=True)
    for src,location,tag in [(large,0,'negative degree'),(dense,2701,'negative kernel'),(small,-101,'negative rectangle')]:
        t=deepcopy(src)
        t['w'][3][location]=-1
        both(tag,t)
    both('nonpositive divisor',dict(large,D=0))
    both('destroyed scaling',dict(small,D=10**30))
    both('missing inequalities',dict(dense,w=[[0]*len(dense['w'][0])]*7))
    t=deepcopy(large)
    for row in t['w']:
        row[:5402]=row[2701:5402]+row[:2701]
    both('permuted deficit corners',t)
    reject('removed interior interval',lambda:audit.coverage([
        (x['name'],audit.F(x['lo']),audit.F(x['hi']),0,0) for x in c if x!=small]),ValueError)
    print('Coverage check rejected an interior gap')
    print('PASS')
