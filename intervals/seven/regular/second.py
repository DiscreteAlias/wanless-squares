"""Second exact regular extension check, adapted from R21. Python 3.10+, standard library only.
Usage: python3 second.py [directory-with-draws.py]
Uses draws.py in the parent directory by default.
Reconstructs each polynomial from values at 11 nodes by finite differences.
"""
import json,sys
from pathlib import Path
from fractions import Fraction as Q
from math import comb,lcm
HERE=Path(__file__).resolve().parent
sys.path.insert(0,sys.argv[1] if len(sys.argv)>1 else str(HERE.parent))
from draws import project,events,ensure,size
SCALE=10**12
n=10
def combo(coefs,rows):
    d=lcm(*(v.denominator for v in coefs))
    a=[int(d*v) for v in coefs]
    return [sum(i*j for i,j in zip(a,col,strict=True)) for col in zip(*rows,strict=True)],d
def sample(data,projected,lo,hi,t):
    N=2+lo+(hi-lo)*t
    p=1/N
    b=2+2*(N-2)**4+3*(2*N-5)**4
    # Subtract row values, multiplying the entire slack by N^4.
    coeffs=[b*N**4*SCALE,-N**8*SCALE]
    rows=list(data[:2])
    for j,block in enumerate(projected):
        w=N**4*comb(6,j)*t**j*(1-t)**(6-j)
        coeffs.extend(w*r for r in (-1,-p,1-p,-p*p,p*(1-p),-(1-p)**2,
                                     -Q(489,500)*p*p,1,-p,1,b*p**4,-1))
        rows.extend(block)
    return combo(coeffs,rows)
def interp():
    # Newton finite differences on the equally spaced nodes 0,1/n,...,1.
    powers=[[Q(1)]]
    for j in range(n):
        x=powers[-1]
        powers.append([(-j*l+n*r)/(j+1) for l,r in zip(x+[0],[0]+x)])
    def row(vals):
        return [sum((-1)**(j-k)*comb(j,k)*v for j,v in enumerate(vals) if j>=k) for k in range(n+1)]
    def control(pos):
        # The control at position pos of t^i is binom(pos,i)/binom(n,i).
        mon=[Q(comb(pos,i),comb(n,i)) for i in range(n+1)]
        return row([sum(a*b for a,b in zip(pol,mon)) for pol in powers])
    q=Q(1,17)
    extra=row([sum(a*q**j for j,a in enumerate(t)) for t in powers])
    return [control(r) for r in range(n+1)],extra
def apply(weights,samples):
    return combo([a/d for a,(_,d) in zip(weights,samples,strict=True)],[cols for cols,_ in samples])
def same(a,b):return all(s*b[1]==t*a[1] for s,t in zip(a[0],b[0],strict=True))
def inspect(data,transforms,fn,x0,x1):
    vecs=json.loads((HERE/fn).read_text())
    ensure(type(vecs)==list and len(vecs)==7,'wrong degree')
    projected=[]
    for v in vecs:
        ensure(type(v)==list and len(v)==3338 and all(type(z)==int for z in v),'control data')
        projected.append(project(data,(v[:2576],v[2576:2701],v[2701:3237],v[3250:],v[3237:3250])))
    E=lambda q:sample(data,projected,x0,x1,q)
    values=[E(Q(j,n)) for j in range(n+1)]
    rows,extra=transforms
    ensure(same(apply(extra,values),E(Q(1,17))),'failed independent node')
    worst=None
    for pos,weights in enumerate(rows):
        vals,d=apply(weights,values)
        i=min(range(size),key=lambda k:Q(vals[k],data[0][k]))
        item=Q(vals[i],d*data[0][i]*SCALE),pos,i
        if worst is None or item<worst:worst=item
    print(fn,'minimum',str(worst[0]),'control, orbit',worst[1:],'floor times 10^12',worst[0]*SCALE//1,flush=True)
    ensure(worst[0]>Q('.001'),'insufficient gap')
    print('PASS',(n+1)*size,'regular coefficients and an additional node',flush=True)

    return worst[0]
if __name__=='__main__':
    data=events()
    tr=interp()
    cases=[(".428",".431")]
    floor=min(inspect(data,tr,'reg%d.json'%(1000*Q(a)),Q(a),Q(b)) for a,b in cases)
    ensure(size*(n+1)*len(cases)==11583,'coefficient count')
    print('PASS',size*(n+1)*len(cases),'positive coefficients, minimum scaled slack times 10^12 rounded down',floor*SCALE//1)
