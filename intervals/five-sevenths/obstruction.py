"""Exact dual witness for a specified 4 by 5 relaxation. No claim of a graph."""
from pathlib import Path
from fractions import Fraction as F
from json import loads
import law
def require(t):
    if not t:raise ArithmeticError("constraint failed")
def parameters():
    a=F(3,8)
    N=1+a
    e=F(585,100000)
    b=2*a**4+(1-2*a)**4+(3*a-1)**4+(2-5*a)**4
    cut=1+b-2*e**2-F(8,3)*e**3
    return N,e,1+b,cut
def get():
    z=loads(Path(__file__).with_name("relaxation.json").read_text())
    require(len(z)==1053 and all(type(t) is int and t>0 for t in z))
    return z
def exercise():
    N,e,target,cut=parameters()
    p=1/N
    z=get()
    mass,sq,tests,oldK,markedK,edge,oldE,hit,base=law.build()
    def w(c):return sum(z[i]*t for i,t in c.items())
    total=w(mass)
    value=F(w(sq),total)*N**4
    dg=[w(a)+p*w(b)+p*p*w(c) for a,b,c in tests]
    require(min(dg[:2576])>0 and all(t==0 for t in dg[2576:]))
    require(all(w(a)==(p-e*p*p)*w(b) for a,b in zip(edge,oldE,strict=True)))
    caps=[p*p*w(a)-w(b) for a,b in zip(oldK,markedK,strict=True)]
    ratios=[N**4*F(w(a),w(b)) for a,b in zip(hit,base,strict=True)]
    require(value>target+F(3,100000) and min(ratios)>target+F(1,100000))
    require(min(caps)>=0 and ratios[0]!=value)
    print("PASS strict degree, transpose and edge identities",N,e,target,cut)
    print("score floor times 10^12",int(value*10**12),"rectangle ratio floor",int(min(ratios)*10**12))
    print("PASS all 536 unit caps and 13 target inequalities")
    print("empty pattern ratio floor",int(ratios[0]*10**12),"different from global score")
    print("gap to cut floor times 10^12",int((value-cut)*10**12))
if __name__=="__main__":exercise()
