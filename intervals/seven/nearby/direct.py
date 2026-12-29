"""Fixed integer witnesses on two adjacent intervals. Expand homogeneous forms directly."""
import sys,json
from math import comb,lcm
from fractions import Fraction as Q
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root))
import law
if not __debug__:raise ValueError('Run with assertions enabled')
D=10**12
one=(Q(1),Q(1))
def form(*args):
    assert len(args)<=8
    r=[Q(1)]
    for a,b in [*args]+[one]*(8-len(args)):
        r=[a*c+b*d for c,d in zip(r+[0],[0]+r)]
    return r
def points(ratio):
    for case,side,lo,hi,slope in [('high',2,'.02','.33','0'),('low',2,'0','.02','.042')]+(
            [('coarse',1,'.005','.046','.1'),('fine',1,'.001','.005','.011')] if ratio==3 else
            [('res',1,'.0007','.046','.1'),('sub',1,'.00055','.0007','.00145'),('tiny',1,'0','.00055','0')]):
        path=root/('terminal/witnesses' if ratio==7 else 'thirds/witnesses' if side==2 else 'smaller')
        ar=json.loads((path/(case+'.json')).read_text())
        assert type(ar)==list and len(ar)=={'high':12065,'low':6039}.get(case,5503) and all(type(v)==int for v in ar)
        for j,cap in enumerate([1,Q(7,8)] if case=='high' else [Q('.976')] if case=='low' else [1]):
            for i,e in enumerate([Q(lo),Q(hi)]):
                u=(i+2*j)*2701
                fixed=ar[u:u+2701]
                if case=='high':
                    v=10804+536*i
                    c=ar[v:v+536]
                    f=ar[11876+88*j:11876+88*(j+1)]
                    r=ar[-13:]
                    sub=Q(9,4)*(1-cap)*e
                else:
                    c=ar[5402:-101] or [0]*536
                    f=ar[-88:]
                    r=ar[-101:-88]
                    sub=e*Q(slope)
                assert min(fixed[:2576]+c+r)>=0
                yield case,side,e,cap,sub,(fixed,c,f,r)
def test(cols,ratio,z,case,side,e,cap,sub,R):
    # z is the variable ratio, N the side. b is the proposed bound.
    N=tuple(side+a for a in z)
    def bform(*args):
        q=Q('1.258') if case=='tiny' else side-sub
        val=[q*h for h in form(*args)]
        if case!='tiny':
            terms=[(2,z),(3,tuple(1-2*a for a in z))] if ratio==3 else [
                (1,z),(2,tuple(1-a for a in z)),(3,tuple(3*a-2 for a in z))]
            for k,v in terms:
                val=[t+k*h for t,h in zip(val,form(*args,v,v,v,v))]
        return val
    def p(n):return form(*([N]*n))
    # D m N^4 times orbit slack, less 10^-9 times m (D N^4 + R).
    eta=Q(1,10**9)
    def mult(c,r):return [c*t for t in r]
    def minus(a,b):return [i-j for i,j in zip(a,b)]
    M=[minus(mult(D,bform(N,N,N,N)),mult(eta,[D*t+R for t in p(4)])),
       mult(-D,p(8)),mult(-1,p(4)),mult(-1,p(3)),mult(-1,p(2)),mult(-cap,p(2)),p(4),
       p(4),minus(mult(e,p(2)),p(3)),mult(-1,p(4)),bform()]
    d=lcm(*(t.denominator for r in M for t in r))
    rows=[[int(d*t) for t in row] for row in zip(*M)]
    assert len(rows)==9 and len(cols)==1053
    # Divide the homogeneous coefficient by the binomial coefficient and orbit multiplicity.
    minimum=None
    for k,row in enumerate(rows):
        for col in cols:
            value=sum(a*b for a,b in zip(col,row,strict=True))
            assert value>0 and col[0]>0
            scaled=value*10**12//(comb(8,k)*d*col[0]*D)
            if minimum is None or minimum>scaled:minimum=scaled
    return minimum

def audit():
    data=law.build()
    for ratio,z,count in [(7,(Q('.6999999'),Q('.7')),12),(3,(Q(3,7),Q(3,7)+Q('.000001')),10)]:
        n=0
        low={}
        for case,side,e,cap,sub,V in points(ratio):
            cols=list(zip(*law.assemble(data,*V),strict=True))
            m=test(cols,ratio,z,case,side,e,cap,sub,max(V[-1]))
            low[case]=min(m,low.get(case,m))
            n+=9*len(cols)
        assert n==9*1053*count
        print('PASS',*z,n,'strict coefficients')
        print('Floored scaled surplus x 10^12',sorted(low.items()))
if __name__=='__main__':audit()
