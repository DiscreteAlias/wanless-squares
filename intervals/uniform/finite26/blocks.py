"""Direct trace and charge tests on finite residual blocks. Python 3.11+.
These examples test expansion (1) before the two diagonal repair costs and (2).
They neither certify initial crops nor search for maximizers.
"""
from fractions import Fraction as F
def tr(A):
    from collections import Counter
    counts=Counter(A)
    return sum(ma*mb*(a&b).bit_count()**2 for a,ma in counts.items() for b,mb in counts.items())
def need(test):
    if not test:raise ArithmeticError()
def cycle(n,k):
    word=(1<<k)-1
    return [((word<<j)|(word>>(n-j)))&((1<<n)-1) for j in range(n)]
def run(d,vb,hb,mode):
    R=vb+hb
    T=d-hb
    U=d-R
    v,r,h,t,u=[F(n,d) for n in (vb,R,hb,T,U)]
    x=(1<<R)-1
    full=(1<<T)-1
    A=[w|(full<<R) for w in cycle(R,hb)]+[x|(w<<R) for w in cycle(T,U)]
    def edit(i,k,old):
        need(((A[i]>>k)&1)==old)
        A[i]^=1<<k
    k=d*d//(4000 if mode==10 else 2000)
    if mode==0:
        for j in range(min(k,U)):
            edit(R,R+j,1)
    if mode==1:
        for j in range(min(k,R)):
            edit(j,R,1)
    if mode==2:
        for j in range(min(k,T)):
            edit(0,R+j,1)
    if mode==3:
        for j in range(min(k,R)):
            edit(j,j,1)
    if mode in (4,10):
        for j in range(min(k,R-hb)):
            edit(j,j+hb,0)
            edit(j,R,1)
            edit(R,j+hb,1)
    if mode==10:
        for j in range(k):edit(R+j,R+j,1)
    if mode==5:
        for j in range(min(k,R-hb)):
            edit(0,j+hb,0)
            edit(0,R+j,1)
            edit(R+j,j+hb,1)
    if mode==6:
        for j in range(min(k,R-hb,T-U)):
            edit(j,j+hb,0)
            edit(j,R+U+j,1)
            edit(R+j,j+hb,1)
            edit(R+j,R+U+j,0)
    if mode==7:
        for j in range(min(k,T-U,R)):
            edit(j,R+U+j,1)
            edit(R,j,1)
            edit(R,R+U+j,0)
    if mode==8:
        for j in range(min(k,T-U,R-hb)):
            edit(j,j+hb,0)
            edit(j,R,1)
            edit(R,j+hb,1)
            edit(R+U+j,R,0)
            edit(R+U+j,j,1)
    if mode==9:
        for j in range(min(k//2,R)):
            edit(j,j,1)
            edit(R+j,R+j,1)
    # In each orientation recompute all degrees from the binary matrix.
    def summary(lines):
        Z=[F((a&x).bit_count(),d) for a in lines[:R]]
        S=[t-F((a>>R).bit_count(),d) for a in lines[:R]]
        H=[r-F((a&x).bit_count(),d) for a in lines[R:]]
        phi=[1-F(a.bit_count(),d) for a in lines]
        need(min(phi)>=0 and max(Z)+max(H)<=r)
        return Z,S,H,phi
    fmt='0'+str(R+T)+'b'
    B=[int(''.join(col),2) for col in zip(*(format(a,fmt)[::-1] for a in A[::-1]))]
    rows,cols=map(summary,(A,B))
    need(max(rows[2])+max(cols[2])<=2*r-F('.52')+F(1,d))
    need(h==0 or max(rows[0])+max(cols[0])<=F('.52')+F(1,d))
    v0=sum(rows[0])/d
    L=v0-r*h
    e=sum(rows[3])/d
    M=e+max(0,L)
    need(M<=F('.002325') and e<=F('.00055'))
    Y=sum(rows[3][:R])/d
    X=sum(cols[3][:R])/d
    delta=L+X+Y-e
    c=r*(t-2*u)
    eps=int(delta<0)
    Ce=2*r*u-eps*u*u
    CR=c+eps*u*u
    CL=2*r*v-t*u+eps*u*u
    j=(r+t)/2-u
    c0=F('.155')-eps*F('.081')
    c1=F('.630')-eps*F('.081')
    def w(b):
        return max(min(c0+F('.857')*b,c1-F('.286')*(1-b)),
                   min(F('.857')*b,F('.476')*b+F('.120')))
    def lines(data):
        Z,S,H,phi=data
        qr=sum((a*a+s*s+t*(z*z-h*h))/2-u*z*s-u*s*max(0,s-u)/2 for z,s,a in zip(Z,S,phi))
        qt=sum((1+r)*a*a/2-(r-u)*a*b+j*b*b for a,b in zip(phi[R:],H))
        return (qr+qt)/d,sum(a*a for a in phi)/(2*d),sum(a*w(a) for a in phi)/d
    charges,squares,cap=[a+b for a,b in zip(lines(rows),lines(cols))]
    traces=F(tr(A)-tr([a&x for a in A[:R]])-tr([a>>R for a in A[R:]]),4*d**4)
    base=r*r*t*t/2+r*t*(h*h+u*u)+t*u*r*h
    error=6*M*M+3*M*v0
    need(traces-base+squares<=-Ce*e-CR*(X+Y)-CL*L+charges+error-u*u*(2*L+X+Y-eps*delta))
    need(charges<=CR*(X+Y)+CL*L-F('.105')*max(L,0)+cap+14*M*M+2*h*M)
    return int(L>0)-int(L<0),eps
if __name__=='__main__':
    tally={}
    for d,vb in [(130,90),(140,98),(260,180),(280,196),(700,490)]:
        for hb in (0,1):
            for mode in range(11):
                if mode in (3,9) and hb==0:continue
                group=run(d,vb,hb,mode)
                tally[group]=tally.get(group,0)+1
    print('By sign of L and indicator of negative delta',sorted(tally.items()))
    print('PASS',sum(tally.values()),'binary block examples')
