"""Independent exact degree-six Bernstein tests for the mixed and ratio caps."""
from fractions import Fraction as F
from math import comb
if not __debug__: raise ValueError("Enable assertions")
v,C,s,rho=map(F,(".699",".37",".12",".86"))
knots=list(map(F,("0",".54",".70",".72","1")))+[1-s/C]
def check(a,b,n=6):
    def vals(t):
        y=1-t
        ratio=C/2 if C*y<=s else s/y-s*s/(2*C*y*y)
        r=1-v/2+F(".7")*ratio-F(".15")*v*v/(v+y)
        z=t-F(".35")*max(F(0),t-F(".70"))
        if t>F(".72"):z+=(1-t)*(t-F(".72"))/(2*t)
        # positive common denominator polynomial on each closed piece
        den=(v+y)*(y*y if b<=1-s/C else 1)*(t if a>=F(".72") else 1)
        g=F(".871") if b<=F(".54") else F(".916")
        return [den*d for d in [F(".713")-r,g-z-r*y,g-z-F(".01")]]
    def at(u):return vals(a+(b-a)*u)
    data=[at(F(i,n)) for i in range(n+1)]
    # Interpolate each polynomial from equally spaced nodes by forward differences.
    low=1
    for h,base in enumerate(zip(*data)):
        d=list(base)
        poly=[F(0)]*(n+1)
        P=[F(1)]
        for i in range(n+1):
            for j,w in enumerate(P):poly[j]+=w*d[0]
            P=[(n*u-i*w)/(i+1) for u,w in zip([0]+P,P+[0])]
            d=[y-x for x,y in zip(d,d[1:])]
        assert sum(w*F(1,13)**j for j,w in enumerate(poly))==at(F(1,13))[h]
        for i in range(n+1):
            c=sum(poly[j]*F(comb(i,j),comb(n,j)) for j in range(i+1))
            low=min(low,c)
    return low
parts=[]
for a,b in zip(sorted(knots),sorted(knots)[1:]):
    for j in range(20):
        u=a+(b-a)*j/20
        h=check(u,u+(b-a)/20)
        assert h>0
        parts.append(h)
print('Positive Bernstein controls',len(parts)*21,'minimum',min(parts))
for gamma in map(F,(".871",".916")):
    U=F(".68")
    sig=1/U+1/(gamma-U)
    prod=1/U/(gamma-U)
    c=gamma-F(".02")
    assert sig<7 and prod<8 and 2*max(1,c/rho)<=F("2.1")
    pos=F("3.65")+F(".713")*(1/(gamma-F(".80"))+1/F(".80"))+1/rho
    zero=F("3.65")+F(".713")*sig+F("2.1")*c+F("1.01")*F("2.1")+max(c,rho)*prod
    assert max(zero,pos)<21
    print("gamma",gamma,"quadratic bounds times 10^6, rounded up", -(-zero*10**6//1), -(-pos*10**6//1))
s0=F(".0034")
for _ in range(4):
    s0=(F(".126")*F(".00055")+F("1e-9"))/(F(".104")-21*s0)
assert 0<s0<F(".00084")
print("S after four rounds",s0)
h=2*(F(".916")-F(".871"))/F(".25")
u=min(F(".894")-F(".871"),1-rho-h*F(".30"))-(21+h*14)*F(".00084")
assert u>F(".001")
print("Final S coefficient",u)
print("PASS")
