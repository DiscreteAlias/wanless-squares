"""Exact scalar checks for each phase of the eight-elevenths comparison."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def qs(s):
    return map(Q, s.split())


a, g, eps = Q(8,11), Q(4276,14641), Q('1e-9')
assert a**4*Q(1069,1024)==g
assert (2+g)*11**4==33558 and (33558-30*11*21)/4==6657
C, z, cut = qs('.436 .12 .26')
assert a-g+eps<C and C/(3+a)<z<Q(1,8)
assert 1-2*z*(1+z)>C/(3+a) and 2+2*z<Q('2.25')
assert 2+a>(3+2*z)*C and 2+a>Q('3.25')*C
assert (C-cut)/(2+a-Q('3.25')*cut)<Q('.1')
for e in (cut,C):
    assert g-eps-Q('.22')*e>(a-e)**2
for e,b in [('.02','.042'),('.002','.0041'),('.006','.0122'),('.046','.1')]:
    assert 2*Q(e)+8*Q(e)**2/3 < Q(b)
assert Q('.02')+Q('.024')<Q('.046')<Q('.06')
eta,tau,h,p,v = qs('.0015 .20 .0031 .00251 .7247')
assert h*(1-h)>2*eta and h+Q(1,11)<Q(1,4)
assert p*(1+tau-h)>2*eta and a-p>v
y0,y = qs('.375 .38')
assert 1/a-1==y0 and 1/v-1<y
print("PASS localization, singular cap and outer moves")

b = g-Q('.4')*a-Q('.8')*eta
assert b<0
assert 1+(g-Q('.8')*eta)/a**4 > Q(2093,1024)-Q('.0044')
assert 4*b*(1+y)**3+Q('1.2')*(1+y0)**2>Q('1.5')
E = Q('.037')*a*a
assert v*(1-a)-E>Q('.178')>Q('.075')>p+E/(1-a)
gain = (v*(2*v-1)-E)*(1-E/(1-a))-(4*a+p)*E-2*a*a*E/(1-a)
assert gain>Q('.151')>Q('.10')
print("PASS lower envelope and integral growth")

price, r, s, radius, heavy, lam = qs('.20 .302 .073 .081 .15 .039')
assert 3*v*v/4>price and eta<lam**2 and eta/Q('.01')==heavy
assert v*(v-heavy)>Q('.40')
assert radius*(1-radius)>Q('.074') and radius+lam/v<Q('.25')
assert s*(Q('1.1')-s)>Q('.074') and y0-s==r
W, W0 = qs('.849 .8125')
assert 1-r/2==W and 1-y0/2==W0
assert 1-r*(1-r)/2<Q('.90') and y<Q('.45')
assert Q('.90')-r*(Q('.90')-r)/2<W
assert Q('1.10')*W<Q('1.04') and Q('1.10')*W0<Q('.90')
assert Q('.55')<2*r
for gamma, cost, rate in [('1.04','9.6','.435'),('.90','22','.5756')]:
    G = Q(gamma)
    assert 5+W/(G-W)<Q(cost)
    assert 5+1/G+W0/(G-W0)<Q(cost)
    assert 2-y-y*y-G>=Q(rate)
assert Q('1.04')<2*W and Q('.90')+2*s*y<2*W
small = Q('.00275')
for t in [small,Q('.037')]:
    assert (Q('.435')-Q('9.6')*t)*t>price*eta/v**4
assert Q('.5756')-22*small>Q('.515')
print("PASS restricted loads and both child estimates")

L = Q('.028')
assert Q('.515')*v*v>price and 2*L*L>eta
assert 2*Q('.90')-(2-y-y*y)+6*small+2*(1+W)*L/v<Q('.485')
for x in (0,Q(10,9),2):
    assert v*v*max(Q('.515'),Q('.90')*x-Q('.485'))>price*x+Q('.041')*(2-x)
assert 2*a*a*small+2*eta<Q('.006')
for cap, loss in [(L,Q('.041')),(lam,Q('.057'))]:
    assert v*(2*v-1)-2*a*cap-Q('.006')>price
    assert 2*a*cap<loss and Q('.40')-loss>price
print("PASS marked and within-block savings")

W, M, P, S = qs('.638 .401 1.04 .00664')
assert 1-a-a*a+price>=Q('-.057') and 1-v/2<=W
assert v>Q('.5') and (1-a*(1-a))/2 < M
assert max(2*M,M+W,(1+tau)*W)<P
assert 4*(P+Q('.057')+(Q('3.5')+W/M)*eta)<Q('4.42')
assert Q('4.42')*tau>Q('.6') and Q('4.42')*eta+eps<S
assert max(p,S)<Q('.033') and Q('5.5')*S<1 and Q('.13')*2>S
assert 1/(1-2*S)<Q('1.04') and 2*Q('1.04')**2<Q('2.17')
gamma,rho,xi,shift,bound = qs('.912 .895 .009 .0062 .78')
assert gamma-2*xi==Q('.894')<rho
assert max(2*xi,W+xi,(1+tau)*W)<gamma
assert (rho-shift)**2 < 2*rho-1 and shift<v*(2*rho-1-a)/2
assert W>=1-a/2 and a+W*(1-a)+shift<gamma
assert 1-a*(1-a)/2+xi<gamma
z = 1-tau
assert z-a*(z-a)/2+(z/2+Q('.5')-rho)*(1-z)/z<bound
assert W<bound and gamma<2*bound
assert W*(1/(gamma-bound)+1/bound)+1/rho<Q('9.16')
u = gamma-W
assert u==Q('.274') and u+rho>gamma and u<W
assert W*(1/u+1/W)<Q('3.34')
assert Q('2.17')*rho+2*Q('1.04')+rho/(u*W)<Q('9.16')
assert Q('.10')-p*p/4-Q('1.10')*S>Q('.092')
assert 1-Q('.057')-gamma==Q('.031') and 1-rho==Q('.105')
print("PASS charge transfer, both offsets and grouping")


def margin(e,s):
    i = s-e
    return (Q('.031')*e+Q('.105')*i-Q('10.26')*s*s-Q('3.34')*e*s
            -i*i/2-Q('3.5')*e*e-Q('.005')*s)


for e,s in [(Q(0),Q(0)),(Q(0),S),(eta,eta),(eta,S)]:
    assert margin(e,s)>=0
    print("PASS parent margin",e,s,margin(e,s))
assert margin(eta,eta)==Q(21,40000000)
