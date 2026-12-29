"""Exact numerical bounds for the small interval and the marked child estimate.
Python 3.10+, standard library only. The comparison certificates are separate.
"""
from fractions import Fraction as Q
from functools import cache
if not __debug__:
    raise RuntimeError("Please enable assertions")

def f(x):
    return Q(str(x))
def g(x,k=2):
    return 2*x**4+k*(1-2*x)**4
def slope(u):
    return 2*u*(1+u)
def prefix(e):
    return 2*e+8*e**2/3
tol=Q(1,10**9)
a,b,c,d=Q(2,5),Q(3,7),Q(4,9),Q(197,400)

# Prefix estimates. The high-deficit spectral comparison uses concavity in e.
assert 2*(1-Q(1,8))-slope(Q(1,8))>f(1.45)
assert slope(Q(1,8))*f(.046)-f(1.45)*f(.05)<0
assert 4*f(.096)+8*f(.096)**2 < f(1.75)
for e,k in ((.02,.042),(.046,.10),(.005,.011)):
    assert prefix(f(e))<f(k)
def head(lo,hi,C,cut,k):
    C,cut=f(C),f(cut)
    assert 8*hi**3<1 and hi-g(hi,k)+tol<C<lo
    assert 8*C<3+lo and 4*C<2+lo
    assert (C-f(.33))/(2+lo-f(3.25)*f(.33))<cut
    if k==3:
        assert 8*lo**3-24*(1-2*lo)**3 > 2*(hi-f(.33))
        for e in (f(.33),C):
            assert g(lo,k)-tol-slope(cut)*e>(lo-e)**2
    else:
        assert 8*lo**3-16*(1-2*lo)**3>0
        assert g(lo,k)-tol-slope(cut)*C>(hi-f(.33))**2
head(b,c,.366,.08,3)
head(b,d,.375,.08,3)
head(a,a,.346,.013,2)
head(a,b,.361,.024,2)
assert g(a)==Q(34,625) and g(a,3)==Q(35,625)
print('PASS prefix, spectral cutoff, corrected benchmark')

def movement(eta,tau,h,p,lo,v,dmin):
    eta,tau,h,p,v=map(f,(eta,tau,h,p,v))
    assert h*(1-h)>2*eta and h+Q(1,dmin)<Q(1,4)
    assert (1-h+tau)*p>2*eta and lo-p>=v
movement(.001,.68,.0021,.0012,b,.427,7)
movement(.001,.32,.0021,.0016,c,.442,7)
movement(.00155,.56,.0032,.002,a,.398,5)
movement(.0026,.56,.0053,.0034,a,.396,5)
assert 1/(b-f(.0012))-2 < f(.34)
assert 1/f(.396)-2 < f(.67)
def growth(lo,hi,p,a,rate):
    lo,hi,p,rate=map(f,(lo,hi,p,rate))
    h=lambda v:(1-2*v)*(3*v-1)
    E=rate*hi**2
    if rate:
        assert lo*(1-a)-E>a*a
    return lo**2*((min(h(lo),h(hi))-rate*(5*hi**2+a**2))/(1-lo)-(2*hi+p)*rate)
assert growth(.427,b,.0012,c,.018)>f(.0034)
assert growth(b,c,.0012,c,0)>f(.0034)
assert growth(.442,d,.0016,d,0)>f(.0016)
assert growth(.398,a,.002,a,0)>f(.010)
pivot=Q(7,17)
assert growth(.396,pivot,.0034,b,0)>f(.007)
assert growth(pivot,b,.0034,b,.020)>f(.0024)
# Chord upper-bounds 2e²(1+e) on the closed interval.
assert 8*b**3<1 and b-2*b**4-(1-2*b)**4<f(.361)
assert f(.361)/(3+Q(1,3))<f(.11)
for u in (f(.02),f(.11)):
    assert slope(u)*u==f(.2894)*u-f(.004972)
print('PASS lattice movement, two growth branches, bridge chord')

def diagonal(p,Smax,z):
    p,Smax,z=map(f,(p,Smax,z))
    assert 1/(1-2*Smax)<z and 2*z*z<f(2.1)
    assert 1/(2-(1+z)*Smax)<f(.54)
    assert 4*z<2*f(2.54)
    assert 1+(3*z*p+3*z*z*Smax)/4<f(1.09)
    assert f(.635)+z**3*Smax/4<f(.65)

def assemble(lo,hi,eta,tau,p,v,W,K,Sun,z,gam,rho,xi,J,kap,costs,tight):
    eta,tau,p,v,W,K,Sun,z,gam,rho,xi,J,kap=map(f,(eta,tau,p,v,W,K,Sun,z,gam,rho,xi,J,kap))
    L=1-hi-hi**2
    assert 1-v/2<=W
    if tight:
        assert (1-v*(1-hi))/2<=f(.4)
        ext=max(f(.8),f(.4)+W,W*(1+tau))
        assert 4*(ext-L+(f(2.5)+W/f(.4))*eta)<K
    else:
        assert 4*(2*W-L+f(3.5)*eta)<K
    assert K*tau>=1 and K*eta+tol<=Sun
    assert f(5.5)*Sun<1 and f(.26)>Sun
    diagonal(p,Sun,z)
    assert max(1+xi,W*(1+tau),W+xi,2*xi)<=gam
    assert 1-tau<=W and W<=gam<=2*W
    # A* shift is at most rho-sqrt(2rho-1).
    h=2*rho-1
    assert h>hi and (rho-v*(h-hi)/2)**2<h
    den=min(rho,gam-W)
    cap=gam-2*xi
    assert 0<den and cap<=rho
    assert f(3.65)+2*W/den+f(2.1)*cap+2*z+rho/den**2 < J
    assert f(3.65)+W*(1/(gam-W)+1/W)+1/rho < J
    if not tight and hi==c:
        cp=kap-p*p/4-f(1.09)*(p+tol)
        ce=1+L-gam-f(1.09)*K*p-J*eta
        ci=1-rho-J*(Sun+eta)
    else:
        cp=kap-p*p/4
        ce=1+L-gam-f(1.09)*p-J*eta
        ci=1-rho-f(1.09)*p-J*(Sun+eta)
    assert all(x>=f(y) for x,y in zip((cp,ce,ci),costs))
    print('PASS assembly',lo,hi,'eta',eta,'lower endpoints',*(int(10**7*x)/10**7 for x in (cp,ce,ci)))
assemble(b,c,.001,.68,.0012,.427,.787,4.88,.004881,1.01,1.324,.90,.23,14,.0034,(.002,.013,.017),False)
assemble(c,d,.001,.32,.0016,.442,.78,5.26,.005261,1.02,1.205,.875,.18,17,.0016,(.0015,.013,.013),False)
assemble(a,a,.00155,.56,.002,.398,.802,3.30,.005116,1.02,1.30,.87,.22,15,.010,(.009,.10,.025),True)
assemble(a,b,.0026,.56,.0034,.396,.802,3.52,.00916,1.02,1.28,.80,.24,15,.0024,(.002,.03,.015),True)

# Near-optimal regular child on the original grid.
v,V,Y,eta=f(.698),Q(5,7),f(.433),f(.001)
assert 1/V-1==a and 1/v-1<Y
assert f(.17)*eta/v**4<f(.000725)
C=f(1.3795)
assert 2-Y-Y**2>C
for u,t,h,r,W,gamma,J,out in [(.031,.031,.067,.333,.84,1,10.25,.0022),(.031,.0022,.035,.365,.82,.908,14.4,.0017)]:
    u,t,h,r,W,gamma,J,out=map(f,(u,t,h,r,W,gamma,J,out))
    assert h*(1-h)>u+t and a-h>=r and h+Q(1,5)<f(.30)
    assert 1-r/2<=W and W<gamma<2*W
    assert W*(1+f(.1))<=gamma and f(.90)<=gamma
    assert f(.90)-r*(f(.90)-Y)/2<=W
    assert W+(1-W)*Y<gamma and 1-r*(1-Y)/2<gamma
    w=f(.8)
    assert 5+W/(gamma-W)<=J and 5+w/(gamma-w)+1/gamma<=J
    assert min((C-gamma-J*x)*x for x in (out,t))>f(.000725)
t=f(.0017)
assert (C-f(.908)-f(14.4)*t)*v**2/2>f(.108)
assert t*V/f(.009)<f(.14)
assert (C-4*t-f(.28)*f(1.82))*v**2/2>f(.2)
assert f(.010)/v<f(.015)
assert (C-f(.03)*f(1.82)-6*t)*v**2/2>f(.320)
assert f(.320)-V**2>-f(.191)
assert f(.30)*f(.320)+f(.70)*f(.108)>f(.17)
assert f(.30)*(-f(.191))+f(.70)*f(.108)>f(.015)
assert 2*V*f(.010)<f(.015) and 2*V*f(.032)<f(.046)
assert f(.17)/f(.108)<f(1.58)
assert v*(2*v-1)-2*V*f(.032)-4*eta>f(.22)
assert v*(v-eta/f(.005))>f(.34)
print('PASS marked edges, load bounds, two-stage cut')

s=f(.387)
assert f(.013)*2*s*(12*s**2-6*s+1)>Y**4/8+f(.035)**3
E=f(.013)*V**2
assert v*(1-V)-E>f(.002)+E/(1-V)
assert (v*(2*v-1)-E)*(1-E/(1-V))-(4*V+f(.002))*E-2*V*V*E/(1-V)>f(.2208)
print('PASS alternate optimal-child spectral estimate')

# Construction-score identities. These checks do not calculate an unrestricted maximum.
@cache
def score(n,d):
    if d==0:
        return 0
    if n>=2*d:
        return d**4+score(n-d,d)
    return d**4-(n-d)**4+score(n,n-d)
cases=0
for degree in range(1,401):
    for rem in range((2*degree+4)//5,(197*degree)//400+1):
        if rem*7<=3*degree:
            assert score(degree,rem)>=2*rem**4+2*(degree-2*rem)**4+(5*rem-2*degree)**4
        if rem*7>=3*degree:
            assert score(degree,rem)>=2*rem**4+3*(degree-2*rem)**4
        for q in (2,3,11):
            assert score(q*degree+rem,degree)==q*degree**4-rem**4+score(degree+rem,rem)
            cases+=1
    for q in (2,3,11):
        assert score((5*q+2)*degree,5*degree)==(625*q+34)*degree**4
        assert score((7*q+5)*degree,7*degree)==(2401*q+659)*degree**4
    for rem in range((9*degree+12)//13,7*degree//10+1):
        s=degree-rem
        t=3*rem-2*degree
        u=7*degree-10*rem
        assert 4*t+u==2*rem-degree and 0<=u<=t and degree<=13*t and 10*t<=degree
        assert score(2*degree+rem,degree)==2*degree**4+rem**4+2*s**4-t**4+score(2*rem-degree,t)
print('PASS construction scores',cases,'small interval grid cases and both endpoint families')
