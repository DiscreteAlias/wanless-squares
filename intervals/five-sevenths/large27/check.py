"""Exact scalar checks for Uniform pp. 8–15 and a conditional outer comparison.

The checks assume the indicated graph inequalities. They use no floating-point
comparisons. Printed decimals are for readability only.
"""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable Python assertions to run these checks")

def show(label,*numbers):
    print(label,*(f'{float(t):.9f}' for t in numbers))
def shifted(s,rho):
    if not s:
        return F(0)
    return max(0,s/2+F('.5')-rho)*(1-s)/s
def A(s,v):
    return s-v*max(0,s-v)/2
def check_original():
    vl,vh=F('.691'),F('.7')
    yl,yh=F(3,7),F('.4472')
    rl,rh=F('.419'),yh
    W,g=F('.791'),F('.9')
    eta=F('.00055')
    assert yl<=1/vh-1<=1/vl-1<=yh
    assert all(not yl<=F(a,b)<=yh for b in range(1,7) for a in range(b+1))
    assert F('.101')*eta*4/vl**4<F('.0011')
    assert 2*F('.022')*(1+F('.022'))<F('.05')
    assert F('.0091')*(1-F('.0091'))>2*F('.0045')
    assert F('.0091')+F(1,7)<F('.25') and yl-F('.0091')>rl
    # At z = r the expression increases with r. At z = 1 it is
    # convex in r, so the endpoint values on [rl,rh] suffice.
    for r in [rl,rh]:
        assert all(A(z,r)+W*(1-z)<=F('.89') for z in [F(0),r,F(1)])
        assert A(F('.89'),r)<=F('.8')
    assert W*F('1.11')<=g
    assert 2-yh-yh**2-g>=F('.452')
    assert 4+2*W/F('.1')<25
    assert 1/(g-W)+1/W<F('10.45')
    assert 4+1/(g-W)+W*F('10.45')<25
    for t in [F('.001'),F('.0045')]:
        assert t*(F('.452')-25*t)>F('.101')*eta/vl**4
    assert F('.427')*vl**2>2*F('.101')
    assert F('.024')**2>eta and eta/F('.015')<F('.037')
    assert F('.75')*vl*vl>F('.101')
    assert vl*(vl-F('.037'))>F('.45')
    assert vl*(2*vl-1)-2*vh*F('.039')-3*eta>F('.2')
    assert 2*vh*F('.039')<F('.055')
    assert F('.45')-F('.055')>=F('.101')>F('.055')
    W=F('.655')
    assert 1-vh-vh**2+F('.101')>=F('-.089')
    assert (1-vh*(1-vh))/2<F('.4')
    assert max(F('.8'),F('.4')+W,W*F('1.18'))<=F('1.055')
    assert 4*(F('1.055')+F('.089')+(F('3.5')+W/F('.4'))*eta)<F('4.6')
    assert F('4.6')*eta+(1-F('4.6')*F('.18'))*F('.001')+F('1e-9')<F('.00271')
    rho,g,xi,M=map(F,('.933','.899','.002','.78'))
    assert max(W*F('1.18'),W+xi,2*xi)<=g
    assert g-2*xi<=rho
    assert (1-rho)*(2-2*rho)/(2*rho-1)<vh*(2*rho-1-vh)/2
    assert all(A(z,vh)+W*(1-z)<=g for z in [F(0),vh,2*rho-1])
    assert (F('1.833')-g)**2 < 4*F('.505')*F('.433')
    assert A(F(1),vh)+xi<=g
    assert A(F('.82'),vh)+shifted(F('.82'),rho)<=M
    assert F('.82')<=g
    r=g-W
    assert 1/r+1/W<=F('5.7') and 1/(r*W)<=F('6.3')
    assert 1/(1-2*F('.00271'))<=F('1.01')
    assert 2*F('1.01')**2<=F('2.1')
    base=F('3.5')+F('.65')+F('.5')
    Jplus=base+W*(1/(g-M)+1/M)+1/rho
    Jzero=base+W*F('5.7')+F('2.1')*(g-2*xi)+2*F('1.01')+rho*F('6.3')
    assert max(Jzero,Jplus)<=19
    assert F('.18')-F('.001')**2/4-F('1.09')*F('.00271')>=F('.175')
    assert 1-F('.089')-g-19*eta>=F('.00155')
    assert 1-rho-19*(F('.00271')+eta)>=F('.00506')
    show('Uniform X: quadratic costs p>0, p=0',Jplus,Jzero)
def common(eta,W,vl,P,saving,rho,g,xi,K1,L,shift_cap):
    vh=F(5,7)
    tau,kappa=F('.20'),F('.14')
    delta=F('1e-9')
    h=F('.0041')
    assert h*(1-h)>2*eta
    assert h+F(1,7)<F('.25')
    assert P*(1-h+tau)>2*eta
    assert F('.7')-P>vl and W>=1-vl/2
    # Growth via a square with holes E <= .031 v^2.
    E=F('.031')*vh**2
    assert vl*(1-vh)-E>P+E/(1-vh)
    growth=(vl*(2*vl-1)-E)*(1-E/(1-vh))-(4*vh+P)*E-2*vh**2*E/(1-vh)
    assert growth>=kappa
    assert 1-vh-vh**2+saving>=L
    assert (1-vh*(1-vh))/2<F('.4')
    assert max(F('.8'),F('.4')+W,(1+tau)*W)<=F('.4')+W
    assert 4*(F('.4')+W-L+(F('3.5')+W/F('.4'))*eta)<K1
    assert 1-4*kappa<=tau*K1
    S=K1*eta+delta
    assert S<=F('.01')
    assert S<=F('.033') and P<=F('.033')
    assert F('5.5')*S<1 and F('.26')>S
    assert 1/(1-2*S)<=F('1.04')
    assert 2*F('1.04')**2<=F('2.17')
    assert rho>F('.5') and 2*rho-1>vh
    # max shift = rho - sqrt(2 rho - 1).
    assert (rho-shift_cap)**2<2*rho-1
    assert shift_cap<vh*(2*rho-1-vh)/2
    assert vh+W*(1-vh)+shift_cap<=g
    assert W>=1-vh/2
    assert A(F(1),vh)+xi<=g
    assert max((1+tau)*W,W+xi,2*xi)<=g and g-2*xi<=rho
    M=F('.78')
    assert A(1-tau,vh)+shifted(1-tau,rho)<=M
    assert W<=M and 1-tau<=g and g<=2*M
    Jplus=F('5.1')+W*(1/(g-M)+1/M)+1/rho
    assert Jplus<14
    assert 2*(F("1.10")+1/rho)<18 and F("1.60")+1/rho<7
    p_gain=kappa-P**2/4-F('1.10')*S
    show('Outer: growth lower, size bound, p margin, p>0 cost',growth,S,p_gain,Jplus)
    return S,p_gain
def simple():
    eta,W,vl,P,saving,rho,g,xi,K1,L,sc=map(F,(
        '.001','.651','.698','.0017','.17','.89','.910','.011','4.45','-.055','.0069'))
    S,margin=common(eta,W,vl,P,saving,rho,g,xi,K1,L,sc)
    assert margin>=F('.135') and S<F('.004451')
    r=g-W
    assert r+rho>=g and r<=rho
    assert 1/r+1/W<=F('5.4') and 1/(r*W)<=6
    Jzero=F('5.1')+W*F('5.4')+F('2.17')*rho+2*F('1.04')+rho*6
    assert Jzero<18
    me,mi=1+L-g-18*eta,1-rho-18*(S+eta)
    assert me>=F('.017') and mi>=F('.011')
    show('Simple: p=0 cost, e margin, I margin',Jzero,me,mi)
    # Alternative with the .44p preliminary gain replaced by p.
    Sc=eta/F('.20')+F('1e-9')
    assert F('.14')-P**2/4-F('1.1')*Sc>=F('.134')
    assert 1-rho-18*(Sc+eta)>=F('.0019')
def wider():
    eta,W,vl,P,saving,rho,g,xi,K1,L,sc=map(F,(
        '.0018','.652','.696','.0034','.145','.92','.905','.006','4.6','-.08','.0035'))
    S,margin=common(eta,W,vl,P,saving,rho,g,xi,K1,L,sc)
    assert margin>=F('.13')
    z,w=F('1.04'),F('2.17')
    assert g-xi<rho
    assert W+rho/(g-W)-z*W>0
    assert W+rho/(g-xi)-z*xi>0
    assert 1/(g-W)+1/W<F('5.5')
    for c in [0,g-xi-W,g-2*xi]:
        m=min(W,g-xi-c)
        r1,r2=g-m,m+c
        a=1/r1+1/r2
        E=F('4.6')+w*c+(W+z*c)*a+rho/(r1*r2)
        assert E<=14
        show('Wider: c, maximal e^2 coefficient',c,E)
    M=F('2.2')+2*w*rho+2*(W+z*rho)/rho+2*z+F('5.5')
    I=F('1.6')+w*rho+2*z+1/rho
    assert M<18 and I<7
    show('Wider: mixed, I^2 coefficients',M,I)
    for eta,saving in [('.001','.145'),('.0013','.15'),('.0018','.16')]:
        eta,saving=F(eta),F(saving)
        S=K1*eta+F('1e-9')
        me=2-F(5,7)-F(5,7)**2+saving-g-14*eta
        mi=1-rho-11*eta-7*S
        assert min(me,mi)>F('.001')
        show('Wider: eta, saving, e margin, I margin',eta,saving,me,mi)
if __name__=='__main__':
    check_original()
    simple()
    wider()
    print('All exact rational inequalities passed.')
