"""Additional scalar checks for the conditional interval [3/8,2/5]. No external inputs."""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError('Assertions must be active')

def f(x):
    return Q(str(x))
a,m,b=Q(3,8),f(.37525),Q(2,5)
v=Q(7,19)
eta=f(.00585)
tol=Q(1,10**9)
def g(x):
    return 2*x**4+(1-2*x)**4+(3*x-1)**4+(2-5*x)**4
def euclid(n,d):
    total=0
    while d:
        total+=d**4
        n,d=(n-d,d) if n>=2*d else (d,n-d)
    return total
def W(x):
    return 1-x/2
def gap(x,tau):
    return 2-x-x*x-(1+tau)*W(x)
assert 8*a**3-8*(1-2*a)**3-20*(2-5*a)**3>0
assert 8*b**3+12*(3*b-1)**3<1
C=f(.346)
assert b-g(b)+tol<C and 8*C<3+a
assert (C-f(.33))/(2+a-f(3.25)*f(.33))<f(.013)
assert g(a)-tol-2*f(.013)*f(1.013)*C>(b-f(.33))**2
h=f(.012)
assert h*(1-h)>2*eta and h+Q(1,5)<Q(1,4)
assert 1/v-2==Q(5,7) and 1/b-2==Q(1,2)
assert v*v*(1-2*b)*(3*v-1)/(1-v)>f(.0045)
print('PASS spectral exclusion, movement distance, child range, growth')

S,p,z,rho,Amax,q=map(f,(.02341,.0068,1.05,.80,.885,.61))
assert 4*eta+tol<S and S<f(.033)
assert 1/(1-2*S)<z and 1/(2-(1+z)*S)<f(.54)
assert 4*z<2*f(2.54)
assert 1+(3*z*p+3*z*z*S)/4<f(1.09)
assert f(.635)+z**3*S/4<f(.65)
assert z*z*S+1-f(.55)*(1+1/z)<0 and 2*f(.55)**2<q
assert (1-v*(1-b))/2<f(.4)
assert rho-v*(f(.6)-b)/2>0
assert (rho-v*(f(.6)-b)/2)**2<f(.60)
assert 1-a*(1-a)/2<Amax and W(b)>f(.75)*Amax
assert f(2.5)+W(v)/f(.4)<f(4.54)
assert f(.0045)-p*p/4>f(.0044)
assert 1-rho-9*eta-4*S-f(1.09)*p>f(.04)
print('PASS grouping and enlarged diagonal allowances, caps')

for l,h,tau,ph,gl,gh,ch,ce in [
    (a,m,f(.785),Q(1,152),f(1.45),f(1.451),f(.32),f(5.61)),
    (m,b,f(.73),p,f(1.384),f(1.406),f(.386),f(6.1))]:
    assert ph*(1+tau-ph)>2*eta and l-ph>=v
    gmin=gap(h,tau)
    assert 4*(1-gmin+f(4.54)*eta)<4
    assert 4*tau>1 and 1-tau<W(b)
    assert (1+tau)*W(b)>max(f(.8),W(v)+f(.4),1)
    # Positive p. Raising two exterior caps to sum gamma gives
    # W*(1/(gamma-W)+1/W) = 1+1/tau.
    ep=f(.65)+1/rho+f(2.5)+1+1/tau-f(1.5)
    assert ep<ce and tau*ep>f(1.09)
    assert 2*(f(.65)+1/rho)<9 and f(1.15)+1/rho<4
    # Zero p. Gamma is between gl and gh, and c is between zero and ch.
    assert gl<=(1+tau)*W(h)<=(1+tau)*W(l)<=gh
    assert gh-Amax<W(b) and gl>Amax
    assert 2*Amax-gl<=ch<=rho and gh<2*Amax
    assert W(a)>z*(gl-Amax)
    def coef(c):
        return f(1.65)+q*c+((W(a)+z*c)*(gh+c)+rho)/(Amax*(gl-Amax+c))
    assert max(coef(0),coef(ch))<ce
    R=(1+1/tau)/W(b)
    assert f(1.3)+2*W(a)/rho+2*q*ch+z*ch*(R+2/rho)+R<9
    assert f(1.15)+q*ch+2*z*ch/rho+1/rho<4
    assert gmin-ce*eta>f(.001)
    print('PASS',l,h,'cutoff',ph*(1+tau-ph)/2,'e coefficient',gmin-ce*eta)

# Within the fixed penalty and distance proof, even a zero quadratic cost
# leaves an upper limit at a=3/8. This is not a bound on other proofs.
ceiling=(a-v)*((2-a-a*a)/W(a)-(a-v))/2
print('Idealized ceiling',ceiling,float(ceiling))
count=0
for d in range(1,401):
    for r in range((3*d+7)//8,2*d//5+1):
        assert euclid(d,r)>=g(Q(r,d))*d**4
        count+=1
print('PASS construction lower bounds',count,'grid points')
