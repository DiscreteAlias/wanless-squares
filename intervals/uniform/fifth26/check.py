"""Rational scalar checks for the 2/5 extension. Four matrix bounds are inputs."""
from fractions import Fraction as Q
if not __debug__:
    raise RuntimeError('Run without -O')
def qs(s):
    return [Q(x) for x in s.split()]
a,g,C,eps,z,emin=qs('2/5 34/625 .346 1e-9 .013 .33')
# d=5t. Child side 7t, degree 2t. Two complete blocks, then
# complement of three degree-t blocks on side 3t.
assert (2*2**4+(2**4-1+3)-2**4)*Q(1,5**4)==g
assert a-g+eps<C<a
f=lambda u:2*u*(1+u)
b=Q(1,8)
assert C/(3+a)<b<1-f(b)
assert 2*(1-b)-f(b)>Q('1.45')
N=2+a
assert 1-Q('3.25')*b>0 and N>Q('3.25')*C
assert (C-emin)/(N-Q('3.25')*emin)<z
margin=min(g-eps-f(z)*e-(a-e)**2 for e in (emin,C))
assert margin>0
print('Spectral margin >=',margin)
assert 2*(1+b)==Q('2.25')
assert f(b)*Q('.046')<Q('1.45')*Q('.05')
r=Q('.096')
assert 4*r+8*r*r<2*(1-b)
for e,slope in zip(qs('.02 .046 .005'),qs('.042 .1 .011')):
    assert 2*e+Q(8,3)*e*e<slope
assert Q('.02')+1-Q('.976')<Q('.046')<b
eta,tau,h,p,v,k=qs('.00155 .56 .0032 .002 .398 .010')
assert eta<Q('.005')
assert h*(1-h)>2*eta and p*(1-h+tau)>2*eta and a-p==v
assert h+Q(1,5)<Q(1,4) and v>Q(1,5)
assert Q('197/400')<1/a-2==Q('.5')<1/v-2<Q('.513')<Q('.67')
assert 2*a<1<3*v
gain=v*v*(1-2*a)*(3*v-1)/(1-v)
assert gain>k
print('Growth >=',gain)
W,L,C0,cap,tot,K,S=qs('.802 .44 2.5 .4 1.252 3.30 .005116')
assert 1-v/2<=W and 1-a-a*a==L
assert (1-v*(1-v))/2<cap
caps=lambda t:max(2*t,W+t,W*(1+tau))
assert caps(cap)<=tot
assert 4*(tot-L+(C0+W/cap)*eta)<K
assert K*tau>1 and K*eta+eps<S
assert S<Q('.033') and Q('5.5')*S<1 and Q('.13')*2>S and 1-2*S-Q(1,5)>Q('.5')
rho,gamma,xi,M,z0,J=qs('.87 1.30 .22 .802 1.02 15')
assert p<Q('.0021') and S<Q('.006')
assert 1/(1-2*S)<z0 and 2*z0*z0<Q('2.1')
assert 1/(2-(1+z0)*S)<Q('.54')
assert 3*p*z0/4<Q('.09') and (3*p*z0**2+z0**3*S)/4<Q('.015')
t=2*rho-1
assert t>a and (1-rho)*(1-t)/t<v*(t-a)/2
assert caps(xi)<gamma and 1+xi<gamma and 0<W<1
assert 1-tau<M and W<=M and M<gamma<2*M
c=gamma-2*xi
r=gamma-M
assert c<rho and 0<r<rho
base=Q('.65')+Q('.5')+C0
jp=base+W*(1/r+1/M)+1/rho
j0=base+2*W/r+Q('2.1')*c+2*z0+rho/r**2
assert max(jp,j0)<J
print('Quadratic costs (positive p, zero p)', jp,j0)
cost=Q('1.09')*p
coefs=[k-p*p/4, 1+L-gamma-cost-J*eta, 1-rho-cost-J*(S+eta)]
assert all(x>y for x,y in zip(coefs,qs('.009 .10 .025')))
print('PASS coefficients',*(str(x) for x in coefs))
