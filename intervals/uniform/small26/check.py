"""Uniform rational estimates for the small comparison, with assertions enabled."""
from fractions import Fraction as R
if not __debug__:raise RuntimeError("Enable assertions")
def r(s):return list(map(R,s.split()))
def g(x):return 2*x**4+3*(1-2*x)**4
lo,hi,Z,Ecut=r('3/7 4/9 .08 .33')
C=hi-g(hi)
assert C==R(2401,6561)<R('.366')<lo
assert 1-8*hi**3>0
assert 8*C<3+lo
assert (C-Ecut)/(2+lo-R('3.25')*Ecut)<Z
assert 8*lo**3-24*(1-2*lo)**3>2*(hi-Ecut)
assert 2*Z*(1+Z)==R('.1728')
spec=[g(lo)-2*Z*(1+Z)*s-(lo-s)**2 for s in [Ecut,R('.366')]]
assert min(spec)>R('.0015')
assert all(2*a+R(8,3)*a*a<b for a,b in zip(r('.02 .046 .005'),r('.042 .10 .011'),strict=True))
assert R('.02')+R('.024')<R('.046')
assert all(not lo<=R(i,d)<=hi for d in range(1,7) for i in range(d+1))
print('Maximum C and spectral margin lower bound',C,min(spec))
p,h,e,lam,v=r('.0012 .0021 .001 .68 .427')
assert h*(1-h)>2*e and h+R(1,7)<R('.25')
assert (1-h+lam)*p>2*e
assert lo-p>v and 1/(lo-p)-2<R('.34')
assert R('3.34')*R('.9')<3+R(1,27)
assert 2*R('.1')*R('1.1')==R('.22')
E=R('.018')*lo**2
assert v*(1-hi)-E>hi*hi
a=(v*v*(1-2*lo)*(3*v-1)-(5*lo**2+hi**2)*E)/(1-v)-(2*lo+p)*E
b=lo**2*(1-2*hi)*(3*lo-1)/(1-lo)
assert a>R('.00349') and b>R('.01')
print('Growth lower bounds, v below then at or above 3/7',a,b)
L=1-hi-hi**2
W,gamma,rho,floor,S,K=r('.787 1.324 .90 .23 .00488 4.88')
assert 1-v/2<W and 4*(2*W-L+R('3.5')*e)<K
assert lam*K>1 and S==K*e
assert S<R('.006') and p<R('.0021')
assert R('5.5')*S+e<1 and R('.13')*2-S>0 and 1/(1-2*S)<R('1.01')
assert 2*R('1.01')**2<R('2.1')
assert R('.10')*R('.20')/R('.80')<hi*(R('.8')-hi)/2
assert R('.8')/2<v
assert 1+floor<gamma and W*(1+lam)<gamma and floor+W<gamma
assert 1-lam<W and gamma<2*W and gamma-2*floor<rho
s=gamma-W
assert s==R('.537')
A=R('3.65')+2*W/s+1/rho
B=R('3.65')+2*W/s+R('2.1')*(gamma-2*floor)+R('2.02')+rho/(s*s)
print('Quadratic multipliers in moving and fixed cut cases',A,B)
assert max(A,B)<14
c=[R('.0034')-p*p/4-R('1.09')*p,1+L-gamma-R('1.09')*K*p-14*e,1-rho-14*(S+e)]
assert all(a>b for a,b in zip(c,r('.002 .013 .017'),strict=True))
print('Final lower coefficients p, e, I',*c)
print('PASS')
