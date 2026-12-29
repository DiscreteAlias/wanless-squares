"""Scalar tests for the extension at 3/7. For its regular comparison also use smaller/arithmetic.py."""
from fractions import Fraction as R
if not __debug__: raise ValueError('Use assertions')
x,G=R(3,7),R(165,2401)
C=x-G
assert C<R('.36') and 8*C<3+x
assert (C-R('.33'))/(2+x-R('3.25')*R('.33'))<R('.08')
assert all(G-R('.1728')*t>(x-t)**2 for t in map(R,('.33','.36')))
assert 2*R('.005')+R(8,3)*R('.005')**2<R('.011')
e,p,h,W,v,S=map(R,('.001','.0011','.0021','.724','.427','.00427'))
assert h*(1-h)>2*e and (1-h+R('.85'))*p>2*e and h+R(1,7)<R('.25')
assert x-p>v and 1/(x-p)-2<R('.34')
L=1-x-x*x
assert 1-v/2-v*v/(2*(v+1))<W
assert 4*(2*W-L+R('3.5')*e)<R('4.27')
assert R('.85')*R('4.27')>1 and 1/(1-2*S)<R('1.01')
assert x*(R('.8')-x)/2>R('.025')
assert W*R('1.85')<R('1.35')
a=R('.626')
assert 2/a<R('3.20') and R('.90')/a**2<R('2.30')
assert R('3.65')+W*R('3.20')+R('2.1')*R('.89')+R('2.02')+R('2.30')<13
assert R('3.65')+2*W/a+1/R('.90')<13
coefs=[R('.0034')-p*p/4-R('1.09')*p,1+L-R('1.35')-R('1.09')*R('4.27')*p-13*e,R('.10')-13*(S+e)]
assert all(t>u for t,u in zip(coefs,map(R,('.002','.019','.03'))))
print('Coefficients of p, e and I',*(str(t) for t in coefs))
print('PASS')
