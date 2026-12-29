"""Bounds for the changes in the one-sided intervals."""
from fractions import Fraction as F
if not __debug__:raise RuntimeError('Enable assertions')
x,X=F('0.6999999'),F('.7')
y,Y=F(3,7),F(3,7)+F('1e-6')
assert y<=1/X-1 and 1/x-1<=Y
assert F(2,3)<x and F(2,5)<y and Y<F('.429')
for w in range(1,10):
    assert all(t/w <x or t/w>X for t in map(F,range(w)))
    if w<7:assert all(t/w <y or t/w>Y for t in map(F,range(w)))
g=2*y**4+3*(1-2*Y)**4
b=x**4*(1+g)
for low,high,score,upper in [(y,Y,g,F('.36')),(x,X,b,F('.45'))]:
    C=high-score+F('1e-9')
    assert C<upper and 8*C<3+low and C<low
    assert (C-F('.33'))/(2+low-F('3.25')*F('.33'))<F('.08')
    assert all(score-F('1e-9')-F('.1728')*e>(high-e)**2 for e in (F('.33'),upper))
    print('C upper bound',C,'strictly below',upper)
assert F('.00094')*F('1.1788')>F('.0011') and x-F('.00094')>F('.699')
eps=F('.0011')
assert F('.427')<y-eps and 1/(y-eps)-2<F('.34')
v,V=F('.427'),F('.429')
E=F('.018')*V**2
assert v*(1-Y)-E>Y*Y
growth=(v**2*(1-2*V)*(3*v-1)-6*V**2*E)/(1-v)-(2*V+eps)*E
assert growth>F('.0034')
L=1-Y-Y**2
assert 4*(2*F('.724')-L+F('.0035'))<F('4.27')
assert V*(F('.8')-V)/2>F('.025')
coef=1+L-F('1.35')-F('1.09')*F('4.27')*eps-F('.013')
assert coef>F('.019')
print('Growth and e coefficient lower bounds',growth,coef)
k=100000
assert (7*k+2)/(F(10)*k+3)>=x
print('PASS')
