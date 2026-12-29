"""Exact scalar verification. Python 3.10 or later. Decimal strings denote rationals."""
from fractions import Fraction as Q
if not __debug__:raise RuntimeError('Enable assertions')
def nums(s):return tuple(map(Q,s.split()))
p,e,x,v,S,z=nums('.001 .00055 .7 .699 .00084 1.01')
F,W,U,r,T,h=nums('1.18 .713 .68 .86 .12 .18')
def P(t):return 2*t*t+8*t**3/3
C=Q('.4434')+Q('1e-9')
assert 8*C<3+x and (C-Q('.33'))/(2+x-Q('3.25')*Q('.33'))<Q('.08')
for t in nums('.33 .45'):assert Q('.256599')-Q('.1728')*t>(x-t)**2
for a,b in zip(nums('.02 .046 .0007'),nums('.042 .1 .00145')):assert P(a)<a*b
assert P(e)<Q('.000001')
assert Q('.0012')*(1-Q('.0012'))>2*e and (1-Q('.0012')+h)*p>2*e
assert 1/x-1>=Q(3,7)>Q('.428') and 1/v-1<Q('.431')
E=Q('.022')*x*x
assert v*(1-x)-E>p+E/(1-x)
gain=(v*(2*v-1)-E)*(1-E/(1-x))-(4*x+p)*E-2*x*x*E/(1-x)
print('Growth per p in quarter units >',int(gain*100000)/100000)
assert gain>Q('.18')
assert (2*x-1)**2/(2*x-1+(1-x)**2/(3*(x+(1-x)/2)))<Q('.37')
assert 1-x-x*x+x*(1-x)*(2*x-1)==Q('-.106')
# w(t) and shifted charge, with interval enclosures in t
def wr(t):
 l=Q('.37'); b=Q('.12')
 return (1-v/2)+x*(l/2 if l*t<=b else b/t-b*b/(2*l*t*t))-Q('.15')*v*v/(v+t)
def star(t):
 return t-x*max(t-x,0)/2+(max(0,t/2-r+Q('.5'))*(1-t)/t if t else 0)
# upper bounds for wr on each interval: first two terms decreasing, last increasing
def rat(a,b):return wr(a)+Q('.15')*v*v*(1/(v+a)-1/(v+b))
assert wr(1)<U
assert (x+1)*Q('.72')>r+x*x/2
assert x*Q('.72')*(Q('.72')-x)/2>0
# derivative of shift for t>=.72 is .36/t²−.5 >=−.14, so star increasing
# .7*(t−.7)/2 ≥ shift because .85 t²−1.105 t+.36≥0 for t≥.72
# need this also at v=.699, where v(t−v) is larger for t≤1
n=4000
mix=Q(0); small=Q(0)
for j in range(n):
 a,b=Q(j,n),Q(j+1,n)
 assert rat(a,b)<W
 cap=star(b)+max(Q('.01'),(1-a)*wr(1-a))
 mix=max(mix,cap)
 if b<=Q('.54'):small=max(small,cap)
assert mix<Q('.916') and small<Q('.871') and star(Q('.82'))<Q('.80')
print('Upper bounds on mixed charge, restricted then full',*[float(z) for z in (small,mix)])
assert W*F<Q('.871') and U+Q('.01')<Q('.871')
assert Q('.5')<U and 4*(2*U+Q('.106')+(Q('2.5')+W/U)*e)<6
assert 6*e+Q('1e-9')<Q('.0034') and 6*h>1
for g in nums('.871 .916'):
 a=1/(g-U)+1/U
 b=1/((g-U)*U)
 assert a<7 and b<8
 assert (1-Q('.02')/g)*g<=Q('.896')
 assert W*(1/(g-Q('.8'))+1/Q('.8'))+1/r+Q('3.65')<21
 assert Q('3.65')+W*7+Q('2.1')+z*Q('2.1')+Q('.896')*8<21
assert 1/(1-2*Q('.0034'))<z
assert Q('2')*z*z<Q('2.1')
s=Q('.0034')
for _ in range(7):
 s=(Q('.126')*e+Q('1e-9'))/(Q('.104')-21*s)
 assert s>0
 print('S <',float(s))
assert s<S
assert 1+Q('.258001')+Q('.0034')+4*e<Q('1.27')
k=Q('.46')
assert k+Q('.27')/v-k*(1-k)/(x+k)<Q('.64')
def loss(k):
 u=k/(k+v)
 return 4*u+2*u*u/(1-u)
assert loss(k)<3 and loss(T)<2 and loss(x)<4
assert 7*e<Q('.033')*T
assert 2*T+2*e+(Q('.27')+Q('.64')*T+10*e)/(v+T)<Q('.72')
for a in [0,T]:
 assert (Q('1.27')-a+2*a*a+8*e)/(1+v-a)<Q('.77')
assert 2*T+Q('.77')+2*S-Q('.72')<Q('.30')
assert 2*(1-T-Q('1.01')*p-Q('2.03')*S)-1>Q('.72')
assert 2+Q('1.72')*z<Q('6.5') and 4/(1-2*S)+Q('2.28')*z<Q('6.5')
assert Q('.1903')+3*e+Q('2.3')*e/v<Q('.20')
for i in range(3000,10000):
 a,b=Q(i,10000),Q(i+1,10000)
 gain=(1-b)*(a-Q('.27')/v+(1-b)*a/(x+1-a))
 assert gain>=(Q('.14')*b if b<=Q('.50') else 0)
assert Q('14.4')*S+Q('1.28')*p<min(Q('.14')*T,Q('.03')/2)
assert 2*S/T<Q('.047')
assert (Q('6.5')+Q('3.4'))*z+2*z<14
assert (Q('6.5')+(Q('2.28')+Q('1.28'))*z+2)*S+Q('2.28')*p<Q('.02')
assert Q('.045')==Q('.25')*h
assert Q('.14')-2*h*Q('.30')==Q('.032')
assert Q('.18')-Q('1.09')*S-p*p/4-2*h*Q('.30')>Q('.07')
assert Q('.023')-(21+2*h*14)*S>Q('.001')
print('Final S coefficient > .001, p coefficient > .07')
print('PASS')
