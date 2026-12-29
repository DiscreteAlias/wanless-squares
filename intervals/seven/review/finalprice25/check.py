"""Independent scalar checks of the price estimates using exact fractions."""
from fractions import Fraction
if not __debug__:
    raise SystemExit("Run with assertions enabled")
def q(x):
    return Fraction(str(x))
S,p,e,v,w=map(q, ('.00084','.001','.00055','.699','.7'))
assert w-p==v and e<S
assert 1/(1-2*S)<q(1.01)
assert 1+p+q(1.01)*S<q(1.01)
assert q(1.01)**2+1<q(2.03)
assert q(1.258001)+q(.0034)+4*e<q(1.27)
def B(k):
    return k+q(.27)/v-k*(1-k)/(w+k)
def err(k):
    t=k/(v+k)
    return 4*t+2*t*t/(1-t)
k=q(.46)
assert max(B(0),B(k)) < q(.64)
assert 4+err(k)<7
assert 7*e<q(.033)*q(.12) and q(.72)-q(.64)-q(.033)==q(.047)
t=q(.12)
assert 8+err(t)<10
assert q(.64)*v>q(.27)+10*e
assert 2*t+2*e+(q(.27)+q(.64)*t+10*e)/(v+t)<q(.72)
for x in (q(0),t):
    assert q(1.27)-x+2*x*x+8*e<q(.77)*(1+v-x)
assert 2*t+2*S+q(.77)-q(.72)<q(.30)
assert 2*(1-t)-2*(q(1.01)*p+q(2.03)*S)-1>q(.72)
print("PASS (8) to (12)")
assert max(2+q(.72)*q(1.01), 2+q(1.01)*(q(1.27)/(1+v)+q(.28))) < q(3.4)
assert 4/(1-2*S)+q(2.28)*q(1.01)<q(6.5)
assert q(1.3)-q(.3)*(1+v)==q(.7903)
assert q(.1903)+3*e+q(2.3)*e/v<q(.20)
assert q(.80)-2*q(.30)>q(.14)
assert 1+4+err(q(.70))<9
def cubic(a):
    k=1-a
    return k*((a-q(.27)/v)*(w+k)+k*a)-q(.14)*a*(w+k)
x0,x1,x2,x3=(cubic(q(.30)+Fraction(j,15)) for j in range(4))
b0,b3=x0,x3
b1=3*x1-Fraction(3,2)*x2+x3/3-Fraction(5,6)*x0
b2=3*x2-Fraction(3,2)*x1+x0/3-Fraction(5,6)*x3
assert 8*b0+12*b1+6*b2+b3==27*x1
assert b0+6*b1+12*b2+8*b3==27*x2
assert min(b0,b1,b2,b3)>0
assert q(.5)>q(.27)/v
print("PASS (13) and (14), cubic controls",b0,b1,b2,b3)
assert 2*S/t<q(.047)
cost=q(14.4)*S+q(1.28)*p
assert cost<min(q(.14)*t,q(.03)*q(.50))
assert q(1.01)*(q(6.5)+q(3.4)+2)<14
assert q(.28)+S*(q(6.5)+q(1.01)*(q(2.28)+q(1.28))+2)+q(2.28)*p<q(.30)
print("PASS (15) and aggregate, heavy-row allowance used",cost)
