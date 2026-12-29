"""Rational checks for the conditional marked repair."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Enable Python assertions to run these checks")


def report(name,*args):
    print(name,*(f'{float(t):.10f}' for t in args))

v,b,eta,s=F('.698'),F(5,7),F('.001'),F('.17')
ylo,yhi=F('.4'),F('.433')
eps=F('.0029')
cut=F('.031')
assert ylo<=1/b-1<=1/v-1<=yhi
assert 4*s*eta/v**4<eps
report('Normalized trace slack required',4*s*eta/v**4)
assert F('.032')**2>eta
assert F('.067')*(1-F('.067'))>2*cut
assert F('.067')+F('.032')/v<F('.25')
assert F('.06')*(F('1.11')-F('.06'))>2*cut
r=F('.34')
assert ylo-F('.06')>=r
W=F('.83')
W0=F('.8')
m=F('.89')
assert 1-r/2<=W and 1-ylo/2<=W0
assert 1-r*(1-r)/2<m
assert m-r*(m-r)/2<W and yhi<m/2
assert W*F('1.11')<=F('.94')
assert W0*F('1.11')<=m and F('1.11')/2<2*r
assert m+2*F('.06')*yhi<=2*W

def cost(g):
    return (4+W*(1/(g-W)+1/W),
            4+W0*(1/(g-W0)+1/W0)+1/g)
g0=F('.94')
assert max(cost(g0))<13
assert max(cost(m))<19
report('First pass p>0 and p=0 costs',*cost(g0))
report('Second pass p>0 and p=0 costs',*cost(m))
assert 2-yhi-yhi*yhi-g0>=F('.439')
assert 2-yhi-yhi*yhi-m>=F('.489')
t0=F('.0018')
for t in [t0,cut]:
    assert (F('.439')-13*t)*t>s*eta/v**4
    report('Initial t endpoint gain versus upper bound',t,(F('.439')-13*t)*t,s*eta/v**4)
alpha=F('.454')
assert F('.489')-19*t0>=alpha
assert alpha*v**2>s
assert eta/2<F('.023')**2
assert F('.75')*v**2>s
assert eta/F('.010')<=F('.1')<v
assert v*(v-F('.1'))>F('.4')
marked=F('.023')
fee=F('.033')
theta=F('.535')
mark_cost=2*m-(2-yhi-yhi*yhi)+6*t0+2*(1+W)*marked/v
assert mark_cost<theta
join=(alpha+theta)/m
assert 0<join<2 and m*v*v>s-fee>0
assert alpha*v**2>s*join+fee*(2-join)
report('Marked cost and joining ratio',mark_cost,join)
report('At the join: available and required credit',alpha*v**2,s*join+fee*(2-join))
assert 2*b**2*t0+2*eta<F('.004')
for cap,charge,within in [(marked,fee,F('.23')),(F('.032'),F('.046'),F('.22'))]:
    assert cap>=F('.020')
    assert 2*b*cap<charge
    assert v*(2*v-1)-2*b*cap-F('.004')>within>s
    assert F('.4')-charge>s
    report('Restricted cap, raw within-block saving, spillover',cap,v*(2*v-1)-2*b*cap-F('.004'),2*b*cap)
print('All exact marked-repair comparisons passed.')
