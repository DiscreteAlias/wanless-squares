"""Uniform charged cut and signed-price estimates. Pure exact arithmetic, Python >=3.10."""
from fractions import Fraction as Q
if not __debug__: raise RuntimeError('Enable assertions')
def ns(s): return tuple(map(Q,s.split()))
L,X,W,U,eta,P,E,S,z=ns('.691 .70 .715 .683 .18 .001 .00055 .00084 1.01')
rho,cap,T=ns('.86 .72 .12')
restricted,coarse=ns('.871 .916')
def piece(a,b,n):
    return [(a+(b-a)*i/n,a+(b-a)*(i+1)/n) for i in range(n)]
def floor(v):return v*10**9//1
assert Q(9,13)-P>L
assert (1-Q('.0012')+eta)*P>2*E
assert Q('.0012')*(1-Q('.0012'))>2*E
# Growth with hole bound .022 v^2
growth=1
for a,b in piece(L,X,9):
    x=min(X,b+P)
    e=Q('.022')*b*b
    assert a*(1-x)-e>P+e/(1-x)
    d=(a*(2*a-1)-e)*(1-e/(1-b))-(4*b+P)*e-2*x*x*e/(1-b)
    growth=min(growth,d)
assert growth>eta
print('growth lower bound x 10^9, floor',floor(growth))
# Upper envelopes on the full v interval
sigma=Q('.12')
C=Q('.37')
assert (2*X-1)**2/(2*X-1+(1-X)**2/(3*(1+X)/2))<C
assert 1-X-X*X+X*(2*X-1)*(1-X)==Q('-.106')
def plus(t):
    return 1-L/2+X*(C/2 if C*t<=sigma else sigma/t-sigma**2/(2*C*t*t))
def minus(t):return Q('.15')*L**2/(L+t)
def w(t):return t*(plus(t)-minus(t))
def A(t):
    return t-X*max(0,t-X)/2+(max(0,t/2+Q('.5')-rho)*(1-t)/t if t else 0)
# 0.85 t^2 -1.105 t +.36 > 0 since its discriminant is negative
assert Q('1.105')**2<4*Q('.85')*Q('.36')
assert A(Q('.82'))<Q('.8')
assert w(1)<U and U>=Q('.5')
# plus,minus decrease. A and w increase. The value plus(0)-minus(0) is the continuous ratio at zero.
M=D=H=0
for a,b in piece(Q(0),Q(1),16000):
    M=max(M,plus(a)-minus(b))
    v=A(b)+max(Q('.01'),w(1-a))
    D=max(D,v)
    if a<Q('.54'): H=max(H,v)
assert M<W and D<coarse and H<restricted
print('upper bounds W, mixture, restricted x 10^9, floors',*(floor(t) for t in (M,D,H)))
assert (1+eta)*W<restricted and U+Q('.01')<restricted
assert 4*(2*U+Q('.106')+(Q('2.5')+W/U)*E)<6 and 6*eta>1
initial=Q('.0034')
assert 6*E+Q('1e-9')<initial
assert 1/(1-2*initial)<z and 2*z*z<Q('2.1')
# Pairing and early S bound
for g in (coarse,restricted):
    assert 1/U+1/(g-U)<7 and 1/(U*(g-U))<8
    Cmax=g-Q('.02')
    assert 2*max(1,Cmax/rho)<Q('2.1')
    assert W*(1/(g-Q('.80'))+1/Q('.80'))+1/rho+Q('3.65')<21
    assert Q('3.65')+W*7+Q('2.1')+z*Q('2.1')+8*max(rho,Cmax)<21
s=initial
for _ in range(4):
    s=(Q('.126')*E+Q('1e-9'))/(Q('.104')-21*s)
    assert s>0
assert s<S
print('S after four updates x 10^9, floor',floor(s))
# Partial profiles and occupied/empty thresholds
assert Q('1.258001')+initial+4*E<Q('1.27')
def profile(k):return k+Q('.27')/L-k*(1-k)/(X+k)
def err(k):
    u=k/(L+k)
    return 4*u+2*u*u/(1-u)
k=Q('.46')
assert max(profile(k),profile(0))<Q('.64')
assert err(k)<3 and err(T)<2 and err(X)<4
assert 7*E<Q('.033')*T
assert Q('.64')*L>Q('.27')+10*E
assert 2*T+2*E+(Q('.27')+Q('.64')*T+10*E)/(L+T)<cap
for a in (0,T):assert (Q('1.27')-a+2*a*a+8*E)/(1+L-a)<Q('.77')
assert 2*T+Q('.77')+2*S-cap<Q('.30')
assert 2*(1-T-z*P-Q('2.03')*S)-1>cap
# Label and residual bounds
assert 2+cap*z<Q('3.4') and 2+z*(1-cap+Q('1.27')/(1+L))<Q('3.4')
assert 4/(1-2*S)+Q('2.28')*z<Q('6.5')
assert Q('1.3')-Q('.3')*(1+L)==Q('.7927')
assert Q('.1927')+3*E+Q('2.3')*E/L<Q('.20')
# Rows of alpha <= .31 use the price floor. Above .31 use the profile case of (14).
assert Q('.80')-2*Q('.31')>=Q('.14')
def h(a):
    k=1-a
    return k*((a-Q('.27')/L)*(X+k)+k*a)-Q('.14')*a*(X+k)
a,b=ns('.31 .50')
r,t=h(a),h(b)
i=27*h((2*a+b)/3)-8*r-t
j=27*h((a+2*b)/3)-r-8*t
controls=[r,(2*i-j)/18,(2*j-i)/18,t]
assert min(controls)>0 and Q('.5')>Q('.27')/L
print('heavy-line cubic Bernstein controls',*(str(v) for v in controls))
# Signed sum and offset errors
assert Q('14.4')*S+Q('1.28')*P<min(Q('.14')*T,Q('.03')/2)
assert 2*S/T<Q('.047')
assert (Q('6.5')+Q('3.4'))*z+2*z<14
assert (Q('6.5')+(Q('2.28')+Q('1.28'))*z+2)*S+Q('2.28')*P<Q('.02')
factor=2*(coarse-restricted)/Q('.25')
e=Q('.894')-restricted
I=1-max(rho,restricted-Q('.02'))-factor*Q('.30')
p=eta-P*P/4-Q('1.09')*S-factor*Q('.30')
net=min(e,I)-(21+factor*14)*S
assert net>Q('.001') and p>Q('.07')
print('final p and S coefficients',p,net)
print('PASS')
