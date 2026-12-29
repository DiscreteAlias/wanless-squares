"""Rational scalar audit of the second cut argument. Python 3.10 or later, no dependencies."""
from fractions import Fraction as R
def seq(s):
    return [R(v) for v in s.split()]
def check(cond,tag):
    if not cond:
        raise ArithmeticError(tag)
def out(tag,*values):
    print(tag,'times 10^9 floored',*[a*10**9//1 for a in values])
e,S,p,vl,vh=seq('.00055 .00084 .001 .691 .7')
check(R(9,13)-p>vl and R(3,7)<=1/vh-1<1/vl-1<=R('.4472'),'normalization')
check(21*(S+e)<R('.104') and e<R('.024')**2,'mass')
gap=4*(R('.022')*e+21*e*e)/vl**4
check(gap<R('.00042'),'residual gap')
check(2*R('.022')*R('1.022')<R('.05'),'crop')
out('Upper bound on normalized residual gap',gap)
V0=R('.0025')*vh**2+e
M,h,r,u,uh,tl,lambda0=seq('.002325 .014 .714 .286 .309 .986 .024')
check(M>=V0+e and (vl-R('.52'))*h>M and h+lambda0<R('.1'),'cut')
check(r==vh+h and tl==1-h and u==1-r and uh==1-vl,'range')
j=R('.564')
check((1+vh)/2-u<=j,'T quadratic')
check(j*r<R('.418'),'thin cap')
check(max(j*(2*r-R('.52')+lambda0),r**2,r*R('.544'),R('.12')+max(r*R('.544'),j*r))<R('.54'),'positive h product caps')
j0=(1+vh)/2-1+vh
check(j0*vh<R('.39') and j0*(2*vh-R('.52')+lambda0)<R('.54'),'zero h product caps')
# For (a+d) and (b+c) in [d,.54] and [c,.54], bilinearity reduces
# ab+ac+bd >= .15(a+b+c+d-.54) to four endpoints.
check(R('.54')-R('.39')==R('.15'),'bilinear cap')
# m(0)=rv-u(2v-1)/2 >= v^2-(1-v)(2v-1)/2, increasing for v>=.691.
m0=vl*vl-uh*(2*vl-1)/2
check(m0>R('.418'),'m0')
# m(0)-c = (1-v)/2 - h(r-.5). m(1)-c decreases in both h and v.
check(uh/2<=R('.155'),'first cap low')
check(1-uh*vl/2-vl*(2*vl-1)<=R('.63'),'first cap high')
check(u*u>R('.081') and 1-u/2<=R('.857'),'epsilon shift')
# Slope of second piece of m is 1-r, at least .286.
# For the T envelope, intercept (2r-1)(1-r) increasing up to r=.75.
check((2*r-1)*(1-r)<R('.123'),'T intercept')
check((1+r)/2<=R('.857') and 3*uh/2<=R('.4635'),'T slopes')
check(R('.003')<=R('.0125')*u,'T upper line')
positive=4*j/R('.418')+2*r*j/R('.12')
zero=4*j/R('.418')+(vh*vh+2*vh*j0)/R('.15')
check(max(positive,zero)<14,'product costs')
out('Two product cost upper bounds',positive,zero)
cl0=2*vl*vl-uh
cl1=2*r*vh-tl*u+uh**2
check(cl0>=R('.645') and cl1<=R('.814')<=2*m0,'L coefficients')
check(R('.645')-R('.54')>=R('.105'),'L savings')
out('Lower and upper C_L bounds',cl0,cl1)
# Errors including both repair costs
check(2+3*r<=R('4.15'),'h multiplier')
check(R('4.15')<=27*(vl-R('.52')),'nonnegative L')
err0=max(27*M,27*e+R('4.15')*h)+2*h*h
check(err0<R('.096') and (R('.096')-err0)**2>uh**2*2*M,'total costs')
out('Error bound before square root term',err0)
check(1+2*r*(1-r)>=R('1.408') and 1+u*(2-3*u)>=R('1.326'),'e coefficients')
rho=R('.92')
def star(b):
    if b==0:return R(0)
    return b-vh*max(0,b-vh)/2+max(0,b/2+R('.5')-rho)*(1-b)/b
check(star(R('.82'))<=R('.8'),'positive p upper')
# For v<=.7 and b>=.84, v(b-v)>=.7(b-.7).
# The .92 shift is dominated by the earlier .86 shift.
check(R('1.105')**2<4*R('.85')*R('.36'),'shift domination')
for eps in (0,1):
    c0,c1=[q-eps*R('.081') for q in seq('.155 .63')]
    eta,g,U=seq('.021 .96 .475') if eps==0 else seq('.068 1.052 .522')
    def w(b):
        return max(min(c0+R('.857')*b,c1-u*(1-b)),min(R('.857')*b,R('.476')*b+R('.12')))-c0
    check(w(0)==0 and w(1)<=U and 2*U<=g and g-2*eta<=rho,'external caps')
    n=4000
    # star is increasing (active shift derivative >= -.08).
    # w is a max/min of increasing affine functions.
    bound=max(star(R(i+1,n))+max(eta,w(1-R(i,n))) for i in range(n))
    check(bound<g,'mixed line cap')
    check(g-2*c0>0 and g+2*c0==(R('1.27') if eps==0 else R('1.2')),'baseline')
    check(min(g-U,rho)>=R('.48'),'reciprocal floors')
    r0=R('.48')
    explicit=R('.65')+R('.5')+1
    error1=explicit+R('.857')*(1/(g-R('.80'))+1/R('.80'))+1/rho
    error0=explicit+R('.857')*2/r0+R('2.1')*rho+R('1.01')*2+rho/r0**2
    check(max(error1,error0)<15,'B costs')
    out('epsilon '+str(eps)+' mixed upper and two quadratic costs',bound,error1,error0)
check(min(R('1.408')-R('1.27'),R('1.326')-R('1.2'))-R('.096')>=R('.030'),'closing e')
check(R('.18')-p*p/4-R('1.09')*S>R('.175'),'closing p')
check(R('.105')-R('.096')==R('.009') and R('.030')>15*S,'closing S')
out('Net coefficient on S',R('.030')-15*S)
print('PASS')
