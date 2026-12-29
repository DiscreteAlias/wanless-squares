"""Rational bounds in the two-interval proof, separate from the sampling checks."""
from fractions import Fraction as Q

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def qs(s):
    return map(Q, s.split())


def quartic(x, terms, derivative=False):
    return sum(c*(4*k*(a+k*x)**3 if derivative else (a+k*x)**4)
               for c, a, k in terms)


def g(x, derivative=False):
    return quartic(x, [(2,0,1),(1,1,-2),(1,-1,3),(1,2,-5)], derivative)


def b(x, derivative=False):
    return quartic(x, [(1,0,1),(2,1,-1),(1,-2,3),(1,3,-4),(1,-5,7)], derivative)


def h(x, derivative=False):
    return quartic(x, [(1,0,1),(1,1,-1),(1,-1,2)], derivative)


def loss(z):
    return 2*z*(1+z)


eps, yl, yu, xl, xu = qs('1e-9 3/8 2/5 5/7 8/11')
assert 1/xu-1==yl and 1/xl-1==yu
assert g(yl)==Q(45,1024) and g(yu)==Q(34,625)
assert g(yl,True)==Q('.28125') and g(yu,True)==Q('.544')
assert yu-g(yu)+eps<Q('.346')
assert Q('.898')*yu-g(yu)+eps<Q('.306') and loss(Q('.102'))<Q('.225')
assert b(xl)==Q(659,2401) and b(xl,True)==Q(432,343)>1
assert xl-b(xl)+eps<Q('.44') and Q('.44')/(3+xl)<Q('.12')
for a in (xl,xu):
    assert b(a)==a**4*(1+g(1/a-1))
assert b(xu)==Q(4276,14641)
for a,C,z,cut,tail,low,price,holes in [
    tuple(qs('3/8 .346 .102 .33 .013 .03 .063 .03')),
    tuple(qs('5/7 .44 .12 .26 .1 .02 .042 .024'))]:
    assert 1-loss(z)>Q(1,8)>C/(3+a) and z<Q(1,8)
    assert 2+a>Q('3.25')*C and C<a and 1-z-loss(z)>0
    assert (C-cut)/(2+a-Q('3.25')*cut)<tail
    assert 2*low+8*low*low/3<price and low+holes<=Q('.06')
    assert 2*(1+z)<Q('2.25')
assert g(yl)-eps-loss(Q('.013'))*Q('.346')>(yu-Q('.33'))**2
assert 2*(xu-Q('.26'))<1
for e in qs('.26 .44'):
    assert xl-Q('.44')-loss(Q('.1'))*e>(xl-e)**2
assert 8*Q('.11')**2+4*Q('.11')<Q('1.75')
assert Q('.06')*loss(Q(1,8))<Q('1.45')*Q('.05')
assert 2*(1-Q(1,8))-loss(Q(1,8))>Q('1.45')
print('PASS lower bounds, deletion prefix and both singular value tails')

for a,A,d,eta,tau,radius,p,v in [
    tuple(qs('3/8 2/5 5 .00585 .575 .012 .0075 .3675')),
    tuple(qs('5/7 8/11 7 .0015 .2 .0031 .00251 .7117'))]:
    assert all(not a<=Q(j,k)<=A for k in range(1,int(d)) for j in range(k))
    assert radius*(1-radius)>2*eta and radius+1/d<Q('.25')
    assert p*(1+tau-radius)>2*eta and a-p>=v
v0, p, u = qs('.3675 .0075 .018')
assert yl**4+g(yl)>Q(7,8)*(1+yl)*yl**3
assert Q('.04')+yl**3/2<Q(21,8)*v0**2
assert p/yl**2+Q(1,8)<Q('.18')
assert Q(20,9)*yl**4==g(yl) and Q('.295')*yl**2>Q('.04')
assert loss(Q(1,8))<Q('.295')
z = Q(5,8)
assert 1/yu-2==Q(1,2) and 1/yl-2==Q(2,3)
assert h(z,True)>Q(7,8)
assert h(z)+h(z,True)*(Q(1,2)-z)-Q(1,16)==Q(5,2048)
assert yl*(1-yu)-u*yu**2>yu**2
assert 5-12*yu>u*(8*yu+1-yl)
bracket = (1-2*yl)*(3*yl-1)-u*(5*yl**2+yu**2+(1-yl)*(yu+yl))
gain = 4*yl**2*bracket/(1-yl)
assert gain>=Q('.0062955')>Q('.005')
print('PASS cut moves and Y growth',gain)

v,p,eta,tau,price,y = qs('.7117 .00251 .0015 .20 .20 .406')
assert 1/v-1<y and b(v,True)>Q('.4') and 4*price*eta==Q('.0012')
E = Q('.037')*xu**2
assert v*(1-xu)-E>Q('.174')>Q('.075')>p+E/(1-xu)
gain = (v*(2*v-1)-E)*(1-E/(1-xu))-(4*xu+p)*E-2*xu**2*E/(1-xu)
assert gain>Q('.128')>Q('.10')
print('PASS deep threshold and X growth',gain)

r,s,radius,heavy,lam,L = qs('.302 .073 .081 1/6 .039 .018')
assert 3*v*v/4>price and eta<lam**2 and eta/(L/2)==heavy
assert v*(v-heavy)>Q('.38')
assert radius*(1-radius)>Q('.074') and radius+lam/v<Q('.25')
assert s*(Q('1.1')-s)>Q('.074') and yl-s==r
W,W0 = qs('.849 .8125')
assert 1-r/2==W and 1-yl/2==W0
assert 1-r*(1-r)/2<Q('.90') and y<Q('.45')
assert Q('.90')-r*(Q('.90')-r)/2<W0
assert Q('1.10')*W<Q('1.04') and Q('1.10')*W0<Q('.90')
assert Q('.55')<2*r and W0+s/2==W
assert 2-y-y*y>Q('1.429')
for gamma, cost, diff in [tuple(qs('1.04 9.6 .191')),tuple(qs('.90 15.4 .0875'))]:
    assert 5+W/diff<cost
    assert 5+1/gamma+W0/(gamma-W0)<cost
    assert gamma+2*s*y<2*W0
assert Q('1.04')-W==Q('.191') and Q('.9')-W0==Q('.0875')
small = Q('.0034')
for t in [small,Q('.037')]:
    assert (Q('.389')-Q('9.6')*t)*t>price*eta/v**4
assert Q('.529')-Q('15.4')*small>Q('.476')
assert 2*Q('.90')-Q('1.429')+6*small+2*(1+W)*L/v<Q('.485')
for x in (0,Q(961,900),2):
    assert v*v*max(Q('.476'),Q('.90')*x-Q('.485'))>price*x+Q('.027')*(2-x)
assert Q('1.429')-4*small-2*(1+W)*xu*small/L>Q('.90')
assert Q('.90')*v*v>2*price
assert 2*xu*xu*small+2*eta<Q('.007')
assert v*(2*v-1)-2*xu*lam-Q('.007')>Q('.237')>price
assert 2*xu*L<Q('.027') and 2*xu*lam<Q('.057')<price
assert Q('.38')-Q('.057')>price
print('PASS both inner estimates, marked and unmarked off-block edges, retained insertions')
# Two rows in the final assembly table.
for name in ['Y','X']:
    if name=='Y':
        a,v,p,eta,tau,growth,L,J = qs('2/5 .3675 .0075 .00585 .575 .005 .44 2.5')
        W,M,P,cost,S = qs('.817 .4 1.29 3.51 .0206')
        gamma,rho,xi,cap,D,H = qs('1.29 .785 .26 .817 2.78 5.90')
        pc,ec,ic,sc = qs('.001 .141 .206 .003')
        assert 1-a-a*a>=L and v*(1-v)>Q('.2') and a<Q('.5')
        assert 1+xi<gamma and 1-tau<cap
        assert (rho-v*(2*rho-1-a)/2)**2<2*rho-1
        assert growth/4-p*p/4>pc
        assert 1+L-gamma-Q('1.10')*p>=ec and 1-rho-Q('1.10')*p>=ic
    else:
        a,v,p,eta,tau,growth,L,J = qs('8/11 .7117 .00251 .0015 .20 .4 -.057 3.5')
        W,M,P,cost,S = qs('.645 .401 1.046 4.45 .00668')
        gamma,rho,xi,cap,D,H = qs('.912 .895 .009 .78 3.42 9.22')
        pc,ec,ic,sc = qs('.092 .031 .105 .005')
        assert 1-a-a*a+Q('.20')>=L and v>Q('.5') and (1-a*(1-a))/2<M
        shift = Q('.0062')
        assert (rho-shift)**2<2*rho-1 and shift<v*(2*rho-1-a)/2
        assert W>=1-a/2 and a+W*(1-a)+shift<gamma
        assert 1-a*(1-a)/2+xi<gamma
        z = 1-tau
        assert z-a*(z-a)/2+(z/2+Q('.5')-rho)*(1-z)/z<cap
        assert growth/4-p*p/4-Q('1.10')*S>pc
        assert 1+L-gamma==ec and 1-rho==ic
    assert 1-v/2<=W<=cap and gamma<2*cap
    assert max(2*M,M+W,(1+tau)*W)<=P
    assert 4*(P-L+(J+W/M)*eta)<cost
    assert cost*tau>=(1 if name=='Y' else 1-growth)
    assert cost*eta+eps<S
    assert max(p,S)<Q('.033') and Q('5.5')*S<1 and Q('.13')*2>S
    assert 1/(1-S/(1-2*S))<Q('1.04') and 2*Q('1.04')**2<Q('2.17')
    assert gamma-2*xi<=rho and max(2*xi,W+xi,(1+tau)*W,1-tau)<gamma
    assert W*(1/(gamma-cap)+1/cap)+1/rho<H
    u = gamma-W
    w = min(W,rho)
    assert 0<u<=w and W*(1/u+1/w)<D
    assert Q('2.17')*rho+2*Q('1.04')+rho/(u*w)<H
    print('PASS',name,'grouping, charge shift and both offset costs')
    margins = []
    for e,s in [(Q(0),Q(0)),(Q(0),S),(eta,eta),(eta,S)]:
        i = s-e
        margin = ec*e+ic*i-(Q('1.10')+H)*s*s-D*e*s-i*i/2-J*e*e-sc*s
        assert margin>0 if s else margin==0
        margins.append(margin)
    assert min(margins[1:])==Q('.0003016747' if name=='Y' else '.00000021')
    print('PASS',name,'four margins',*margins)
