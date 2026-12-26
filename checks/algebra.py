"""Identities derived before the inequalities. Run with SymPy and assertions."""
import sympy as s
if not __debug__: raise RuntimeError("Do not disable assertions")
Q=s.Rational
def same(a,b):
    assert s.cancel(a-b)==0, s.factor(a-b)

def rect():
    p,l,t,P,R,L,c,j=s.symbols('p l t P R L c j')
    u,v=p+l,p-l
    n,m=1+u,1+v
    a,b=n-(1+p-t),m-(1+p-t)
    h=n*m-(1+p-t)
    A2=n*v**2+2*v*a+P
    B2=m*u**2+2*u*b+R
    A3=u*v*h+u*(P+v*a)+v*(R+u*b)+L
    drop=n*n*m*m-4*n*m*h+2*n*A2+2*m*B2+2*h*h-3*A3
    eq2=1+p**3-(2+p-t)*l**2+2*t*t-(2-p)**2*t+(2-u)*P+(2-v)*R-3*L
    same(drop,eq2)
    f=p**3-(6+p-t)*l*l+6*t**2-(2-p)**2*t
    same(eq2-1+4*a*b,f+(2-u)*P+(2-v)*R-3*L)
    wx,wy,mx,my,Sx,Sy,X,Y=s.symbols('wx wy mx my Sx Sy X Y')
    sx=v*X+Sx-u*(v*(a-wx)+P-mx)-L
    sy=u*Y+Sy-v*(u*(b-wy)+R-my)-L
    # Upper bound Qx,Qy in their original two units only.
    xx=(1-c)*(a-wx)-(1-c)*(P-mx)/c+Sx/c
    yy=(1-c)*(b-wy)-(1-c)*(R-my)/c+Sy/c
    total=eq2-1+4*(a*b-L)+2*(P+R-mx-my+xx+yy)-3*(Sx+Sy)-j*(sx+sy)
    K=6-2/c
    rhs=f+4*(1-c)*t+2*j*u*v*t+K*(P+R)+(j-1)*(u*P+v*R)-j*(v*X+u*Y)+(2/c-3-j)*(Sx+Sy)-(7-2*j)*L
    penalty=(2*(1-c)+j*u*v)*(wx+wy)-(2/c-4-j*u)*mx-(2/c-4-j*v)*my
    same(total,rhs-penalty)
    same(penalty.subs({mx:c*wx,my:c*wy}),(2*c+j*u*(c+v))*wx+(2*c+j*v*(c+u))*wy)
    cap=c*h-v*a-u*b+L/c
    same(cap,c*(p+p**2+t)-2*p*t+(2-c)*l*l+L/c)
    # Three cases on page 5.
    neg=(f+4*(1-c)*t+2*j*u*v*t+K*cap-(v*a+u*b)/2).subs({j:1,c:Q(1,2),L:0})
    same(neg,p+p**2+p**3+(p**2-p)*t-t+6*t**2-(2+p+t)*l**2)
    pos=f+Q(8,3)*t+4*u*v*t+2*(t*t+l*l)+(2*p*t+2*l*l+l*(t-l))/3+4*l*(t+l)/3
    same(pos,p**3+(3*p**2+14*p/3-Q(4,3)+8*t)*t+5*l*t/3-(Q(7,3)+p+3*t)*l*l)
    zero=(f+4*(1-c)*t+2*j*u*v*t+K*cap+(2/c-3-j)*2*(t*t+l*l)+(j-c)*l*(t+l)).subs({p:0,L:0})
    same(zero.subs(j,2),-(2-2*c)*t+(4/c-4)*t**2+(2-c)*l*t-7*c*l*l-3*t*l*l)
    same(zero.subs(j,2/c-3),-(2-2*c)*t+6*t*t+((1-2*(2/c-3))*t+K*(2-c)-6)*l*l+(2/c-3-c)*l*(t+l))
    # Resizing estimate. At p=t both u,v are nonnegative.
    at=(f+4*(1-c)*t+2*j*u*v*t+K*cap+(2/c-3-j)*2*(t*t+l*l)).subs({p:t,j:1,L:0})
    same(at,-8*(Q(1,2)-c)*t+(6*c+8/c-12+2*t)*t**2-(6*c+2*t)*l**2)
    Z,w=s.symbols('Z w')
    scale=1-Z
    Epos=p**3+(3*p**2+14*p/3-Q(4,3)+Q(83,10)*t)*t
    raw=scale*(p+t)-Epos-(scale-Q(2,3))*2*t-(1-Q(11,2)*Z)*(p+t)
    same(raw,(Q(9,2)*p+Q(13,2)*t)*Z+2*t/3-p**2*(p+3*t)-14*p*t/3-Q(83,10)*t**2)
    same(raw.subs(Z,(p+3*t)/4),(Q(9,8)-p-3*t)*p**2+p*t/3+t*(Q(2,3)-Q(137,40)*t))
    print("Resizing identities at and above the threshold passed.")
    print("Diagonal, opposite crossings, prior-edge charge and all three local bounds passed.")

def other():
    t,S,L,R,D=s.symbols('t S L R D')
    raw=2*S+2*D+4*(S-L-D)+3*(t*t-S+L)+2*R
    same(raw,3*t*t+3*S-L+2*R-2*D)
    a,b,d,m,mu,q,y=s.symbols('a b d m mu q y')
    gain=4*b*(m*a**3-q)/m+2*a*a*b*b+4*b*b*mu+4*a*b**3+b**4
    same(gain-(a+b)**4+a**4+4*y,4*(y-b*q/m)+4*b*b*(mu-a*a))
    same((d*a**3-d*a**4/m-a**3*d**2/m).subs(m,d+a),0)
    same((4*b**2*(a**3/m-a*a)+4*a*a*d*b*b/m).subs(m,d+a),0)
    same(4*(b*q/m-a**3*d*b/m)**2/(a**3*d*d/m),4*a**2*b**2*a/m*(1-q/(a**3*d))**2)
    W,X=s.symbols('W X')
    Y=1+W-X
    low=(X+W/2)*(Y-Q(1,3))-W
    high=low+W*(X-Q(1,3))/2
    same(low.subs(X,W),0)
    same(low.subs(X,Q(1,3)),(Q(1,3)-W)*(Q(2,3)-W)/2)
    same(high.subs(X,(1+W)/2),(1-3*W)**2/12)
    print("Partition sum, enlargement, centered products and flow cut endpoints passed.")
if __name__=='__main__':
    rect()
    other()
