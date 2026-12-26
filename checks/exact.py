"""Exact endpoint certificates for Wanless-Third. Standard library, rational arithmetic."""
from fractions import Fraction as F
if not __debug__: raise RuntimeError("Do not disable assertions")
X=F(1,3)
def G(x): return x**3-x**4/2

def local():
    z=F('.13')
    assert X-G(X)<z*(2+X)
    assert F('.84')*F('.16')>z and F('.84')*F('1.2')>1
    # Penalty on previously removed edges. For p>=0 the negative product
    # u(c+v) or v(c+u) is bounded by considering signs separately.
    assert 1-2*F('.39')**2>F('.54')
    assert 1-F('.29')*(F('.5')+F('.29'))>F('.54')
    assert 2*X-2*z*(X+z)>F('.54')
    # p = 0.
    assert F(25,84)<F('.30')
    for c in (X,F('.4')):
        assert (4/c-10+F('.05'))*z <= 1-2*c
    assert F('1.6')**2/(4*(3-F('1.6')))<F('.46')
    assert F('.21')*z<F('.10')
    # Prefix with z<=.13
    s=1-z
    k=1-F('6.25')*z+s-F('1.2')*(s-(1-F('2.25')*z))
    assert k-(s-F('.54'))>F('.53') and s-F('.19')>F('.54')
    for zz,ss,cc,bb in [('.105','1','.60','.12'),('.13','.895','.50','.19')]:
        Z,S,C,B=map(F,(zz,ss,cc,bb))
        assert S-B>C
        assert 1-F('6.25')*Z+F('.54')-F('1.2')*max(0,S-1+F('2.25')*Z)>C
    assert 12*X**3<1 and X-3*X**4<F('.30')
    assert F('.895')*X-F('.105')<F('.25')
    assert X+F('1.2')/2<1
    print('Local caps and initial bound passed')

# Each (endpoint, slope, type) covers M from the previous endpoint.
# d tests the residual edge bound and s the spectral bound.
tables=[
 ('0','.075','.06', [('.17','.10','s'),('.29','.46','s'),('.5','.80','s'),('.8','1.15','s'),('1','1.38','s')]),
 ('.075','.08','.07', [('.09','.36','d'),('.269','.36','s'),('.5','.875','s'),('.8','1.15','s'),('1','1.15','d')]),
 ('.08','.09','.09', [('.10','.36','d'),('.264','.36','s'),('.5','.85','s'),('.8','1.15','s'),('1','1.15','d')]),
 ('.09','.105','.12', [('.115','.37','d'),('.263','.37','s'),('.5','.85','s'),('.8','1.15','s'),('1','1.15','d')]),
 ('.105','.12','.16', [('.14','.42','d'),('.282','.42','s'),('.5','.95','s'),('.76','1.15','s'),('1','1.15','d')]),
 ('.12','.13','.19', [('.17','.54','d'),('.36','.54','s'),('.71','1.05','s'),('1','1.05','d')]),
]
def positive_quadratic(f,a,b):
    # Exact minimum, including the vertex whenever it is in the interval.
    c=f(F(0))
    l=(f(F(1))-f(F(-1)))/2
    q=f(F(1))-c-l
    assert all(f(F(u))==c+l*u+q*u*u for u in (-2,2,3))
    m=min(f(a),f(b))
    if q>0 and a<-l/(2*q)<b: m=min(m,f(-l/(2*q)))
    return m
def compare_table():
    # Compare both endpoints and the choice of inequality with the TeX source.
    from pathlib import Path
    import re
    tex=(Path(__file__).resolve().parents[1]/'docs'/'Wanless-Third.tex').read_text(encoding="utf-8")
    part=tex.split('Successive endpoint and slope pairs')[1].split(r'\bottomrule')[0]
    rows=[line for line in part.splitlines() if line.startswith('$')]
    assert len(rows)==len(tables)==6
    prior=F(0)
    for raw,(a,b,c,segments) in zip(rows,tables):
        entries=re.findall(r'\$([^$]+)\$',raw)
        assert list(map(F,entries[:3]))==list(map(F,(a,b,c)))
        assert F(a)==prior and F(a)<F(b)
        prior=F(b)
        assert len(entries[3:])==len(segments)
        for item,(hi,s,kind) in zip(entries[3:],segments):
            flag=item.endswith('^*')
            assert flag==(kind=='d')
            assert list(map(F,item.removesuffix('^*').split('/')))==list(map(F,(hi,s)))
    assert prior==F('.13')
    print("TeX table matches all 29 tests.")

def budget():
    gaps=[]
    for row,(z,Z,B,lines) in enumerate(tables):
        z,Z,B=map(F,(z,Z,B))
        A=1-F('6.25')*Z
        C=1-F('2.25')*Z
        def slack(p):
            t=Z-p/3
            return B*p-p**3-(3*p*p+14*p/3-F(4,3)+F('8.30')*t+A)*t
        assert 9*Z**2<=B
        bmin=positive_quadratic(slack,F(0),3*Z)
        assert bmin>=0
        lo=F(0)
        for j,(hi,s,kind) in enumerate(lines):
            hi,s=map(F,(hi,s))
            assert lo<hi and s>=B
            k=A+s-F('1.2')*max(0,s-C)
            h=max(0,s-F('.54'))
            assert k>=h
            charge=min(k,2*(k-h),3*(s-B))*z if row else min(k/2,k-h)*F('.14')
            if s==F('.10'):
                target=F('.025')
                assert s*X-G(F(1,4))<target
            else:
                assert s>=F('.36')>12*F('.31')**3
                assert 3*F('.31')**4+12*F('.31')**3*(X-F('.31'))>F('.036')
                target=s*X-F('.036')
            if kind=='d':
                f=lambda m: charge-target+z+(s+z-1)*m
            else:
                f=lambda m: charge-target+s*m-m*m
            if not j and row:
                assert kind=='d' and s+z<=1
            # In the first row M<0 is checked separately below.
            gap=min(f(lo),f(hi))
            method = 'density' if kind == 'd' else 'spectral'
            print(f'Row {row+1} [{lo}, {hi}] {method} slope {s} minimum gap {gap}')
            assert gap>0
            gaps.append(gap)
            if row==0 and j==0:
                assert charge-target>0 and s<1
            lo=hi
        assert lo==1
    assert len(gaps)==29 and min(gaps)==F(13,9600)
    print('Global table passed. Smallest gap',min(gaps))

def partition():
    t=F('.14')
    assert F('.91')*F('.09')>t/2 and F('.91')*F('1.1')>1
    assert F('.91')-t/2-X>F('.5')
    assert 2-F('.09')-t/2>=F('1.84')
    assert 3+F('6.16')/2<F('6.1')
    # Derivative in the largest positive group's flow
    assert 4*X-F('1.1')*(3*(X+F('1.1')*t)**2+2*t)>0
    for t in (F('.14'),F('.006')):
        u=X+F('.55')*t
        loss=2*t-F('6.1')*t*t-2*u*t-(u**3-X**3)
        print('Crossing bound at',t,'margin',loss-X**4/2)
        assert loss>X**4/2
    t=F('.012')
    assert F('.99')*F('.01')>t/2
    assert F('.99')*F('1.02')>1
    u=F('.346')
    assert X+F('1.02')*t<=u
    cost=8*u**2+4*u**3+6*u*u*F('1.02')*t
    assert 2*t<F('.155')**2
    margin=2-2*F('.155')-5*t-max(2*u*(1+u)+F('.51')*cost,F('1.02')*cost)
    print('Repair margin at least',margin)
    assert margin>F('.12')

def merge():
    a=F(1,3)
    assert min(9*y/(1+y)**3 for y in (F('.1'),F(1)))>F('.5')
    assert F('.1')/4<F(1,12)*F(3,4)**2
    assert F('.1')/4<F(1,2)*(1-2*F(1,4))
    assert F(4,8)*F(5,6)**2>F('1.1')**3/6
    assert 4*(F(7,8)**2-F(1,16))>F('1.1')**3/6
    # Three endpoint differences for the flow cut
    for w in (F(0),F(1,7),F(1,3)):
        def cut(x):
            y=1+w-x
            return x*(y-a)+w*(y-a+max(0,x-a))/2-w
        assert cut(w)==0
        assert cut(a)==(a-w)*(2*a-w)/2
        assert cut((1+w)/2)==(1-3*w)**2/12
    print('Flow endpoints and merge constants passed')

def all_remainders():
    x=F('.652')
    p=x-x**4-x*(1-x)**3+(1-x)**4/2
    dp=2*x**3-15*x**2+12*x-2
    assert dp>0 and p+dp*(1-x)<F('.452')
    assert F('.452')-F('.065')<F('.39')
    assert F('.87')/2-G(F('.5'))<F('.39')
    assert F('4.375')*F('.452')<2
    for z in [F(0),F('.13')]:
        assert 3*z<F('1.9')/3 and F('2.05')*z<F(1,3)
        k=1-F('6.25')*z+1-z-F('1.2')*F('1.25')*z
        assert 0<k/2==1-F('4.375')*z<=min(k-(1-z-F('.54')),1-F('2.9')*z)
    print('Every-remainder partition constants passed.')

def square_blocks():
    # Scalar checks for (16). The affine coefficients bound the change
    # in the right side when Z moves over [0,.13].
    z=F('.13')
    B=F('5.5')
    assert B*F('.452')<F('2.5')
    x=F('.5')
    assert F('4.5')-F('16.5')*x**2>0
    assert F('4.5')*x-F('5.5')*x**3+F('2.75')*x**4<2
    assert 1-B*z>z
    # Negative p
    assert 1+F('6.25')+F('1.25')*F('1.2')+F('.2')==F('8.95')
    assert F('8.95')+F('1.2')**2<2*B
    # Positive p below t
    assert 1+2*z+F('6.125')<=F('7.4')
    assert 2+F('7.4')<2*B
    # p=t. Convexity in c, and 42t-4 <= 12t.
    for c in (F(1,3),F(1,2)):
        assert 6*c+8/c-12==7+42*(F('.5')-c)
    assert 42*z<8 and 30*z<=4
    assert 2+7+2*z<2*B
    # p>t
    assert 4*z==F('.52')<F('1.125')
    assert F('3.425')*z<F(2,3)
    print('Resizing inequalities for exact-size blocks passed.')

if __name__=='__main__':
    local()
    compare_table()
    budget()
    partition()
    merge()
    all_remainders()
    square_blocks()
