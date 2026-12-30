"""Independent orbit generation, event bitsets and power-to-Bernstein conversion."""
import json, pathlib
if not __debug__:
    raise RuntimeError("Assertions required")
from fractions import Fraction as Q
from math import comb,lcm
from itertools import product
root=pathlib.Path(__file__).resolve().parents[2]/'intervals'/'half-cut'
def read(x):return json.loads((root/(x+'.json')).read_bytes())
# Generate orbit equivalence by adjacent row swaps, and transpose, using flood fill.
todo=set(range(65536))
orbits=[]
while todo:
    w=todo.pop()
    current=[w]
    for v in current:
        u=sum(((v>>(4*j+i))&1)<<(4*i+j) for i,j in product(range(4),repeat=2))
        if u in todo:
            todo.remove(u)
            current.append(u)
        for i in range(3):
            r=(v^(v>>1))&(0x1111<<i)
            u=v^r^(r<<1)
            if u in todo:
                todo.remove(u)
                current.append(u)
    orbits.append((len(current),sum(1<<w for w in current)))
assert len(orbits)==192 and sum(n for n,_ in orbits)==65536
def event(mask,targets):
    # Vectorize boolean truth values for all words as bits in a 65536-bit vector.
    ans=1
    for i in range(16):
        if mask&(1<<i):
            if targets&(1<<i):ans <<= 1<<i
        else:
            ans |= ans << (1<<i)
    return ans
def box(h,w):
    return sum(1<<(4*j+i) for i,j in product(range(h),range(w)))
def tables(mask,p,first,second=0):
    assert p|mask==mask and mask&(first|second)==0
    old=event(mask,p)
    hit=event(mask|first,p|first)
    if second:
        pair=event(mask|second,p|second)
        return [(i,(o&old).bit_count(),(o&hit).bit_count()+(o&pair).bit_count(),(o&hit&pair).bit_count()) for i,(_,o) in enumerate(orbits) if o&old]
    return [(i,(o&old).bit_count(),(o&hit).bit_count()) for i,(_,o) in enumerate(orbits) if o&old]
t=read('tests')
columns=[]
for h,w,p,a,b in t['deg']:
    assert a.bit_count()==1 and 1<<(4*w)<=a<1<<(4*w+h)
    if (h,w)==(4,3):assert not b
    elif (h,w)==(4,2):assert b.bit_count()==1 and 1<<12<=b<1<<16
    elif (h,w)==(3,3):assert b in [8,128,2048]
    else:assert False
    columns.append(('p' if b else 's',tables(box(h,w),p,a,b)))
for p,i,j in t['cap']:
    assert 0<=i<=2 and 0<=j<=2
    columns.append(('k',tables(box(3,3),p,(1<<15)|(1<<(12+i))|(1<<(4*j+3)))))
for p in t['edge']:
    columns.append(('e',tables(box(3,3),p,1<<15)))
for p in t['rect']:
    columns.append(('r',tables(box(2,2),p,box(2,2)<<10)))
assert tuple(len(t[key]) for key in ['deg','cap','edge','rect'])==(426,102,26,6)
rect=event(box(2,2),box(2,2))
size=[n for n,o in orbits]
score=[(o&rect).bit_count() for n,o in orbits]
print('192 orbits and test legality passed')
def read_weights(raw,nz,ie,iz):
    weights=[0]*(426*2*nz+102*2+26*nz+6)
    for i,w in raw:
        assert type(i) is int and type(w) is int and 0<=i<len(weights) and weights[i]==0 and w!=0
        assert w>0 or len(weights)-6-26*nz<=i<len(weights)-6
        weights[i]=w
    ans=[]
    for count,ncopies,pick in [(426,2*nz,ie+2*iz),(102,2,ie),(26,nz,iz),(6,1,0)]:
        ans.extend(weights[count*pick:count*(pick+1)])
        weights=weights[count*ncopies:]
    assert len(ans)==len(columns) and not weights
    return ans
def aggregate(raw,nz,ie,iz,e,z):
    # Signed factors of N^2, N^3, N^4, B in -N^4 sum(w_i test_i), in units of 1e-12.
    out=[[0]*4 for _ in orbits]
    for weight,(kind,data) in zip(read_weights(raw,nz,ie,iz),columns):
        if weight==0:continue
        for i,h,y,*tail in data:
            if kind=='s': terms=0,-h,y,0
            if kind=='p': terms=-h,y,-tail[0],0
            if kind=='k': terms=0,0,y,0;out[i][0]-=h*weight*(1000-z)
            if kind=='e': terms=0,-h,y,0;out[i][0]+=h*weight*e
            if kind=='r': terms=0,0,-y,h
            for j,c in enumerate(terms):out[i][j]+=1000*weight*c
    return out
def mul(*ps):
    a=[1]
    for p in ps:
        tmp=[0]*(len(a)+len(p)-1)
        for i,t in enumerate(a):
            for j,u in enumerate(p):tmp[i+j]+=t*u
        a=tmp
    return a
def mix(*ps):
    return [sum(scale*p[i] for scale,p in ps if i<len(p)) for i in range(max(len(p) for _,p in ps))]
def coefficients(a,b,offset,cost):
    # Ordinary polynomial in segment coordinate, raised by power→Bernstein triangular transform.
    x=[a,b-a];y=[1-a,a-b];m=[1-2*a,2*(a-b)];n=[offset+a,b-a]
    if b<=Q(1,2): B=mix((1,[offset-cost]),(2,mul(x,x,x,x)),(1,mul(x,m,m,m)),(-Q(1,2),mul(m,m,m,m)))
    else:
        assert a>=Q(1,2)
        B=mix((1,[offset-cost]),(1,mul(x,x,x,x)),(1,mul(y,y,y,y)),(1,mul(m,m,m,m)))
    n4=mul(n,n,n,n)
    pieces=[mul(B,n4),mul([-1],n4,n4)]
    for factor in [[1,-1],[0,1]]:
        for poly in [mul(n,n),mul(n,n,n),n4,B]:
            pieces.append(mul(factor,poly))
    assert max(len(p) for p in pieces)<=10
    for j in range(10):
        r=[sum(p[k]*Q(comb(j,k),comb(9,k)) for k in range(min(j+1,len(p)))) for p in pieces]
        d=lcm(*[v.denominator for v in r])
        yield d,[int(v*d) for v in r]
if __name__ == '__main__':
    for name,lo,hi,e0,e1,zs,expected in [
        ('high',45,51,0,395,[105],17608270561),('middle',45,51,30,395,[0,105],247640630),
        ('near',45,50,6,30,[0],341160211),('early',50,51,6,10,[0],19567392),('late',50,51,10,30,[0],147908341)]:
        grid=read(name)
        xs=[Q(x) for x,_ in grid]
        assert xs[0]==Q(lo,100) and xs[-1]==Q(hi,100) and xs==sorted(set(xs)) and Q(1,2) in xs
        minimum=None;count=0
        for ie,e in enumerate([e0,e1]):
            for iz,z in enumerate(zs):
                E=Q(e,1000);Z=Q(z,1000)
                cost= E/4 if name=='high' else Q(221,100)*E*Z if name=='middle' else 2*E**2+Q(16,3)*E**3
                arr=[aggregate(raw,len(zs),ie,iz,e,z) for _,raw in grid]
                for ix,(a,b) in enumerate(zip(xs,xs[1:])):
                    vals=[[10**12*size[i],10**12*score[i],*arr[ix][i],*arr[ix+1][i]] for i in range(len(orbits))]
                    for j,(den,r) in enumerate(coefficients(a,b,2 if name=='high' else 1,cost)):
                        for i,v in enumerate(vals):
                            p=sum(x*y for x,y in zip(v,r))
                            assert p>0
                            cur=(p//(size[i]*den),e,z,str(a),str(b),j,i)
                            if minimum is None or cur<minimum:minimum=cur
                            count+=1
        print(name,count,minimum)
        assert expected==minimum[0]
