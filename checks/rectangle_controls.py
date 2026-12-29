"""Targeted edge-count checks independent of the scalar endpoint checker."""
from fractions import Fraction as Q
from itertools import product

def require(ok, why):
    if not ok:
        raise ArithmeticError(why)

def label_controls():
    count=0
    for g in range(2,6):
        for n in range(1,4):
            for shifts in product(range(g),repeat=n):
                # Regular degree n on ng+ng vertices. For each of n
                # shifts add a matching, with a distinct within-group offset.
                side=n*g
                graph=[]
                for i in range(side):
                    line=set()
                    for k,shift in enumerate(shifts):
                        line.add(n*((i//n+shift)%g)+(i+k)%n)
                    graph.append(line)
                x=[[0]*g for _ in range(g)]
                for i,row in enumerate(graph):
                    for j in row:
                        if i//n!=j//n:x[i//n][j//n]+=1
                tau=sum(map(sum,x))
                q=sum(sum(x[i])*sum(x[j][i] for j in range(g)) for i in range(g))
                d2=sum(x[i][j]*x[j][i] for i in range(g) for j in range(g))
                j3=j4=op=0
                for i,row in enumerate(graph):
                    for k,row2 in enumerate(graph):
                        for j,l in product(row&row2,repeat=2):
                            c=[i//n!=j//n,k//n!=j//n,k//n!=l//n,i//n!=l//n]
                            j3+=sum(c)==3
                            j4+=sum(c)==4
                            op+=sum(c)==2 and c[0]==c[2]
                require(op<=2*d2 and j3<=4*(q-d2) and j4<=tau*tau-2*q+d2,
                        (n,g,shifts,op,j3,j4,tau,q,d2))
                count+=1
    print('Crossing-label controls',count)

def local_controls():
    count=both=0
    for d in (28,40,56):
      for x,y in product(range(-2,3),repeat=2):
        r,c=d-x,d-y
        if max(-x,-y)*10>d:continue
        a,b=Q(x,d),Q(y,d)
        bp=max(0,-a,-b)
        holes=set()
        for i in range(r):
            for j in range(max(0,-y)):holes.add((i,(i+j)%c))
        for j in range(c):
            for i in range(max(0,-x)):holes.add(((j+i)%r,j))
        for cutoff in [0,d//4,d//2,3*d//4,d-2]:
            h=holes|{(0,j) for j in range(cutoff)}|{(i,0) for i in range(cutoff)}
            j=Q(len(h),d*d)
            rh=[Q(sum(k==i for k,l in h),d) for i in range(r)]
            ch=[Q(sum(k==i for l,k in h),d) for i in range(c)]
            s,n=max(a,0)+max(b,0),max(-a,0)+max(-b,0)
            k=-2+2*bp+8*(a+b)-8*a*b+2*(1+bp)*(s+2*n)+(9+8*bp)*j
            if a<0 and b<0 and n>j:
                both+=1
                k-=2*(1+bp)*(n/j-1)
            def square(h,b):
                p=b+h
                require(0<=p<=1,'degree')
                return h*(h+min(p,1-p))+max(-b,0)*p
            terms=sum(square(hi,b) for hi in rh)+sum(square(hi,a) for hi in ch)
            old=((-4+8*(a+b)-8*a*b)*j+4*j*j
                +2*(1+bp)*terms/d-3*sum(rh[i]*ch[z] for i,z in h)/(d*d))
            require(old<=k*j,(d,x,y,cutoff,old,k*j))
            count+=1
    print('Local hole charge controls',count,'with strict double-negative correction',both)

label_controls()
local_controls()
