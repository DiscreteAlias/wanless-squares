"""Exact diagnostics for the stability criterion. Standard Python 3.10+. No external files."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd

if not __debug__:
    raise RuntimeError("Run without -O")

def transpose(B):
    return list(map(list,zip(*B)))

def product_matrix(A,B):
    columns=transpose(B)
    return [[sum(x*y for x,y in zip(r,c) if x and y) for c in columns] for r in A]

def inverse(A):
    n=len(A)
    U=[[F(z) for z in row]+[F(i==j) for j in range(n)] for i,row in enumerate(A)]
    for j in range(n):
        i=next(i for i in range(j,n) if U[i][j])
        U[i],U[j]=U[j],U[i]
        p=U[j][j]
        U[j]=[z/p for z in U[j]]
        for i in range(n):
            if i!=j and U[i][j]:
                p=U[i][j]
                U[i]=[v-p*w for v,w in zip(U[i],U[j])]
    return [row[n:] for row in U]

def circular(n,d):
    return [[int((i+j)%n<d) for j in range(n)] for i in range(n)]

def join(A,B):
    return [row+[0]*len(B) for row in A]+[[0]*len(A)+row for row in B]

def euclidean(n,d):
    if n==d:
        return [[1]*n for _ in range(n)]
    if n>=2*d:
        return join(euclidean(d,d),euclidean(n-d,d))
    return [[1-z for z in row] for row in euclidean(n,n-d)]

def parameters(B):
    assert B==transpose(B)
    n=len(B)
    d=sum(B[0])
    assert all(sum(row)==d for row in B)
    indices=[i for i,row in enumerate(B) if B.index(row)==i]
    a=[B.count(B[i]) for i in indices]
    M=[[B[i][j] for j in indices] for i in indices]
    k=len(M)
    I=inverse(M)
    gram=product_matrix(B,B)
    K=product_matrix(gram,B)
    Q=[sum(z*z for z in gram[i]) for i in indices]
    prices=[sum(x*y for x,y in zip(row,Q))/mult for row,mult in zip(I,a)]
    rs=[[],[]]
    for i,ii in enumerate(indices):
        for j,jj in enumerate(indices):
            rs[B[ii][jj]].append(2*K[ii][jj]-prices[i]-prices[j])
    lo=min(rs[1]);hi=max(rs[0]);g=lo-hi
    H=max(max(rs[1])-(lo+hi)/2,(lo+hi)/2-min(rs[0]))
    return M,a,I,prices,lo,hi,g,H

def binary_test(B):
    M,a,I,prices,*_=parameters(B)
    d=sum(B[0])
    beta=None
    count=equal=0
    if max(a)==1:
        choices=((i in s for i in range(len(M))) for s in combinations(range(len(M)),d))
    else:
        choices=(s for s in product(*(range(m+1) for m in a)) if sum(s)==d)
    for vector in choices:
        v=list(vector)
        q=sum(weight*sum(x*y for x,y in zip(row,v))**2 for row,weight in zip(M,a))
        slack=sum(x*y for x,y in zip(v,prices) if x)-q
        is_row=any(all(x==y*w for x,y,w in zip(v,row,a)) for row in M)
        assert slack>=0 and (slack==0)==is_row
        if slack>0:
            beta=min(slack,beta) if beta is not None else slack
        count+=1
        equal+=int(is_row)
    assert equal==len(M)
    return beta,count,equal

def circular_checks():
    count=pairs=0
    for n in range(4,18):
        for d in range(2,n//2+1):
            B=circular(n,d)
            K=product_matrix(product_matrix(B,B),B)
            assert min(K[0][:d])==d*(d+1)//2
            assert max(K[0][d:])==d*(d-1)//2
            rows=[sum(x<<j for j,x in enumerate(row)) for row in B]
            q0=(2*d**3+d)//3
            beta=q0
            for s in combinations(range(n),d):
                v=sum(1<<i for i in s)
                deficit=q0-sum((v&r).bit_count()**2 for r in rows)
                if v in rows:
                    assert deficit==0
                else:
                    assert deficit>=2*d-2
                    beta=min(beta,deficit)
                count+=1
            assert beta==2*d-2
            T=euclidean(n,d)
            advantage=sum(z*z for row in product_matrix(T,T) for z in row)-n*q0
            if gcd(n,d)==1:
                assert 4*advantage>=d**4
                assert (4*advantage==d**4)==((n,d)==(5,2))
            pairs+=1
    print("Circular checks",pairs,"bases",count,"binary sets")

def radius(B,name,beta):
    n=len(B)
    d=sum(B[0])
    M,a,I,prices,lo,hi,g,H=parameters(B)
    D=min(d,n-d)
    tau=(g-1)/(2*D)
    kappa=min(F(1,2),F(beta,2*D))
    alpha=min(g-2*D*tau,2*kappa)
    norm=max(sum(abs(z) for z in row) for row in I)
    J=1+2*n*norm
    V=7+2*D/tau+(2*H+alpha)/tau**2
    delta=min(tau/2,alpha/(2*J*V))/n**2
    c=alpha/(8*J)
    assert alpha==1 and c>0 and delta>0
    print(name,"beta",beta,"lo",lo,"hi",hi,"H",H,"tau",tau,"J",J,"V",V)
    print("delta",delta,"c",c,"delta approx %.8g"%float(delta))

def direct_example(d):
    l=2*d+1
    B=join(circular(l,d),[[int(i!=j) for i in range(d+1)] for j in range(d+1)])
    M,a,I,prices,lo,hi,g,H=parameters(B)
    beta,count,eq=binary_test(B)
    assert min(a)==max(a)==1
    assert prices==[F(2*d*d+1,3)]*l+[d*d-d+1]*(d+1)
    assert (lo,hi)==(-F((d-1)*(d-2),3),-2)
    z=[-1]+[0]*(l-1)+[1]+[0]*d
    x=[-sum(c*w for c,w in zip(row,z)) for row in I]
    assert sum(x)==0 and x[0]==F(1,d) and x[l]==F(d-1,d)
    H=[[m*y+int(i==j)*z[i] for j,(m,y) in enumerate(zip(row,x))] for i,row in enumerate(M)]
    assert all(sum(row)==0 for row in H)
    tr=lambda A:sum(A[i][i] for i in range(len(A)))
    def trace_word(word):
        value=word[0]
        for matrix in word[1:]:
            value=product_matrix(value,matrix)
        return tr(value)
    coeff=[F(0)]*5
    for bits in product([0,1],repeat=4):
        coeff[sum(bits)]+=trace_word([H if bit else M for bit in bits])
    expected={4:[0,18,-4,-F(7,16)],5:[4,F(118,5),-F(156,25),-F(67,125)]}[d]
    assert coeff[1:]==expected
    print("Direct sum d",d,"binary sets",count,"equalities",eq,"beta",beta,"gap",g)
    print("Trace gain coefficients",*(str(c) for c in coeff[1:]))
    for t in (d*4,d*9,d*15):
        widths=[int(t+d*y) for y in x]
        assert all(F(w)==t+d*y for w,y in zip(widths,x))
        assert sum(widths)==len(B)*t
        assert all(sum(m*w for m,w in zip(row,widths))+d*zz==t*d
                   for row,zz in zip(M,z))
        A=[]
        for i,row in enumerate(M):
            for p in range(widths[i]):
                v=0
                start=0
                for j,y in enumerate(row):
                    if y:v|=((1<<widths[j])-1)<<start
                    if j==i and z[i]:
                        for h in range(d):
                            v^=1<<(start+(h-p)%widths[j])
                    start+=widths[j]
                A.append(v)
        assert all(v.bit_count()==d*t for v in A)
        assert all(sum((v>>i)&1 for v in A)==d*t for i in range(len(A)))
        actual=sum((v&w).bit_count()**2 for v in A for w in A)
        estimate=sum(q*d**i*t**(4-i) for i,q in enumerate(coeff))
        assert actual>=estimate>coeff[0]*t**4
        print("t",t,"direct trace gain",actual-coeff[0]*t**4,"lower bound",estimate-coeff[0]*t**4)

if __name__=="__main__":
    circular_checks()
    E=euclidean(27,10)
    beta,count,eq=binary_test(E)
    print("Euclidean (27,10) count vectors",count,"equality vectors",eq)
    assert beta==10
    radius(E,"Euclidean (27,10)",beta)
    radius(circular(27,10),"Circular (27,10)",18)
    for d in (4,5):
        direct_example(d)
    print("PASS")
