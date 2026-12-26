"""Finite checks of the walk, flow and clone arguments. No claim of generality."""
from fractions import Fraction as F
from collections import Counter
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_flow
from scipy.optimize import linear_sum_assignment
if not __debug__: raise RuntimeError("Do not disable assertions")
rng=np.random.default_rng(261226)

def tr(A):
    H=A@A.T
    return int((H*H).sum())

def cycle(n,d):
    return ((np.arange(n)[None,:]-np.arange(n)[:,None])%n<d).astype('int64')

def euclid(n,d):
    if n==d: return np.ones((n,n),dtype='int64')
    if n<2*d: return 1-euclid(n,n-d)
    A=np.zeros((n,n),dtype='int64')
    A[:d,:d]=1
    A[d:,d:]=euclid(n-d,d)
    return A

def mix(D,count,protected=None):
    for _ in range(count):
        i,k=rng.choice(len(D),size=2,replace=False)
        j1=np.flatnonzero(D[i]>D[k])
        j2=np.flatnonzero(D[k]>D[i])
        if protected is not None:
            j1=j1[protected[k,j1]==0]
            j2=j2[protected[i,j2]==0]
        if len(j1) and len(j2):
            j,l=rng.choice(j1),rng.choice(j2)
            D[i,j]=D[k,l]=0
            D[i,l]=D[k,j]=1

def rectangle(D,n,m,d):
    # D is allowed to have deficient lines. Count the three-walk kernels directly.
    B,X,Y,C=D[:n,:m],D[:n,m:],D[n:,:m],D[n:,m:]
    H=1-B
    alpha=d-B.sum(1)
    beta=d-B.sum(0)
    L=F(int(alpha@H@beta),d**4)
    p=F(n+m,2*d)-1
    l=F(n-m,2*d)
    t=1+p-F(int(B.sum()),d**2)
    P=F(int(alpha@alpha),d**3)
    R=F(int(beta@beta),d**3)
    u=p+l
    v=p-l
    upper=1+p**3-(2+p-t)*l*l+2*t*t-(2-p)**2*t+(2-u)*P+(2-v)*R-3*L
    deficit=int(H.sum(1)@H@H.sum(0))-tr(H)
    assert deficit>=0 and upper==F(tr(B)+deficit,d**4)
    for A,W,M,f,g in [(B,X,C,alpha,beta),(B.T,Y.T,C.T,beta,alpha)]:
        r=W.sum(1)
        q=W.sum(0)
        Z=A.T@W
        slack=int((Z*(q-Z)).sum())
        assert slack>=0
        assert int((Z**2).sum())==int(d*(q@q)-f@W@q)-slack
        assert int(((W@M.T)**2).sum())<=int(d*(f@r)-f@W@q)
        s,h=A.shape
        assert slack>=(h-d)*int(q@q)+int(f@W@q)-(s-d)*((h-d)*int(W.sum())+int(f@r))-int(f@(1-A)@g)
    return l,t,p

def walks():
    counts=Counter()
    for d in [5,8,12,16]:
        for q in [2,3,4]:
            n=q*d+d//3
            for i in range(30):
                A=euclid(n,d)
                mix(A,i%11)
                D=A[:n-i%3,:n-(2*i)%5]
                r=d+i%4-2
                c=d+(i//4)%4-2
                l,t,p=rectangle(D,r,c,d)
                counts['all']+=1
                counts['unequal']+=int(l!=0)
                counts['deficient']+=int((D.sum(1)<d).any() or (D.sum(0)<d).any())
                # Remove and rearrange one group to exercise earlier-edge terms.
                if q>2:
                    W=A[d:,d:]
                    l,t,p=rectangle(W,r,c,d)
                    counts['all']+=1
                    counts['unequal']+=int(l!=0)
                    counts['deficient']+=int((W.sum(1)<d).any() or (W.sum(0)<d).any())
                labels1=np.minimum(np.arange(n)//d,q-1)
                labels2=labels1.copy()
                # Moving one endpoint may create a non-optimal partition.
                if i%3==0: labels1[d]=0
                if i%5==0: labels2[d-1]=1
                internal=(labels1[:,None]==labels2[None,:])
                B=A*internal
                X=A-B
                T=np.zeros((q,q),dtype='int64')
                np.add.at(T,(labels1[:,None],labels2[None,:]),X)
                a=X.sum(1); b=X.sum(0)
                rev=int((T*T.T).sum())
                # Collect the walk counts by number of crossings using interpolation.
                c0=tr(B); c4=tr(X)
                c3=(tr(B+X)-tr(B-X))//2
                c2=tr(A)-c0-c3-c4
                assert c3<=4*(int(T.sum(1)@T.sum(0))-rev)
                assert c4<=int(a@X@b)
                j,k=np.nonzero(X)
                v=np.array([X[r,labels2==labels2[s]].sum() for r,s in zip(j,k)],dtype='int64')
                w=np.array([X[labels1==labels1[r],s].sum() for r,s in zip(j,k)],dtype='int64')
                assert c2<=2*int((v*(d-b[k])+w*(d-a[j])).sum())+2*rev
                counts['partition']+=1
                if np.all(a[j]+v<=d) and np.all(b[k]+w<=d):
                    counts['local']+=1
                    lhs=tr(A)-c0+2*d*int(a@a+b@b)
                    rhs=2*d*d*int(X.sum())+3*int(a@X@b)+2*int(v@w)+2*rev+4*(int(T.sum(1)@T.sum(0))-rev)
                    assert lhs<=rhs
    print('Walk counts',dict(sorted(counts.items())))
    A=euclid(30,9)
    assert sum((z:=int(A[i]@A[k]))*(z-1)//2 for i in range(30) for k in range(i))==3834
    print('Endpoint construction at degree 9 and order 30 has 3834 squares.')

def planted(d,n,m,holes):
    """Build an asymmetric high-density corner and complete its margins."""
    N=3*d
    D=np.zeros((N,N),dtype='int64')
    length=min(m,d,m*d//n)-holes
    for i in range(n):
        D[i,np.arange(i*length,(i+1)*length)%m]=1
    def fill(A,width):
        n,m=A.shape
        p=0
        for i in range(n):
            needed=d-int(A[i,:].sum())
            if needed:
                A[i,np.arange(p,p+needed)%(m-width)+width]=1
                p+=needed
    fill(D[:n,:],m)
    fill(D[:,:m].T,n)
    free=d-D[:,m:].sum(0)
    for i in np.argsort(D[n:,:m].sum(1),kind='stable')+n:
        need=d-int(D[i,:].sum())
        j=np.argsort(-free,kind='stable')[:need]
        D[i,m+j]=1
        free[j]-=1
    assert np.all(D.sum(1)==d) and np.all(D.sum(0)==d)
    return D

def local_bounds():
    # Rectangles with a prescribed feasible threshold. No optimality of a
    # selected rectangle is needed for (4) beyond the degree caps.
    counts=Counter()
    for d in [13,17,21,29,35]:
        for n in range(d-3,d+5):
            for m in range(d-3,d+5):
                for rep in range(6):
                    D=planted(d,n,m,rep//2)
                    if rep%2: D=np.delete(np.delete(D,np.arange(n,n+d//2),0),np.arange(m,m+d//3),1)
                    B=D[:n,:m]
                    p=F(n+m,2*d)-1
                    t=1+p-F(int(B.sum()),d**2)
                    if t+max(0,p)/3>F('.13'):continue
                    low=1-F(min(int(B.sum(0).min()),int(B.sum(1).min())),d)
                    high=1-F(max(int(D[n:,:m].sum(1).max()),int(D[:n,m:].sum(0).max())),d)
                    if p==0:
                        if max(low,F(1,3))>min(high,F(1,2)):continue
                    elif not low<=(F(1,3) if p>0 else F(1,2))<=high:continue
                    w=2*t-F(int(D[n:,:m].sum()+D[:n,m:].sum()),d*d)
                    assert w>=0
                    lhs=F(tr(D)-tr(D[n:,m:]),d**4)-1+F('.54')*w
                    rhs=(p**3+(3*p*p+14*p/3-F(4,3)+F('8.3')*t)*t if p>0 else
                         -(1-F('6.25')*t)*t+(1-F('2.25')*t)*p)
                    assert lhs<=rhs
                    counts['total']+=1
                    counts['different_sizes']+=int(n!=m)
                    counts['prior_edges']+=int(w>0)
                    counts['positive']+=int(p>0)
                    counts['negative']+=int(p<0)
                    counts['zero']+=int(p==0)
    print('Local inequality (4)',dict(sorted(counts.items())))

def square_blocks():
    # The second score has its change of slope at p=t, not p=0.
    counts=Counter()
    for d in [13,17,21,29,35]:
        for n in range(d-3,d+5):
            for m in range(d-3,d+5):
                for rep in range(6):
                    D=planted(d,n,m,rep//2)
                    if rep%2: D=np.delete(np.delete(D,np.arange(n,n+d//2),0),np.arange(m,m+d//3),1)
                    B=D[:n,:m]
                    p=F(n+m,2*d)-1
                    t=1+p-F(int(B.sum()),d**2)
                    z=max(t,(3*t+p)/4)
                    if z>F('.13'): continue
                    low=1-F(min(int(B.sum(0).min()),int(B.sum(1).min())),d)
                    high=1-F(max(int(D[n:,:m].sum(1).max()),int(D[:n,m:].sum(0).max())),d)
                    if p==t:
                        if max(low,F(1,3))>min(high,F(1,2)):continue
                    elif not low<=(F(1,3) if p>t else F(1,2))<=high:continue
                    w=2*t-F(int(D[n:,:m].sum()+D[:n,m:].sum()),d*d)
                    E=F(tr(D)-tr(D[n:,m:]),d**4)-1
                    b=t+max(abs(p),t)
                    # (16) is affine in the maximum score Z.
                    for Z in [z,F('.13')]:
                        assert (1-Z)*(p+t-w)-E>=(1-F('5.5')*Z)*b
                    assert 1-F(int(D[:d,:d].sum()),d*d)<=b
                    counts['total']+=1
                    counts['different_sizes']+=int(n!=m)
                    counts['prior_edges']+=int(w>0)
                    counts['above']+=int(p>t)
                    counts['below']+=int(0<=p<t)
                    counts['negative']+=int(p<0)
                    counts['threshold']+=int(p==t)
    print('Resizing inequality (16)',dict(sorted(counts.items())))

def flow():
    # Cast all capacities into integer units of 1/(12d).
    runs=Counter()
    for a,b,d in [(1,1,6),(2,1,9),(3,1,12),(2,2,12),(4,2,18),(5,1,18),(11,1,36)]:
        m=d+a
        D=cycle(m,a)
        factors=[(np.arange(m)+k)%m for k in range(a,a+b)]
        Fmat=np.zeros((m,m),dtype='int64')
        for perm in factors:Fmat[np.arange(m),perm]=1
        mix(D,5*m,Fmat)
        assert (D+Fmat).max()==1
        assert np.all(D.sum(0)==a) and np.all(D.sum(1)==a)
        scale=12*d
        agg=np.zeros_like(D)
        for u in range(m):
            for v in range(m):
                I=np.flatnonzero(1-D[:,v])
                J=np.flatnonzero(1-D[u,:])
                eligible=1-D-Fmat
                Y=np.zeros_like(D)
                for perm in factors:
                    common=(perm[I,None]==J[None,:]).astype('int64')
                    R=1-common.sum(1)
                    S=1-common.sum(0)
                    cap=(12+6*R[:,None]+6*S[None,:])*eligible[np.ix_(I,J)]
                    cap+=(scale-d)*common
                    A=np.zeros((2*d+2,2*d+2),dtype='int64')
                    A[0,1:d+1]=scale-d*(1-R)
                    A[1:d+1,d+1:-1]=cap
                    A[d+1:-1,-1]=scale-d*(1-S)
                    res=maximum_flow(csr_matrix(A),0,2*d+1)
                    assert res.flow_value==A[0].sum()
                    L=res.flow.toarray()[1:d+1,d+1:-1]+d*common
                    assert L.min()>=0 and np.all(L.sum(0)==scale) and np.all(L.sum(1)==scale)
                    Y[np.ix_(I,J)]+=L
                    runs['networks']+=1
                assert Y.max()<=scale and (Y*D).sum()==0
                agg+=Y
        assert np.all(agg[eligible==1]<=scale*b*m)
        runs['marginal_tests']+=1
        # The lower bound needs b/m small. These particular tests also
        # exercise larger b outside (13), so only test it where guaranteed.
        if 12*b*m<=d*d:
            assert np.all(agg[Fmat==1]>=scale*b*m)
            runs['loop_tests']+=1
    print('Independent clone flows',dict(sorted(runs.items())))

def enlargement():
    # Exact corner identity and the analytical filling lower bound, b=1.
    for a,d in [(2,9),(3,12),(3,21),(4,18),(20,63)]:
        m=d+a
        D=euclid(m,a)
        mix(D,2)
        P=D@D.T@D
        Phi=tr(D)
        Delta=m*a**3-Phi
        choose_edge=d>=7*a
        tests=0;checked=0;lin=0;pm=0
        for u in range(m):
            for v in range(m):
                if choose_edge and not D[u,v]:continue
                I=np.flatnonzero(1-D[:,v])
                J=np.flatnonzero(1-D[u,:])
                cost=np.where(D,-10**8,P)[np.ix_(I,J)]
                r,c=linear_sum_assignment(cost,maximize=True)
                assert len(r)==d and not np.any(D[I[r],J[c]])
                Z=np.zeros_like(D)
                Z[I[r],J[c]]=1
                wt=int((P*Z).sum())
                lin+=wt;pm+=int(P[u,v]);tests+=1
                if tests>200 and tests%173:continue
                E=np.block([[D,D[:,v:v+1]],[D[u:u+1,:],np.ones((1,1),dtype='int64')]])
                single=2*int(P[u]@D[u]+P[:,v]@D[:,v])
                assert tr(E)-Phi==single+2*a*a+4*P[u,v]+4*a+1
                prev=tr(E)
                E[:-1,:-1]+=Z
                assert np.all(E.sum(1)==a+1) and np.all(E.sum(0)==a+1)
                quad=0
                for L in [D.T@Z,D@Z.T]:
                    h=int((L*L).sum()); quad+=2*h
                    assert (m*h-a*a*d)*a**3*d*d>=(m*wt-a**3*d)**2
                assert tr(E)-prev>=4*wt+quad
                checked+=1
        assert m*lin>=tests*Delta
        assert pm==(Phi if choose_edge else m*a**3)
        print('Clone degrees',a,d,'weight comparisons',tests,'full corner checks',checked)
if __name__=='__main__':
    walks()
    local_bounds()
    square_blocks()
    flow()
    enlargement()
