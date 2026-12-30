"""Independent integer checks of the delicate five- and six-below comparisons.

Run python3 -I -B check_five_six.py /path/to/repository/checks
The only inputs are five-scores.txt, six-below.txt and six-below-detail.txt.
All prior scores and excesses are recalculated before comparison. This
check does not regenerate the list or verify the mathematical lemmas.
All calculations use unbounded Python integers.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys

cache = lru_cache(maxsize=None)


def F(n, d):
    ans = 0
    while d:
        n -= d
        ans += d**4
        if n < d:
            n, d = d, n
    return ans


def quarter(d, t, j):
    assert 2 <= t and 4*t <= d*d
    return min(2*j*(d*d-t), 2*j*t*(d*d+2*t)//(d*d))


@cache
def first(d, t):
    """Two whole-line replacement thresholds. Scan every exterior degree."""
    def evaluate(limit):
        peak = []
        for low in (True, False):
            top = d//2 if low else d-1

            @cache
            def side(a, b, reverse):
                if not low and t >= d and a >= limit:
                    return 2*(d*d-t)-a
                cap = min(d-b, d-(t+d-1)//d, t+1-a)
                if not low and reverse:
                    cap = min(cap, (d-1)//2)
                return max(2*((d-a)*g + a*(d-g) + t-a*b) + a*g
                           + (2*a*(b-g) if low else 0) for g in range(1, cap+1))

            for a, b in product(range(1, top+1), repeat=2):
                if a+b <= t+1:
                    peak.append(2*d*(a+b)-3*a*b + side(a,b,False) + side(b,a,True))
        return t*(max(peak)-4*d*d+2*t)
    return min(quarter(d,t,t), evaluate(d-1), evaluate(d-2))


@lru_cache(maxsize=65536)
def line(d, width, p, a, b, cap, L, lam):
    # Adjacent and four-crossing walks, with the next rectangle bound L.
    return max(2*((d-2*a)*g + a*min(g,b) + min(p*min(width,d-g), d*d-L))
               + (p-lam)*g for g in range(1,cap+1))


@lru_cache(maxsize=8192)
def corners(d, t, width, p, q, G, H, A, B, L, lam, nu):
    best = [-10**15]*4
    for a in range(1,A+1):
        for b in range(1,min(B,t+1-a)+1):
            h = 2*d*(a+b)-3*a*b-max(0,a*b-t)-nu//a-nu//b
            g, k = min(G,d-b,t+1-a), min(H,d-a,t+1-b)
            best[0] = max(best[0],h)
            if g:
                X = line(d,width,min(a,p),a,b,g,L,lam)
                best[1] = max(best[1],h+X)
            if k:
                Y = line(d,width,min(b,q),b,a,k,L,lam)
                best[2] = max(best[2],h+Y)
            if g and k:
                best[3] = max(best[3],h+X+Y-4*a*b)
    assert min(best) > -10**10
    return best


def plane(V,t,x,y):
    """Minimize affine majorants of the four corner values, avoiding overlap."""
    a,b,c,e = V
    return min(t*max(a,b-r,c-s,e-r-s)+x*r+y*s
               for r,s in product((b-a,e-c),(c-a,e-b)))


@cache
def intermediate(d,t,K,L):
    G = d-(t+d-1)//d
    a,b,c,e = corners(d,t,d,K,K,G,G,d,d,L,0,0)
    assert b == c
    # Twice an affine majorant at the number 0, 1 or 2 of active ratios.
    return [(t*max(2*a,2*b-r,2*e-2*r),r)
            for r in (2*(b-a),e-a,2*(e-b))]


@cache
def internal(d,t,large):
    limit = d if large else d-1
    return max(2*d*(a+b)-3*a*b-max(0,a*b-t)
               for a,b in product(range(1,limit+1),repeat=2) if a+b<=t+1)


def advance(d,m,k,states,K,L):
    """Store spare trace δ = d² times edges minus the required trace.
    Prefix maxima over t allow every transition without resampling (t,j).
    """
    out = {}

    @cache
    def pref(t,j,large):
        w = t+j
        base = 2*t*t-4*d*d*t
        walk = base+w*w+min(a+b*w for a,b in intermediate(d,t,K,L))//2
        kernel = base+t*internal(d,t,large)+(2*(d*d-t)-1)*w
        score = min(walk,kernel,quarter(d,t,j))-d*d*j
        if t == max(2,abs(j)):
            return score
        return max(score,pref(t-1,j,large))

    for c,spare in states.items():
        n = (k*d+m)*d-c
        assert n > 0
        u = spare//n
        assert 4*u <= d*d
        for r in range(max(0,c-u), c+u+1):
            j = r-c
            last = min(u,c+r)
            if last < max(2,abs(j)):
                continue
            # For j<=0 and t<=c use the larger hole limit d. Since the
            # kernel is nondecreasing in that limit, the smaller prefix
            # can safely cover that interval too when taking the maximum.
            val = pref(last,j,False)
            if j<=0 and min(c,u)>=max(2,abs(j)):
                val = max(val,pref(min(c,u),j,True))
            out[r] = max(out.get(r, -10**15),spare+val)
    pref.cache_clear()
    return out


@cache
def history(d,m,last,K,L):
    D = m*d**3-F(d,m)
    states = {}
    for k in range(last,1,-1):
        states = advance(d,m,k,states,K if k==2 else d,L if k==2 else 0)
        if k>=3 or last==2:
            for t in range(2,1+D//((k*d+m)*d)):
                states[t] = max(states.get(t,-10**15),D+first(d,t)-d*d*t)
    return {c: spare-D+d*d*c for c,spare in states.items()}


def schedules(root):
    def load(file, end):
        groups = Counter()
        for row in (root/file).read_text().splitlines():
            fields = row.split()
            assert len(fields)==(14 if end==22 else 10)
            d,s,start = map(int,fields[:3])
            stop = int(fields[10]) if end==22 else (2 if start==2 else end)
            assert start==(2 if stop==2 else 3)
            groups[d,d-s,stop] += 1
        return groups

    for shortfall, end, file in [(5,18,'five-scores.txt'),(6,22,'six-below.txt')]:
        expected = Counter((d,d-shortfall,k) for d in range(shortfall+1,22*shortfall)
                           if 3*(d-shortfall)>d for k in (2,end))
        if shortfall==5:
            expected.update((d,5,2) for d in range(10,15))
        else:
            expected.update((d,m,k) for d in range(1,17) for m in range(1,d)
                            if 3*m>d and d-m>6 for k in (2,d-1))
            expected[17,6,2] += 1
        assert expected == load(file,end)
        triples = Counter()
        for (d,m,stop),copies in expected.items():
            for q in range(2 if stop==2 else 3,stop+1):
                triples[d,m,q] += copies
        n = sum(triples.values())
        assert (n,len(triples))==((1739,1738) if shortfall==5 else (2735,2735))
        assert {key for key in triples if triples[key]>1} == (
            {(10,5,2)} if shortfall==5 else set())
        exceptions = []
        for d,m,k in expected:
            D = m*d**3-F(d,m)
            assert 0 <= 4*D < d**3*(2*d+m)
            # Common slope 3d²/4 gives S<=3d²c/4 through every earlier
            # quarter-limited step. This proves all preterminal guards by
            # induction. For the remaining final guards, run the full DP.
            if 4*D > d**3*(d+m):
                for c,S in history(d,m,k,d,0).items():
                    bound = (D+S-d*d*c)//((d+m)*d-c)
                    if 4*bound>d*d:
                        exceptions.append((d,m,k,c,bound))
        assert sorted(exceptions)==([] if shortfall==5 else
                   [(15,9,2,2,57),(16,10,2,2,66),(17,11,2,2,74)])
        print('Shortfall',shortfall,'groups',sum(expected.values()),'inputs',n,
              'distinct',len(triples),'nonquarter final states',sorted(exceptions),flush=True)


def pack(n,G):
    q,r=divmod(n,G)
    return q*G**2+r**2


def linked(d,m,c,e,h,f,y):
    K = min(c,d-1,m+e-y)
    G = max(g for g in range(1,d) if d*(d-g)>=c and
            (g<=d-m+f or (g<=e-h and m*(d-g)>=h)))
    return min(c*(6*c-4*d*d+corners(d,c,d,K,K,G,G,K,K,e,lam,nu)[3])
               + 2*lam*pack(c,G)+2*d*nu
               for lam in (0,d//2,d,2*d) for nu in (0,d,3*d//2,2*d,4*d,6*d))


def trace_ordered(rs):
    return sum((2*i+1)*r*r for i,r in enumerate(reversed(rs)))


@cache
def lists(m,n):
    return tuple(rs for rs in combinations_with_replacement(range(m+1),m)
                 if sum(rs)==n)


@cache
def shape(d,m,n,x,G,column,lam,mu,k):
    """Twice the contribution of one shore including half of T(C).
    For positive price the largest possible sum of squares under degree
    caps is bounded by filling descending caps (prefix-sum majorization)."""
    assert lam>=0 and mu>=0 and 0<=k<=m
    def choices():
        for rs in lists(m,n):
            left, moment = x,0
            for r in rs:
                g = min(left,G,d-r)
                left -= g
                moment += g*g
            if not left:
                dual = -sum(rs[m-k:]) if column else sum(min(k,r) for r in rs)
                yield trace_ordered(rs)+2*(lam*moment+mu*dual)
    return max(choices())


def terminal(row,kind):
    d,s,group,c,e,h,f,x,A,B = row
    m,y = d-s,e+h-x
    assert c+h==s*m+f and 0<=f<=m*m and min(A,B)*d>=e and A+B<=e+1
    assert 0<y<=x<=min(e,s*m+f) and y>=e-c
    assert x<=m*(d-B) and y<=m*(d-A) and max(A+x,B+y)<=m+e
    G,H = min(d-B,x,s+f),min(d-A,y,s+f)
    T = min((m*m-f)**2,m**4-f*(4*m*m-2*m*(f+1)+f))
    prices = (0,d//2,d,2*d)
    fees = (0,d,2*d,3*d,4*d,6*d,8*d,12*d)
    if kind=='paper' and group==2:
        prices += (d//4,3*d//4)
        if m<=6:
            T = min(T,max(map(trace_ordered,lists(m,m*m-f))))
    if kind=='alternate':
        if group==3:
            prices, fees = (-d,), (4*d,)
        else:
            prices = (d//4,3*d//4)
    bounds = []
    for lam in prices:
        if lam<0:
            # Cauchy on all m exterior lines. The price has negative sign.
            repaid = T + lam*(x*x+y*y)//m
        elif kind=='alternate':
            mu,k = (10,5) if c==43 else (0,0)
            # Sum of largest k column degrees of C cannot exceed the sum
            # of row degrees truncated to k. Add mu times the slack.
            repaid = (shape(d,m,m*m-f,x,G,True,lam,mu,k)
                      + shape(d,m,m*m-f,y,H,False,lam,mu,k))//2
        else:
            repaid = T+lam*(min(pack(x,G),s*x+G*f)+min(pack(y,H),s*y+H*f))
        for nu in fees:
            V = corners(d,e,m,min(x,m),min(y,m),G,H,A,B,0,lam,nu)
            bounds.append(plane(V,e,x,y)+2*d*nu+repaid)
    return 2*e*e-4*d*d*e+4*x*y-F(d,m)+min(bounds)


def controls():
    for c,before,after,gap in ((19,460,-653,33),(20,522,-532,76)):
        row = (13,5,3,c,39,39,c-1,39,3,3)
        assert history(13,8,18,13,0)[c]==before
        assert history(13,8,18,8,0)[c]==after
        tail = terminal(row,'old')
        assert before+tail==gap and after+tail<0
        print('Five-below c',c,'support off/on',before+tail,after+tail,flush=True)


def retained(root):
    data = [tuple(map(int,line.split())) for line in
            (root/'six-below-detail.txt').read_text().splitlines()]
    assert len(set(data))==len(data)==213
    scores, alternative = defaultdict(list),defaultdict(list)
    for values in data:
        assert len(values)==13
        row = values[:10]
        old,gap,revised = values[10:]
        d,s,group,c,e,h,f,x,A,B = row
        m,y = d-s,e+h-x
        common = quarter(d,e,c)
        if group==2:
            prior = min(common,first(d,c),linked(d,m,c,e,h,f,h))
            new = min(prior,linked(d,m,c,e,h,f,y))
            alt = first(d,c)
        else:
            assert group==3 and d in range(26,30) and s==6 and m+e-h>=d
            assert e>=d*d//6
            prior = min(common,history(d,m,22,d,0)[c])
            new = min(prior,history(d,m,22,d,d*d//6)[c])
            alt = prior
        assert (prior,new)==(old,revised)
        assert prior+terminal(row,'old')==gap>=0
        corrected = new+terminal(row,'paper')
        independent = alt+terminal(row,'alternate')
        assert max(corrected,independent)<0
        scores[group].append(corrected)
        alternative[group,d].append(independent)
    assert {g:(len(v),max(v)) for g,v in scores.items()}=={2:(13,-29),3:(200,-1891)}
    assert {k:max(v) for k,v in alternative.items()}=={
        (2,15):-778,(2,16):-28,(3,26):-1437,(3,27):-1084,
        (3,28):-712,(3,29):-833}
    print('Six-below supplied rows and maximum recomputed corrected excess',
          [(g,len(v),max(v)) for g,v in scores.items()])
    print('Alternate maximum excess by group and degree',
          {k:max(v) for k,v in alternative.items()})


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    root = Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
    schedules(root)
    controls()
    retained(root)
