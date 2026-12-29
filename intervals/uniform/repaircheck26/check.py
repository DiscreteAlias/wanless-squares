"""Exact inequalities and finite stress tests for the position-based repair.
Run with python3 check.py (standard library, assertions enabled).
The stress examples do not test stability of the smaller optimum.
"""
from fractions import Fraction as F
from itertools import product
if not __debug__:
    raise RuntimeError("Use assertions")

L, V, E, c = map(F, ('.691', '.7', '.00055', '.101'))
s, cap, heavy = map(F, ('.015', '.039', '.037'))
assert F(9,13) - F('.001') > L
assert F(3,4)*L**2 > c
assert E < (cap-s)**2 and E/s < heavy < L
assert L*(L-heavy) > F('.45')
assert 2*V*cap < F('.055')
assert L*(2*L-1) - 2*V*cap - 3*E > F('.20')
assert F('.45') - F('.055') > c and F('.20') > c > F('.055')
assert L*(2*L-1) - F('.055') > c  # weaker v+b bound
assert V+V**2-1-c == F('.089') and 1-L/2 <= F('.655')
for u, v, a, i in product((0, 1),repeat=4):
    assert u*i + v*a - u*a <= (u or v)*(i or a)
print('PASS scalar bounds and rectangle indicators')

# Unnormalized denominator d^4 for T, d^2 for K and mass, d for degrees.
d, r = 100, 70
n = d+r
idx = range(n)
def score(rows):
    masks = [sum(1<<j for j in row) for row in rows]
    return sum((a & b).bit_count()**2 for a in masks for b in masks)
def comp(rows):
    return [set(idx)-row for row in rows]
def degree(rows):
    return ([len(row)-r for row in rows],
            [sum(j in row for row in rows)-r for j in idx])
def kernel(rows, i, j):
    return sum(len(row & rows[i]) for row in rows if j in row)
def block(h):
    return int(h>=r)

def test(name, rows, moves):
    f,g = degree(rows)
    b0 = sum(f)
    assert min(f+g)>=0 and b0 == sum(g) == len(moves) and b0<=E*d*d
    l0 = sum(f[i]*g[j] for i in idx for j in rows[i])
    p0 = sum(x*x for x in f+g)
    T, Tc = score(rows), score(comp(rows))
    xload, yload = [0]*n, [0]*n
    inserted, savings, u, diff, last = set(), 0, 0, 0, 0
    for z,(phase,i,j,k,l) in enumerate(moves):
        a,b=degree(rows)
        e=b0-z
        assert min(a+b)>=0 and sum(a)==sum(b)==e and a[i]>0 and b[j]>0
        old=score(rows)
        if phase=='direct':
            loss=kernel(rows,i,j)
            assert loss <= 2*r*r-c*d*d+2*e+a[i]*b[j]
            rows[i].remove(j)
        else:
            assert all(a[t]*b[w]==0 for t in idx for w in rows[t])
            assert a[k]==b[l]==0 and l not in rows[k]
            price=kernel(rows,k,l)
            loss=kernel(rows,i,l)+kernel(rows,k,j)-price
            assert loss <= 2*r*r+2*e-price
            if phase=='spread':
                assert max(xload[k],yload[l])<s*d
                xload[k]+=1
                yload[l]+=1
                if block(k)==block(l):
                    u+=1
                    savings+=price
                else:
                    diff+=1
            else:
                assert phase=='last' and xload[k]<s*d
                for t,w in product(idx,idx):
                    if a[t] and b[w]:
                        for q in idx:
                            if w in rows[q] and xload[q]<s*d:
                                assert all(m in rows[q] or yload[m]>=s*d for m in rows[t])
                assert loss<=2*r*r+2*e-F('.45')*d*d
                last+=1
            rows[i].remove(l)
            rows[k].remove(j)
            rows[k].add(l)
            inserted.add((k,l))
            assert all(y in rows[x] for x,y in inserted)
        assert old-score(rows) <= 4*loss
    assert degree(rows)==([0]*n,[0]*n)
    assert score(comp(rows))-Tc == (4*(d*d-r*d+r*r)*b0 - 2*(d-r)*p0 -
                                   2*b0*b0+4*l0 - T+score(rows))
    B=sum(block(x)!=block(y) for x in idx for y in rows[x])
    if B<=b0:
        assert savings >= d*d*(F('.20')*u-F('.055')*(B-diff+last))
        # Conditional cost using only the hypothetical lower bound c*B for delta.
        assert F(T-score(rows),4)-c*B*d*d <= (2*r*r-c*d*d)*b0+2*b0*b0+l0
    assert F(T-score(rows),4) <= 2*r*r*b0+2*b0*b0+l0
    print(f'PASS {name}, e*d^2={b0}, same={u}, across={diff}, last={last}, B*d^2={B}')

rows = [{(i+t)%n for t in range(r)} for i in idx]
for j in range(r,r+5):
    rows[0].add(j)
test('direct star',rows,[('direct',0,j,None,None) for j in range(r,r+5)])

# A nearly separated optimizer surrogate. One switch gives a matched
# partition with two crossing entries, one of them added by the repair.
rows = [set(range(r)) for i in range(r)] + [
    {r+(i+t)%d for t in range(r)} for i in range(d)]
rows[0].remove(0)
rows[r].remove(r)
rows[0].add(r)
rows[r].add(0)
moves=[('spread',r+3,0,0,r), ('spread',r+2,r+1,1,1)]
for _,i,j,k,l in moves:
    assert l not in rows[i] and j not in rows[k]
    rows[k].remove(l)
    rows[i].add(l)
    rows[k].add(j)
test('matched pair',rows,moves)

# Last-stage stress test. Row/column 0 each have one excess, with
# 69 light and 2 future heavy neighbors. Exactly four spread transfers
# saturate those heavy lines, then no light-light zero remains.
h = r+2
rows = [set(range(1,h))] + [set(range(r)) for i in range(1,r)]
rows += [{0,r,r+1} | set(range(h,h+r-3)) for i in range(2)]
for i in range(n-h):
    t={h+(i+a)%(n-h) for a in range(r)}
    if i<r-3:
        t.remove(h+i)
        t.remove(h+(i+1)%(r-3))
        t.update((r,r+1))
    rows.append(t)
moves=[]
for z,(k,l) in enumerate(product((r,r+1), repeat=2)):
    i,j=h+74+z,h+67+z
    assert l not in rows[i] and j not in rows[k]
    rows[k].remove(l)
    rows[i].add(l)
    rows[k].add(j)
    moves.append(('spread',i,j,k,l))
moves.append(('last',0,0,1,r))
test('forced last stage under this spread schedule',rows,moves)
