if not __debug__: raise RuntimeError("Assertions must be enabled")
from itertools import combinations

def heaviest(M,d):
  caps=[]
  for S in combinations(range(len(M)),d):
    caps.append(sum(sorted((sum(int(line[i]) for i in S) for line in M),reverse=True)[:d]))
  first=sum(line[:d].count('1') for line in M[:d])
  assert first==max(caps)
  return d*d-first
def example(d):
  assert d in [4,5]
  n=2*d+1
  M=['00'+'1'*(d-2)+'1'+'0'*(d-1)+'1']+['1'*d+'0'*(d+1)]*(d-1)
  for j in range(d):
    M+=['0'*d+('1'*j+'0'+'1'*(d-j-1)+'1' if j<d-2 else '1'*d+'0')]
  M+=['11'+'0'*(d-2)+'0'+'1'*(d-3)+'00'+'1']
  assert len(M)==n
  assert all(len(r)==n and r.count('1')==d for r in M)
  assert all(col.count('1')==d for col in zip(*M))
  c=heaviest(M,d)
  tail=[row[d:] for row in M[d:]]
  e=heaviest(tail,d)
  x=sum(row[-1]=='1' for row in tail[:d])
  y=tail[-1][:d].count('1')
  h=x+y-e
  K=min(d-1,1+e-h)
  print('d,m,c,e,x,y,h,K',d,1,c,e,x,y,h,K)
  print(*M,sep='\n')
  assert h<e and K==2==M[0][:d].count('0')
for d in [4,5]:example(d)
