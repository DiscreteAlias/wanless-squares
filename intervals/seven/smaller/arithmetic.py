"""Exact scalar checks for the smaller comparison."""
from fractions import Fraction as Q
def check(t,lab):
    if not t:raise ValueError(lab)
def passed(t,lab,b):
    check(t>b,lab)
    print(lab,'>',b,'floor at 10^-8', (10**8*t)//1)
x=Q(3,7)
check(x**4*2+3*Q(1,7)**4==Q(165,2401),'target')
check(2*7**4+2*3**4+3==4967,'raw')
for u,w in [('.013','.1'),('.005','.011'),('.1','.22')]:
    check(2*Q(u)*(1+Q(u))<=Q(w),'removal')
p=Q('.004')
W=Q('.789')
check(W>=1-(x-p)/2 and W*Q('1.25')<1,'weight')
check(2*W/(1-W)<8,'positive')
check((1+2*W)/(Q('1.05')-W)<10,'zero')
passed(2-x-x*x-Q('1.05')-Q('.015'),'repair',Q('.322'))
eps=Q('.0011')
check(eps*(1-eps)>Q('.001001'),'split')
L=Q('.427'); H=Q('.429')
check(L<x-eps<x<H and 1/(x-eps)-2<Q('.34'),'smaller parameter')
check((Q('3.34')-3-Q(1,27))/Q('3.34')<Q('.1'),'first cut')
E=Q('.018')*H*H
passed(L*(1-x)-E-x*x,'path',Q('.056'))
C=L**2*(1-2*H)*(3*L-1)
b=(C-6*H**2*E)/(1-L)-(2*H+eps)*E
passed(b,'growth',Q('.0034'))
check(4*b>eps**2,'merge')
print('PASS')
