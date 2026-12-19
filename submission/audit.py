"""Exact independent checks on the supply bound and Hessian update."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("run without -O")
p=F(1,4)
for a,b,u,limit in [(1,4,F(13107,100000),F(5,8)),(4,1,F(398,1000),F(10,21))]:
    val=F(3,16)/(u*(1-u))
    deriv=val*(2*u-1)/(u*(1-u))
    margins=[a*(val-1+(v-u)*deriv)+F(8*b,3)*(v-p)+limit for v in (0,1)]
    print('tangent',a,b,'minimum endpoint margin',min(margins))
    assert min(margins)>0
    assert min(margins)<F(1,250)  # Negative control: reduce allowance by .004.
n=rescued=reject=0
for x,y,i,j in product(range(1,20),range(1,20),range(1,9),range(8)):
    r,s,v,w=F(x,4),F(y,4),F(i,9),F(j,3)
    u=1-v
    a,b,d=1/r+w-v*v,-w-v*u,1/s+w-u*u
    det=a*d-b*b
    test=(r*v*v+s*u*u+w*r*s)/(1+w*(r+s))
    assert r*s*det==(1+w*(r+s))*(1-test)
    assert (a>0 and det>0)==(test<1)
    if test<1<=r*v*v+s*u*u:
        rescued+=1
    if det<=0:
        reject+=1
    n+=1
assert min(reject,rescued)>0
print('exact rational matrices',n,'rescued',rescued,'not positive definite',reject)
print('PASS')
