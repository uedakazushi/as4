"""Exact rational arithmetic with cross-cancellation before multiplication.

Call enable() explicitly in a verifier process. Existing verifiers keep their
original arithmetic unless they opt in. Fraction operands must be reduced;
Fraction's ordinary constructor and all operations below preserve this invariant.

For addition write d1=g*t and d2=g*u, gcd(t,u)=1. If both input fractions
are reduced, the only cancellable factor of n1*u+n2*t in g*t*u divides g.
Products cancel gcd(n1,d2) and gcd(n2,d1) first. Division is the same formula
with the second fraction inverted. These are polynomial-ring identities over QQ.
No parameter specialization, floating point or probabilistic rank is used.
"""
from exact_multivariate_hilbert import Fraction

def finish(K,n,d):
 if not d:raise ZeroDivisionError
 if not n:return K.zero
 lc=d.leading_coefficient()
 return Fraction(K,n/lc,d/lc,False)

def add(a,b):
 b=a.K(b);K=a.K
 if not a:return b
 if not b:return a
 if a.d==b.d:
  n=a.n+b.n
  if not n:return K.zero
  g=n.gcd(a.d)
  return finish(K,n//g,a.d//g)
 g=a.d.gcd(b.d);t=a.d//g;u=b.d//g
 n=a.n*u+b.n*t
 if not n:return K.zero
 h=n.gcd(g)
 return finish(K,n//h,t*(b.d//h))

def mul(a,b):
 b=a.K(b);K=a.K
 if not a or not b:return K.zero
 g1=a.n.gcd(b.d);g2=b.n.gcd(a.d)
 return finish(K,(a.n//g1)*(b.n//g2),(a.d//g2)*(b.d//g1))

def div(a,b):
 b=a.K(b);K=a.K
 if not b:raise ZeroDivisionError
 if not a:return K.zero
 gn=a.n.gcd(b.n);gd=a.d.gcd(b.d)
 return finish(K,(a.n//gn)*(b.d//gd),(a.d//gd)*(b.n//gn))

def enable():
 Fraction.__add__=add;Fraction.__radd__=add
 Fraction.__mul__=mul;Fraction.__rmul__=mul
 Fraction.__truediv__=div
