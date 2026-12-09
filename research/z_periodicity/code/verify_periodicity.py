#!/usr/bin/env python3
"""Exact audit of the period-two AS4 family. No floating point arithmetic.
Run: python code/verify_periodicity.py (SymPy required).
This checks finite identities; the manuscript supplies the homological/geometric proofs.
"""
from functools import lru_cache
from itertools import product, combinations
import json
import sympy as s

lam, t = s.symbols('lambda t')

from nc_rewrite import Reduction, require, clean, addto

# Primal order W<Y<Z<X. Each quadratic coefficient belongs to its start vertex.
pr=[]
for eps in (1,-1):
    pr.append({(3,1):{(1,3):-1,(2,2):1,(0,0):1},
               (3,2):{(2,3):-1,(0,1):eps*lam},
               (3,0):{(0,3):-1,(2,2):1},
               (2,1):{(1,2):-1,(0,0):1},
               (1,0):{(0,1):-1},(2,0):{(0,2):-1}})
A=Reduction(pr)
# Dual order x<y<z<w. Labels correspond to primal X,Y,Z,W, respectively.
dr=[]
for eps in (1,-1):
    dr.append({(0,0):{},(1,1):{},(2,2):{(0,3):-1,(0,1):-1},
               (3,3):{(1,2):-1,(0,1):-1},
               (1,0):{(0,1):1},(2,0):{(0,2):1},(3,0):{(0,3):1},
               (2,1):{(1,2):1},(3,2):{(2,3):1},
               (3,1):{(1,3):1,(0,2):-eps*lam}})
E=Reduction(dr)
A.check_order(); E.check_order()
report={'primal_critical_pairs':A.ambiguities(), 'dual_critical_pairs':E.ambiguities()}
require(report['primal_critical_pairs']==8, 'wrong primal count')
require(report['dual_critical_pairs']==40, 'wrong dual count')

pairs=list(product(range(4),repeat=2))
perm={0:3,1:1,2:2,3:0}
def relmat(rules, dual=False):
    rows=[]
    for leading,rhs in rules.items():
        rel={leading:s.S.One}
        for w,c in rhs.items(): addto(rel,w,-c)
        if dual: rel={tuple(perm[j] for j in w):c for w,c in rel.items()}
        rows.append([rel.get(w,0) for w in pairs])
    return s.Matrix(rows)
for i in range(2):
    r,rd=relmat(pr[i]),relmat(dr[i],True)
    require(r.rank()==6 and rd.rank()==10, 'relation rank')
    require(r*rd.T==s.zeros(6,10), 'duality')
report['orthogonality']='6 x 10 at both starts, over Q[lambda]'

bases={p:list(combinations(range(4),p)) for p in range(5)}
top=(0,1,2,3)
matrices={}
for i in range(2):
    for p in range(5):
        G=s.Matrix([[E.nf(a+b,i).get(top,0) for b in bases[4-p]] for a in bases[p]])
        det=s.factor(G.det())
        require(det in (s.S.One,s.S.NegativeOne), f'pairing not invertible {i,p,det}')
        matrices[f'{i}:{p},{4-p}']={'det':str(det),'matrix':str(G.tolist())}
        if p in (1,3): require(G==s.eye(4)[:,::-1], 'J4 pairing')
        if p==2:
            expected=s.eye(6)[:,::-1]
            expected[4,4]=(-1)**i*lam; expected[5,5]=1
            require(G==expected,'middle pairing')
report['frobenius_pairings']=matrices
# Explicit associative multiplication of the finite dual at every start.
allbasis=[a for p in range(5) for a in bases[p]]
assoc_count=0
for i in range(2):
    for a,b,c in product(allbasis,repeat=3):
        ab=E.nf(a+b,i)
        bc=E.nf(b+c,(i+len(a))%2)
        left={}; right={}
        for w,coef in ab.items():
            for v,z in E.nf(w+c,i).items(): addto(left,v,coef*z)
        for w,coef in bc.items():
            for v,z in E.nf(a+w,i).items(): addto(right,v,coef*z)
        require(clean(left)==clean(right),f'associativity {i,a,b,c}')
        assoc_count+=1
report['dual_associativity_checks']=assoc_count

# Point correspondence; equations are independently read from original relations.
a,b,c,d,aa,bb,cc,dd=s.symbols('a b c d aa bb cc dd')
rels=s.Matrix([a*bb+b*aa-c*cc-d*dd,
               a*cc+c*aa-lam*d*bb,a*dd+d*aa-c*cc,
               b*cc+c*bb-d*dd,b*dd+d*bb,c*dd+d*cc])
p=s.Matrix([t-t**2/2-t**3,-1/(2*t),t,1]); q=p.subs(t,-t)
sub=dict(zip([a,b,c,d,aa,bb,cc,dd],list(p)+list(q)))
f=4*t**5-4*t**3-lam
res=rels.subs(sub, simultaneous=True).applyfunc(s.factor)
require(res==s.Matrix([0,f/(2*t),0,0,0,0]),f'point equations {res}')
report['point_substitution']=[str(x) for x in res]
disc=s.factor(s.discriminant(f,t))
require(s.expand(disc-256*lam**2*(3125*lam**2-1728))==0,'disc')
report['quintic_discriminant']=str(disc)
f1=f.subs(lam,1)
f3=s.Poly(f1,t,modulus=3)
require(s.Poly((t*t+t-1)*(t**3-t*t+t+1)-f1,t,modulus=3).is_zero,'mod 3 factorization')
require(s.Poly(t*t+t-1,t,modulus=3).is_irreducible,'quadratic mod3')
require(s.Poly(t**3-t*t+t+1,t,modulus=3).is_irreducible,'cubic mod3')
g=s.Poly(t**5-t**3-2,t,modulus=7)
r1=s.Poly(t**7-t,t,modulus=7).rem(g)
r2=s.Poly(t**49-t,t,modulus=7).rem(g)
require(s.gcd(g,r1).degree()==0 and s.gcd(g,r2).degree()==0,'irreducibility mod7')
report['mod7_remainders']=[str(r1.as_expr()),str(r2.as_expr())]
report['mod7_irreducible']=bool(g.is_irreducible)
require(report['mod7_irreducible'],'mod7')
alpha,beta,gamma,delta=s.symbols('alpha beta gamma delta')
ob=s.expand(2*t*(t*t-alpha*p[0]-beta*p[1]-gamma*t-delta))
expected=2*alpha*t**4+(2+alpha)*t**3-2*(alpha+gamma)*t**2-2*delta*t+beta
require(s.expand(ob-expected)==0,'projective obstruction')
require(s.Poly(ob,t).coeff_monomial(t**4)==2*alpha,'leading coeff')
require(s.Poly(ob.subs(alpha,0),t).coeff_monomial(t**3)==2,'contradiction')
report['projective_obstruction']=str(ob)
report['status']='PASS: finite exact identities only; see manuscript for complete logical argument'
print(json.dumps(report,indent=2,ensure_ascii=False))
