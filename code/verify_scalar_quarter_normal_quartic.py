"""Expand a free-associative derivation of a nonzero normal quartic,over the full localized parameter ring."""
import json,sympy as s
from itertools import combinations,product
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1];u=s.Symbol('u');K=s.QQ_I.frac_field(u);ii=K.from_sympy(s.I);D0=s.Poly(u*(1+4*u**4),u,domain=s.QQ_I)
D=json.loads((ROOT/'certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);z=[s.Integer(0)]*18
for j in[3,6,7,17]:z[j]=s.Integer(1)
for j,v in{14:u,15:2*u*u,12:2*u*u,2:-4*u**3,1:4*u**3,9:-1/(2*u*u),0:(1+8*u**4)/(2*u*u),11:2*u,5:2*u}.items():z[j]=v
C=s.zeros(12)
for(a,b),v in zip(combinations(range(12),2),N.T*s.Matrix(z)):C[a,b]=v;C[b,a]=-v
Th=(s.I*C[6:,:6]*C[:6,:6].inv()).applyfunc(s.cancel);pairs=list(combinations(range(4),2));R=s.zeros(6,16)
for j,(a,b)in enumerate(pairs):
 R[j,4*a+b]=R[j,4*b+a]=s.Rational(1,2)
 for k,(a,b)in enumerate(pairs):R[j,4*a+b]+=Th[k,j];R[j,4*b+a]-=Th[k,j]
original=[{(a,b):K.from_sympy(s.cancel(R[j,4*a+b]))for a,b in product(range(4),repeat=2)if R[j,4*a+b]!=0}for j in range(6)]
def unit(e):
 n,d=s.cancel(K.to_sympy(e)).as_numer_denom()
 for expr in[n,d]:
  P=s.Poly(expr,u,domain=s.QQ_I)
  if P.is_zero:return False
  while P.degree()>0:
   g=s.gcd(P,D0)
   if g.degree()==0:return False
   P=P.exquo(g)
 return True
def parse(e):return K.from_sympy(s.sympify(e,locals={'u':u}))
def add(a,b,co=K.one):
 r=dict(a)
 for w,v in b.items():
  x=r.get(w,K.zero)+co*v
  if x:r[w]=x
  else:r.pop(w,None)
 return r
def ctx(a,l=(),r=()):return{tuple(l)+w+tuple(r):v for w,v in a.items()}
def decode(entries):
 out={tuple(w):parse(c)for w,c in entries}
 for c in out.values():assert unit(parse(str(c.denom)))
 return out
proof=json.loads((ROOT/'research_inputs/scalar_quarter_normal_quartic_derivation.json').read_text());G=[];original_indices=[]
for index,rec in enumerate(proof['basis']):
 P=decode(rec['polynomial']);lm=max(P);assert P[lm]==K.one and all(len(w)==len(lm)for w in P)
 source=rec['source']
 if 'original_relation'in source:p=dict(original[source['original_relation']]);original_indices.append(source['original_relation'])
 else:
  a,b,ov=source['overlap'];assert a<index and b<index;la,lb=G[a][1],G[b][1];assert 0<ov<min(len(la),len(lb))and la[-ov:]==lb[:ov];p=add(ctx(G[a][0],r=lb[ov:]),ctx(G[b][0],l=la[:-ov]),-K.one)
 for j,l,r,value in rec['reductions']:
  assert j<index;co=parse(value);assert unit(parse(str(co.denom)));p=add(p,ctx(G[j][0],l,r),-co)
 lc=parse(rec['normalizing_coefficient']);assert unit(lc)and p=={w:lc*c for w,c in P.items()};G.append((P,lm))
assert sorted(original_indices)==list(range(6))
q={(1,0,0,1):K.one,(0,1,1,0):-K.one}
for a,rec in enumerate(proof['normal_quartic_commutators']):
 assert rec['normal_form']==[];p=add(ctx(q,r=(a,)),ctx(q,l=(a,)),-ii)
 for j,l,r,value in rec['reductions']:
  co=parse(value);assert unit(parse(str(co.denom)));p=add(p,ctx(G[j][0],l,r),-co)
 assert not p
# Independently check the finite degree-five Diamond criterion and the nonzero normal form.
def normal(p):
 p=dict(p);out={}
 while p:
  w=max(p);co=p[w];choice=None
  for j,(poly,lm)in enumerate(G):
   for k in range(len(w)-len(lm)+1):
    if w[k:k+len(lm)]==lm:choice=(j,w[:k],w[k+len(lm):]);break
   if choice:break
  if choice:
   j,l,r=choice;p=add(p,ctx(G[j][0],l,r),-co)
  else:out[w]=p.pop(w)
 return out
for i,(P,la)in enumerate(G):
 for j,(Q,lb)in enumerate(G):
  if i!=j:assert not any(la[k:k+len(lb)]==lb for k in range(len(la)-len(lb)+1))
ambiguities=0
for a,(P,la)in enumerate(G):
 for b,(Q,lb)in enumerate(G):
  for ov in range(1,min(len(la),len(lb))):
   if len(la)+len(lb)-ov<=5 and la[-ov:]==lb[:ov]:
    assert not normal(add(ctx(P,r=lb[ov:]),ctx(Q,l=la[:-ov]),-K.one));ambiguities+=1
nq=normal(q);assert nq and max(nq)==(1,0,0,1)and nq[max(nq)]==K.one
counts=[sum(not any(w[k:k+len(lm)]==lm for _,lm in G for k in range(n-len(lm)+1))for w in product(range(4),repeat=n))for n in range(6)];assert counts==[1,4,10,20,35,56]
report={'status':'PASS','scope':'Every u withu(1+4u^4)!=0,including the nine-weight boundary.','quartic':'Q=b*a*a*b-a*b*b*a','normality':'Q*x=i*x*Q for each degree-one generator x','nonzero_witness':'The truncated Diamond normal form has leading word b*a*a*b with coefficient1.','Hilbert_dimensions_through5':counts,'critical_ambiguities_checked':ambiguities,'basis_leading_words':[list(lm)for _,lm in G],'quartic_normal_form':[(list(w),str(c))for w,c in nq.items()],'method':'Independent expansion of each derivation in the free associative algebra;all divisions are units in Q(i)[u,1/(u(1+4u^4))].','limitations':['Regularity of Q as a nonzerodivisor is not asserted.','Koszulity and AS regularity are not inferred from these finite degree checks.']}
(ROOT/'certificates/scalar_quarter_normal_quartic_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: nonzero normal quartic for all parameters;all free-word identities and degree<=5 critical pairs verified')
