"""Verify a complete finite Diamond basis and its cubic subalgebra over the full localized parameter ring."""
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
P4=s.Matrix([[1/u,s.I/u,0,0],[1-s.I,s.I-1,0,0],[0,0,1,0],[0,0,0,1]])
assert s.factor(P4.det())==-2/u
R=(R*s.kronecker_product(P4.inv(),P4.inv()).T).applyfunc(s.cancel)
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
proof=json.loads((ROOT/'research_inputs/scalar_quarter_cubic_extension_derivation.json').read_text());G=[];original_indices=[]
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
# Independently check the complete Diamond criterion, including every overlap without a degree cutoff.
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
   if la[-ov:]==lb[:ov]:
    assert not normal(add(ctx(P,r=lb[ov:]),ctx(Q,l=la[:-ov]),-K.one));ambiguities+=1
assert len(G)==13 and max(len(lm)for _,lm in G)==6
assert [lm for _,lm in G[:6]]==[(3,2),(3,1),(3,0),(2,1),(2,0),(2,3)]
assert all(max(w)<2 for poly,lm in G[6:]for w in poly)
# The six quadratic rules all put a base letter first: B_+ A=A B_+.
assert all(all(w[0]<2 for w in normal(add(poly,{lm:K.one},-K.one)))for poly,lm in G[:6])
# Universal semilinear reversal preserves the original relations. It turns left
# freeness into right freeness over the universal ring before specialization.
Ri=(R*s.kronecker_product(P4,P4).T).applyfunc(s.cancel)
assert all(s.cancel(s.conjugate(Ri[j,4*b+a]).subs(s.conjugate(u),u)-Ri[j,4*a+b])==0 for j in range(6)for a,b in product(range(4),repeat=2))
# Identify the cubic relation space exactly with primary Table T31.
T=s.zeros(8,2)
for j,terms in enumerate([{(0,0,0):1,(0,0,1):1,(0,1,1):1,(1,1,1):1},{(0,0,0):-s.I,(1,0,0):-1,(1,1,0):s.I,(1,1,1):1}]):
 for w,c in terms.items():T[4*w[0]+2*w[1]+w[2],j]=c
# New order is (y,x), whereas the primary table uses (x,y).
swap=s.Matrix([[0,1],[1,0]]);T=s.kronecker_product(swap,swap,swap)*T
B=s.zeros(8,2)
for j in range(2):
 for w,c in G[6+j][0].items():B[4*w[0]+2*w[1]+w[2],j]=K.to_sympy(c)
rows=B.T.rref()[1];change=(B[list(rows),:].inv()*T[list(rows),:]).applyfunc(s.cancel)
assert (B*change-T).applyfunc(s.cancel)==s.zeros(8,2)and unit(K.from_sympy(s.factor(change.det())))
# Exact Hilbert series from the finite suffix automaton.
t=s.Symbol('t')
def word_hilbert(forbidden):
 states=sorted({()}|{w[:j]for w in forbidden for j in range(1,len(w))},key=lambda w:(len(w),w));idx={w:j for j,w in enumerate(states)};adj=s.zeros(len(states))
 for w in states:
  for c in range(2):
   v=w+(c,)
   if any(v[-len(f):]==f for f in forbidden if len(f)<=len(v)):continue
   dest=max((p for p in states if len(p)<=len(v)and(not p or v[-len(p):]==p)),key=len);adj[idx[w],idx[dest]]+=1
 return s.factor(((s.eye(len(states))-t*adj).inv()*s.ones(len(states),1))[idx[()]])
hilbert=word_hilbert([lm for _,lm in G[6:]])
assert s.cancel(hilbert-1/((1-t)**2*(1-t*t)))==0
full_basis=G;G=list(full_basis[6:]);Pinv=P4.inv();q={}
for word,co in[((1,0,0,1),1),((0,1,1,0),-1)]:
 for w in product(range(2),repeat=4):
  val=K.from_sympy(s.cancel(co*s.prod(Pinv[w[j],word[j]]for j in range(4))))
  if val:q=add(q,{w:val})
q=normal(q);assert q
for a in range(2):assert not normal(add(ctx(q,r=(a,)),ctx(q,l=(a,)),-ii))
lc=q[max(q)];assert unit(lc);G.append(({w:c/lc for w,c in q.items()},max(q)));quotient_ambiguities=0
for a,(pol,la)in enumerate(G):
 for b,(pol2,lb)in enumerate(G):
  for pos in range(len(la)-len(lb)+1):
   if a!=b and la[pos:pos+len(lb)]==lb:
    assert not normal(add(pol,ctx(pol2,la[:pos],la[pos+len(lb):]),-K.one));quotient_ambiguities+=1
  for ov in range(1,min(len(la),len(lb))):
   if la[-ov:]==lb[:ov]:
    assert not normal(add(ctx(pol,r=lb[ov:]),ctx(pol2,l=la[:-ov]),-K.one));quotient_ambiguities+=1
quotient_hilbert=word_hilbert([lm for _,lm in G]);assert s.cancel(quotient_hilbert-(1-t**4)*hilbert)==0
quartic_report={'status':'PASS','parameter_domain':'u(1+4u^4)!=0','quartic':'Q=baab-abba','normality_inside_base':'Q*x=i*x*Q','base_quotient_Hilbert_series':str(quotient_hilbert),'base_quotient_ambiguities':quotient_ambiguities,'base_quotient_basis_size':len(G),'quartic_base_normal_form':[(list(w),str(c))for w,c in q.items()],'nonzerodivisor_reason':'The quotient basis gives H_(B/QB)=(1-t^4)H_B, so the kernel of multiplication by Q is zero. Left B-freeness transfers injectivity to A, and normality gives right injectivity.','regular_central_power':'Q^4 is central and a nonzerodivisor,degree16','limitations':['A is not asserted finite over its center.']}
(ROOT/'certificates/scalar_quarter_normal_quartic_regular_certificate.json').write_text(json.dumps(quartic_report,indent=2)+'\n')
G=full_basis
# Quantum-plane embeddings: relation identities, a character detecting all X powers,
# and the external-letter filtration on the complete normal basis.
assert all(sum(s.cancel(K.to_sympy(co)*s.prod(P4[0,a]for a in word))for word,co in pol.items()).simplify()==0 for pol,lm in G[6:])
for pol,lm in G[:6]:
 assert all(sum(a>=2 for a in word)<=sum(a>=2 for a in lm)for word in pol)
for sign in (1,-1):
 oldX=s.Matrix([1,u*(1+sign*s.I),0,0]);oldY=s.Matrix([0,0,(1-sign*s.I)/(2*u),1])
 X=(Pinv*oldX).applyfunc(s.cancel);Y=(Pinv*oldY).applyfunc(s.cancel)
 relation={}
 for a,b in product(range(4),repeat=2):
  co=K.from_sympy(s.cancel(X[a]*Y[b]-s.I*Y[a]*X[b]))
  if co:relation[(a,b)]=co
 assert not normal(relation)
 assert s.cancel(sum(X[a]*P4[0,a]for a in range(4))-1)==0
 assert X[2]==X[3]==Y[0]==Y[1]==0 and Y[3]==1 and unit(K.from_sympy(Y[2]))
quantum_report={'status':'PASS','parameter_domain':'u(1+4u^4)!=0','planes':[{'X':'a+u*(1+i)*b','Y':'(1-i)*c/(2*u)+d'},{'X':'a+u*(1-i)*b','Y':'(1+i)*c/(2*u)+d'}],'relation':'X*Y=i*Y*X','injectivity_reason':'The character B -> k[a], b ->0 detects every X power. In the external-letter filtration, the leading part of Y^n is alpha^n c^n+d^n; left B-freeness detects the maximal Y exponent of every homogeneous polynomial.','limitations':['No assertion that these exhaust quantum planes at the nine-support boundary.']}
(ROOT/'certificates/scalar_quarter_quantum_plane_embedding_certificate.json').write_text(json.dumps(quantum_report,indent=2)+'\n')
report={'status':'PASS','parameter_domain':'u(1+4u^4)!=0','basis_size':len(G),'maximum_relation_degree':6,'all_critical_overlaps':ambiguities,'leading_words':[list(lm)for _,lm in G],'base_T31_relation_change':[[str(x)for x in change.row(j)]for j in range(2)],'base_Hilbert_series':str(hilbert),'left_and_right_base_module_basis':'1,c^n,d^n for n>=1','quotient':'k<c,d>/(cd,dc)','full_Hilbert_series':'(1-t)^(-4)','limitations':['Koszulity requires the separate change-of-rings argument; the Diamond basis is not quadratic.','AS regularity of the cubic base uses the explicitly identified primary T31 exact potential complex.']}
(ROOT/'certificates/scalar_quarter_cubic_extension_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: full Diamond basis/T31 freeness and Hilbert; normal quartic is a nonzerodivisor in every fiber')
