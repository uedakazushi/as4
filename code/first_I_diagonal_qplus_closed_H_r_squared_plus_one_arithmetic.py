"""Exact actual closed r^2+1 arithmetic over the original n/s/r/ell/k ring.

Only known original AS parent units and nonzero numeric Q(k,r) constants
are inverted. Numeric conjugate norms are used only for constants.
"""
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient

def base_closed():
 c=Closed();a=c.a;n,s,r,l,k=a.C.gens();g=r*r+1;oldred=c.red
 def red(P):
  P=oldred(P);Q,R=divmod(P,g);assert a.bound(a.pmul(Q,g)+R)==P;return R
 c.red=red
 N1=a.bound(r*s*(n-1)-s*s+1);Np=a.bound(s*s+(n-1)*s+1)
 a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,r+1,s-r,N1,Np,k,k-1,k+1]
 def flipr(P):return a.bound(a.C.from_dict({tuple(map(int,mo)):v*(-1)**int(mo[2])for mo,v in P.to_dict().items()}))
 constcache={}
 def constinv(P):
  P=red(P);key=str(P)
  if key in constcache:return constcache[key]
  assert P and all(not mo[0]and not mo[1]and not mo[3]for mo in P.to_dict())
  N,C=c.fieldnorm(P);NC=flipr(N);NN=red(a.pmul(N,NC));assert NN.is_constant()and NN
  Q=red(a.pmul(C,NC))/NN.leading_coefficient();assert red(a.pmul(P,Q))==a.o;constcache[key]=a.bound(Q);return Q
 factors=[];factorproof=[]
 for F in list(a.units):
  if not any(mo[0]or mo[1]for mo in F.to_dict()):continue
  label=max((int(mo[0]),int(mo[1]))for mo in F.to_dict());dd={(0,0,int(mo[2]),0,int(mo[4])):v for mo,v in F.to_dict().items()if(int(mo[0]),int(mo[1]))==label};LC=a.C.from_dict(dd);LCinv=constinv(LC);FM=red(a.pmul(LCinv,F));assert not red(a.pmul(LC,FM)-F)
  factors.append(FM);factorproof.append({'actual_original_parent_AS_unit':str(F),'actual_numeric_closed_r_k_field_leading_coefficient':str(LC),'actual_all_four_embeddings_numeric_inverse':str(LCinv),'actual_monic_parent_AS_unit':str(FM)})
  if all(FM!=U for U in a.units):a.units.append(FM)
 cache={}
 def factor(P):
  P=red(P);key=str(P)
  if key in cache:return cache[key]
  if not P:cache[key]=None;return None
  G=P;counts=[]
  for i,F in enumerate(factors):
   cnt=0
   while any(mo[0]or mo[1]for mo in G.to_dict()):
    Q,R=divmod(G,F);a.bound(Q);a.bound(R);RR=red(R)
    if RR:break
    Q=red(Q);assert not red(a.pmul(Q,F)-G);G=Q;cnt+=1;assert cnt<=100
   if cnt:counts.append([i,cnt])
  if any(mo[0]or mo[1]for mo in G.to_dict()):cache[key]=None;return None
  GI=constinv(G);U=a.o
  for i,cnt in counts:
   for _ in range(cnt):U=a.pmul(U,factors[i])
  a.unit(U);assert not red(a.pmul(G,U)-P);ans=(G,GI,U,counts);cache[key]=ans;return ans
 def unit(P):return factor(P)is not None
 def inv(F):
  ans=factor(F[0]);assert ans is not None;G,GI,U,counts=ans;a.unit(F[1]);return c.norm((red(a.pmul(GI,F[1])),U))
 c.actual_working_unit_monic_factor_proofs=factorproof;c.actual_numeric_field_constant_inverse=constinv
 c.unit=unit;c.inv=inv;c.actual_known_parent_unit_factorisation=factor;c.actual_parent_monic_factors=factors
 def normalize(row,weights):
  D=a.o
  for F in row:D=a.pmul(D//D.gcd(F[1]),F[1])
  a.unit(D);NN=[red(a.pmul(F[0],D//F[1]))for F in row];G=a.z
  for P in NN:
   for h in range(2):G=G.gcd(coefficient(a,P,4,h))
  U=a.o
  for un in a.units:
   while G and not G.is_constant()and not G%un:G=a.bound(G//un);U=a.pmul(U,un)
  a.unit(U);scale=a.norm(D,U);new=[a.poly(a.bound(P//U))for P in NN]
  for F,H in zip(row,new):assert not c.sub(c.mul(F,scale),H)[0]
  return new,[c.mul(scale,F)for F in weights]
 c.normalize=normalize
 return c

def make_closed():
 c=base_closed();a=c.a;factors=c.actual_parent_monic_factors
 def cancel_known(N,D):
  N=c.red(N)
  if not N:return a.Z
  rec=c.actual_known_parent_unit_factorisation(D);assert rec is not None
  beta,betainv,U,counts=rec;N=c.red(a.pmul(N,betainv));left=[]
  for i,count in counts:
   F=factors[i];leftcount=count
   for _ in range(count):
    Q,R=divmod(N,F);a.bound(Q);a.bound(R)
    if c.red(R):break
    Q=c.red(Q);assert not c.red(a.pmul(Q,F)-N);N=Q;leftcount-=1
   if leftcount:left.append([i,leftcount])
  D=a.o
  for i,count in left:
   for _ in range(count):D=a.pmul(D,factors[i])
  a.unit(D);return a.norm(N,D)
 def norm(F):return cancel_known(*F)
 def mul(F,G):
  if not F[0]or not G[0]:return a.Z
  N,D=cancel_known(F[0],G[1]);M,E=cancel_known(G[0],F[1]);return norm((a.pmul(N,M),a.pmul(D,E)))
 def add(F,G):return norm(a.add(F,G))
 c.norm=norm;c.mul=mul;c.add=add;c.sub=lambda F,G:add(F,a.neg(G));c.actual_closed_parent_known_unit_fraction_cancellation=cancel_known
 return c
