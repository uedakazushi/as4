"""Original n/s/r/ell/k H0 arithmetic with known AS parent units only.
Numeric k inverses are restricted to parent-independent Q(k) constants.
The original physical degree and full k^2 product bounds remain active.
"""
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient

def make_closed():
 c=Closed();a=c.a;n,s,r,l,k=a.C.gens();N1=n*s*r-s*s-s*r-r*r;N2=n*s*r*r-s*s-s*r*r-r**4;a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,r+1,s-r,s-r*r,N1,N2,n*r-r*r-r-1,r*r+1,k,k-1,k+1];factors=[a.bound(F/F.leading_coefficient())for F in a.units if any(mo[0]or mo[1]or mo[2]or mo[3]for mo in F.to_dict())];numericcache={}
 def cinv(P):
  P=c.red(P);assert P and all(not mo[0]and not mo[1]and not mo[2]and not mo[3]for mo in P.to_dict());key=str(P)
  if key in numericcache:return numericcache[key]
  N,C=c.fieldnorm(P);assert N.is_constant()and N;V=a.bound(C/N.leading_coefficient());assert c.red(a.pmul(P,V))==a.o;numericcache[key]=V;return V
 cache={}
 def factor(P):
  P=c.red(P);key=str(P)
  if key in cache:return cache[key]
  if not P:cache[key]=None;return None
  G=P;counts=[]
  for i,F in enumerate(factors):
   cnt=0
   while any(mo[0]or mo[1]or mo[2]or mo[3]for mo in G.to_dict()):
    Q,R=divmod(G,F);a.bound(Q);a.bound(R)
    if c.red(R):break
    Q=c.red(Q);assert not c.red(a.pmul(Q,F)-G);G=Q;cnt+=1;assert cnt<=100
   if cnt:counts.append([i,cnt])
  if any(mo[0]or mo[1]or mo[2]or mo[3]for mo in G.to_dict()):cache[key]=None;return None
  GI=cinv(G);U=a.o
  for i,cnt in counts:
   for _ in range(cnt):U=a.pmul(U,factors[i])
  assert not c.red(a.pmul(G,U)-P);a.unit(U);ans=G,GI,U,counts;cache[key]=ans;return ans
 def unit(P):return factor(P)is not None
 c.unit=unit;c.actual_parent_monic_factors=factors;c.actual_known_parent_unit_factorisation=factor;c.actual_numeric_field_constant_inverse=cinv
 def cancel(N,D):
  N=c.red(N)
  if not N:return a.Z
  rec=factor(D);assert rec is not None;beta,bi,U,counts=rec;N=c.red(a.pmul(N,bi));left=[]
  for i,cnt in counts:
   F=factors[i];lc=cnt
   for _ in range(cnt):
    Q,R=divmod(N,F);a.bound(Q);a.bound(R)
    if c.red(R):break
    Q=c.red(Q);assert not c.red(a.pmul(Q,F)-N);N=Q;lc-=1
   if lc:left.append([i,lc])
  D=a.o
  for i,cnt in left:
   for _ in range(cnt):D=a.pmul(D,factors[i])
  a.unit(D);return a.norm(N,D)
 c.norm=lambda F:cancel(*F)
 def mul(F,G):
  if not F[0]or not G[0]:return a.Z
  N,D=cancel(F[0],G[1]);M,E=cancel(G[0],F[1]);return c.norm((a.pmul(N,M),a.pmul(D,E)))
 c.mul=mul;c.add=lambda F,G:c.norm(a.add(F,G));c.sub=lambda F,G:c.add(F,a.neg(G))
 def inv(F):
  rec=factor(F[0]);assert rec is not None;beta,bi,U,counts=rec;a.unit(F[1]);return c.norm((c.red(a.pmul(bi,F[1])),U))
 c.inv=inv
 def normalize(row,weights):
  D=a.o
  for F in row:D=a.pmul(D//D.gcd(F[1]),F[1])
  a.unit(D);NN=[c.red(a.pmul(F[0],D//F[1]))for F in row];G=a.z
  for P in NN:
   for h in range(2):G=G.gcd(coefficient(a,P,4,h))
  U=a.o
  for un in a.units:
   while G and not G.is_constant()and not G%un:G=a.bound(G//un);U=a.pmul(U,un)
  a.unit(U);scale=a.norm(D,U);new=[a.poly(a.bound(P//U))for P in NN]
  for F,H in zip(row,new):assert not c.sub(c.mul(F,scale),H)[0]
  return new,[c.mul(scale,F)for F in weights]
 c.normalize=normalize;return c
