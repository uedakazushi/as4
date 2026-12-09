"""A quintic controls the shifted one-sided parent off Aa=1."""
from math import prod
from flint import nmod_poly
from sympy.ntheory.residue_ntheory import sqrt_mod
from flint import fmpq_mpoly_ctx
import verify_first_I_diagonal_direct294_two_ratio_curves as aff
import verify_first_I_strategy293_equal_ratios_empty as sw
from verify_first_I_diagonal_direct290_global_phase_graph import original_data
from verify_first_I_ex286_three_nil_sheets import gcd_many
R=sw.R
n,L,l,s,r,H,k,d=R.gens();I=k*k+1;oo=R.constant(1)
T=fmpq_mpoly_ctx.get(('U','w','t','v','i'));U,w,t,v,i=T.gens();J=i*i+1;o=T.constant(1);z=T.constant(0)
def comp(q):
 out={}
 for m,c in q.to_dict().items():
  e=(m[0],m[5],m[3],m[7],m[6]%2);out[e]=out.get(e,0)+c*(-1)**(m[6]//2)
 return T.from_dict(out)
def system():
 gates=(s,r,H,k,d,k-1,k+1,k-2,k-3,s-1,s+1,H-1,r-1,s-r*H,s-r,s-H,r*H-1,s-r*r*H)
 def cv(q):return sw.strip(q.compose(n,L,l,s,r,H,k,2-k,d),gates)
 fs=[cv(q)for q in aff.rows()];arr=[sw.linear_row(fs[j])for j in (0,1,3)]
 vec=[(-1)**j*sw.det3([x[:j]+x[j+1:]for x in arr]) for j in range(4)]
 B=max(q.degrees()[5]for q in vec);vec=[sw.root2(q,B)for q in vec];g=gcd_many(vec);assert sw.strip(g,sw.endpoint_gates+(k-1,k+1,k-2,k-3)).is_constant()
 p0,p1,p2,V=[q//g for q in vec]
 f=sw.root2(cv(aff.chart(aff.projected_forms()[1])));bag=sw.coeffs(f,(0,1,2));D=max(sum(m)for m in bag)
 f=sum((q*p0**a*p1**b*p2**c*V**(D-a-b-c)for(a,b,c),q in bag.items()),R.constant(0))
 f=sw.strip(f,sw.endpoint_gates+(k-1,k+1,k-2,k-3))
 ff,gg=[comp(q)for q in sw.involution_parts(f)]
 return ff,gg,[p0,p1,p2,V]
def conj(q):return T.from_dict({m:c*(-1)**m[-1]for m,c in q.to_dict().items()})
def norm(q):return q*conj(q)%J
def cut(q,gs):
 for h in gs:
  while q and not q%h:q//=h
 return q
def coeff(q,a,b):
 return T.from_dict({(0,m[1],0,m[3],m[4]):c for m,c in q.to_dict().items()if m[0]==a and m[2]==b})
def rev(q,j):return T.from_dict({m[:j]+(q.degrees()[j]-m[j],)+m[j+1:]:c for m,c in q.to_dict().items()})
p=65537;iv=256;ww=10;vv=173
def scalar(c):return int(c.numerator)*pow(int(c.denominator),-1,p)%p
def mv(poly,xs):
 return sum((scalar(c)*prod(pow(x,e,p)for e,x in zip(m,xs)) for m,c in poly.to_dict().items()),0)%p
def uni(poly,j,xs):
 cs=[0]*(poly.degrees()[j]+1)
 for m,c in poly.to_dict().items():
  cs[m[j]]+=scalar(c)*prod(pow(x,e,p)for idx,(e,x)in enumerate(zip(m,xs))if idx!=j)
 return nmod_poly([c%p for c in cs],p)
def div(a,b):return a*pow(int(b)%p,-1,p)%p
def sample(F,G,vec,RU):
 uniU=uni(RU,0,[0,ww,0,vv,iv]);rr=uniU.factor()[1];assert len(rr)==5 and all(f.degree()==m==1 for f,m in rr)
 raw,_=original_data();check=[]
 for f,_ in rr:
  U0=-int(f[0])%p;x0=[U0,ww,0,vv,iv];f0=uni(F,2,x0);g0=uni(G,2,x0);gc=f0.gcd(g0)
  assert max(f0.degree(),g0.degree())==3 and gc.degree()==1
  t0=-int(gc[0])%p
  for u0 in sqrt_mod(U0,p,all_roots=True):
   a=div(u0*(1+ww),2);b=div(u0*(1-ww),2);tau=u0*t0%p
   ss=div(1+tau,1-tau);rr=div(a+1,a-1);rh=div(b+1,b-1);d0=div(vv*(b-1),a-1);Z0=rh*d0%p
   g=[mv(h,[0,0,0,ss,rr,rh,iv,d0])for h in vec];nn,l1,l2=[div(x,g[3])for x in g[:3]]
   def native(q,jval):return mv(q,[nn,ss,rr,(l1+rr+1)%p,d0,Z0,jval,iv])
   y0=native(raw[10],0);y1=(native(raw[10],1)-y0)%p;Y=div(-y0,y1)
   v0=native(raw[0],Y);assert v0;check.append(v0)
 assert sorted(check)==[1316,3821,12191,18091,23419,27121,38396,47546,49989,51541]

def check():
 F,G,vec=system()
 assert all(0<=m[0]<=m[2]<=3 for q in (F,G) for m in q.monoms())
 units=[w,v,U*(1+w)**2-4,U*(1-w)**2-4]
 RU=cut(F.resultant(G,2)%J,units)
 assert RU.degrees()==(5,14,0,14,1)
 coeffs=[T.from_dict({(0,m[1],m[2],m[3],m[4]):c for m,c in RU.to_dict().items() if m[0]==j}) for j in range(6)]
 assert gcd_many([norm(q)for q in coeffs]).is_constant()
 assert cut(norm(coeff(F,0,0)).gcd(norm(coeff(G,0,0))),[w]).is_constant()
 pieces=[coeff(F,a,b) for a,b in [(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3)]]
 eliminants=[norm(q.resultant(pieces[0],3)%J) for q in pieces[1:]]
 assert cut(gcd_many(eliminants),[w]).is_constant()
 sample(F,G,vec,RU)
 print("PASS. The shifted one-sided open locus and its base image have dimension at most one.")


if __name__=="__main__":
 check()
