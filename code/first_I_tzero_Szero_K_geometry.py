"""Original Szero K-family: a certified AS seed, local flatness and actual normalizer actions.

Generic AS regularity uses the written degreewise bar specialization proof.
No all-closed Koszul or all-closed AS sufficiency claim is made.
"""
from pathlib import Path
import sys,json,time,functools,itertools
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat
from first_I_tzero_Szero_Hunit_exclusion import fresh_Szero_sources
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,NativeQuadraticFunctionField
from first_I_resonant_fzero_uniform_Koszul import echelon

def build_Szero_K_tensors(root):
 st=time.monotonic();hs=S.Symbol('h');B=GaussianMultivariateFunctionField(hs);F=NativeQuadraticFunctionField(B,2);h=F(B(hs));r=F.generator;u=h**3;x=(u+4)/(3*h);y=(4*u+1)/(3*h*h);f=3*r*u/(u+1);z,o=F.zero,F.one;ii=F(B(S.I));V=[z for _ in range(12)];V[1]=2*h;V[3]=-2*o;V[5]=f;V[6]=-o;V[8]=h;V[9]=f/(h*h);V[11]=2*h*(h+y);p=2*f/h;V[7]=x*f+y*V[9]-(x*y+1)*p/4;V[0]=(x*y+3)*p/2-2*x*f-2*y*V[9]
 data=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));pc=fmpq_mpoly_ctx.get(('x','y','t'))
 @functools.cache
 def param(text):return sum((F(int(c.numerator))/int(c.denominator)*x**int(a)*y**int(b)for(a,b,t),c in fmpq_mpoly(text,pc).to_dict().items()if not t),z)
 rows=[[param(text)for text in row]for row in data['linear_rows']];V[2]=-sum((a*V[k]for k,a in enumerate(rows[1])if k!=2),z)*3/2;V[10]=-sum((a*V[k]for k,a in enumerate(rows[2])if k!=10),z);assert all(not sum((a*v for a,v in zip(row,V)),z)for row in rows)
 C=[[z for _ in range(12)]for _ in range(12)]
 for row,(a,b)in zip(data['global_kernel_numerator'],itertools.combinations(range(12),2)):C[a][b]=sum((param(c)*v for c,v in zip(row,V)),z);C[b][a]=-C[a][b]
 L=[[z for _ in range(12)]for _ in range(16)]
 for n,entries in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,x),(2,y/2),(8,y/2)]]):
  for at,a in entries:L[at][n]=a
 for n,(a,b)in enumerate(itertools.combinations(range(4),2)):L[4*a+b][6+n]=ii;L[4*b+a][6+n]=-ii
 LC=[[sum((L[a][k]*C[k][b]for k in range(12)),z)for b in range(12)]for a in range(16)]
 W=[sum((LC[a][k]*L[b][k]for k in range(12)),z)for a in range(16)for b in range(16)]
 # Normalize the first six coefficient columns by their nonsingular SS block.
 aug=[C[a][:6]+[o if a==b else z for b in range(6)]for a in range(6)];rr,pivs=echelon(aug,12,F);assert pivs==list(range(6));inv=[row[6:]for row in rr]
 R=[[sum((LC[a][k]*inv[k][b]for k in range(6)),z)for b in range(6)]for a in range(16)]
 return locals()

def verify_Szero_K_seed(root):
 st=time.monotonic();old,Q,Phi,P=fresh_Szero_sources(root);ctx=fmpq_mpoly_ctx.get(('r','s'));r,s=ctx.gens();mods=[r*r-2,s*s-3];zero=ctx.constant(0);one=ctx.constant(1)
 def red(q):
  for m in mods:q=divmod(q,m)[1]
  return q
 h=2+s;inv=2-s;u=26+15*s;uinv=(9-5*s)/18;assert red(h*inv)==one and red((u+1)*uinv)==one and red(h**3)==u
 x=red((u+4)*inv/3);y=red((4*u+1)*inv*inv/3);f=red(3*r*u*uinv);assert x==y==5
 im=[2*h,zero,-one,h,f,red(f*inv*inv),red(2*f*inv),red(2*h*(h+y)),x,y];assert all(not red(q.compose(*im))for q in Q+Phi);PP=red(P.compose(*im));assert PP==red(-96*u*(u-1)*uinv)
 basis=[one,s,r,r*s];where={(0,0):0,(0,1):1,(1,0):2,(1,1):3};M=fmpq_mat(4,4)
 for j,b in enumerate(basis):
  for m,c in red(PP*b).to_dict().items():M[where[m],j]=c
 norm=M.det();assert norm
 report={'status':'PASS_FRESH_ORIGINAL_KFAMILY_N5_AS_SEED_COORDINATES_AND_PUNIT','h':'2+s','s_square':3,'r_square':2,'x':str(x),'y':str(y),'normalized_V_model':[str(q)for q in im],'P':str(PP),'P_full_QQ_rank4_algebra_norm':str(norm),'all30_original_Q_Phi_zero':True,'all_r_and_s_conjugates_simultaneously_verified':True,'AS_uses_pinned_entire_original_n5_all8_candidate_AS_theorem':True,'seconds':time.monotonic()-st}
 return report

def verify_Szero_K_actions(root,d):
 st=time.monotonic();F=d['F'];B=d['B'];h=d['h'];r=d['r'];V=d['V'];W=d['W'];x=d['x'];y=d['y'];ii=d['ii'];z=F.zero
 pc=fmpq_mpoly_ctx.get(('x','y','t'));data=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'))
 cache={}
 def parameter(txt):
  if txt not in cache:cache[txt]=sum((F(int(c.numerator))/int(c.denominator)*x**int(a)*y**int(b)for(a,b,t),c in fmpq_mpoly(txt,pc).to_dict().items()if not t),z)
  return cache[txt]
 raw=[sum((parameter(q)*v for q,v in zip(row,V)),z)for row in data['reflection_T']];scale=-raw[6];normalized=[v/scale for v in raw]
 def pol(p,H):return sum((F(int(c.numerator))/int(c.denominator)*H**int(ex[0])for ex,c in p.to_dict().items()),z)
 def sub(v,H,sg):
  def base(q):return(pol(q.real,H)+ii*pol(q.imag,H))/pol(q.den,H)
  return base(v.a)+sg*r*base(v.b)
 choices=[]
 for sg in [1,-1]:
  if normalized==[sub(v,1/h,sg)for v in V]:choices.append(sg)
 assert len(choices)==1;sg=choices[0];assert -(raw[1]+2*raw[8])/(4*raw[6])==1/h
 assert sg==1 and scale==-h*h
 perm=[3,2,1,0]
 for a,b,c,e in itertools.product(range(4),repeat=4):
  j=64*a+16*b+4*c+e;k=64*perm[a]+16*perm[b]+4*perm[c]+perm[e];assert W[k]==scale*sub(W[j],1/h,sg)
 family=d['data'];pairs=list(itertools.combinations(range(12),2));fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(fw[pairs[k][0]]+fw[pairs[k][1]])%6 for k in family['compact_free_rows']];gw=[0,5,2,1];assert vc[6]==1
 def weights(v):
  out=set()
  for rpow,leaf in enumerate([v.a,v.b]):
   if not leaf:continue
   dw={4*int(e[0])%6 for e in leaf.den.monoms()};assert len(dw)==1
   for poly in [leaf.real,leaf.imag]:
    out.update((4*int(e[0])+3*rpow-next(iter(dw)))%6 for e in poly.monoms())
  return out
 for k,v in enumerate(V):assert not v or weights(v)=={(vc[k]-vc[6])%6},(k,weights(v),(vc[k]-vc[6])%6)
 for a,b,c,e in itertools.product(range(4),repeat=4):
  v=W[64*a+16*b+4*c+e]
  assert not v or weights(v)=={(gw[a]+gw[b]+gw[c]+gw[e]-vc[6])%6}
 report={'status':'PASS_ACTUAL_ALL_PARAMETER_KFAMILY_D_AND_J_TENSOR_ACTIONS','J_r_sign':sg,'J_scalar_minus_h_squared':scale==-h*h,'J_full_12_coordinate_and_256_tensor_identities':True,'D_q6_full_12_coordinate_and_256_tensor_weights':True,'D_compact_weights':vc,'C_weight':vc[6],'D_tensor_scale':'q','parameter_actions':'D(q):h->q4h,r->q3r; J:h->1/h,r->'+str(sg)+'*r','all_closed_action_scalars_units_on_h_nonzero':scale==-h*h,'seconds':time.monotonic()-st}
 return report

def verify_Szero_K_flattenings(d):
 st=time.monotonic();F=d['F'];W=d['W'];i=d['ii'];z,o=F.zero,F.one
 assert all(W[64*b+16*c+4*e+a]==i*W[64*a+16*b+4*c+e] for a in range(4)for b in range(4)for c in range(4)for e in range(4))
 ctx=fmpq_mpoly_ctx.get(('s',));s,=ctx.gens();zero=ctx.constant(0)
 red=lambda q:divmod(q,s*s-3)[1]
 def special_poly(p):return red(sum((ctx.constant(c)*(2+s)**int(ex[0])for ex,c in p.to_dict().items()),zero))
 def qnorm(q):
  p=red(q);return red(p*p.compose(-s))
 def seednorm(v):
  q=v.norm();nn=q.real*q.real+q.imag*q.imag;dd=q.den*q.den
  a,b=qnorm(special_poly(nn)),qnorm(special_poly(dd));assert a and b and len(a.to_dict())==len(b.to_dict())==1
  return str(next(iter(a.to_dict().values()))/next(iter(b.to_dict().values())))
 def determinant(A):
  A=[row[:]for row in A];n=len(A);det=o
  for j in range(n):
   k=next(k for k in range(j,n)if A[k][j]);
   if k!=j:A[j],A[k]=A[k],A[j];det=-det
   p=A[j][j];det*=p
   for k in range(j+1,n):
    if A[k][j]:
     c=A[k][j]/p;A[k]=[a-c*b for a,b in zip(A[k],A[j])]
  return det
 def rank_minor(A):
  B=[row[:]for row in A];idx=list(range(len(A)));rr=[];cc=[];k=0
  for j in range(len(A[0])):
   a=next((a for a in range(k,len(A))if B[a][j]),None)
   if a is None:continue
   B[k],B[a]=B[a],B[k];idx[k],idx[a]=idx[a],idx[k];p=B[k][j];B[k]=[v/p for v in B[k]]
   for a in range(k+1,len(A)):
    c=B[a][j]
    if c:B[a]=[v-c*w for v,w in zip(B[a],B[k])]
   rr.append(idx[k]);cc.append(j);k+=1
   if k==len(A):break
  v=determinant([[A[a][b]for b in cc]for a in rr]);return {'rank':k,'row_indices':rr,'column_indices':cc,'all_conjugate_seed_minor_norm':seednorm(v)}
 out=[]
 for n in range(5):
  A=[[W[a*4**(4-n)+b]for b in range(4**(4-n))]for a in range(4**n)];out.append(rank_minor(A))
 assert [q['rank']for q in out]==[1,4,6,4,1]
 def ci(v):
  def leaf(q):return type(q)(q.K,q.real,-q.imag,q.den,False)
  return type(v)(v.F,leaf(v.a),leaf(v.b))
 Wc=[ci(v)for v in W]
 assert all(Wc[64*b+16*c+4*e+a]==-i*Wc[64*a+16*b+4*c+e]for a in range(4)for b in range(4)for c in range(4)for e in range(4))
 report={'status':'PASS_ALL_GENERIC_FLATTENINGS_14641_WITH_SEED_UNIT_MINORS_AND_TWISTED_CYCLICITY','twisted_cycle_phase':'i','opposite_Gaussian_phase':'-i','opposite_sign_from_exact_Gaussian_conjugation':True,'flattenings':out,'seconds':time.monotonic()-st}
 return report

def verify_Szero_K_normalization():
 st=time.monotonic();ctx=fmpq_mpoly_ctx.get(('h','I'));h,I=ctx.gens();u=h**3;x=(u+4)*I/3;y=(4*u+1)*I*I/3
 red=lambda q:divmod(q,h*I-1)[1]
 K=16*(x**3+y**3)-3*x*x*y*y-90*x*y+125
 assert not red(K)
 den=16*x*x-3*x*y*y-5*y;num=4*(5*x-y*y)
 assert not red(h*den-num)
 assert str(red(den))
 # Degree four homogeneous map has no base points: W=3H²Z² vanishes only at H=0 or Z=0,
 # and respectively Y=Z4 or X=H4 is nonzero. The inverse proves birationality.
 out={'K_substitution_zero':True,'rational_inverse_identity':True,'inverse_denominator_Laurent':str(red(den)),'degree_four_basepoint_free_map':'[H(H^3+4Z^3):Z(4H^3+Z^3):3H^2Z^2]','irreducibility_uses_written_birational_degree_proof':True,'seconds':time.monotonic()-st}
 return out
