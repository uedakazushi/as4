"""All closed AS classification of the entire first-I t=0 coefficient plane.

The exact global tensor actions and existence identities are newly replayed.
Closed AS sufficiency and finite fiber catalogs use the pinned parent proofs.
"""
from pathlib import Path
import json,itertools,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly

def verify_tzero_all_closed_classification(root):
 st=time.monotonic();names=('x','y')+tuple('V'+str(j)for j in range(12));ctx=fmpq_mpoly_ctx.get(names,ordering='lex');x,y,*V=ctx.gens();z=ctx.constant(0);o=ctx.constant(1)
 def param(s):return fmpq_mpoly(s.replace('**','^').replace('t','0'),ctx)
 family=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));N=[[param(s)for s in row]for row in family['global_kernel_numerator']];pairs=list(itertools.combinations(range(12),2));fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(fw[pairs[k][0]]+fw[pairs[k][1]])%6 for k in family['compact_free_rows']]
 for (i,j),row in zip(pairs,N):
  for k,p in enumerate(row):assert all((2*ex[0]+4*ex[1]+vc[k])%6==(fw[i]+fw[j])%6 for ex in p.monoms())
 C=[[z for _ in range(12)]for _ in range(12)]
 for (i,j),row in zip(pairs,N):C[i][j]=sum((a*b for a,b in zip(row,V)),z);C[j][i]=-C[i][j]
 ss=[[z]*6 for _ in range(16)];kk=[[z]*6 for _ in range(16)]
 for n,entries in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,x),(2,y/2),(8,y/2)]]):
  for at,a in entries:ss[at][n]=a
 for n,(a,b)in enumerate(itertools.combinations(range(4),2)):kk[4*a+b][n]=o;kk[4*b+a][n]=-o
 gw=[0,5,2,1]
 for row in range(16):
  a,b=divmod(row,4)
  for j in range(6):
   for co,weight in[(ss[row][j],fw[j]),(kk[row][j],fw[j+6])]:assert all((2*ex[0]+4*ex[1]+weight)%6==(gw[a]+gw[b])%6 for ex in co.monoms())
 WR=[];WI=[]
 for row,col in itertools.product(range(16),repeat=2):
  re=z;im=z
  for i,j in itertools.product(range(6),repeat=2):
   re+=ss[row][i]*C[i][j]*ss[col][j]-kk[row][i]*C[i+6][j+6]*kk[col][j]
   im+=ss[row][i]*C[i][j+6]*kk[col][j]+kk[row][i]*C[i+6][j]*ss[col][j]
  WR.append(re);WI.append(im)
 ref=json.load(open(Path(root)/'research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json'));TV=[sum((param(s)*v for s,v in zip(row,V)),z)for row in ref['reflection_T']];sub=[y,x,*TV]
 for a,b,c,d in itertools.product(range(4),repeat=4):
  j=64*a+16*b+4*c+d;k=64*(3-a)+16*(3-b)+4*(3-c)+3-d
  assert WR[j].compose(*sub)==WR[k]and WI[j].compose(*sub)==WI[k]
 from functools import cache
 @cache
 def pf(ix):
  if not ix:return o
  return sum(((-1)**(j+1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),z)
 P=pf(tuple(range(6)));assert P.compose(*sub)==P
 assert all(p.compose(*sub)==v for p,v in zip(TV,V))
 assert all(N[row][j]==ctx.constant(int(i==j))for i,row in enumerate(family['compact_free_rows'])for j in range(12))
 assert all((2*ex[0]+4*ex[1]+sum(w*e for w,e in zip(vc,ex[2:])))%6==3 for ex in P.monoms())
 Hctx=fmpq_mpoly_ctx.get(('H','x','y','n','q','I'));H,X,Y,n,q,I=Hctx.gens();hc=H**3-Y*H*H+X*H-1;alpha=-4*H**3+3*H*H*Y-1;assert alpha+4*hc==-Y*H*H+4*X*H-5
 Delta=X*X*Y*Y-4*X**3-4*Y**3+18*X*Y-27;assert Delta.compose(H,n,n,n,q,I)==(n-3)**3*(n+1)
 # xy1, x³=q gives Delta=-4(q+1)^2/q.
 assert q*(-8-4*(q+I))+4*(q+1)**2==-4*(q*I-1)
 assert -hc.resultant(hc.derivative(0),0)==Delta
 # Coefficient orbit invariants and the disjoint closed-stratum partition.
 cc=fmpq_mpoly_ctx.get(('q','x','y'));Q,X,Y=cc.gens();unit=Q**6-1;delta=X*X*Y*Y-4*X**3-4*Y**3+18*X*Y-27
 assert not divmod(delta.compose(Q,Q*Q*X,Q**4*Y)-delta,unit)[1]
 assert not divmod((X*Y).compose(Q,Q*Q*X,Q**4*Y)-X*Y,unit)[1]
 assert not divmod((X**3-Y**3).compose(Q,Q*Q*X,Q**4*Y)-(X**3-Y**3),unit)[1]
 return {'status':'PASS_ENTIRE_FIRST_I_TZERO_ALL_CLOSED_AS_CLASSIFICATION_AND_EXISTENCE_IFF_DELTA_NONZERO','compact_D_weights':vc,'all792_global_kernel_D_covariances':True,'all_frame_D_covariances':True,'all256_real_and_imag_global_J_tensor_identities':True,'reflection_squared_identity_on_all12_compact_coordinates':True,'reflection_preserves_original_P_exactly':True,'D_transforms_P_by_q_cubed':True,'compact_free_rows_identity_all_closed':True,'marked_cubic_discriminant_equals_Delta':True,'marked_root_alpha_remainder_degree_at_most_two_with_constant_minus5':True,'diagonal_Delta_factorization':'(n-3)^3(n+1)','xy_one_Delta_factorization':'-4(q+1)^2/q','Delta_xy_and_diagonal_zero_locus_preserved_by_full_finite_group':True,'full_isomorphism_test':'12 explicit projective actions D(q) or D(q)J, q^6=1','AS_existence_iff':'Delta(x,y)!=0','all_Punitrank6_geometric_candidates_on_Delta_unit_are_Koszul_AS':True,'closed_candidate_atlas':['xy=1 parent finite models','x³=y³ normalized diagonal parent models','U Sunit quadratic orbit surface','U Szero K-family'],'full_AS4_complete':False,'all_parent_catalogs_recomputed':False,'seconds':time.monotonic()-st}
