"""Closed n=1+r+r^-1 AS exclusion via actual k-dependent L2 unit target.

Only three prescribed ordinary-unit phase pivots are used. The actual AS
unit L2 is never inverted, and its norm is not assumed to be a unit.
"""
import hashlib,json,signal,time
from flint import fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient,finish
from verify_first_I_diagonal_qplus_closed_H_phase_fibre_five import CERT as BASE246
from verify_first_I_diagonal_qplus_closed_H_t_plus_two_phase_unit import CERT as BASE245
from verify_first_I_diagonal_qplus_h_one_closed_H_phase_unit import CERT as BASE244
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_parent_n_r_inverse_eleven_QQ_actual_L2_AS_unit_weights.json.gz'

def matched_sources(previous):
 chain=[]
 for path,key in[(BASE246,'fresh246_whole_all_closed_original_phase_necessary_fibre_length_five_sha256'),(BASE245,'fresh245_whole_closed_true_t_minus_two_AS_empty_global_second_H_zero_phase_unit_sha256'),(BASE244,'fresh244_whole_actual_J_reference_closed_H_b_equals_s_plus_one_AS_empty_and_L_phase_unit_sha256')]:
  p=archive(path);digest=hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':')).encode()).hexdigest();assert previous[key]==digest;chain.append({'path':path,'key':key,'sha256':digest});previous=p
 return archive(BASE245)['fresh_closed_t_minus_two_actual_J_X_b_graphs_original_all15_early_actual_n_scalar_source'],previous['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference'],chain

def original_closed_parent_one_phase(source,actualJ):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();S=s+1;RR=r*r+r+1;ng=a.norm(RR,r);lg=a.norm(-(s-r)*(s-r*r),s*r)
 a.units=[s,s-1,s+1,r,r-1,r+1,r*r+1,RR,s-r,s-r*r,s-r**3]
 def nsub(P):
  out=a.Z
  for j in range(max(0,int(P.degrees()[0]))+1):
   F=a.poly(coefficient(a,P,0,j))
   for _ in range(j):F=c.mul(F,ng)
   out=c.add(out,F)
  return out
 def nlsub(P):
  out=a.Z
  for j in range(max(0,int(P.degrees()[0]))+1):
   for h in range(max(0,int(P.degrees()[3]))+1):
    F=a.poly(coefficient(a,coefficient(a,P,0,j),3,h))
    for _ in range(j):F=c.mul(F,ng)
    for _ in range(h):F=c.mul(F,lg)
    out=c.add(out,F)
  return out
 N1=n*s*r-s*s-s*r-r*r;N2=n*s*r*r-s*s-s*r*r-r**4
 assert nsub(N1)==a.poly(-(s-1)*(s-r*r))and nsub(N2)==a.poly(-(s-r)*(s-r**3))
 for root,P in[(0,RR),(1,r*r+1),(-1,(r+1)**2),(3,(r-1)**2)]:assert c.sub(ng,a.poly(a.C.constant(root)))==a.norm(P,r)
 dd={tuple(m):nlsub(a.decode(F)[0])for m,F in zip(actualJ['actual_reference_difference_phase_monomials'],actualJ['actual_reference_difference_coefficients'])}
 assert all(a.decode(F)[1]==a.o for F in actualJ['actual_reference_difference_coefficients'])
 E=a.norm(-(s-r)*(s-1)*(s-r*r),s);a.unit(E[0]);a.unit(E[1]);lead=c.mul(a.poly((k-1)*S),E)
 assert not c.sub(dd[(1,0,0)],a.neg(lead))[0]
 assert not c.sub(c.mul(dd[(1,0,1)],a.poly(S)),lead)[0]
 const=[dd[(0,0,0)],c.mul(dd[(0,0,1)],a.poly(S)),c.mul(dd[(0,0,2)],a.poly(S*S))]
 expected=[c.mul(lead,a.poly(S*r)),a.neg(c.mul(lead,a.poly(S*r+S/2))),c.mul(lead,a.poly(S/2))]
 assert all(not c.sub(F,G)[0]for F,G in zip(const,expected))
 O=[];mons=list(map(tuple,source['actual_original_all15_closed_H_quadratic_phase_monomials']))
 for row in source['actual_original_all15_closed_H_quadratic_source']:
  rr=[]
  for encoded in row:
   P,D=map(nsub,a.decode(encoded));a.unit(D[0]);a.unit(D[1]);rr.append(c.mul(P,a.norm(D[1],D[0])))
  O.append(rr)
 def add(P,Q):
  out=dict(P)
  for j,F in Q.items():out[j]=c.add(out.get(j,a.Z),F)
  return{j:F for j,F in out.items()if F[0]}
 def mul(P,Q):
  out={}
  for i,F in P.items():
   for j,G in Q.items():out[i+j]=c.add(out.get(i+j,a.Z),c.mul(F,G))
  out={j:F for j,F in out.items()if F[0]};assert sum(len(F[0].to_dict())+len(F[1].to_dict())for F in out.values())<=100000;return out
 def power(P,e):
  ans={0:a.O}
  for _ in range(e):ans=mul(ans,P)
  return ans
 X={0:a.poly(r*S),1:a.poly(-S/2)};b={1:a.poly(S)};CY=O[0][mons.index((0,1,0))];a.unit(CY[0]);a.unit(CY[1]);K={}
 assert all(not F[0]or not mo[1]or mo==(0,1,0)for mo,F in zip(mons,O[0]))
 for mo,F in zip(mons,O[0]):
  if not mo[1]and F[0]:K=add(K,mul({0:F},mul(power(X,mo[0]),power(b,mo[2]))))
 Y={j:a.neg(c.mul(F,a.norm(CY[1],CY[0])))for j,F in K.items()}
 frame=[];records=[]
 for i,row in enumerate(O):
  P={}
  for mo,F in zip(mons,row):
   if F[0]:P=add(P,mul({0:F},mul(mul(power(X,mo[0]),power(Y,mo[1])),power(b,mo[2]))))
  assert not P or max(P)<=3
  R,W=c.normalize([P.get(j,a.Z)for j in range(4)],[a.O]);assert all(F[1]==a.o for F in R);assert sum(len(F[0].to_dict())for F in R)<=100000
  frame.append(R);records.append({'actual_original_owner':i,'actual_positive_parent_unit_graph_scale':a.encode(W[0])})
 # Prescribed ordinary-unit pivots ONLY: no unit search or norm of L2.
 R=[row[:]for row in frame];W=[[a.O if i==j else a.Z for j in range(15)]for i in range(15)];owners=list(range(15));piv=[];pivotproof=[]
 for i in range(15):R[i],W[i]=c.normalize(R[i],W[i])
 for rank,(j,owner)in enumerate([(3,1),(0,2),(1,3)]):
  i=owners.index(owner,rank);R[rank],R[i]=R[i],R[rank];W[rank],W[i]=W[i],W[rank];owners[rank],owners[i]=owners[i],owners[rank]
  val=R[rank][j];N,C=c.fieldnorm(val[0]);a.unit(N);a.unit(val[1]);iv=c.inv(val)
  pivotproof.append({'actual_original_owner':owner,'actual_B_power':j,'actual_literal_pivot':a.encode(val),'actual_explicit_ordinary_unit_norm':str(N),'actual_unit_inverse':a.encode(iv)})
  R[rank]=[c.mul(F,iv)for F in R[rank]];W[rank]=[c.mul(F,iv)for F in W[rank]]
  for i in range(15):
   if i==rank or not R[i][j][0]:continue
   value=R[i][j];R[i]=[c.sub(F,c.mul(value,G))for F,G in zip(R[i],R[rank])];W[i]=[c.sub(F,c.mul(value,G))for F,G in zip(W[i],W[rank])];R[i],W[i]=c.normalize(R[i],W[i])
  piv.append(j)
 for i,row in enumerate(R):
  for j,F in enumerate(row):
   V=a.Z
   for h in range(15):
    if W[i][h][0]and frame[h][j][0]:V=c.add(V,c.mul(W[i][h],frame[h][j]))
   assert not c.sub(V,F)[0]
 assert R[2][1][0]and all(not R[2][j][0]for j in[0,3]);a.unit(R[2][1][0]);a.unit(R[2][1][1]);a.unit(R[2][2][1])
 primitive,scale=c.normalize([R[2][2]],[a.O]);T=primitive[0][0];assert primitive[0][1]==a.o;a.unit(scale[0][0]);a.unit(scale[0][1])
 scalars=[];scalarowners=[]
 for i,row in enumerate(R[3:],3):
  assert all(not F[0]for j,F in enumerate(row)if j!=2)
  if row[2][0]:a.unit(row[2][1]);scalars.append(row[2][0]);scalarowners.append(i)
 assert len(scalars)==11
 return finish(a,st,{'actual_n_graph':a.encode(ng),'actual_ell_graph':a.encode(lg),'actual_E_AS_unit_graph':a.encode(E),
  'actual_full_J_reference_linear_multiplier_B_minus_one':a.encode(lead),'actual_X_graph_coefficients_B0_B1':[[j,a.encode(F)]for j,F in sorted(X.items())],
  'actual_beta_graph_coefficients':[[j,a.encode(F)]for j,F in sorted(b.items())],'actual_Y_graph_coefficients':[[j,a.encode(F)]for j,F in sorted(Y.items())],
  'actual_original_all15_positive_one_phase_source':[[a.encode(F)for F in row]for row in frame],'actual_positive_graph_row_scales':records,
  'actual_prescribed_unit_pivot_proofs':pivotproof,'actual_prescribed_Gauss_pivots':piv,'actual_prescribed_Gauss_owner_order':owners,
  'actual_full_positive_Gauss_frame':[[a.encode(F)for F in row]for row in R],'actual_full_positive_Gauss_weights':[[a.encode(F)for F in row]for row in W],
  'all60_original_B_coefficients_backmapped_native_exact':True,'actual_eleven_parent_scalar_sources':list(map(str,scalars)),
  'actual_scalar_original_unit_frame_owners':scalarowners,'actual_B_linear_reference_coefficients':list(map(a.encode,R[2])),
  'actual_L2_unit_target_scale':a.encode(scale[0]),'actual_primitive_L2_actual_AS_unit_target':str(T),'actual_known_parent_units':list(map(str,a.units)),
  'logical_bridge':'Onclosedn=R/r,H0 globalell/Jandnonexceptionaln givealllistedparentunits,includingN1=-(s-1)(s-r²),N2=-(s-r)(s-r³). Actual244JreferenceFULL3coefficientsfactoras(k-1)E*S*(B-1)*(X-rS+SB/2), B=b/S, B-1unit244, EunitH0,numerick-1unit; henceXgraphunique. OriginalunitYreferencegivesYgraph. Actualoriginal15positiveB<=3polynomialsareevaluatedwithoutanyphasecoefficientalias. Exactlythreeprescribedordinary-unitpivots(original1/B³,2/1,3/B),all60backmaps; noscanofunknownL2norm. Residual11scalar*B²necessitiesgive11parentzerosbecauseBphysicalASunit. SeparateL1*B+L2*B²necessityhasL1knownunit=>L2actualASunit; primitiveT=knownparentunitscale*L2actualASunit. ItsκconjugatenormNOTassumedunitandTneverinverted.'})

def eleven_QQ_actual_unit(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens()
 a.units=[a.bound(fmpq_mpoly(text,a.C))for text in source['actual_known_parent_units']]
 for key in['actual_eleven_parent_scalar_sources','actual_scalar_original_unit_frame_owners','actual_B_linear_reference_coefficients','actual_L2_unit_target_scale','actual_primitive_L2_actual_AS_unit_target']:assert source[key]==fixed[key]
 P=[a.bound(fmpq_mpoly(text,a.C))for text in source['actual_eleven_parent_scalar_sources']];W=[a.bound(fmpq_mpoly(text,a.C))for text in fixed['actual_eleven_literal_QQ_weights']];assert len(P)==len(W)==11
 B=a.bound((s-1)*(s+1)*r*(r-1)*(r+1)*(r*r+1)*(r*r+r+1)*(s-r)*(s-r*r)*(s-r**3));a.unit(B);assert str(B)==fixed['actual_known_parent_unit_base']
 T=a.bound(fmpq_mpoly(source['actual_primitive_L2_actual_AS_unit_target'],a.C));target=a.pmul(B,T);assert str(target)==fixed['actual_positive_unit_target']
 full=a.z;terms=0;inputterms=sum(len(F.to_dict())for F in P+W)
 for wi,pi in zip(W,P):
  V=a.pmul(wi,pi);terms+=len(V.to_dict());assert terms+inputterms<=100000;full=a.bound(full+V)
 Q,R=divmod(full-target,c.f);assert not R;assert a.bound(a.pmul(Q,c.f)+target)==full
 return finish(a,st,{'actual_eleven_literal_QQ_weights':list(map(str,W)),'actual_full_unreduced_k2_positive_weighted_source':str(full),'actual_full_minpoly_correction':str(Q),
  'actual_known_parent_AS_unit_factor':str(B),'actual_actual_kappa_dependent_AS_unit_T':str(T),'actual_positive_actual_AS_unit_target':str(target),
  'actual_all_unreduced_reference_terms':terms,'actual_source_and_weight_terms':inputterms,
  'all_closed_H_zero_n_minus_one_minus_r_minus_inverse_r_original_AS_empty':True,
  'n_minus_one_minus_r_minus_inverse_r_AS_unit_on_entire_closed_H_zero_original_AS_domain':True,
  'actual_polynomial_parent_AS_unit':'r*n-r²-r-1',
  'logical_bridge':'All11necessaryscalarparentsvanish. Literal11QQweightsmultiplyactualk1sourceasFULLk²beforefandgiveB_parent*T+fQ. B_parentknownκ-independentASunitandTactualASunitbypositiveB-linearreference,notbyNorm. HencecontradictiononENTIREclosedn=1+r+1/r,H0. OnlythenmR=n-1-r-1/r(andunitmultipler*n-r²-r-1)ASunitgloballyoncurrentH0ASscope. NeverinvertTnoritsunknownκnorm. EntireH0ASempty/generalqplusASemptyNOTclaimed.'})
