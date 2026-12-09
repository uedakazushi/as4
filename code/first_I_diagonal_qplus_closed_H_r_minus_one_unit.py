"""Original closed-H r=-1 exclusion by twelve full six-component QQ weights."""
import hashlib,json,signal,time
from flint import fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient,finish
from verify_first_I_diagonal_qplus_closed_H_t_plus_two_phase_unit import CERT as BASE245
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_zero_r_minus_one_twelve_original_six_phase_QQ_beta_unit_weights.json.gz'

def original_r_minus_one_source(previous):
 st=time.monotonic();signal.alarm(120)
 p=archive(BASE245);digest=hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':')).encode()).hexdigest()
 assert digest==previous['fresh245_whole_closed_true_t_minus_two_AS_empty_global_second_H_zero_phase_unit_sha256']
 source=p['fresh_closed_t_minus_two_actual_J_X_b_graphs_original_all15_early_actual_n_scalar_source']
 c=Closed();a=c.a;n,s,r,l,k=a.C.gens();Np=a.bound(s*s+(n-1)*s+1);Nm=a.bound(s*s-(n-1)*s+1)
 a.units=[n,n-1,n+1,n-3,s,s-1,s+1,Np,Nm]
 def sub(P):
  out=a.z
  for j in range(max(0,int(P.degrees()[2]))+1):out=a.bound(out+coefficient(a,P,2,j)*((-1)**j))
  return out
 N1=a.bound(n*s*r-s*s-s*r-r*r);N2=a.bound(n*s*r*r-s*s-s*r*r-r**4)
 assert sub(N1)==-Np and sub(N2)==-Nm
 lg=a.norm(s*s-1,s);a.unit(lg[0]);a.unit(lg[1])
 Jg=c.add(c.mul(lg,lg),a.poly(-n*n+2*n+3));assert Jg==a.norm(a.pmul(Np,Nm),s*s)
 O=[]
 for row in source['actual_original_all15_closed_H_quadratic_source']:
  rr=[]
  for encoded in row:
   P,D=map(sub,a.decode(encoded));a.unit(D);rr.append(a.norm(P,D))
  O.append(rr)
 R,W,rank,piv,owners=c.gauss(O);assert rank==3 and piv==[3,7,8]
 for i,row in enumerate(R):
  for j,F in enumerate(row):
   T=a.Z
   for h in range(15):
    if W[i][h][0]and O[h][j][0]:T=c.add(T,c.mul(W[i][h],O[h][j]))
   assert not c.sub(T,F)[0]
 mons=source['actual_original_all15_closed_H_quadratic_phase_monomials'];rest=R[3:]
 cols=sorted({j for row in rest for j,F in enumerate(row)if F[0]});assert len(cols)==6
 P=[[row[j][0]for j in cols]for row in rest];assert all(F[1]==a.o for row in rest for F in row)
 phase=[mons[j]for j in cols];assert phase==[[0,0,0],[0,0,1],[0,0,2],[0,1,1],[1,0,0],[1,0,1]]
 scales=[]
 for j in range(6):
  G=a.z
  for row in P:
   for e in range(2):G=G.gcd(coefficient(a,row[j],4,e))
  U=a.o
  for un in a.units:
   while G and not G.is_constant()and not G%un:G=a.bound(G//un);U=a.pmul(U,un)
  a.unit(U);scales.append(str(U))
  for row in P:
   before=row[j];row[j]=a.bound(before//U);assert a.pmul(row[j],U)==before
 assert all(not m[2]and not m[3]for row in P for F in row for m in F.to_dict())
 assert sum(len(F.to_dict())for row in P for F in row)<=100000
 return finish(a,st,{'actual_matched_ancestor245_sha256':digest,'actual_closed_r_minus_one_ell_graph':a.encode(lg),'actual_closed_r_minus_one_N1':str(-Np),'actual_closed_r_minus_one_N2':str(-Nm),'actual_closed_r_minus_one_J_graph':a.encode(Jg),
  'actual_known_parent_units':list(map(str,a.units)),
  'actual_all15_closed_original_quadratic_phase_monomials':mons,
  'actual_all15_closed_original_quadratic_source':[[a.encode(F)for F in row]for row in O],
  'actual_unit_Gauss_rank':rank,'actual_unit_Gauss_pivots':piv,'actual_unit_Gauss_owner_order':owners,
  'actual_unit_Gauss_frame':[[a.encode(F)for F in row]for row in R],
  'actual_unit_Gauss_positive_weights':[[a.encode(F)for F in row]for row in W],
  'all135_positive_original_phase_backmaps_native_exact':True,
  'actual_true_phase_monomials':phase,'actual_known_positive_column_unit_scales':scales,
  'actual_twelve_six_component_source':[[str(F)for F in row]for row in P],
  'logical_bridge':'Fresh246WHOLEincludesfresh245matchedgold; canonical245hashmatchedbeforeoriginal15H0h1quadraticsreuse. r=-1originalell=(s²-1)/s,N1=-Nplus,N2=-Nminus,J=NplusNminus/s². Globalell/JunitsandregularslegitimatelygiveNplus,NminusASunitsonthisclosedPARENTH0stratum; nooldh0-onlyunitused. ThreeY/XY/X²knownunitpivotsandall135positivebackmaps. Restoreknownunitcolumnscalestoconvert12sixcomponentrowsbacktooriginalphase(1,b,b²,Yb,X,Xb). Actualn,s,kretained,bactualASunit230/hunit243.'})

def twelve_QQ_beta_unit(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();Np=a.bound(s*s+(n-1)*s+1);Nm=a.bound(s*s-(n-1)*s+1)
 a.units=[n,n-1,n+1,n-3,s,s-1,s+1,Np,Nm]
 assert source['actual_twelve_six_component_source']==fixed['actual_twelve_six_component_source']
 assert fixed['actual_target_phase_column']==1 and fixed['actual_target_phase_monomial']==[0,0,1]
 P=[[a.bound(fmpq_mpoly(t,a.C))for t in row]for row in source['actual_twelve_six_component_source']]
 W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_twelve_literal_QQ_weights']];assert len(W)==len(P)==12
 inputterms=sum(len(F.to_dict())for F in W)+sum(len(F.to_dict())for row in P for F in row);assert inputterms<=100000
 B=a.bound(s*(s-1)*(s+1)*Np*Nm);T=a.pmul(B,B);a.unit(T);assert str(T)==fixed['actual_positive_known_unit_target']
 allterms=0;fulls=[];corrections=[]
 for j in range(6):
  full=a.z
  for wi,row in zip(W,P):
   V=a.pmul(wi,row[j]);allterms+=len(V.to_dict());assert allterms+inputterms<=100000;full=a.bound(full+V)
  Q,R=divmod(full-(T if j==1 else a.z),c.f);assert not R
  assert a.bound(a.pmul(Q,c.f)+(T if j==1 else a.z))==full;fulls.append(str(full));corrections.append(str(Q))
 U=a.bound(fmpq_mpoly(source['actual_known_positive_column_unit_scales'][1],a.C));a.unit(U)
 return finish(a,st,{'actual_twelve_literal_QQ_weights':list(map(str,W)),
  'actual_full_six_unreduced_k2_positive_weighted_sources':fulls,'actual_full_six_minpoly_corrections':corrections,
  'actual_known_unit_base':str(B),'actual_positive_beta_column_AS_unit_target':str(T),'actual_known_AS_unit_original_beta_column_scale':str(U),
  'actual_all_unreduced_k2_reference_terms':allterms,'actual_source_and_weight_terms':inputterms,
  'all_closed_H_zero_r_minus_one_original_AS_empty':True,
  'r_plus_one_is_AS_unit_on_entire_closed_H_zero_original_general_qplus_AS_domain':True,
  'logical_bridge':'FULLsixcomponentκ²nativeQQidentitiesΣWiPij=fQj+delta_j1*B². OriginalpositivecolumnbackmaprestorestargetB²*U_beta*b=0. B,U_beta,bareallprovedASunits=>ALLclosedH0,r=-1ASemptyincludingallkconjugates. Onlythenr+1ASunitonENTIREcurrentclosedH0ASdomain,NOToutsideH0. EntireH0ASempty/generalqplusASempty/ASsufficiencyNOTclaimed.'})
