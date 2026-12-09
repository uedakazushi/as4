"""Actual J Y-reference difference; exclude H=0, b=(s+1)h.

All inverses have known AS unit denominators. Fixed literal QQ weights,
full original phase maps, and full k^2 products are checked natively.
"""
import hashlib,json,signal,time
from flint import fmpq_mpoly,fmpq
from first_I_reflected_regular_points import archive
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_qplus_general_h_zero_H_unit import general_units
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient,finish
from first_I_diagonal_qplus_h_zero_actual_J_reference_exclusion import matched_actual_J
from first_I_diagonal_qplus_h_zero_n_leading_unit import matched_h_zero_source
from verify_first_I_diagonal_qplus_h_zero_E_ell_leading_phase_unit import CERT as BASE242
from verify_first_I_diagonal_qplus_h_zero_n_leading_unit import CERT as BASE241
from verify_first_I_diagonal_qplus_h_zero_A_pm_one_exclusion import CERT as BASE240
from verify_first_I_diagonal_qplus_actual_J_h_covariance import CERT as BASE237
from verify_first_I_diagonal_qplus_general_h_zero_H_unit import CERT as BASE234

INPUT='research_inputs/first_I_diagonal_qplus_h_one_closed_H_zero_b_equals_s_plus_one_twelve_two_phase_QQ_unit_weights.json.gz'

def digest(p):
 return hashlib.sha256(json.dumps(p,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def matched_sources(previous):
 assert previous['actual_h_is_AS_unit_on_entire_original_general_qplus_AS_domain']
 p=archive(BASE242);assert digest(p)==previous['fresh242_whole_closed_E_ell_leading_V_zero_AS_empty_and_global_E_phase_unit_sha256']
 chain=matched_actual_J(p)
 p1=archive(BASE241);assert digest(p1)==p['fresh241_whole_n_leading_phase_unit_and_closed_n_leading_zero_AS_empty_sha256']
 p0=archive(BASE240);assert digest(p0)==p1['fresh240_whole_closed_A_pm_one_AS_empty_and_global_s_minus_r_squared_unit_sha256']
 original=matched_h_zero_source(p0)
 assert original==archive(BASE234)
 chain.append({'path':BASE234,'matched_key':'matched_h_zero_source(original240) through original237/236/235','sha256':digest(original)})
 return original['fresh_general_all15_original_physical_source_and_all135_positive_anchor_eliminations'],archive(BASE237),chain

def original_h_one_quadratics_and_actual_J_reference(original,actualJ):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();general_units(c)
 alpha=a.norm(s*(r+1),r*(s*s-1));delta=a.norm(r*r+(2*r+1)*s,2*r*(s*s-1))
 forms=[{(0,0,0):a.O,(1,0,0):a.neg(alpha),(0,0,1):a.neg(delta)},
        {(1,0,0):a.O},{(0,1,0):a.O},{(0,0,1):a.O}]
 O=[]
 for row in original['actual_necessary_field_frame']:
  dd={}
  for mo,encoded in zip(original['actual_phase2_monomials'],row):
   F=a.decode(encoded)
   if not F[0]:continue
   ii,jj=[i for i,e in enumerate(mo)for _ in range(e)]
   for m,V in forms[ii].items():
    for mm,U in forms[jj].items():
     loc=tuple(x+y for x,y in zip(m,mm));dd[loc]=c.add(dd.get(loc,a.Z),c.mul(F,c.mul(V,U)))
  dd={m:F for m,F in dd.items()if F[0]}
  assert sum(len(F[0].to_dict())+len(F[1].to_dict())for F in dd.values())<=100000
  O.append(dd)
 assert O[0][(0,1,0)]==a.O and all(not m[1]or m==(0,1,0)for m in O[0])
 K={m:F for m,F in O[0].items()if not m[1]}
 transport=actualJ['fresh_all_original_raw_phase_J_backmaps_triangular_unit_involution_h_b_Z_covariance']
 assert transport['all48_original_raw_phase_backmaps_native_exact']and transport['all16_original_phase_involution_coefficients_native_exact']
 def normalized_transport(F):
  assert not F['imag'];terms=[]
  for mo,z in F['real']:
   en,eu,ea,ec,ek=map(int,mo);pu=eu-ea-ec-4;assert pu%2==0;terms.append((en,pu//2,ea-5,ec,ek,z))
  if not terms:return a.Z
  cs=max([0]+[-m[1]for m in terms]);cr=max([0]+[-m[2]for m in terms]);P=a.z
  for en,es,er,ec,ek,z in terms:P=a.bound(P+a.pmul(a.bound(a.C.constant(fmpq(z))*n**en*s**(es+cs)*r**(er+cr)*k**ek),(l-r-1)**ec))
  D=a.z
  for mo,z in F['den']:
   en,eu,ea,ec,ek=map(int,mo);assert en==ea==ec==ek==0 and eu%2==0;D=a.bound(D+a.C.constant(fmpq(z))*s**(eu//2))
  ans=a.norm(P,a.pmul(D,a.bound(s**cs*r**cr)));a.unit(ans[1]);return ans
 t20,t21,lam,t23=map(normalized_transport,transport['actual_literal_original_phase_J_transport'][2]);assert lam==a.norm(-r,s)
 extra={(0,0,0):t20,(1,0,0):c.sub(t21,c.mul(t20,alpha)),(0,0,1):c.sub(t23,c.mul(t20,delta))}
 XJ={(1,0,0):a.norm(a.o,r*r),(0,0,1):a.norm(s-r*r,2*s*r*r),(0,0,0):a.norm(1-s*s,s*r)}
 bJ={(0,0,1):a.norm(a.o,s)}
 def add(P,Q):
  out=dict(P)
  for m,F in Q.items():out[m]=c.add(out.get(m,a.Z),F)
  return{m:F for m,F in out.items()if F[0]}
 def mul(P,Q):
  out={}
  for m,F in P.items():
   for mm,G in Q.items():
    loc=tuple(x+y for x,y in zip(m,mm));out[loc]=c.add(out.get(loc,a.Z),c.mul(F,G))
  assert sum(len(F[0].to_dict())+len(F[1].to_dict())for F in out.values())<=100000
  return{m:F for m,F in out.items()if F[0]}
 def reflect_poly(P):
  if not P:return a.Z
  ds=max(0,int(P.degrees()[1]));dr=max([0]+[int(m[2])+int(m[3])for m in P.to_dict()])
  Q=a.bound(a.C.from_dict({(int(m[0]),ds-int(m[1]),dr-int(m[2])-int(m[3]),int(m[3]),int(m[4])):z for m,z in P.to_dict().items()}))
  return a.norm(Q,a.bound(s**ds*r**dr))
 def reflect(F):
  N,D=map(reflect_poly,F);a.unit(D[0]);a.unit(D[1]);return c.mul(N,a.norm(D[1],D[0]))
 JK={}
 for m,F in K.items():
  P={(0,0,0):reflect(F)}
  for _ in range(m[0]):P=mul(P,XJ)
  for _ in range(m[2]):P=mul(P,bJ)
  JK=add(JK,P)
 diff=add(add(extra,JK),{m:a.neg(c.mul(lam,F))for m,F in K.items()})
 mons=sorted(diff);R,W=c.normalize([diff[m]for m in mons],[a.O]);assert all(F[1]==a.o for F in R)
 dd={m:F[0]for m,F in zip(mons,R)};E=a.bound(r*(s-r)*n+r*(s-1)*l-(s-r)*(r*r+r+1));S=s+1
 assert dd[(1,0,1)]==a.pmul(k-1,E)
 assert dd[(1,0,0)]==-a.pmul(S,dd[(1,0,1)])
 assert dd[(0,0,2)]==dd[(1,0,1)]/2
 closedb=a.bound(dd[(0,0,0)]+a.pmul(S,dd[(0,0,1)])+a.pmul(S*S,dd[(0,0,2)]))
 target=a.bound((k-1)*r*(r-1)*S*S*(n*r-r*r-r-1)/2);assert closedb==target
 assert c.mul(a.poly(k-1),a.poly((k+3)/-2))==a.O
 return finish(a,st,{'actual_h_one_all15_original_quadratics':[[[list(m),a.encode(F)]for m,F in sorted(row.items())]for row in O],
  'actual_global_alpha':a.encode(alpha),'actual_global_delta':a.encode(delta),
  'actual_J_normalized_Y_diagonal':a.encode(lam),'actual_J_normalized_Y_extra':[[m,a.encode(F)]for m,F in sorted(extra.items())],
  'actual_J_normalized_X_transport':[[m,a.encode(F)]for m,F in sorted(XJ.items())],
  'actual_reference_difference_phase_monomials':list(map(list,mons)),
  'actual_reference_difference_coefficients':list(map(a.encode,R)),
  'actual_reference_difference_known_unit_scale':a.encode(W[0]),'actual_E':str(E),
  'actual_closed_b_equals_s_plus_one_difference':str(closedb),
  'actual_closed_b_equals_s_plus_one_n_graph':a.encode(a.norm(r*r+r+1,r)),
  'all_general_actual_J_difference_coefficients_and_closed_b_n_necessity_exact':True,
  'logical_bridge':'hunit243normalization; actual237generatorJpreservesASandn, hnew=s²r5h,bnew=s r5b. NormalizedbJ=b/s,XJ=X/r²+(s-r²)b/(2sr²)+(1-s²)/(sr),YJ=-(r/s)Y+extra. SubstituteactualreflectedY+Kreferenceandsubtract-(r/s)timesoriginalreference: displayedfivecomponentquadraticnecessity. NoX²term. Xb=(k-1)E,X=-(s+1)(k-1)E,b²=(k-1)E/2. Closedb=s+1leaves(k-1)r(r-1)(s+1)²(nr-r²-r-1)/2; onlyprovedglobalunits=>genuinen=(r²+r+1)/r. EunitNOTassertedoutsideH0.'})

def closed_H_b_equals_s_plus_one_original_two_phase(source):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens();J=general_units(c)
 ng=a.norm(r*r+r+1,r);lg=a.norm(-(s-r)*(s-r*r),s*r)
 def nsub(P):
  out=a.Z
  for j in range(max(0,int(P.degrees()[0]))+1):
   T=a.poly(coefficient(a,P,0,j))
   for _ in range(j):T=c.mul(T,ng)
   out=c.add(out,T)
  return out
 def lsub(P):
  out=a.Z
  for j in range(max(0,int(P.degrees()[3]))+1):
   T=a.poly(coefficient(a,P,3,j))
   for _ in range(j):T=c.mul(T,lg)
   out=c.add(out,T)
  return out
 def sub(P):
  F=nsub(P);N,D=map(lsub,F);a.unit(D[0]);a.unit(D[1]);return c.mul(N,a.norm(D[1],D[0]))
 a.units=[s,s-1,s+1,r,r-1,r+1,r*r+1,r*r+r+1,s-r,s-r*r,s-r**3]
 JH=sub(J);a.unit(JH[0]);a.unit(JH[1])
 N1=a.bound(n*s*r-s*s-s*r-r*r);N2=a.bound(n*s*r*r-s*s-s*r*r-r**4)
 assert nsub(N1)==a.poly(-(s-1)*(s-r*r)) and nsub(N2)==a.poly(-(s-r)*(s-r**3))
 assert c.mul(sub(J),a.poly(s*s*r*r))==c.mul(nsub(N1),nsub(N2))
 for root,F in [(0,r*r+r+1),(1,r*r+1),(-1,(r+1)**2),(3,(r-1)**2)]:assert c.sub(ng,a.poly(a.C.constant(root)))==a.norm(F,r)
 rows=[]
 for oldrow in source['actual_h_one_all15_original_quadratics']:
  dd={}
  for mo,encoded in oldrow:
   N,D=map(sub,a.decode(encoded));a.unit(D[0]);a.unit(D[1]);T=c.mul(N,a.norm(D[1],D[0]));T=c.mul(T,a.poly((s+1)**mo[2]));loc=tuple(mo[:2]);dd[loc]=c.add(dd.get(loc,a.Z),T)
  rows.append({m:F for m,F in dd.items()if F[0]})
 mons=sorted({m for row in rows for m in row});O=[];scales=[]
 for row in rows:
  R,W=c.normalize([row.get(m,a.Z)for m in mons],[a.O]);assert sum(len(F[0].to_dict())+len(F[1].to_dict())for F in R)<=100000;O.append(R);scales.append(a.encode(W[0]))
 baseunit,baseinv=c.unit,c.inv
 def split(P):
  G,U=P,a.o
  for un in a.units:
   while G and not G.is_constant()and not G%un:G=a.bound(G//un);U=a.pmul(U,un)
  assert a.pmul(G,U)==P;a.unit(U);return G,U
 def safeunit(P):
  if not P:return False
  G,U=split(P)
  if any(2*int(m[1])+int(m[2])+int(m[3])>50 for m in G.to_dict()):return False
  return baseunit(G)
 def inv(F):
  G,U=split(F[0]);a.unit(F[1]);return c.mul(c.mul(baseinv(a.poly(G)),a.poly(F[1])),a.norm(a.o,U))
 c.unit,c.inv=safeunit,inv
 R,W,rank,piv,owners=c.gauss(O);assert rank==3 and piv==[1,3,4]
 for i,row in enumerate(R):
  for j,F in enumerate(row):
   V=a.Z
   for h in range(15):
    if W[i][h][0]and O[h][j][0]:V=c.add(V,c.mul(W[i][h],O[h][j]))
   assert not c.sub(V,F)[0]
 cols=[mons.index((0,0)),mons.index((1,0))];P=[[row[j][0]for j in cols]for row in R[3:]]
 assert len(P)==12 and all(F[1]==a.o for row in R[3:]for F in row)
 assert all(not F[0]for row in R[3:]for j,F in enumerate(row)if j not in cols)
 return finish(a,st,{'actual_n_graph':a.encode(ng),'actual_ell_graph':a.encode(lg),'actual_J_closed_graph':a.encode(JH),
  'actual_closed_n_N1':a.encode(nsub(N1)),'actual_closed_n_N2':a.encode(nsub(N2)),
  'actual_closed_known_parameter_units':list(map(str,a.units)),
  'actual_phase_monomials_X_Y':list(map(list,mons)),
  'actual_all15_original_closed_quadratic_source':[[a.encode(F)for F in row]for row in O],
  'actual_known_unit_source_scales':scales,'actual_unit_Gauss_pivots':piv,'actual_owner_order':owners,
  'actual_full_positive_unit_Gauss_frame':[[a.encode(F)for F in row]for row in R],
  'actual_full_positive_unit_Gauss_weights':[[a.encode(F)for F in row]for row in W],
  'all75_original_full_phase_backmaps_native_exact':True,
  'actual_twelve_two_component_source':[[str(F)for F in row]for row in P],
  'logical_bridge':'OnclosedPARENTH0, globalellunitimpliesD=s-r,D0=s-r²units; globalJunitandJ=N1N2/(s²r²)implyN1,N2units. Actualclosedb=s+1nreferencegivesn=(r²+r+1)/r. ThenN1=-(s-1)D0,N2=-D(s-r³),so(s-r³)unit. Nonexceptionaln,n-1,n+1,n-3give(r²+r+1),(r²+1),(r+1),(r-1)units. Original15h1quadraticsareliteralngraph,ellgraph,b=s+1substitutions. ThreeunitpivotsY,XY,X²withall75positivebackmapsleave12actual(1,X)necessaryrows. NoNormofunknownASunitused.'})

def twelve_QQ_positive_constant_unit(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens()
 a.units=[s,s-1,s+1,r,r-1,r+1,r*r+1,r*r+r+1,s-r,s-r*r,s-r**3]
 assert source['actual_twelve_two_component_source']==fixed['actual_twelve_two_component_source']
 P=[[a.bound(fmpq_mpoly(t,a.C))for t in row]for row in source['actual_twelve_two_component_source']]
 W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_twelve_literal_QQ_weights']];assert len(W)==len(P)==12
 assert sum(len(F.to_dict())for row in P for F in row)+sum(len(F.to_dict())for F in W)<=100000
 B=a.bound((s-1)*(s+1)*r*(r-1)*(r+1)*(r*r+1)*(r*r+r+1)*(s-r)*(s-r*r)*(s-r**3));T=a.pmul(B,B);a.unit(T)
 assert str(T)==fixed['actual_positive_known_unit_target'];fulls=[];corrections=[];terms=0
 for j in range(2):
  full=a.z
  for wi,row in zip(W,P):
   V=a.pmul(wi,row[j]);terms+=len(V.to_dict());assert terms<=100000;full=a.bound(full+V)
  Q,R=divmod(full-(T if j==0 else a.z),c.f);assert not R
  assert a.bound(a.pmul(Q,c.f)+(T if j==0 else a.z))==full;fulls.append(str(full));corrections.append(str(Q))
 return finish(a,st,{'actual_twelve_literal_QQ_weights':list(map(str,W)),
  'actual_full_two_unreduced_k2_positive_weighted_sources':fulls,'actual_full_two_minpoly_corrections':corrections,
  'actual_factored_known_AS_unit_base':str(B),'actual_positive_constant_AS_unit_target':str(T),
  'actual_sum_all_unreduced_reference_product_terms':terms,
  'all_original_general_qplus_H_zero_and_b_equals_s_plus_one_h_AS_empty':True,
  's_plus_one_minus_b_is_AS_unit_on_entire_H_zero_h_one_original_general_qplus_AS_domain':True,
  'homogeneous_actual_AS_unit':'(s+1)*h-beta',
  'logical_bridge':'All12positive(1,X)necessitiesvanishonAS. LiteralQQweights,fullk²multiplicationBEFOREf,give(T,0),T=B²knownASunit. ContradictionexcludesALLclosedH0,b=s+1includingallkconjugates. OnlythenL=(s+1)-bASunitonH0,h1; homogeneous(s+1)h-betaunitonH0inoriginalprojectivephase. H/E/ZunitsNOTextendedfromoldh0. H0allASemptyandgeneralqplusASemptyNOTclaimed.'})
