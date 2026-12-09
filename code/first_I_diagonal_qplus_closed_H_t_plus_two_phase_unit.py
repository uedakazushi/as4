"""Closed true t=-2 original AS exclusion by fourteen literal QQ weights."""
import signal,time
from flint import fmpq_mpoly
from first_I_diagonal_qplus_r1_h0_finite_two_phase import Closed
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import coefficient,finish

INPUT='research_inputs/first_I_diagonal_qplus_h_one_closed_H_zero_true_t_minus_two_fourteen_original_scalar_QQ_unit_weights.json.gz'

def closed_original_source(previous):
 st=time.monotonic();signal.alarm(120)
 assert previous['s_plus_one_h_minus_beta_is_AS_unit_on_entire_closed_H_zero_general_qplus_original_AS_domain']
 source=previous['fresh_general_h_one_original15_and_actual_J_two_Y_reference_difference'];c=Closed();a=c.a;n,s,r,l,k=a.C.gens()
 N1=a.bound(n*s*r-s*s-s*r-r*r);N2=a.bound(n*s*r*r-s*s-s*r*r-r**4)
 a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,s-r,s-r*r,N1,N2];lg=a.norm(-(s-r)*(s-r*r),s*r)
 def sub(P):
  out=a.Z
  for j in range(max(0,int(P.degrees()[3]))+1):
   F=a.poly(coefficient(a,P,3,j))
   for _ in range(j):F=c.mul(F,lg)
   out=c.add(out,F)
  a.unit(out[1]);return out
 E=a.bound(r*(s-r)*n+r*(s-1)*l-(s-r)*(r*r+r+1))
 assert sub(E)==a.norm((s-r)*N1,s)
 dd={tuple(m):sub(a.decode(F)[0])for m,F in zip(source['actual_reference_difference_phase_monomials'],source['actual_reference_difference_coefficients'])}
 assert all(a.decode(F)[1]==a.o for F in source['actual_reference_difference_coefficients'])
 X=a.poly((r-1)*(s+1));b=a.poly(2*(s+1));lead=c.add(dd[(1,0,0)],c.mul(dd[(1,0,1)],b))
 assert lead==c.mul(a.poly((k-1)*(s+1)),sub(E))
 constant=c.add(c.add(dd[(0,0,0)],c.mul(dd[(0,0,1)],b)),c.mul(dd[(0,0,2)],c.mul(b,b)))
 assert not c.add(constant,c.mul(lead,X))[0]
 closed=[];ellrecords=[]
 for oldrow in source['actual_h_one_all15_original_quadratics']:
  row={}
  for m,encoded in oldrow:
   N,D=map(sub,a.decode(encoded));a.unit(D[0]);a.unit(D[1]);row[tuple(m)]=c.mul(N,c.inv(D))
  closed.append({m:F for m,F in row.items()if F[0]})
 mons=sorted({m for row in closed for m in row});O=[]
 for i,row in enumerate(closed):
  R,W=c.normalize([row.get(m,a.Z)for m in mons],[a.O]);assert all(F[1]==a.o for F in R);assert sum(len(F[0].to_dict())for F in R)<=100000;O.append(R);ellrecords.append({'actual_original_row':i,'actual_known_unit_ell_graph_scale':a.encode(W[0])})
 CY=O[0][mons.index((0,1,0))]
 assert all(not F[0]or not mo[1]or mo==(0,1,0)for mo,F in zip(mons,O[0]))
 def power(F,G,e):
  for _ in range(e):F=c.mul(F,G)
  return F
 C0=a.Z
 for mo,F in zip(mons,O[0]):
  if not mo[1]:C0=c.add(C0,power(power(F,X,mo[0]),b,mo[2]))
 Y=a.neg(c.mul(C0,c.inv(CY)));a.unit(Y[1]);rows=[];records=[]
 for i,row in enumerate(O):
  F=a.Z
  for mo,G in zip(mons,row):
   if G[0]:F=c.add(F,power(power(power(G,X,mo[0]),Y,mo[1]),b,mo[2]))
  a.unit(F[1]);R,W=c.normalize([F],[a.O]);assert R[0][1]==a.o;rows.append(R[0][0]);records.append({'actual_original_row':i,'actual_positive_phase_graph_unit_scale':a.encode(W[0])})
 normalized=[];owners=[];scales=[];seen=set()
 for i,F in enumerate(rows):
  if not F:continue
  zz=F.to_dict()[max(F.to_dict())];G=a.bound(F/zz);assert a.bound(G*zz)==F
  if str(G)in seen:continue
  seen.add(str(G));normalized.append(G);owners.append(i);scales.append(str(zz))
 assert len(normalized)==14
 return finish(a,st,{'actual_true_phase_definition':'t=b/(s+1-b)','actual_closed_t_minus_two_b_graph':a.encode(b),'actual_closed_t_minus_two_X_graph':a.encode(X),'actual_original_Y_graph':a.encode(Y),
  'actual_closed_E_graph':a.encode(sub(E)),'actual_actual_J_reference_X_leading':a.encode(lead),
  'actual_original_all15_closed_H_quadratic_phase_monomials':list(map(list,mons)),
  'actual_original_all15_closed_H_quadratic_source':[[a.encode(F)for F in row]for row in O],
  'actual_original_ell_graph':a.encode(lg),'actual_all15_positive_ell_graph_records':ellrecords,
  'actual_original_all15_parent_scalar_necessities':list(map(str,rows)),
  'actual_all15_positive_phase_graph_records':records,
  'actual_fourteen_parent_scalar_sources':list(map(str,normalized)),
  'actual_original_positive_source_owners':owners,'actual_numeric_source_scales':scales,
  'actual_closed_H_parameter_units':list(map(str,a.units)),
  'logical_bridge':'Fresh244L=s+1-bunitallowsgenuinet=b/Lwitht,t+1units. Closedt=-2forcesb=2(s+1). Actual244JreferencenecessityonH0hasXleading(k-1)(s+1)E,whereE=(s-r)N1/sASunit; literalconstantpluslead*(r-1)(s+1)=0=>X=(r-1)(s+1). NoNormofunknownunit. EARLYoriginal15h1quadraticsintoellgraphandthesetwophasegraphs,actualnindependentX/b,thenoriginalunitYreferencegivesuniqueY. All15positivefullphasegraphmapsbeforetrueoriginalnpolynomials; onlyrationalnumericunitnormalization, fourteenactualscalarnecessities.'})

def fourteen_positive_unit(source,fixed):
 st=time.monotonic();signal.alarm(120);c=Closed();a=c.a;n,s,r,l,k=a.C.gens()
 N1=a.bound(n*s*r-s*s-s*r-r*r);N2=a.bound(n*s*r*r-s*s-s*r*r-r**4)
 a.units=[n,n-1,n+1,n-3,s,s-1,s+1,r,r-1,s-r,s-r*r,N1,N2]
 for key in['actual_fourteen_parent_scalar_sources','actual_original_positive_source_owners','actual_numeric_source_scales']:assert source[key]==fixed[key]
 P=[a.bound(fmpq_mpoly(t,a.C))for t in source['actual_fourteen_parent_scalar_sources']];W=[a.bound(fmpq_mpoly(t,a.C))for t in fixed['actual_fourteen_literal_QQ_weights']];assert len(P)==len(W)==14
 assert sum(len(F.to_dict())for F in P+W)<=100000
 B=a.bound((s-1)*(s+1)*(r-1)*(s-r)*(s-r*r));T=a.pmul(a.pmul(a.pmul(B,B),N1),N2);a.unit(T);assert str(T)==fixed['actual_positive_known_unit_target']
 full=a.z;terms=0
 for wi,pi in zip(W,P):
  V=a.pmul(wi,pi);terms+=len(V.to_dict());assert terms<=100000;full=a.bound(full+V)
 Q,R=divmod(full-T,c.f);assert not R;assert a.bound(a.pmul(Q,c.f)+T)==full
 return finish(a,st,{'actual_fourteen_literal_QQ_weights':list(map(str,W)),
  'actual_full_unreduced_k2_positive_weighted_source':str(full),'actual_full_minpoly_correction':str(Q),
  'actual_known_unit_base':str(B),'actual_positive_AS_unit_target':str(T),'actual_all_unreduced_reference_product_terms':terms,
  'all_closed_H_zero_true_t_minus_two_original_AS_empty':True,
  't_plus_two_AS_unit_on_entire_closed_H_zero_original_AS_domain':True,
  'homogeneous_new_phase_AS_unit':'2*(s+1)*h-beta',
  'logical_bridge':'All14necessaryparentpolynomialsfromoriginalASvanish. LiteralQQweightsmultiplyactualk1sourcesasfullk²beforef; weightedidentity=B²N1N2+fQ,alltargetfactorsknownASunitsonH0. ContradictionatALLclosedt=-2. Onlythen(t+2)unit; Lunit244gives2(s+1)-b=L(t+2)unit,homogeneous2(s+1)h-beta. EntireH0ASempty/generalqplusASemptyNOTclaimed.'})
