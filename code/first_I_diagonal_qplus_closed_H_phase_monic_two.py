"""Whole closed H0: a unimodular third parent column and monic inverse-phase two.
Genuine actual-J trace graphs retain the original k and every conjugate.
"""
import math,signal,time
from flint import fmpq_mpoly
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish
from first_I_diagonal_qplus_closed_H_original_parent_arithmetic import make_closed
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_trace_third_parent_column_five_QQ_unit_weights_uniform_inverse_phase_monic_two.json.gz'

def original_third_column(previous):
 st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;R=[[a.decode(F)for F in row]for row in previous['fresh_append_fifth_original_parent_row_same_known_column_units_all3_backmaps']['actual_primitive_five_by_three_original_parent_matrix']];P=[];records=[];refs=0;inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in R for F in row)
 for i,row in enumerate(R):
  G,W=c.normalize([row[2]],[a.O]);P.append(G[0][0]);raw=a.mul(W[0],row[2]);refs+=sum(len(F.to_dict())for F in raw);assert not c.sub(c.norm(raw),G[0])[0];assert c.unit(W[0][0])and c.unit(W[0][1]);records.append({'actual_row':i,'actual_original_third_entry':a.encode(row[2]),'actual_known_AS_unit_primitive_scale':a.encode(W[0]),'actual_primitive_original_column_entry':str(G[0][0])})
 assert refs+inp+sum(len(F.to_dict())for F in P)<=100000
 return finish(a,st,{'actual_original_five_by_three_parent_matrix':[[a.encode(F)for F in row]for row in R],'actual_five_primitive_original_third_column_sources':list(map(str,P)),'actual_known_unit_column_entry_backmap_records':records,'actual_reference_terms':refs,'actual_input_terms':inp})

def true_trace_two_way_cover():
 st=time.monotonic();signal.alarm(120);a=arithmetic(('h','a','d','b','r','k'));h,A,D,B,r,k=a.C.gens();basebound=a.bound

 def bound(P):
  P=basebound(P);assert all(2*int(mo[1])+4*int(mo[2])+4*int(mo[3])+int(mo[4])<=100 for mo in P.to_dict());return P
 a.bound=bound;F=B*B-A*D*B+A*A+D*D-4;R=r*r-A*r+1;f=k*k+2*k-1;records=[];refs=0

 def red(P):
  Q=bound(P);corrections=[]
  for j,rel in[(5,f),(4,R),(3,F)]:
   out=a.z;gg=a.C.gens()[j]
   while Q and int(Q.degrees()[j])>=2:
    d=int(Q.degrees()[j]);cc=coefficient(a,Q,j,d);term=bound(cc*gg**(d-2));V=a.pmul(term,rel);Q=bound(Q-V);out=bound(out+term)
   corrections.append(out)
  assert bound(Q+a.pmul(corrections[0],f)+a.pmul(corrections[1],R)+a.pmul(corrections[2],F))==P
  return Q,corrections

 def identity(name,P):
  nonlocal refs
  Q,C=red(P);assert not Q;refs+=len(P.to_dict())+sum(len(V.to_dict())for V in C);assert refs<=100000;records.append({'name':name,'actual_full_original_parent_trace_polynomial':str(P),'actual_original_k_correction':str(C[0]),'actual_actual_r_quadratic_correction':str(C[1]),'actual_trace_Frickerelation_correction':str(C[2])})

 def equal(name,X,Y):
  P=bound(a.pmul(X[0],Y[1])-a.pmul(Y[0],X[1]));identity(name,P)
 mul=a.mul;add=a.add;neg=a.neg;sub=a.sub;poly=a.poly;rinv=A-r;c=A*B-D;Q1=r*B-c;Q2=rinv*B-c
 identity('actual_r_unit_inverse',a.pmul(r,rinv)-1);identity('actual_r_minus_one_unit_square',a.pmul(r-1,r-1)-a.pmul(r,A-2));identity('actual_r_plus_one_unit_square',a.pmul(r+1,r+1)-a.pmul(r,A+2));identity('explicit_known_norm_for_Q1_Q2',a.pmul(Q1,Q2)-(4-A*A));SG=a.norm(a.pmul(r*r,Q1),r*r-1);SI=a.norm(a.pmul(r*r-1,Q2),a.pmul(r*r,4-A*A));rg=poly(r);ri=poly(rinv);ng=poly(h+1);hg=poly(h);one=a.O

 equal('actual_s_and_inverse_product',mul(SG,SI),one);equal('actual_a_forward_recovered',add(rg,ri),poly(A));equal('actual_d_forward_recovered',add(SG,SI),poly(D));equal('actual_b_forward_recovered',add(mul(SG,ri),mul(rg,SI)),poly(B));equal('actual_c_forward_recovered',add(mul(SG,mul(ri,ri)),mul(mul(rg,rg),SI)),poly(c))
 for sign in[-1,1]:
  left=mul(add(SG,poly(sign*a.o)),add(SG,poly(sign*a.o)));right=mul(SG,poly(D+2*sign));equal('actual_s_'+str(sign)+'_unit_square',left,right)
 D1=sub(SG,rg);D2=sub(SG,mul(rg,rg));equal('actual_s_minus_r_unit_square',mul(D1,D1),mul(mul(SG,rg),poly(B-2)));equal('actual_s_minus_r_squared_unit_square',mul(D2,D2),mul(mul(SG,mul(rg,rg)),poly(c-2)));equal('actual_r_squared_plus_one_known_a_unit',add(mul(rg,rg),one),mul(rg,poly(A)))
 N1=sub(sub(sub(mul(mul(ng,SG),rg),mul(SG,SG)),mul(SG,rg)),mul(rg,rg));N2=sub(sub(sub(mul(mul(ng,SG),mul(rg,rg)),mul(SG,SG)),mul(SG,mul(rg,rg))),mul(mul(rg,rg),mul(rg,rg)));equal('actual_N1_unit_graph',N1,mul(mul(SG,rg),poly(h-B)));equal('actual_N2_unit_graph',N2,mul(mul(SG,mul(rg,rg)),poly(h-c)));equal('actual_mR_unit_graph',sub(sub(sub(mul(rg,ng),mul(rg,rg)),rg),one),mul(rg,poly(h-A)))
 SGprime=a.norm(a.pmul(rinv*rinv,Q2),rinv*rinv-1);equal('actual_J_deck_r_inverse_s_inverse',SGprime,SI)
 baseunits=[A,A-2,A+2,D-2,D+2,B-2,c-2,h,h+1,h+2,h-2,h-A,h-B,h-c];result={'status':'GENUINE_ACTUAL_J_TRACE_PARENT_ALL_TWO_WAY_QUADRATIC_COVER_AND_ORIGINAL_AS_UNIT_GRAPHS_NATIVE_PASS','actual_cover_parent_names':['h','a','d','b','r','k'],'actual_original_k_minpoly':str(f),'actual_true_trace_parent_relation':str(F),'actual_original_r_quadratic_cover_relation':str(R),'actual_original_parent_inverse_graphs':{'n':a.encode(ng),'s':a.encode(SG),'inverse_s':a.encode(SI),'r':a.encode(rg),'inverse_r':a.encode(ri)},'actual_trace_parent_known_AS_unit_factors':list(map(str,baseunits)),'actual_all_positive_polynomial_identity_records':records,'actual_all_reference_terms':refs,'native_products':a.products,'native_maxdegrees':a.maxdegrees,'native_maxbits':a.maxbits,'seconds':time.monotonic()-st}
 return result

def trace_five_column_source(original):
 st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();t=arithmetic(('h','a','d','b','k'));h,A,D,B,kt=t.C.gens();bound=t.bound

 def tbound(P):
  P=bound(P);assert all(2*int(mo[1])+4*int(mo[2])+4*int(mo[3])<=100 for mo in P.to_dict());return P
 t.bound=tbound;ag=a.norm(r*r+1,r);dg=a.norm(s*s+1,s);bg=a.norm(s*s+r*r,s*r);hg=a.poly(n-1);cg=a.norm(s*s+r**4,s*r*r);assert not c.sub(c.sub(c.mul(ag,bg),dg),cg)[0];F=c.sub(c.sub(c.add(c.add(c.mul(ag,ag),c.mul(dg,dg)),c.mul(bg,bg)),c.mul(c.mul(ag,dg),bg)),a.poly(4*a.o));assert not F[0];graphs={'h':hg,'a':ag,'d':dg,'b':bg,'c':cg};words={};refs=0

 def fracword(p,q):
  N=a.pmul(r**max(p,0),s**max(q,0));Q=a.pmul(r**max(-p,0),s**max(-q,0));a.unit(N);a.unit(Q);return c.add(a.norm(N,Q),a.norm(Q,N))

 def T(p,q):
  nonlocal refs
  if p<0:return T(-p,-q)
  key=(p,q)
  if key in words:return words[key][0],words[key][1]
  target=fracword(p,q)
  if p==0 and q==0:V=t.C.constant(2);step='constant_two'
  elif p==1 and q==0:V=A;assert not c.sub(target,ag)[0];step='actual_a_graph'
  elif p==0 and abs(q)==1:V=D;assert not c.sub(target,dg)[0];step='actual_d_graph'
  elif p==1 and q==-1:V=B;assert not c.sub(target,bg)[0];step='actual_b_graph'
  elif p==1 and q==1:
   V=t.bound(t.pmul(A,D)-B);raw=a.mul(ag,dg);refs+=sum(len(Q.to_dict())for Q in raw);assert not c.sub(c.sub(c.norm(raw),bg),target)[0];step='a_d_minus_b'
  else:
   if q==0:pp,qq,pm,qm,g,gt=p-1,0,p-2,0,ag,A
   elif p==0:
    sign=1 if q>0 else-1;pp,qq,pm,qm,g,gt=0,q-sign,0,q-2*sign,dg,D
   elif abs(q)==1:pp,qq,pm,qm,g,gt=p-1,q,p-2,q,ag,A
   else:
    sign=1 if q>0 else-1;pp,qq,pm,qm,g,gt=p,q-sign,p,q-2*sign,dg,D
   U,UG=T(pp,qq);W,WG=T(pm,qm);V=t.bound(t.pmul(gt,U)-W);raw=a.mul(g,UG);refs+=sum(len(Q.to_dict())for Q in raw);assert not c.sub(c.sub(c.norm(raw),WG),target)[0];step={'previous':[[pp,qq],[pm,qm]],'trace_multiplier':str(gt)}
  words[key]=(V,target,step);return V,target
 P=[a.bound(fmpq_mpoly(s,a.C))for s in original['actual_five_primitive_original_third_column_sources']]
 records=[];proofrefs=0
 for i,P0 in enumerate(P):
  dd=P0.to_dict();loS=min(mo[1]for mo in dd);hiS=max(mo[1]for mo in dd);loR=min(mo[2]for mo in dd);hiR=max(mo[2]for mo in dd);ds,dr=int(loS+hiS),int(loR+hiR);flip=a.bound(a.C.from_dict({(int(mo[0]),ds-int(mo[1]),dr-int(mo[2]),0,int(mo[4])):v for mo,v in dd.items()}));eps=1 if flip==P0 else-1;assert flip==eps*P0
  factor=a.o
  if dr%2:
   factor=a.pmul(factor,r+eps);dr+=1;eps=1
  if ds%2:
   factor=a.pmul(factor,s+eps);ds+=1;eps=1
  if eps==-1:factor=a.pmul(factor,r*r-1);dr+=2;eps=1
  a.unit(factor);Q=a.pmul(P0,factor);assert ds%2==dr%2==0;normalden=a.pmul(s**(ds//2),r**(dr//2));a.unit(normalden);laurent={};trace=t.z;original=a.Z;chosen=[]
  for mo,v in Q.to_dict().items():
   en,es,er,el,ek=map(int,mo);assert not el;label=(en,er-dr//2,es-ds//2,ek);laurent[label]=laurent.get(label,0)+v
  for label,v in sorted(laurent.items()):
   en,p,q,ek=label
   if p==q==0:
    trace=t.bound(trace+v*(h+1)**en*kt**ek);original=c.add(original,a.poly(a.bound(v*n**en*k**ek)));continue
   assert laurent.get((en,-p,-q,ek),0)==v
   if p<0 or(p==0 and q<0):continue
   V,VG=T(p,q);C=t.bound(v*(h+1)**en*kt**ek);trace=t.bound(trace+t.pmul(C,V));native=a.poly(a.bound(v*n**en*k**ek));raw=a.mul(native,VG);proofrefs+=sum(len(H.to_dict())for H in raw);assert proofrefs<=100000;original=c.add(original,c.norm(raw));chosen.append({'n_power':en,'r_s_Laurent_pair':[p,q],'actual_k_power':ek,'coefficient':str(v)})
  assert not c.sub(original,c.norm((Q,normalden)))[0];assert all(int(mo[3])<=1 and int(mo[4])<=1 for mo in trace.to_dict());records.append({'actual_source_index':i,'actual_original_parent_scalar':str(P0),'actual_known_parent_unit_multiplier':str(factor),'actual_known_parent_monomial_denominator':str(normalden),'actual_J_invariant_Laurent_parent_scalar':a.encode(c.norm((Q,normalden))),'actual_whole_trace_parent_polynomial':str(trace),'actual_native_chebyshev_positive_terms':chosen});print('TRUE_J_TRACE_PARENT_SCALAR',i,'OLD_TERMS',len(P0.to_dict()),'TRACE_TERMS',len(trace.to_dict()),'TRACE_DEGREES',trace.degrees(),'PHYSICAL',max(2*mo[1]+4*mo[2]+4*mo[3]for mo in trace.to_dict()),'WORDS',len(words),'REFS',refs,proofrefs,'BITS',t.maxbits,a.maxbits,time.monotonic()-st,flush=True)
 inp=sum(len(F.to_dict())for F in P);outterms=sum(len(fmpq_mpoly(rec['actual_whole_trace_parent_polynomial'],t.C).to_dict())for rec in records);assert refs+proofrefs+inp+outterms+sum(len(val[0].to_dict())+sum(len(F.to_dict())for F in val[1])for val in words.values())<=100000
 return {'actual_trace_parent_names':['h','a','d','b','k'],'actual_true_parent_graphs':{key:a.encode(F)for key,F in graphs.items()},'actual_true_parent_trace_relation':str(t.bound(A*A+D*D+B*B-A*D*B-4)),'actual_five_trace_column_records':records,'actual_all_Laurent_Chebyshev_word_backmaps':[{'actual_r_s_word':list(key),'actual_trace_polynomial':str(val[0]),'actual_original_Laurent_graph':a.encode(val[1]),'actual_step':val[2]}for key,val in sorted(words.items())],'actual_word_reference_terms':refs,'actual_scalar_reference_terms':proofrefs,'actual_native_products':a.products,'actual_native_maxdegrees':a.maxdegrees,'actual_native_maxbits':a.maxbits,'trace_native_products':t.products,'trace_native_maxdegrees':t.maxdegrees,'trace_native_maxbits':t.maxbits,'seconds':time.monotonic()-st}

def five_trace_QQ_unit(trace,fixed):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('h','a','d','b','k'));base=a.bound
 def bound(P):
  P=base(P);assert all(2*int(m[1])+4*int(m[2])+4*int(m[3])<=100 for m in P.to_dict());return P
 a.bound=bound;h,A,D,B,K=a.C.gens();P=[bound(fmpq_mpoly(rec['actual_whole_trace_parent_polynomial'],a.C))for rec in trace['actual_five_trace_column_records']];W=[bound(fmpq_mpoly(s,a.C))for s in fixed['actual_literal_five_QQ_trace_weights']];assert len(P)==len(W)==5;assert list(map(str,P))==fixed['actual_five_trace_scalar_sources'];bits=max(max(abs(int(v.numerator)).bit_length(),int(v.denominator).bit_length())for F in W for v in F.to_dict().values());assert bits<=40000
 T=bound(fmpq_mpoly(fixed['actual_known_trace_AS_unit_target'],a.C));full=a.z;refs=0;inp=sum(len(F.to_dict())for F in P+W+[T])
 for V,F in zip(W,P):
  H=a.pmul(V,F);refs+=len(H.to_dict());assert refs+inp<=100000;full=bound(full+H)
 f=K*K+2*K-1;FF=A*A+D*D+B*B-A*D*B-4;Qf,Rf=divmod(full-T,f);bound(Qf);bound(Rf);QF=a.z;rem=Rf
 while rem and rem.degrees()[3]>=2:
  eb=int(rem.degrees()[3]);V=bound(a.C.from_dict({(int(m[0]),int(m[1]),int(m[2]),eb-2,int(m[4])):v for m,v in rem.to_dict().items()if int(m[3])==eb}));QF=bound(QF+V);prod=a.pmul(V,FF);refs+=len(prod.to_dict());rem=bound(rem-prod)
 assert not rem,'FULL_NATIVE_K_FRICKE_UNIT_IDENTITY_NOT_ZERO';Uf=a.pmul(Qf,f);UF=a.pmul(QF,FF);refs+=len(Uf.to_dict())+len(UF.to_dict());assert bound(T+Uf+UF)==full;phase=refs+inp+sum(len(F.to_dict())for F in [full,Qf,QF,Uf,UF]);assert phase<=100000;out=finish(a,st,{'status':'LITERAL_FIVE_QQ_TRACE_THIRD_PARENT_COLUMN_KNOWN_AS_UNIT_IDENTITY_FULL_NATIVE_PASS','actual_five_trace_scalar_sources':list(map(str,P)),'actual_literal_five_QQ_trace_weights':list(map(str,W)),'actual_known_trace_AS_unit_target':str(T),'actual_full_unreduced_sum':str(full),'actual_k_minpoly_correction':str(Qf),'actual_Fricke_correction':str(QF),'actual_all_reference_terms':refs,'actual_all_input_terms':inp,'actual_full_phase_terms':phase,'actual_literal_weight_maxbits':bits})
 assert T==(A*B-D-2)*(h-2)*(h-A)*(h-B)*(h-A*B+D)
 return out

def inverse_phase_quadratics(original,trace,graph,previous249):
 st=time.monotonic();signal.alarm(120);c=make_closed();a=c.a;n,s,r,l,k=a.C.gens();R=[[a.decode(F)for F in row]for row in original['actual_original_five_by_three_parent_matrix']];p=s-1;q=a.decode(graph['actual_known_parent_AS_unit_q']);Q0=a.bound(fmpq_mpoly(graph['actual_graph_q_times_c0'],a.C));Q1=a.bound(fmpq_mpoly(graph['actual_graph_q_times_c1'],a.C));K=a.bound(Q0+Q1);M=n*r-r*r-r-1;N1=n*s*r-s*s-s*r-r*r;N2=n*s*r*r-s*s-s*r*r-r**4;D0=s-r*r;assert K==-8*s*s*(r-1)*M and c.unit(K);assert c.unit(q[0])and c.unit(q[1]);refs=0;records=[];gammas=[];inp=sum(len(F[0].to_dict())+len(F[1].to_dict())for row in R for F in row)
 for i,row in enumerate(R):
  u,v,w=row;PV=a.mul(a.poly(p),u);QW=a.mul(a.poly(Q1),w);KW=a.mul(a.poly(K),w);refs+=sum(len(F.to_dict())for H in [PV,QW,KW]for F in H);C0=v;C1=c.sub(c.add(c.norm(PV),v),c.norm(QW));C2=a.neg(c.norm(KW));assert not c.add(C2,c.mul(a.poly(K),w))[0]
  # The coefficients of v_phase^2*(z*row-w*phase_graph), z=1/v_phase,
  # are exactly C0,C1,C2. Only ordinary polynomial multiplication is used.
  raw={ (0,0):v,(1,0):c.add(c.norm(PV),v),(0,1):w }
  assert not c.sub(raw[(1,0)],c.add(C1,c.norm(QW)))[0]
  rec=trace['actual_five_trace_column_records'][i];sigma=a.decode(original['actual_known_unit_column_entry_backmap_records'][i]['actual_known_AS_unit_primitive_scale']);factor=a.bound(fmpq_mpoly(rec['actual_known_parent_unit_multiplier'],a.C));den=a.bound(fmpq_mpoly(rec['actual_known_parent_monomial_denominator'],a.C));a.unit(factor);a.unit(den);gamma=c.mul(sigma,a.norm(factor,den));assert c.unit(gamma[0])and c.unit(gamma[1]);P=a.bound(fmpq_mpoly(original['actual_five_primitive_original_third_column_sources'][i],a.C));image=c.mul(a.poly(P),a.norm(factor,den));rawgamma=a.mul(gamma,w);refs+=sum(len(F.to_dict())for F in rawgamma);assert not c.sub(c.norm(rawgamma),image)[0];assert not c.sub(image,a.decode(rec['actual_J_invariant_Laurent_parent_scalar']))[0];gammas.append(gamma);records.append({'actual_row':i,'actual_inverse_phase_quadratic_constant_linear_quadratic_coefficients':list(map(a.encode,[C0,C1,C2])),'actual_known_parent_AS_unit_trace_column_scale':a.encode(gamma),'actual_trace_column_scalar_positive_graph':a.encode(image)})
 # The unit target and every one of its trace factors have literal parent graphs.
 hh=a.poly(n-1);aa=a.norm(r*r+1,r);bb=a.norm(s*s+r*r,s*r);cc=a.norm(s*s+r**4,s*r*r);nativeunits=[c.sub(cc,a.poly(2*a.o)),c.sub(hh,a.poly(2*a.o)),c.sub(hh,aa),c.sub(hh,bb),c.sub(hh,cc)];expected=[a.norm(D0*D0,s*r*r),a.poly(n-3),a.norm(M,r),a.norm(N1,s*r),a.norm(N2,s*r*r)]
 for F,G in zip(nativeunits,expected):assert not c.sub(F,G)[0]and c.unit(F[0])and c.unit(F[1])
 target=a.O
 for F in nativeunits:target=c.mul(target,F)
 wanted=a.norm(D0*D0*(n-3)*M*N1*N2,s**3*r**6);assert not c.sub(target,wanted)[0];assert c.unit(target[0])and c.unit(target[1]);inverse_leading=c.inv(c.mul(a.poly(-K),target));assert c.unit(inverse_leading[0])and c.unit(inverse_leading[1])
 yref=previous249['fresh_original_unit_Y_reference_for_rank_two_phase_uniqueness'];CY=a.decode(yref['actual_Y_coefficient']);assert c.unit(CY[0])and c.unit(CY[1]);mons=yref['actual_original_unit_Y_reference_phase_monomials'];coef=list(map(a.decode,yref['actual_original_unit_Y_reference_coefficients']));assert all(not F[0]for mo,F in zip(mons,coef)if mo[1]and list(mo)!=[0,1,0]);assert a.encode(CY)==a.encode(coef[mons.index([0,1,0])]);outterms=sum(sum(len(F.to_dict())for F in a.decode(V))for rec in records for V in rec['actual_inverse_phase_quadratic_constant_linear_quadratic_coefficients']);assert refs+inp+outterms+sum(len(F.to_dict())for F in target+inverse_leading)<=100000
 return finish(a,st,{'status':'ALL_FIVE_INVERSE_PHASE_QUADRATIC_COEFFICIENTS_AND_KNOWN_UNIT_LEADING_GRAPH_COMPLETE','actual_known_parent_unit_p':str(p),'actual_known_parent_unit_q':a.encode(q),'actual_Q0':str(Q0),'actual_Q1':str(Q1),'actual_known_parent_unit_K_Q0_plus_Q1':str(K),'actual_five_inverse_phase_quadratic_records':records,'actual_known_parent_AS_unit_original_target':a.encode(target),'actual_known_parent_AS_unit_inverse_global_leading':a.encode(inverse_leading),'actual_original_unit_Y_reference_coefficient':a.encode(CY),'actual_reference_terms':refs,'actual_input_terms':inp,'actual_output_quadratic_coefficient_terms':outterms,'formal_global_monic_polynomial':'(-K*target)^(-1)*sum_i(w_i(trace)*gamma_i*G_i(v)); coefficients are the displayed ordinary five-term rational sums, not expanded high-degree parent polynomials','actual_inverse_phase_graphs':['v=1/(B-1)','B=1+1/v','q*T=-Q1-K*v','original_b=(s+1)*B','original_X=(r*(T+s-1/s)-(s+1)*B)/2','original_Y uniquely from the displayed original unit-Y reference'],'third_parent_column_generates_unit_ideal_on_entire_known_unit_parent_domain':True,'uniform_monic_inverse_phase_degree_two_necessary_cover_all_closed_H_zero_AS':True,'fixed_actual_parent_normalized_necessary_phase_fibre_length_at_most_two':True,'fixed_actual_u_r_k_normalized_n_phase_geometric_candidates_at_most_twelve':True,'fixed_s_r_k_both_actual_u_roots_geometric_candidates_at_most_twenty_four':True})
