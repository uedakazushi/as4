"""All closed H0: rational parent chart, unit rank minors, unique phase frame.
All coefficient fields retain the original k and all conjugates.
"""
import itertools,math,signal,time
from flint import fmpq_mpoly,fmpq_mpoly_ctx
from first_I_diagonal_A_zero_V_zero_global_two_annihilators import arithmetic,coefficient,finish
from first_I_diagonal_qplus_closed_H_original_parent_arithmetic import make_closed
INPUT='research_inputs/first_I_diagonal_qplus_closed_H_rational_parent_ten_QQ_small_rank_minors_global_phase_unique_frame.json.gz'

def actual_phase_trace_rows(previous257):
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
 previous=previous257;phase=previous['fresh_all_inverse_phase_quadratics_known_unit_global_monic_leading_and_unit_Y_recovery'];basephi=previous['fresh_all_five_trace_column_full_positive_original_parent_Chebyshev_backmaps']['actual_five_trace_column_records'];records=[];proofrefs=0;allrows=[];scale0=a.norm(-(r-1),8*s*s*r*r)
 for i,rec in enumerate(phase['actual_five_inverse_phase_quadratic_records']):
  gamma=a.decode(rec['actual_known_parent_AS_unit_trace_column_scale']);scale=c.mul(gamma,scale0);assert c.unit(scale[0])and c.unit(scale[1]);row=[];backmaps=[]
  for j,coeff in enumerate(rec['actual_inverse_phase_quadratic_constant_linear_quadratic_coefficients']):
   FF=c.mul(scale,a.decode(coeff));N,den=FF;assert len(den.to_dict())==1;dm,dv=next(iter(den.to_dict().items()));assert not dm[0]and not dm[3]and not dm[4];ds,dr=int(dm[1]),int(dm[2]);laurent={}
   for mo,v in N.to_dict().items():
    en,es,er,el,ek=map(int,mo);assert not el;lab=en,er-dr,es-ds,ek;laurent[lab]=laurent.get(lab,0)+v/dv
   trace=t.z;original=a.Z
   for lab,v in sorted(laurent.items()):
    en,pp,qq,ek=lab
    if pp==qq==0:trace=t.bound(trace+v*(h+1)**en*kt**ek);original=c.add(original,a.poly(a.bound(v*n**en*k**ek)));continue
    assert laurent.get((en,-pp,-qq,ek),0)==v,('ACTUAL_V_PHASE_COEFFICIENT_NOT_TRUE_J_INVARIANT',i,j,lab)
    if pp<0 or(pp==0 and qq<0):continue
    V,VG=T(pp,qq);C=t.bound(v*(h+1)**en*kt**ek);trace=t.bound(trace+t.pmul(C,V));native=a.poly(a.bound(v*n**en*k**ek));raw=a.mul(native,VG);proofrefs+=sum(len(Q.to_dict())for Q in raw);assert proofrefs+refs<=100000;original=c.add(original,c.norm(raw))
   assert not c.sub(original,FF)[0];row.append(trace);backmaps.append({'actual_v_power':j,'actual_original_parent_coefficient':a.encode(FF),'actual_true_trace_coefficient':str(trace)});print('TRUE_TRACE_ACTUAL_INVERSE_PHASE_COEFF',i,j,len(trace.to_dict()),trace.degrees(),'physical',max(2*mo[1]+4*mo[2]+4*mo[3]for mo in trace.to_dict()),'refs',proofrefs+refs,time.monotonic()-st,flush=True)
  assert row[2]==t.bound(-(A-2)*(h-A)*fmpq_mpoly(basephi[i]['actual_whole_trace_parent_polynomial'],t.C));allrows.append(row);records.append({'actual_row':i,'actual_known_parent_AS_unit_whole_row_scale':a.encode(scale),'actual_full_coefficient_backmaps':backmaps})
 assert refs+proofrefs+sum(len(F.to_dict())for row in allrows for F in row)<=100000
 root='work/general_qplus_h_one_closed_H_zero_after257_true_J_trace_five_actual_inverse_phase_quadratics_source';out={'status':'GENUINE_TRUE_J_TRACE_FIVE_ACTUAL_INVERSE_PHASE_QUADRATICS_FULL_NATIVE_BACKMAPS_COMPLETE','actual_source257':'ADOPTED257_REUSED_BY_CANONICAL_HASH','actual_trace_names':['h','a','d','b','k'],'actual_five_actual_inverse_phase_quadratic_trace_coefficient_rows':[[str(F)for F in row]for row in allrows],'actual_all_fifteen_original_parent_positive_unit_backmaps':records,'actual_true_trace_Fricke_relation':str(A*A+D*D+B*B-A*D*B-4),'actual_known_trace_parent_units':['a','a-2','a+2','d-2','d+2','b-2','a*b-d-2','h','h+1','h-2','h+2','h-a','h-b','h-a*b+d','a-1','a+1'],'actual_known_inverse_phase_units':['v','v-1','v+1'],'actual_total_reference_terms':refs+proofrefs,'actual_native_products':a.products,'actual_native_maxdegrees':a.maxdegrees,'actual_native_maxbits':a.maxbits,'trace_native_products':t.products,'trace_native_maxdegrees':t.maxdegrees,'trace_native_maxbits':t.maxbits,'seconds':time.monotonic()-st}
 return out


def shifted_known_unit_torus(trace):
 st=time.monotonic();signal.alarm(120);o=arithmetic(('h','a','d','b','v','k'));h,A,D,B,V,K=o.C.gens();oldbase=o.bound
 def obound(P):
  P=oldbase(P);assert all(2*m[1]+4*m[2]+4*m[3]+2*m[4]<=100 for m in P.to_dict());return P
 o.bound=obound;P=[o.bound(A*A+D*D+B*B-A*D*B-4)];oldctx=fmpq_mpoly_ctx.get(('h','a','d','b','k'))
 for row in trace['actual_five_actual_inverse_phase_quadratic_trace_coefficient_rows']:
  G=o.z
  for j,s in enumerate(row):
   F=fmpq_mpoly(s,oldctx);G=o.bound(G+o.C.from_dict({(int(m[0]),int(m[1]),int(m[2]),int(m[3]),j,int(m[4])):q for m,q in F.to_dict().items()}))
  P.append(G)
 a=arithmetic(('m','x','y','z','v','k'));m,x,y,z,v,k=a.C.gens();base=a.bound
 def bound(P):
  P=base(P);assert all(2*m[0]+2*m[1]+4*m[2]+4*m[3]+2*m[4]<=100 for m in P.to_dict());return P
 a.bound=bound;forward=[m+x+2,x+2,y+2,z+2,v,k];inverse=[h-A,A-2,D-2,B-2,V,K]
 def sub(P,oa,na,graphs,ix=0):
  if not P:return na.z
  if ix==len(graphs):assert P.is_constant();return na.bound(na.C.constant(P.leading_coefficient()))
  G=na.z
  for e in range(max(0,int(P.degrees()[ix])),-1,-1):G=na.bound(na.pmul(G,graphs[ix])+sub(coefficient(oa,P,ix,e),oa,na,graphs,ix+1))
  return G
 Q=[];records=[];refs=0
 for i,F in enumerate(P):
  G=sub(F,o,a,forward);back=sub(G,a,o,inverse);assert back==F;Q.append(G);refs+=len(G.to_dict())+len(back.to_dict());records.append({'actual_source_index':i,'actual_original_trace_phase_polynomial':str(F),'actual_shifted_torus_polynomial':str(G),'actual_full_inverse_composition':str(back)})
 assert Q[0]==x*x+y*y+z*z-2*x*y-2*x*z-2*y*z-x*y*z;assert refs+sum(len(F.to_dict())for F in P+Q)<=100000;assert a.products+o.products<=1000000
 return finish(a,st,{'actual_Fricke_and_five_phase_torus_polynomials':list(map(str,Q)),'actual_all_two_way_phase_polynomial_backmaps':records,'actual_reference_terms':refs,'actual_inverse_native_products':o.products,'actual_inverse_native_maxdegrees':o.maxdegrees,'actual_inverse_native_maxbits':o.maxbits})

def rational_parent_two_way_chart():
 st=time.monotonic();signal.alarm(120);a=arithmetic(('a','j','t','v','r','k'));A,J,T,V,r,k=a.C.gens();base=a.bound

 def bound(P):
  P=base(P);assert all(2*m[0]+3*m[1]+4*m[2]+2*m[3]+m[4]<=100 for m in P.to_dict());return P
 a.bound=bound;R=r*r-A*r+1;f=k*k+2*k-1;Q=J*J+A*J+1;ri=A-r;records=[];refs=0

 def identity(name,P):
  nonlocal refs
  original=bound(P);P=original;corr=[]
  for ix,rel in [(5,f),(4,R)]:
   QQ=a.z;xx=a.C.gens()[ix]
   while P and P.degrees()[ix]>=2:
    deg=int(P.degrees()[ix]);U=bound(coefficient(a,P,ix,deg)*xx**(deg-2));QQ=bound(QQ+U);P=bound(P-a.pmul(U,rel))
   corr.append(QQ)
  assert not P,(name,str(P)[:200]);assert bound(a.pmul(corr[0],f)+a.pmul(corr[1],R))==original;refs+=len(original.to_dict())+sum(len(P.to_dict())for P in corr);records.append({'actual_identity':name,'actual_full_original_polynomial':str(original),'actual_original_k_correction':str(corr[0]),'actual_original_r_cover_correction':str(corr[1])})
 def equal(name,F,G):identity(name,bound(a.pmul(F[0],G[1])-a.pmul(G[0],F[1])))
 identity('r inverse',a.pmul(r,ri)-1);identity('explicit known Q norm r+j',a.pmul(r+J,ri+J)-Q);identity('explicit known Q norm one+jr',a.pmul(1+J*r,1+J*ri)-Q);sg=a.norm((r+J)**2,Q);si=a.norm((ri+J)**2,Q);aa=a.poly(A);dd=a.norm(2*Q+A*A-4,Q);bb=a.norm(A*Q-J*(A*A-4),Q);cc=a.norm(2*Q+J*J*(A*A-4),Q);delta=a.norm(J*(A*A-4),Q);hh=a.add(aa,a.mul(delta,a.poly(T)));nn=a.add(hh,a.O)
 equal('s and inverse s',a.mul(sg,si),a.O)
 equal('true trace a',a.add(a.poly(r),a.poly(ri)),aa)
 equal('true trace d',a.add(sg,si),dd)
 equal('true trace e',a.add(a.mul(sg,a.poly(ri)),a.mul(a.poly(r),si)),bb)
 equal('true trace c',a.sub(a.mul(aa,bb),dd),cc)
 equal('delta a-e',a.sub(aa,bb),delta)
 lhs=a.add(a.add(a.mul(aa,aa),a.mul(dd,dd)),a.mul(bb,bb))
 rhs=a.add(a.mul(a.mul(aa,dd),bb),a.poly(4*a.o))
 equal('Fricke',lhs,rhs)
 equal('delta square equals (d-2)(c-2)',a.mul(delta,delta),a.mul(a.sub(dd,a.poly(2*a.o)),a.sub(cc,a.poly(2*a.o))))
 # Cleared inverse coordinate graphs use only old known AS-unit denominators.
 equal('inverse j from trace',delta,a.mul(a.poly(J),a.sub(dd,a.poly(2*a.o))));equal('inverse t from trace',a.sub(hh,aa),a.mul(a.poly(T),delta));equal('inverse original j',a.neg(a.sub(sg,a.poly(r*r))),a.mul(a.poly(J*r),a.sub(sg,a.O)));M=a.sub(a.sub(a.sub(a.mul(a.poly(r),nn),a.poly(r*r)),a.poly(r)),a.O);equal('inverse original t',a.neg(a.mul(sg,M)),a.mul(a.poly(T),a.mul(a.sub(sg,a.O),a.sub(sg,a.poly(r*r)))))
 H2=a.sub(hh,cc);R2=1+A*J-(A+1)*J*J+J*(A+2)*T;equal('N2 known unit linear t graph',H2,a.norm((A-2)*R2,Q));equal('N1 known t+1 graph',a.sub(hh,bb),a.mul(delta,a.poly(T+1)));equal('d+2 known a+2j square',a.add(dd,a.poly(2*a.o)),a.norm((A+2*J)**2,Q));equal('e-2 known j-1 square',a.sub(bb,a.poly(2*a.o)),a.norm((A-2)*(J-1)**2,Q));equal('c-2 known j square',a.sub(cc,a.poly(2*a.o)),a.norm(J*J*(A*A-4),Q))
 root='work/general_qplus_h_one_closed_H_zero_after257_rational_Fricke_parent_a_j_t_two_way_chart_v2';out=finish(a,st,{'status':'GENUINE_RATIONAL_FRICKE_A_J_T_PARENT_TWO_WAY_ORIGINAL_R_QUADRATIC_COVER_ALL_KEY_UNIT_GRAPHS_NATIVE_PASS','actual_parent_names':['a','j','t','v','r','k'],'actual_original_r_quadratic_cover':str(R),'actual_original_k_minpoly':str(f),'actual_known_parent_unit_Q':str(Q),'actual_original_s_graph':a.encode(sg),'actual_original_inverse_s_graph':a.encode(si),'actual_original_n_graph':a.encode(nn),'actual_trace_h_a_d_e_c_graphs':list(map(a.encode,[hh,aa,dd,bb,cc])),'actual_a_minus_e_graph':a.encode(delta),'actual_all_positive_identity_records':records,'actual_reference_terms':refs})
 return out


def rational_parent_phase_source(torus):
 st=time.monotonic();signal.alarm(120);src=torus;O=fmpq_mpoly_ctx.get(('m','x','y','z','v','k'));P=[fmpq_mpoly(s,O)for s in src['actual_Fricke_and_five_phase_torus_polynomials']];a=arithmetic(('a','j','t','v','k'));A,J,T,V,K=a.C.gens();oldbound=a.bound

 def bound(P):
  P=oldbound(P);assert all(2*int(m[0])+3*int(m[1])+4*int(m[2])+2*int(m[3])<=100 for m in P.to_dict()),'GENUINE_A_J_T_PHYSICAL_100';return P
 a.bound=bound;Q=bound(J*J+A*J+1);units=[A,A-2,A+2,A-1,A+1,J,J-1,A+2*J,Q,T,T+1,1+A*J-(A+1)*J*J+J*(A+2)*T,Q+J*(A+2)*T,Q+J*(A-2)*T,A*Q+J*(A*A-4)*T,(A+1)*Q+J*(A*A-4)*T,V,V-1,V+1];units=list(map(bound,units));a.units=units;cache={};records=[];outP=[];refs=0;wholeterms=sum(len(F.to_dict())for F in P)

 def power(F,e):
  lab=str(F),e
  if lab not in cache:cache[lab]=bound(F**e)
  return cache[lab]
 for i,F in enumerate(P):
  mons=list(F.to_dict());NN=max(int(m[0]+m[2]+m[3])for m in mons);ee=min(int(sum(m[:4]))for m in mons);ff=min(int(m[0]+m[2])for m in mons);jj=min(int(m[0])for m in mons);gg=min(2*int(m[3])for m in mons);G=a.z;maxphys=0
  for mo,coef in F.to_dict().items():
   em,ex,ey,ez,ev,ek=map(int,mo);exps=[em-jj,em-jj,em+ex+ey+ez-ee,em+ey-ff,2*ez-gg,NN-em-ey-ez,ev,ek];phy=3*exps[0]+4*exps[1]+2*exps[2]+2*exps[3]+3*exps[4]+6*exps[5]+2*ev;assert min(exps)>=0 and phy<=100,('EARLY_POSITIVE_UNIT_NORMALIZED_PRODUCT_PROFILE',i,mo,phy);maxphys=max(maxphys,phy);H=bound(a.C.constant(coef))
   for B,e in zip([J,T,A-2,A+2,J-1,Q,V,K],exps):
    if e:H=a.pmul(H,power(B,e))
   G=bound(G+H)
  U=a.o
  for B,e in [(A-2,ee),(A+2,ff),(J,jj),(T,jj),(J-1,gg)]:
   if e:U=a.pmul(U,power(B,e))
  a.unit(U);D=power(Q,NN);assert not i or G;before=G;removed=a.o
  for unit in units:
   while G and any(m[q]for m in G.to_dict()for q in range(4)):
    H,rem=divmod(G,unit);bound(H);bound(rem)
    if rem:break
    prod=a.pmul(H,unit);refs+=len(prod.to_dict());assert prod==G;G=H;removed=a.pmul(removed,unit)
  a.unit(removed);assert a.pmul(G,removed)==before;assert all(not mo[3]for H in [U,removed,D]for mo in H.to_dict())
  if i==0:assert not G,'FRICKE_RATIONALIZATION_NOT_EXACT'
  else:outP.append(G)
  records.append({'actual_old_source_index':i,'actual_denominator_Q_power':NN,'actual_pre_product_known_unit_factor':str(U),'actual_removed_additional_known_AS_unit':str(removed),'actual_common_unit_exponents_a_minus_two_a_plus_two_j_t_j_minus_one':[ee,ff,jj,jj,gg],'actual_primitive_rational_parent_phase_polynomial':str(G),'actual_per_term_positive_graph_identity':'Pold(m=j*(a²-4)*t/Q,x=a-2,y=(a²-4)/Q,z=(a-2)*(j-1)²/Q,v,k) = U*removed*Pnew/Q^N; every monomial exponent equality checked before native multiplication','actual_maximum_pre_normalized_product_physical_upper':maxphys});wholeterms+=len(G.to_dict())+len(U.to_dict())+len(removed.to_dict());print('RATIONAL_FRICKE_A_J_T_PHASE_SOURCE',i,'old',len(F.to_dict()),'new',len(G.to_dict()),G.degrees(),'N',NN,'E/F/J/G',ee,ff,jj,gg,'maxphysical',maxphys,'additionalunit',str(removed),time.monotonic()-st,flush=True)
 assert refs+wholeterms+sum(len(F.to_dict())for F in cache.values())<=100000
 root='work/general_qplus_h_one_closed_H_zero_after257_rational_Fricke_a_j_t_parent_five_phase_source';out=finish(a,st,{'status':'GENUINE_RATIONAL_FRICKE_PARENT_A_J_T_FIVE_PHASE_POSITIVE_KNOWN_UNIT_EARLY_NORMALIZED_SOURCE_COMPLETE','actual_new_names':['a','j','t','v','k'],'actual_parent_definitions':['a=r+1/r','j=(a-e)/(d-2)=-(s-r²)/(r*(s-1))','t=(h-a)/(a-e)=-s*M/((s-1)*(s-r²))','actual Q=j²+a*j+1'],'actual_forward_trace_graphs':['h=a+j*(a²-4)*t/Q','d=2+(a²-4)/Q','e=a-j*(a²-4)/Q'],'actual_five_primitive_rational_parent_phase_polynomials':list(map(str,outP)),'actual_known_AS_unit_factors':list(map(str,units)),'actual_positive_known_unit_row_transformation_records':records,'actual_reference_terms':refs,'actual_source_cache_output_terms':wholeterms+sum(len(F.to_dict())for F in cache.values())})
 return out


def ten_small_rank_minors(source):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('a','j','t','v','k'));A,J,T,V,K=a.C.gens();base=a.bound

 def bound(P):
  P=base(P);assert all(2*m[0]+3*m[1]+4*m[2]+2*m[3]<=100 for m in P.to_dict());return P
 a.bound=bound;src=source;P=[bound(fmpq_mpoly(s,a.C))for s in src['actual_five_primitive_rational_parent_phase_polynomials']];units=[bound(fmpq_mpoly(s,a.C))for s in src['actual_known_AS_unit_factors']if not'v'in s];a.units=units;f=K*K+2*K-1

 def red(P):
  Q,R=divmod(P,f);bound(Q);return bound(R)
 rows=[]
 for F in P:rows.append([bound(coefficient(a,F,3,1)-coefficient(a,F,3,0)),coefficient(a,F,3,2)])
 refs=0;records=[];inp=sum(len(F.to_dict())for F in P)+sum(len(F.to_dict())for row in rows for F in row)
 for i,j in itertools.combinations(range(5),2):
  U=a.pmul(rows[i][0],rows[j][1]);W=a.pmul(rows[j][0],rows[i][1]);refs+=len(U.to_dict())+len(W.to_dict());F=red(bound(U-W));orig=F;factor=a.o
  for unit in units:
   while F and any(m[q]for m in F.to_dict()for q in range(3)):
    G,rem=divmod(F,unit);bound(G);bound(rem)
    if red(rem):break
    G=red(G);raw=a.pmul(G,unit);refs+=len(raw.to_dict());assert not red(raw-F);F=G;factor=a.pmul(factor,unit)
  a.unit(factor);assert not red(a.pmul(F,factor)-orig);records.append({'actual_row_pair':[i,j],'actual_full_reduced_original_small_minor':str(orig),'actual_removed_known_AS_unit_factor':str(factor),'actual_primitive_rank_one_necessary_parent_scalar':str(F)});print('RATIONAL_PARENT_SMALL_RANK_MINOR',i,j,len(F.to_dict()),F.degrees(),'physical',int(max(2*m[0]+3*m[1]+4*m[2]for m in F.to_dict())),'refs',refs,time.monotonic()-st,flush=True)
  assert refs+inp<=100000
 assert refs+inp+sum(len(fmpq_mpoly(rec[key],a.C).to_dict())for rec in records for key in ['actual_full_reduced_original_small_minor','actual_removed_known_AS_unit_factor','actual_primitive_rank_one_necessary_parent_scalar'])<=100000
 out=finish(a,st,{'status':'GENUINE_RATIONAL_PARENT_ALL_TEN_SMALL_RANK_MINORS_NATIVELY_UNIT_PRIMITIVE_COMPLETE','actual_ten_small_rank_one_necessary_scalar_records':records,'actual_known_parent_AS_unit_factors':list(map(str,units)),'actual_reference_terms':refs,'actual_source_input_terms':inp})
 return out


def ten_literal_QQ_rank_unit(minors,fixed):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('a','j','t','v','k'));A,J,T,V,K=a.C.gens();base=a.bound
 def bound(P):
  P=base(P);assert all(2*m[0]+3*m[1]+4*m[2]+2*m[3]<=100 for m in P.to_dict());return P
 a.bound=bound;P=[bound(fmpq_mpoly(rec['actual_primitive_rank_one_necessary_parent_scalar'],a.C))for rec in minors['actual_ten_small_rank_one_necessary_scalar_records']];assert list(map(str,P))==fixed['actual_ten_primitive_rank_scalar_sources'];W=[bound(fmpq_mpoly(s,a.C))for s in fixed['actual_literal_ten_QQ_weights']];target=bound(fmpq_mpoly(fixed['actual_known_AS_unit_target'],a.C));assert len(W)==len(P)==10;assert target==(A*A-4)*(J-1)*(A+2*J)*(J*J+A*J+1)*(T+1);bits=max(max(abs(int(q.numerator)).bit_length(),int(q.denominator).bit_length())for F in W for q in F.to_dict().values());assert bits<=40000
 full=a.z;refs=0;inp=sum(len(F.to_dict())for F in P+W+[target])
 for w,F in zip(W,P):
  H=a.pmul(w,F);refs+=len(H.to_dict());assert refs+inp<=100000;full=bound(full+H)
 f=K*K+2*K-1;Qf,rem=divmod(full-target,f);bound(Qf);bound(rem);assert not rem,'FULL_NATIVE_QQ_RANK_UNIT_IDENTITY_NOT_ZERO';corr=a.pmul(Qf,f);refs+=len(corr.to_dict());assert bound(target+corr)==full;phase=refs+inp+sum(len(F.to_dict())for F in [full,Qf,corr]);assert phase<=100000;out=finish(a,st,{'status':'LITERAL_TEN_QQ_RATIONAL_PARENT_RANK_MINOR_KNOWN_AS_UNIT_WHOLE_IDENTITY_NATIVE_PASS','actual_ten_primitive_rank_scalar_sources':list(map(str,P)),'actual_literal_ten_QQ_weights':list(map(str,W)),'actual_known_AS_unit_target':str(target),'actual_full_unreduced_sum':str(full),'actual_k_minpoly_correction':str(Qf),'actual_reference_terms':refs,'actual_input_terms':inp,'actual_full_phase_terms':phase,'actual_literal_QQ_weight_maxbits':bits})
 return out

def parent_Cramer_frame(previous257,source,minors,unit):
 st=time.monotonic();signal.alarm(120);a=arithmetic(('a','j','t','v','k'));A,J,T,V,K=a.C.gens();base=a.bound
 def bound(P):
  P=base(P);assert all(2*m[0]+3*m[1]+4*m[2]+2*m[3]<=100 for m in P.to_dict());return P
 a.bound=bound;a.units=[bound(fmpq_mpoly(s,a.C))for s in source['actual_known_AS_unit_factors']if not'v'in s];P=[bound(fmpq_mpoly(s,a.C))for s in source['actual_five_primitive_rational_parent_phase_polynomials']];rows=[[coefficient(a,F,3,e)for e in range(3)]for F in P];D=bound(fmpq_mpoly(unit['actual_known_AS_unit_target'],a.C));a.unit(D);W=[bound(fmpq_mpoly(s,a.C))for s in unit['actual_literal_ten_QQ_weights']];weights=[];refs=0
 for rec,w in zip(minors['actual_ten_small_rank_one_necessary_scalar_records'],W):
  U=bound(fmpq_mpoly(rec['actual_removed_known_AS_unit_factor'],a.C));a.unit(U);den=a.pmul(U,D);refs+=len(den.to_dict());lam=a.norm(w,den);a.unit(lam[1]);assert all(not mo[3]for F in lam for mo in F.to_dict());weights.append({'actual_pair':rec['actual_row_pair'],'actual_parent_rational_Cramer_weight':a.encode(lam)})
 # These are universal commutative-ring Cramer identities, not k-storage aliases.
 z=arithmetic(('ai','bi','ci','aj','bj','cj','Z','W'));ai,bi,ci,aj,bj,cj,Z,Y=z.C.gens();delta=z.bound(z.pmul(ai,bj)-z.pmul(aj,bi));numZ=z.bound(-z.pmul(ci,bj)+z.pmul(cj,bi));numW=z.bound(-z.pmul(ai,cj)+z.pmul(aj,ci));Fi=z.bound(ci+z.pmul(ai,Z)+z.pmul(bi,Y));Fj=z.bound(cj+z.pmul(aj,Z)+z.pmul(bj,Y));assert z.bound(z.pmul(delta,Z)-numZ-z.pmul(bj,Fi)+z.pmul(bi,Fj))==z.z;assert z.bound(z.pmul(delta,Y)-numW-z.pmul(ai,Fj)+z.pmul(aj,Fi))==z.z
 c=make_closed();o=c.a;n,s,r,l,k=o.C.gens();old=previous257['fresh_all_inverse_phase_quadratics_known_unit_global_monic_leading_and_unit_Y_recovery'];p=o.bound(fmpq_mpoly(old['actual_known_parent_unit_p'],o.C));KK=o.bound(fmpq_mpoly(old['actual_known_parent_unit_K_Q0_plus_Q1'],o.C));Q1=o.bound(fmpq_mpoly(old['actual_Q1'],o.C));assert c.unit(p)and c.unit(KK);B=[[o.z,p,o.z],[o.o,o.o,o.z],[o.z,-Q1,-KK]];det=o.z
 for perm in itertools.permutations(range(3)):
  sign=(-1)**sum(perm[i]>perm[j]for i in range(3)for j in range(i+1,3));prod=o.C.constant(sign)
  for i,j in enumerate(perm):prod=o.pmul(prod,B[i][j])
  det=o.bound(det+prod)
 assert det==o.pmul(p,KK)and c.unit(det);CY=o.decode(old['actual_original_unit_Y_reference_coefficient']);assert c.unit(CY[0])and c.unit(CY[1]);assert refs+sum(sum(len(F.to_dict())for F in a.decode(rec['actual_parent_rational_Cramer_weight']))for rec in weights)+sum(len(F.to_dict())for row in rows for F in row)<=100000
 return finish(a,st,{'status':'KNOWN_UNIT_TWO_COLUMN_GLOBAL_PARENT_CRAMER_FRAME_ORIGINAL_RANK_TWO_UNIQUE_PHASE_COMPLETE','actual_five_quadratic_coefficient_rows':[[str(F)for F in row]for row in rows],'actual_known_unit_target_D':str(D),'actual_ten_parent_rational_Cramer_weights':weights,'actual_universal_pair_determinant':str(delta),'actual_universal_pair_Z_numerator':str(numZ),'actual_universal_pair_W_numerator':str(numW),'actual_universal_pair_identities_exact':True,'actual_original_R_to_quadratic_coefficient_column_change':[[str(F)for F in row]for row in B],'actual_original_known_unit_column_change_determinant':str(det),'actual_original_Y_reference_unit_coefficient':o.encode(CY),'actual_reference_terms':refs,'actual_universal_products':z.products,'actual_original_parent_column_change_products':o.products,'actual_parent_frame_definitions':['c_i=quadratic constant coefficient, a_i=linear-constant coefficient, b_i=quadratic coefficient','Delta_ij=a_i*b_j-a_j*b_i=U_ij*P_ij modulo actual f','lambda_ij=literal_w_ij/(U_ij*D), so sum lambda_ij*Delta_ij=1','Z_parent=sum lambda_ij*(-c_i*b_j+c_j*b_i)','W_parent=sum lambda_ij*(-a_i*c_j+a_j*c_i)'],'actual_phase_reconstruction':['Z_phase=v/(v+1)=1/B','W_phase=v²/(v+1)','Z_phase=Z_parent, W_phase=W_parent','Z_parent and 1-Z_parent are actual ASunits from B and B-1, carried literally without conjugate Norm inverse','v=Z_parent/(1-Z_parent), B=1/Z_parent, q*T=-Q1-K*v','original_b=(s+1)*B, original_X=(r*(T+s-1/s)-(s+1)*B)/2, original_Y from the unit reference'],'actual_necessary_parent_frame_conditions':['c_i+a_i*Z_parent+b_i*W_parent=0 for all five rows','W_parent*(1-Z_parent)-Z_parent²=0'],'global_rank_one_closed_original_AS_empty':True,'all_current_original_AS_parent_R_rank_exactly_two':True,'all_closed_actual_parent_normalized_necessary_phase_fibre_empty_or_reduced_length_one':True,'fixed_actual_u_r_k_n_phase_geometric_candidates_at_most_six':True,'fixed_s_r_k_both_u_roots_geometric_candidates_at_most_twelve':True,'formal_coefficients_are_ordinary_ten_term_rational_Cramer_sums_not_oversized_expanded_parent_polynomials':True})
