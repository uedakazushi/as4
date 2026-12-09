"""All-closed shared S-square positive elimination and exact small resultants."""
import json,time,signal,resource,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish

def eliminate(retained, P_retained):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;K=r*k-k*k-k-1;M=(k*k+1)*(n+3*r*c)-2*c*(r-1);a.units=[n,n-1,n+1,n-3,r,r-1,r+1,c,c-1,k,k-1,k+1,K];x=retained;g=x['fresh_positive_Gb_Bezout_frame'];rows=[[a.decode(v)for v in row]for row in g['actual_frame']];W=[[a.decode(v)for v in row]for row in g['positive_weights']];base=rows[4];L=(r*c+1)*(n*r*c+r*r*c*c-r*c+1);ratio0=a.mul(base[0],a.inv(a.poly(L)));a.unit(ratio0[0]);a.unit(ratio0[1]);linear=[];weights=[];ratios=[]
 for idx in range(2,16):
  row=rows[idx];ratio=a.mul(row[0],a.inv(base[0]));a.unit(ratio[1]);nr=[a.sub(v,a.mul(ratio,w))for v,w in zip(row,base)];nw=[a.sub(v,a.mul(ratio,w))for v,w in zip(W[idx],W[4])];assert all(not v[0]for j,v in enumerate(nr)if j not in(2,5));assert a.add(a.mul(ratio,base[0]),nr[0])==row[0];linear.append([nr[2],nr[5]]);weights.append(nw);ratios.append(ratio);print('PROPER_LINEAR_AFTER_SHARED_S2',idx,[(v[0].degrees(),len(v[0].to_dict()),v[1].degrees())for v in(nr[2],nr[5])],a.maxdegrees,flush=True)
 # Compare every new positive coefficient to the original fifteen three-source quadrics.
 old=[[a.decode(v)for v in row]for row in x['fresh_both_root_r_c_descent']['actual_original15Q_three_r_c_source']]
 for idx,(pair,ww)in enumerate(zip(linear,weights)):
  for j in range(6):assert a.total(a.mul(ww[h],old[h][j])for h in range(15))==(pair[0]if j==2 else pair[1]if j==5 else a.Z)
 P=P_retained;PS,PG,PB=map(a.decode,P['actual_P_linear_three_source']);E=rows[1];Pquad=[a.neg(a.mul(PG,E[0])),a.sub(PS,a.mul(PG,E[2])),a.sub(PB,a.mul(PG,E[5]))];pratio=a.mul(Pquad[0],a.inv(base[0]));a.unit(pratio[1]);Plinear=[a.sub(Pquad[j],a.mul(pratio,base[col]))for j,col in zip((1,2),(2,5))];assert a.sub(Pquad[0],a.mul(pratio,base[0]))==a.Z
 out={'actual_shared_S2_factor_text':str(L),'base_quadric_index':4,'actual_base_leading_unit_ratio':a.encode(ratio0),'actual_positive_S_square_elimination_ratios':list(map(a.encode,ratios)),'actual_linear_pairs':[[a.encode(v)for v in row]for row in linear],'actual_positive_linear_weights':[[a.encode(v)for v in row]for row in weights],'actual_P_affine_S_quadratic':list(map(a.encode,Pquad)),'actual_P_quadratic_to_base_ratio':a.encode(pratio),'actual_P_linear_after_base_necessity':list(map(a.encode,Plinear)),'all84_positive_original_Q_coefficients_exact':True,'all_P_quadratic_elimination_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_PROPER_SHARED_S_SQUARE_ELIMINATION',a.products,a.maxdegrees,a.maxbits,'Plinear',[(v[0].degrees(),len(v[0].to_dict()))for v in Plinear],time.monotonic()-st,flush=True)

 return finish(out,a,st)

def parameter(fresh, mu, P_retained):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;K=r*k-k*k-k-1;M=(k*k+1)*(n+3*r*c)-2*c*(r-1);a.units=[n,n-1,n+1,n-3,r,r-1,r+1,c,c-1,k,k-1,k+1,K,M,k*k+1,k*k-2*k-1];x=fresh;S=a.decode(mu['S_from_parameters']);texts=[];records=[]
 for idx,row in enumerate(x['actual_linear_pairs']):
  A,B=map(a.decode,row);value=a.add(a.mul(A,S),B);a.unit(value[1]);pp,den=value;U=a.o
  if pp:
   for f in a.units:
    while not pp.is_constant()and not pp%f:pp=pp//f;U=a.pmul(U,f)
  scale=a.norm(den,U);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(value,scale)==a.poly(pp);texts.append(str(pp));records.append({'frame_index':idx+2,'unit_scale':a.encode(scale)});print('LINEAR_PARAMETER',idx+2,pp.degrees(),len(pp.to_dict()),flush=True)
  if pp:
   degree=pp.degrees()[0];lc=a.C.from_dict({(0,)+m[1:]:v for m,v in pp.to_dict().items()if m[0]==degree});fac=lc.factor();print('LC_FACTORS',idx+2,[(str(f)if len(f.to_dict())<40 else str(f.degrees()),e)for f,e in fac[1]],flush=True)
 PA,PB=map(a.decode,x['actual_P_linear_after_base_necessity']);value=a.add(a.mul(PA,S),PB);a.unit(value[1]);pp,den=value;U=a.o
 for f in a.units:
  while not pp.is_constant()and not pp%f:pp=pp//f;U=a.pmul(U,f)
 scale=a.norm(den,U);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(value,scale)==a.poly(pp)
 out={'necessary_scalar_texts':texts,'records':records,'actual_P_unit_target_text':str(pp),'actual_P_target_unit_scale':a.encode(scale),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_PROPER_LINEAR_PARAMETER_SOURCE',a.products,a.maxdegrees,a.maxbits,'Ptarget',pp.degrees(),len(pp.to_dict()),time.monotonic()-st,flush=True)

 # The new P target differs from the actual old P value only by a positive Q4 multiple.
 new_value=a.mul(a.poly(pp),a.inv(scale))
 old_value=a.mul(a.poly(fmpq_mpoly(P_retained['actual_parameter_P_unit_target_text'],a.C)),a.inv(a.decode(P_retained['actual_target_workingunit_scale'])))
 H3=a.poly(fmpq_mpoly(mu['necessary_scalar_texts'][4],a.C));Q4value=a.mul(H3,a.inv(a.decode(mu['unit_scales'][4])))
 pratio=a.decode(x['actual_P_quadratic_to_base_ratio'])
 assert a.sub(old_value,new_value)==a.mul(pratio,Q4value)
 out.update(all_linear_parameter_pullbacks_and_unit_normalizations_exact=True,actual_P_difference_Q4_weight=a.encode(pratio),all_actual_old_P_minus_new_P_equals_weight_times_Q4_coefficients_exact=True)
 return finish(out,a,st)

def resultants(fresh, mu):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;t=k*k+1;K=r*k-k*k-k-1;M=t*(n+3*r*c)-2*c*(r-1);a.units=[r,r-1,r+1,c,c-1,k,k-1,k+1,t,k*k-2*k-1,K];lin=fresh;H=a.bound(fmpq_mpoly(mu['necessary_scalar_texts'][4],a.C));out=[]
 for frameidx in[2,12]:
  i=next(i for i,r in enumerate(lin['records'])if r['frame_index']==frameidx);F=a.bound(fmpq_mpoly(lin['necessary_scalar_texts'][i],a.C));print('RESULTANT_START',frameidx,H.degrees(),F.degrees(),flush=True);stt=time.monotonic()
  dh=int(H.degrees()[0]);df=int(F.degrees()[0]);size=dh+df
  hc=[a.C.from_dict({(0,)+m[1:]:v for m,v in H.to_dict().items()if m[0]==i})for i in range(dh,-1,-1)]
  fc=[a.C.from_dict({(0,)+m[1:]:v for m,v in F.to_dict().items()if m[0]==i})for i in range(df,-1,-1)]
  matrix=[[a.z for j in range(size)]for i in range(size)]
  for i in range(df):
   for j,v in enumerate(hc):matrix[i][i+j]=v
  for i in range(dh):
   for j,v in enumerate(fc):matrix[df+i][i+j]=v
  budgets=[0]*4
  for perm in itertools.permutations(range(size)):
   selected=[matrix[i][j]for i,j in enumerate(perm)]
   if any(not v for v in selected):continue
   for slot in range(4):budgets[slot]=max(budgets[slot],sum(int(v.degrees()[slot])for v in selected))
  assert all(d<=100 for d in budgets)
  R=a.bound(H.resultant(F,'n'));assert R and R.degrees()[0]==0;print('RESULTANT_DONE',frameidx,R.degrees(),len(R.to_dict()),a.maxbits,time.monotonic()-stt,flush=True);U=a.o;V=R
  for f in a.units:
   while not V.is_constant()and not V%f:V=V//f;U=a.pmul(U,f)
  assert R==a.pmul(U,V);a.unit(U);out.append({'frame_index':frameidx,'actual_Sylvester_matrix':[[str(v)for v in row]for row in matrix],'exact_parameter_degree_budgets':budgets,'actual_H_text':str(H),'actual_other_necessity_text':str(F),'actual_resultant_text':str(R),'workingunit_content_text':str(U),'normalized_resultant_text':str(V)});print('NORMALIZED_RESULTANT',frameidx,V.degrees(),len(V.to_dict()),[(str(f)if len(f.to_dict())<30 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in V.factor()[1]],flush=True)
 G=a.bound(fmpq_mpoly(out[0]['normalized_resultant_text'],a.C).gcd(fmpq_mpoly(out[1]['normalized_resultant_text'],a.C)));print('RESULTANT_GCD',G.degrees(),len(G.to_dict()),[(str(f)if len(f.to_dict())<30 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in G.factor()[1]],flush=True);print('PASS_PROPER_SMALL_LINEAR_RESULTANTS',a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 E=r*c+1;Z=2*r*r*c*c*k*k+2*r*c*c+(r*c-1)*(k*k+1);expected=a.pmul(E,Z);numeric=G//expected;assert numeric.is_constant()and numeric;assert G==a.pmul(numeric,expected)
 cofactors=[]
 for rec in out:
  v=a.bound(fmpq_mpoly(rec['normalized_resultant_text'],a.C));cof=a.bound(v//G);assert v==a.pmul(G,cof);cofactors.append(cof)
 assert cofactors[0].gcd(cofactors[1])==a.o
 answer={'records':out,'actual_gcd_text':str(G),'actual_E_text':str(E),'actual_Z_text':str(Z),'gcd_over_E_Z_numeric_constant':str(numeric),'actual_coprime_resultant_cofactor_texts':list(map(str,cofactors)),'all_resultant_inputs_contents_and_gcd_multiplybacks_exact':True,'all_char_zero_resultant_cofactors_coprime':True,'native_exact_resultant_operations':2,'domain_for_dimension_one':'properAS and V*E*Zunit ONLY;V0/E0/Z0 are separate closed loci (E0 handled by companion coprime-annihilator proof). Dimension argument uses194actualmonicn3/finitetwouroots/uniquephase.'}
 return finish(answer,a,st)

def E_zero_source(fresh,mu_fresh):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','k'));n,r,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*3;t=k*k+1;qminus=k*k-2*k-1;K=r*k-k*k-k-1;Me=r*t*(n-3)+2*(r-1);a.units=[n,n-1,n+1,n-3,r,r-1,r+1,k,k-1,k+1,t,qminus,K,Me];oldctx=fmpq_mpoly_ctx.get(('n','r','c','k'));delta=a.norm(-a.o,r);mu=mu_fresh;lin=fresh;texts=[mu['necessary_scalar_texts'][4]]+lin['necessary_scalar_texts']+[lin['actual_P_unit_target_text']];out=[];records=[]
 for idx,text in enumerate(texts):
  p=fmpq_mpoly(text,oldctx);deg=max([0]+[int(m[2])for m in p.to_dict()]);v=a.Z
  for j in range(deg,-1,-1):v=a.add(a.mul(v,delta),a.poly(a.C.from_dict({(m[0],m[1],m[3]):q for m,q in p.to_dict().items()if m[2]==j})))
  a.unit(v[1]);p,d=v;U=a.o
  if p:
   for f in a.units:
    while not p.is_constant()and not p%f:p=p//f;U=a.pmul(U,f)
  scale=a.norm(d,U);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(v,scale)==a.poly(p);out.append(str(p));records.append({'index':idx,'unit_scale':a.encode(scale)});print('E0_SOURCE',idx,p.degrees(),len(p.to_dict()),flush=True)
 D=n*(n-1)*(n+1)*(n-3)*r*(r-1)*(r+1)*t*qminus*K*Me;a.unit(D);result={'domain':'E=rc+1=0,properbecausec=-1/rand r(r+1)unit,allprior194gatesretained','source_texts':out[:-1],'actual_P_unit_target_text':out[-1],'unit_D_text':str(D),'records':records,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_PROPER_RC_PLUS_ONE_ZERO_SOURCE',a.products,a.maxdegrees,a.maxbits,'Ptarget',out[-1][:300],time.monotonic()-st,flush=True)

 # Exact closed-parent and physical M/boundary maps. No c or r root is selected.
 assert a.add(a.mul(a.poly(r),delta),a.O)==a.Z
 assert a.sub(delta,a.O)==a.norm(-(r+1),r)
 a.unit(Me)
 result.update(actual_c_image=a.encode(delta),actual_M_image=a.encode(a.norm(Me,r)),all_closed_parent_physical_unit_images_exact=True,all_actual_parameter_and_P_target_pullbacks_exact=True)
 return finish(result,a,st)
