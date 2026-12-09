"""Fresh proper actual principal P, closed coefficient sources, cubic leading map."""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support import finish

def actual_P(global_seed, four_seed):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();n,u,C,k=a.C.gens();a.units.extend([k,C,u-C]);z,o=a.Z,a.O;x=global_seed;q=four_seed;raw=[[a.decode(v)for v in row]for row in x['actual_original_phase_from_C_phase']];top=[[a.decode(v)for v in row]for row in q['actual_original_top_polynomial_four_source']];Cb=[[[a.decode(v)for v in row]for row in cb]for cb in x['actual_original_C_basis']];M=[list(row)for row in raw];V=[[o if i==j else z for j in range(12)]for i in range(12)];cache={}
 def unit(p):
  key=str(p)
  if key not in cache:
   try:a.unit(p);cache[key]=True
   except AssertionError:cache[key]=False
  return cache[key]
 for j in range(12):
  candidates=[(0 if unit(M[i][j][0])else 1,len(M[i][j][0].to_dict())+len(M[i][j][1].to_dict()),i)for i in range(j,12)if M[i][j][0]];assert candidates;_,_,i=min(candidates);M[i],M[j]=M[j],M[i];V[i],V[j]=V[j],V[i];iv=a.inv(M[j][j]);M[j]=[a.mul(v,iv)for v in M[j]];V[j]=[a.mul(v,iv)for v in V[j]]
  for i in range(12):
   if i==j or not M[i][j][0]:continue
   factor=M[i][j];M[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(M[i],M[j])];V[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(V[i],V[j])]
 for i,j in itertools.product(range(12),repeat=2):
  assert a.total(a.mul(raw[i][h],V[h][j])for h in range(12))==(o if i==j else z);assert a.total(a.mul(V[i][h],raw[h][j])for h in range(12))==(o if i==j else z)
 for row in V:
  for p,d in row:assert all(not m[0]and not m[2]and not m[3]for m in d.to_dict());a.unit(d)
 old=[[a.total(a.mul(V[i][h],top[h][j])for h in range(12))for j in range(4)]for i in range(12)]
 for i,j in itertools.product(range(12),range(4)):assert a.total(a.mul(raw[i][h],old[h][j])for h in range(12))==top[i][j]
 CC=[[[a.total(a.mul(Cb[h][i][j],old[h][p])for h in range(12))for p in range(4)]for j in range(6)]for i in range(6)]
 for i,j,p in itertools.product(range(6),range(6),range(4)):assert CC[i][j][p]==a.neg(CC[j][i][p])
 D=a.o
 for row in CC:
  for entry in row:
   for p,d in entry:D=a.pmul(D,d//D.gcd(d))
 a.unit(D);CC=[[[a.pmul(p,D//d)for p,d in entry]for entry in row]for row in CC];weights=[a.o for _ in range(6)]
 for i in range(6):
  for f in a.units:
   values=[v for j in range(6)if j!=i for v in CC[i][j]if v]
   if not values:continue
   count=0
   while all(not v%f for v in values):values=[v//f for v in values];count+=1
   if count:
    factor=f**count;weights[i]=a.pmul(weights[i],factor)
    for j in range(6):
     if i==j:continue
     CC[i][j]=[v//factor for v in CC[i][j]];CC[j][i]=[-v for v in CC[i][j]]
 print('CU_ACTUAL_CSS_SIX_SOURCE','products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True);m1=[tuple(int(h==j)for h in range(4))for j in range(4)];matrix=[[{m:p for m,p in zip(m1,entry)if p}for entry in row]for row in CC]
 def prod(A,B):
  out={}
  for m,v in A.items():
   for p,w in B.items():at=tuple(i+j for i,j in zip(m,p));out[at]=a.bound(out.get(at,a.z)+a.pmul(v,w))
  return{m:v for m,v in out.items()if v}
 @functools.lru_cache(None)
 def pf(ids):
  if not ids:return{(0,0,0,0):a.o}
  out={}
  for j in range(1,len(ids)):
   for m,v in prod(matrix[ids[0]][ids[j]],pf(ids[1:j]+ids[j+1:])).items():out[m]=a.bound(out.get(m,a.z)+(v if j%2 else-v))
  return{m:v for m,v in out.items()if v}
 P=pf(tuple(range(6)));G=a.z
 for p in P.values():G=G.gcd(p)
 U=a.o
 if G:
  for f in a.units:
   while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
 P={m:p//U for m,p in P.items()};rowproduct=a.o
 for v in weights:rowproduct=a.pmul(rowproduct,v)
 scale=a.norm(a.pmul(a.pmul(D,D),D),a.pmul(rowproduct,U));a.unit(scale[0]);a.unit(scale[1]);out={'status':'ACTUAL_PRINCIPAL_PF_ON_PROPER_C_UNIT_ALL_OTHER_NONZERO_RATIOS_FOUR_SOURCE','actual_global12_phase_inverse':[[a.encode(v)for v in row]for row in V],'actual_old12_phases_from_polynomial_four_source':[[a.encode(v)for v in row]for row in old],'actual_polynomial_six_CSS_source':[[[a.encode(a.poly(p))for p in entry]for entry in row]for row in CC],'actual_uniform_CSS_denominator_clearing_unit':a.encode(a.poly(D)),'actual_six_diagonal_row_unit_factors':[a.encode(a.poly(v))for v in weights],'actual_P_workingunit_content_removed':a.encode(a.poly(U)),'actual_normalized_P_equals_workingunit_times_original_P':a.encode(scale),'actual_normalized_principal_P':[[list(m),a.encode(a.poly(p))]for m,p in sorted(P.items())],'all288_global_phase_inverse_and48_top_back_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;print('PASS_ACTUAL_CU_PRINCIPAL_P_FOUR',len(P),a.products,a.maxdegrees,a.maxbits,out['seconds'],flush=True);return out

def P_unit_bridge(fresh, retained):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;K=r*k-k*k-k-1;M=(k*k+1)*(n+3*r*c)-2*c*(r-1);a.units=[n,n-1,n+1,n-3,r,r-1,r+1,c,c-1,k,k-1,k+1,K,M];p=fresh;three=retained['fresh_actual_three_phase_source'];mu=retained['fresh_M_unit_unique_phase_and_parameter_necessities']
 def pairpoly(vals,phase_u=0,remove_u=0):
  pp=[{},{}]
  for m,v in vals:
   e=int(m[1])+int(m[2])+phase_u-remove_u;assert e>=0;at=(int(m[0]),e//2,int(m[2]),int(m[3]));pp[e%2][at]=pp[e%2].get(at,fmpq(0))+fmpq(v)
  return[a.poly(a.bound(a.C.from_dict(d)))for d in pp]
 def ratpair(val):
  assert not val['imag'];N=pairpoly(val['real']);D=pairpoly(val['den']);assert bool(D[0][0])+bool(D[1][0])==1
  if D[0][0]:
   a.unit(D[0][0]);return[a.mul(v,a.inv(D[0]))for v in N]
  a.unit(D[1][0]);return[a.mul(N[1],a.inv(D[1])),a.mul(N[0],a.inv(a.mul(a.poly(r),D[1])))]
 F0,F1=map(ratpair,three['actual_F_from_S_and_b']);assert F0[1]==a.Z and F1[0]==a.Z;F=[F0[0],a.mul(a.poly(r),F1[1])];P4={}
 for mons,val in p['actual_normalized_principal_P']:
  assert not val['imag']and val['den']==[[[0,0,0,0],'1']];vv=pairpoly(val['real'],phase_u=mons[3],remove_u=3);assert not vv[1][0];P4[tuple(mons)]=vv[0]
 assert set(P4)=={(1,0,0,2),(0,1,0,2),(0,0,1,2),(0,0,0,3)}
 PS=P4[(1,0,0,2)];PF=P4[(0,1,0,2)];PG=P4[(0,0,1,2)];PB=P4[(0,0,0,3)];P3=[a.add(PS,a.mul(PF,F[0])),PG,a.add(PB,a.mul(PF,F[1]))];S=a.decode(mu['S_from_parameters']);G=a.decode(mu['G_from_parameters']);T=a.total([a.mul(P3[0],S),a.mul(P3[1],G),P3[2]]);a.unit(T[1]);U=a.o;g=T[0]
 for f in a.units:
  while not g.is_constant()and not g%f:g=g//f;U=a.pmul(U,f)
 scale=a.norm(T[1],U);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(T,scale)==a.poly(g)
 out={'actual_new_F_from_S_and_bhat':list(map(a.encode,F)),'actual_P_four_after_u_cube_and_bhat_square':[[list(m),a.encode(v)]for m,v in sorted(P4.items())],'actual_P_linear_three_source':list(map(a.encode,P3)),'actual_parameter_P_unit_target_text':str(g),'actual_target_workingunit_scale':a.encode(scale),'all_P_phase_parity_F_substitution_and_unique_phase_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_PROPER_ACTUAL_P_UNIQUE_PHASE_R_C',a.products,a.maxdegrees,a.maxbits,'target',g.degrees(),len(g.to_dict()),time.monotonic()-st,flush=True);print('P_TARGET_FACTORS',[(str(f)if len(f.to_dict())<20 else str(f.degrees())+'terms'+str(len(f.to_dict())),e)for f,e in g.factor()[1]],flush=True)

 return finish(out,a,st)

def t_zero_source(fresh):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,c,c-1];q=k*k+1;x=fresh;texts=[];recs=[]
 for idx,text in enumerate(x['necessary_scalar_texts']):
  p=a.bound(fmpq_mpoly(text,a.C));quot,rem=divmod(p,q);assert p==a.bound(a.pmul(quot,q)+rem);u=a.o;norm=rem
  if norm:
   for f in a.units:
    while not norm.is_constant()and not norm%f:norm=norm//f;u=a.pmul(u,f)
   assert rem==a.pmul(u,norm);a.unit(u);texts.append(str(norm));recs.append({'frame_index':idx,'raw_polynomial_text':str(p),'minpoly_division_quotient_text':str(quot),'unit_content':str(u)})
  print('PROPER_T0_SCALAR',idx,rem.degrees(),len(rem.to_dict()),'NORMAL',norm.degrees(),len(norm.to_dict()),flush=True)
  if norm:print('NORMAL_FACTORS',[(str(f)if len(f.to_dict())<40 else str(f.degrees())+'terms'+str(len(f.to_dict())),e)for f,e in norm.factor()[1]],flush=True)
 D=n*(n-1)*(n+1)*(n-3)*r*(r-1)*(r+1)*c*(c-1);a.unit(D);out={'minpoly':str(q),'degree':2,'source_texts':texts,'records':recs,'unit_D_text':str(D),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_PROPER_T_ZERO_SCALAR_SOURCE',len(texts),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)

def qminus_source(fresh, P_fresh):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;tag='qminus';q={'qminus':k*k-2*k-1,'qplus':k*k+2*k-1,'cubic':k**3-k*k+3*k-1}[tag];K=r*k-k*k-k-1;M=(k*k+1)*(n+3*r*c)-2*c*(r-1);a.units=[n,n-1,n+1,n-3,r,r-1,r+1,c,c-1,K%q,M%q];x=fresh;p=P_fresh;texts=[];recs=[]
 for idx,text in enumerate(x['necessary_scalar_texts']):
  raw=a.bound(fmpq_mpoly(text,a.C));quot,rem=divmod(raw,q);assert raw==a.bound(a.pmul(quot,q)+rem);U=a.o;poly=rem
  if poly:
   for f in a.units:
    while not poly.is_constant()and not poly%f:poly=poly//f;U=a.pmul(U,f)
   assert rem==a.pmul(U,poly);a.unit(U);texts.append(str(poly));recs.append({'frame_index':idx,'raw_polynomial_text':str(raw),'q_quotient_text':str(quot),'workingunit_content_text':str(U)})
 rawT=a.bound(fmpq_mpoly(p['actual_parameter_P_unit_target_text'],a.C));Tq,T=divmod(rawT,q);assert rawT==a.bound(a.pmul(Tq,q)+T);U=a.o
 for f in a.units:
  while T and not T.is_constant()and not T%f:T=T//f;U=a.pmul(U,f)
 a.unit(U);D=n*(n-1)*(n+1)*(n-3)*r*(r-1)*(r+1)*c*(c-1)*(K%q)*(M%q);a.unit(D);Dq,d=divmod(D,q);assert D==a.bound(a.pmul(Dq,q)+d);out={'tag':tag,'minpoly':str(q),'degree':int(q.degrees()[-1]),'source_texts':texts,'records':recs,'actual_P_unit_target_text':str(T),'target_unit_content_text':str(U),'unit_D_text':str(d),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_PROPER_CLOSED_GATE_SOURCE',tag,len(texts),'target',T.degrees(),len(T.to_dict()),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 return finish(out,a,st)

def cubic_leading_source(fresh):
 st=time.monotonic();signal.alarm(120);a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4
 t=k*k+1;A=(k*k-1)*(k**3-k*k+3*k-1);B=k**6+k**5+4*k**4+4*k**3+3*k*k-k;V=A*r-B;a.units=[r,t,V]
 H=a.bound(fmpq_mpoly(fresh['necessary_scalar_texts'][4],a.C));assert H.degrees()[0]==3
 coeffs=[a.bound(a.C.from_dict({(0,)+m[1:]:v for m,v in H.to_dict().items()if m[0]==j}))for j in range(4)]
 lc=a.pmul(-2*r*r,a.pmul(t*t,V));assert coeffs[3]==lc;a.unit(lc);monic=[a.norm(p,lc)for p in coeffs]
 for p,d in monic:a.unit(d)
 assert a.total(a.mul(v,a.poly(n**i))for i,v in enumerate(monic))==a.norm(H,lc)
 assert A.gcd(B).is_constant()
 out={'actual_A_text':str(A),'actual_B_text':str(B),'actual_V_text':str(V),'actual_H3_text':str(H),'actual_n_coefficient_texts':list(map(str,coeffs)),'actual_leading_coefficient_text':str(lc),'actual_monic_cubic_coefficients_on_V_unit':list(map(a.encode,monic)),'all_leading_and_monic_full_coefficients_exact':True,'A_B_coprime':True,'N_or_n_NOT_newly_declared_unit':True,'domain':'ProperASremaining hasr*t unit. ConditionalVunit =>monicn3 necessity =><=3 n roots perr,c,k, <=6 normalizedphysicalphase/parametercandidatesincludingbothuroots perNak sign;notisomorphismclasses.'}
 return finish(out,a,st)
