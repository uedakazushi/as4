"""Proper A0,K-unit: actual three source, both-root r/c descent, M support.
Only inherited physical units and explicitly justified open factors are inverted.
"""
import json,resource,signal,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic

def finish(out,a,st):
 out.update(native_products=a.products,native_max_degrees=a.maxdegrees,native_max_coefficient_bits=a.maxbits,seconds=time.monotonic()-st)
 assert out['seconds']<120
 signal.alarm(0)
 return out

def three_source(four_seed, E_seed):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=AZeroArithmetic();n,u,C,k=a.C.gens();K=u*u*k-k*k-k-1;a.units.extend([C,u-C,K,k]);x=four_seed;r=E_seed;Q=[[a.decode(v)for v in row]for row in x['actual_original15Q']];E=list(map(a.decode,r['actual_quadric_consequence_coefficients']));W=list(map(a.decode,r['actual_positive_original15Q_weights']));mons=x['actual_phase2_monomials'];assert[j for j,v in enumerate(E)if v[0]]==[3,6,9]
 for j in range(10):assert a.total(a.mul(w,Q[i][j])for i,w in enumerate(W))==E[j]
 assert E[6]==a.poly(-4*K*(k-1)*u*(u-1)*(u+1)*(u-C));a.unit(E[6][0]);a.unit(E[6][1]);F=[a.neg(a.mul(E[3],a.inv(E[6]))),a.neg(a.mul(E[9],a.inv(E[6])))];ph=[[a.O,a.Z,a.Z],[F[0],a.Z,F[1]],[a.Z,a.O,a.Z],[a.Z,a.Z,a.O]];m3=[tuple(ids.count(i)for i in range(3))for ids in itertools.combinations_with_replacement(range(3),2)];mi={m:j for j,m in enumerate(m3)};phaseproducts=[]
 for m in mons:
  inds=[i for i,e in enumerate(m)for z in range(e)];assert len(inds)==2;i,j=inds;out=[a.Z for _ in m3]
  for h,l in itertools.product(range(3),repeat=2):pos=tuple(int(z==h)+int(z==l)for z in range(3));at=mi[pos];out[at]=a.add(out[at],a.mul(ph[i][h],ph[j][l]))
  phaseproducts.append(out)
 rows=[];scales=[]
 for idx,row in enumerate(Q):
  vals=[a.total(a.mul(row[h],phaseproducts[h][j])for h in range(10))for j in range(6)];D=a.o
  for p,d in vals:a.unit(d);D=a.pmul(D,d//D.gcd(d))
  pp=[a.pmul(p,D//d)for p,d in vals];g=a.z
  for p in pp:g=g.gcd(p)
  U=a.o
  if g:
   for f in a.units:
    while not g.is_constant()and not g%f:g=g//f;U=a.pmul(U,f)
  scale=a.norm(D,U);a.unit(scale[0]);a.unit(scale[1]);nr=[a.mul(v,scale)for v in vals];assert all(d==a.o for p,d in nr);rows.append(nr);scales.append(a.encode(scale));print('PROPER_K_UNIT_THREE_ROW',idx,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 result={'domain':'properC(u-C)unit,otherk2!=1,n!=-1,0,1,3,regularu,AS=>kunit177,Kunit192;beta=>b!=0','phase_names':['S','G','b'],'phase2_monomials':m3,'actual_F_from_S_and_b':list(map(a.encode,F)),'actual_original15Q_three_source':[[a.encode(v)for v in row]for row in rows],'unit_scales':scales,'positive_E_from_Q_weights':list(map(a.encode,W)),'all10_positive_E_and90_source_coefficients_exact':True,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};print('PASS_PROPER_K_UNIT_THREE_SOURCE',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 result.update(actual_beta_nonzero_retained=True,only_K_and_declared_unit_F_coefficient_inverted=True)
 return finish(result,a,st)

def r_c_source(fresh):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;K=r*k-k*k-k-1;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,c,c-1,k,k-1,k+1,K];x=fresh;mons=x['phase2_monomials'];choices=[]
 for eps in itertools.product(range(2),repeat=3):
  pars=[];good=True
  for row in x['actual_original15Q_three_source']:
   ps={(int(m[1])+int(m[2])+sum(v*w for v,w in zip(eps,ph)))%2 for val,ph in zip(row,mons)for m,q in val['real']if q!='0'}
   if len(ps)>1:good=False;break
   pars.append(next(iter(ps),0))
  if good:choices.append((sum(eps),eps,pars))
 print('THREE_PARITY_CHOICES',choices,flush=True);assert choices;_,eps,pars=min(choices);rows=[];scales=[]
 for row,par in zip(x['actual_original15Q_three_source'],pars):
  vals=[]
  for val,ph in zip(row,mons):
   pp={}
   for m,q in val['real']:
    power=int(m[1])+int(m[2])+sum(v*w for v,w in zip(eps,ph))-par;assert power>=0 and power%2==0;at=(int(m[0]),power//2,int(m[2]),int(m[3]));pp[at]=pp.get(at,fmpq(0))+fmpq(q)
   assert not val['imag'];assert val['den']==[[[0,0,0,0],'1']];vals.append(a.bound(a.C.from_dict(pp)))
  g=a.z
  for p in vals:g=g.gcd(p)
  U=a.o
  if g:
   for f in a.units:
    while not g.is_constant()and not g%f:g=g//f;U=a.pmul(U,f)
  for p in vals:assert a.pmul(p//U,U)==p
  rows.append([a.poly(p//U)for p in vals]);scales.append(a.encode(a.inv(a.poly(U))))
 result={'phase_u_weights':eps,'row_u_parities':pars,'phase2_monomials':mons,'actual_original15Q_three_r_c_source':[[a.encode(v)for v in row]for row in rows],'unit_scales':scales,'parameter_units':list(map(str,a.units)),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_PROPER_THREE_R_C_PARITY',eps,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert eps==(0,0,1)
 result.update(all90_source_both_root_parity_and_unit_coefficients_exact=True)
 return finish(result,a,st)

def unit_frame(fresh):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;K=r*k-k*k-k-1;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,c,c-1,k,k-1,k+1,K];x=fresh;old=[[a.decode(v)for v in row]for row in x['actual_original15Q_three_r_c_source']];R=[list(row)for row in old];W=[[a.O if i==j else a.Z for j in range(15)]for i in range(15)];rank=0;piv=[]
 while rank<6:
  choices=[]
  for i in range(rank,15):
   for j,v in enumerate(R[i]):
    if j in piv or not v[0]:continue
    try:a.unit(v[0]);a.unit(v[1]);choices.append((len(v[0].to_dict())+len(v[1].to_dict()),j,i))
    except AssertionError:pass
  if not choices:break
  _,j,i=min(choices);R[i],R[rank]=R[rank],R[i];W[i],W[rank]=W[rank],W[i];iv=a.inv(R[rank][j]);R[rank]=[a.mul(v,iv)for v in R[rank]];W[rank]=[a.mul(v,iv)for v in W[rank]]
  for i in range(15):
   if i==rank:continue
   factor=R[i][j];R[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(R[i],R[rank])];W[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(W[i],W[rank])]
  rank+=1;piv.append(j);print('PROPER_K_UNIT_THREE_UNIT_PIVOT',rank,j,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 for i,row in enumerate(R):
  for j,v in enumerate(row):assert v==a.total(a.mul(W[i][h],old[h][j])for h in range(15))
 out={'rank':rank,'pivots':piv,'phase2_monomials':x['phase2_monomials'],'actual_frame':[[a.encode(v)for v in row]for row in R],'positive_weights':[[a.encode(v)for v in row]for row in W],'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_PROPER_K_UNIT_THREE_FRAME',rank,piv,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert rank==1 and piv==[1]
 for row in R+W:
  for v in row:a.unit(v[1])
 out["all90_positive_three_source_coefficients_exact"]=True
 return finish(out,a,st)

def Gb_frame(fresh, source):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;K=r*k-k*k-k-1;a.units=[n,n-1,n+1,n-3,r,r-1,r+1,c,c-1,k,k-1,k+1,K];x=fresh;Q=source;old=[[a.decode(v)for v in row]for row in Q['actual_original15Q_three_r_c_source']];rows=[[a.decode(v)for v in row]for row in x['actual_frame']];W=[[a.decode(v)for v in row]for row in x['positive_weights']];q=k*k+2*k-1;h=3*k*k-1;uA=a.mul(rows[2][4],a.inv(a.poly(q)));uB=a.mul(rows[6][4],a.inv(a.poly(h)))
 for v in(uA,uB):a.unit(v[0]);a.unit(v[1])
 alpha=a.mul(a.poly((9*k+3)/4),a.inv(uA));beta=a.mul(a.poly(-(3*k+7)/4),a.inv(uB));E=[a.add(a.mul(alpha,v),a.mul(beta,w))for v,w in zip(rows[2],rows[6])];EW=[a.add(a.mul(alpha,v),a.mul(beta,w))for v,w in zip(W[2],W[6])];assert E[4]==a.O;rows=rows[:1]+[E]+rows[1:];W=W[:1]+[EW]+W[1:]
 for i in range(len(rows)):
  if i==1:continue
  factor=rows[i][4];rows[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(rows[i],E)];W[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(W[i],EW)]
 rank=2;piv=[1,4]
 while rank<6:
  choices=[]
  for i in range(rank,len(rows)):
   for j,v in enumerate(rows[i]):
    if j in piv or not v[0]:continue
    try:a.unit(v[0]);a.unit(v[1]);choices.append((len(v[0].to_dict())+len(v[1].to_dict()),j,i))
    except AssertionError:pass
  if not choices:break
  _,j,i=min(choices);rows[i],rows[rank]=rows[rank],rows[i];W[i],W[rank]=W[rank],W[i];iv=a.inv(rows[rank][j]);rows[rank]=[a.mul(v,iv)for v in rows[rank]];W[rank]=[a.mul(v,iv)for v in W[rank]]
  for i in range(len(rows)):
   if i==rank:continue
   factor=rows[i][j];rows[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(rows[i],rows[rank])];W[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(W[i],W[rank])]
  rank+=1;piv.append(j);print('PROPER_K_UNIT_EXTRA_PIVOT',rank,j,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 for i,row in enumerate(rows):
  for j,v in enumerate(row):assert v==a.total(a.mul(W[i][h],old[h][j])for h in range(15))
 out={'rank':rank,'pivots':piv,'phase2_monomials':x['phase2_monomials'],'actual_frame':[[a.encode(v)for v in row]for row in rows],'positive_weights':[[a.encode(v)for v in row]for row in W],'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_PROPER_K_UNIT_GB_FRAME',rank,piv,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert rank==2 and piv==[1,4]
 assert (9*k+3)*q-(3*k+7)*h==4
 for row in rows+W:
  for v in row:a.unit(v[1])
 out.update(actual_Gb_unit_ratios=list(map(a.encode,(uA,uB))),actual_positive_Gb_pair=list(map(a.encode,(alpha,beta))),all96_positive_three_source_coefficients_exact=True)
 return finish(out,a,st)

def M_zero_source(fresh):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;t=k*k+1;K=r*k-k*k-k-1;Z=3*r*t-2*(r-1);Nnum=-c*Z;Nden=t;a.units=[r,r-1,r+1,c,c-1,k,k-1,k+1,K,t,Z,c*Z+t,c*Z-t,c*Z+3*t];Nm=a.norm(Nnum,Nden);x=fresh
 def ev(p):
  deg=max([0]+[m[0]for m in p.to_dict()]);v=a.Z
  for j in range(deg,-1,-1):v=a.add(a.mul(v,Nm),a.poly(a.C.from_dict({(0,)+m[1:]:q for m,q in p.to_dict().items()if m[0]==j})))
  return v
 def rat(v):
  N=ev(v[0]);D=ev(v[1]);a.unit(D[0]);a.unit(D[1]);return a.mul(N,a.inv(D))
 # M0 implies t-unit, since M=t(n+3rc)-2c(r-1) and c(r-1) is unit.
 M=t*(n+3*r*c)-2*c*(r-1)
 assert M==t*(n+3*r*c)-2*c*(r-1)
 assert ev(M)==a.Z
 physical_n=[Nm,a.sub(Nm,a.O),a.add(Nm,a.O),a.sub(Nm,a.poly(a.C.constant(3)))]
 for v in physical_n:a.unit(v[0]);a.unit(v[1])
 old_linear=list(map(a.decode,x['actual_frame'][11]))
 assert old_linear[2]==a.poly(-8*(r-1)*M)
 assert rat(old_linear[2])==a.Z
 constant=rat(old_linear[5]);qminus=k*k-2*k-1
 assert constant==a.poly(-8*k*qminus*(c-1)*K)
 rows=[[rat(a.decode(v))for v in row]for row in x['actual_frame']];E=rows[1];assert E[4]==a.O;G=[a.neg(E[j])for j in(5,2,0)];ph=[[a.Z,a.O],G,[a.O]]
 def conv(P,Q):
  out=[a.Z for h in range(len(P)+len(Q)-1)]
  for i,v in enumerate(P):
   for j,w in enumerate(Q):out[i+j]=a.add(out[i+j],a.mul(v,w))
  return out
 powers=[[[a.O],p,conv(p,p)]for p in ph];ctx=fmpq_mpoly_ctx.get(('r','c','S','k'));kk=ctx.gen(3);q=kk*kk-2*kk-1;texts=[];records=[]
 for idx,row in enumerate(rows):
  out=[a.Z for j in range(5)]
  for m,coef in zip(x['phase2_monomials'],row):
   if not coef[0]:continue
   vals=[a.O]
   for j,e in enumerate(m):vals=conv(vals,powers[j][e])
   for j,v in enumerate(vals):out[j]=a.add(out[j],a.mul(coef,v))
  D=a.o
  for p,d in out:a.unit(d);D=a.pmul(D,d//D.gcd(d))
  pp=[a.pmul(p,D//d)for p,d in out];g=a.z
  for p in pp:g=g.gcd(p)
  U=a.o
  if g:
   for f in a.units:
    while not g.is_constant()and not g%f:g=g//f;U=a.pmul(U,f)
  scale=a.norm(D,U);a.unit(scale[0]);a.unit(scale[1]);pp=[p//U for p in pp]
  for p,v in zip(pp,out):assert a.mul(v,scale)==a.poly(p)
  poly=ctx.from_dict({(m[1],m[2],i,m[3]):v for i,p in enumerate(pp)for m,v in p.to_dict().items()});quot,closed=divmod(poly,q);assert poly==quot*q+closed
  if closed:texts.append(str(closed));records.append({'frame_index':idx,'raw_polynomial_text':str(poly),'minpoly_division_quotient_text':str(quot),'unit_scale':a.encode(scale)})
  print('PROPER_M0_QMINUS_S_ROW',idx,'rawterms',len(poly.to_dict()),'closedterms',len(closed.to_dict()),closed.degrees(),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 D=r*(r-1)*(r+1)*c*(c-1)*K*Z*(c*Z+t)*(c*Z-t)*(c*Z+3*t);a.unit(D);rawD=ctx.from_dict({(m[1],m[2],0,m[3]):v for m,v in D.to_dict().items()});Dquot,d=divmod(rawD,q);assert rawD==Dquot*q+d
 out={'domain':'properKunit,M0=>tunit,qminus0,b=1,allkconjugates','minpoly':str(q),'degree':2,'source_texts':texts,'records':records,'unit_D_text':str(d),'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_PROPER_M0_QMINUS_SOURCE',len(texts),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert len(texts)==14
 out.update(actual_M_text=str(M),actual_n_image=a.encode(Nm),actual_M_zero_blinear_constant=a.encode(constant),all_M_unit_justification_and_n_boundary_images_exact=True,all16_phase_pullbacks_and_unit_normalizations_exact=True,unit_D_raw_text=str(rawD),unit_D_q_quotient_text=str(Dquot))
 return finish(out,a,st)

def M_unit_source(fresh):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('n','r','c','k'));n,r,c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*4;t=k*k+1;K=r*k-k*k-k-1;M=t*(n+3*r*c)-2*c*(r-1);a.units=[n,n-1,n+1,n-3,r,r-1,r+1,c,c-1,k,k-1,k+1,K,M];x=fresh;rows=[[a.decode(v)for v in row]for row in x['actual_frame']];L=rows[11];assert[j for j,v in enumerate(L)if v[0]]==[2,5];a.unit(L[2][0]);a.unit(L[2][1]);S=a.neg(a.mul(L[5],a.inv(L[2])));E=rows[1];assert E[4]==a.O;G=a.neg(a.total([a.mul(E[0],a.mul(S,S)),a.mul(E[2],S),E[5]]));ph=[S,G,a.O];mons=x['phase2_monomials'];vals=[];scales=[]
 for idx,row in enumerate(rows):
  value=a.Z
  for m,coef in zip(mons,row):
   vv=coef
   for i,e in enumerate(m):
    for h in range(e):vv=a.mul(vv,ph[i])
   value=a.add(value,vv)
  a.unit(value[1]);p,d=value;U=a.o
  if p:
   pp=p
   for f in a.units:
    while not pp.is_constant()and not pp%f:pp=pp//f;U=a.pmul(U,f)
   scale=a.norm(d,U);a.unit(scale[0]);a.unit(scale[1]);assert a.mul(value,scale)==a.poly(pp)
  else:pp=a.z;scale=a.O
  vals.append(str(pp));scales.append(a.encode(scale));print('PROPER_K_M_SCALAR',idx,'terms',len(pp.to_dict()),'degrees',pp.degrees(),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
  if pp:
   fact=pp.factor();print('SCALAR_FACTORS',idx,[(str(f)if len(f.to_dict())<35 else str(f.degrees())+' terms'+str(len(f.to_dict())),e)for f,e in fact[1]],flush=True)
 result={'domain':'properKunit/Munit,b=1,kunit177,Kunit192','M_text':str(M),'S_from_parameters':a.encode(S),'G_from_parameters':a.encode(G),'necessary_scalar_texts':vals,'unit_scales':scales,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits};print('PASS_PROPER_K_M_UNIT_SCALAR_NECESSITIES',a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 P2=a.bound(fmpq_mpoly(vals[2],a.C));P4=a.bound(fmpq_mpoly(vals[4],a.C));common=a.bound(P2.gcd(P4));assert common==a.o
 assert P2 and P4 and P4.degrees()[0]==3
 result.update(all16_fixed_phase_and_unit_normalizations_exact=True,actual_coprime_necessary_indices=[2,4],actual_necessary_gcd_text=str(common),necessary_locus_dimension_upper_bound=2,normalized_phase_unique=True)
 return finish(result,a,st)
