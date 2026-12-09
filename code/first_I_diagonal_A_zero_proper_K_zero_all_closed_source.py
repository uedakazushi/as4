"""Proper A=0,K=0 source maps and positive frames, all closed physical values.
Every inverse is a declared working unit; the G4 inverse is confined to open_phase.
"""
import json,time,signal,resource,itertools
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_h_u_split_quadric_frame import Arithmetic
from first_I_reflected_regular_points import ROOT

def finish(out,a,st):
 out.update(native_products=a.products,native_max_degrees=a.maxdegrees,native_max_coefficient_bits=a.maxbits,seconds=time.monotonic()-st)
 assert out['seconds']<120
 signal.alarm(0)
 return out

def source(seed, beta_coordinate):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('c','k'));c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0]*2;T=k*k+k+1;R=3*k*k+3*k+1;t=k*k+1;a.units=[c,c-1,k,k-1,k+1,T,t,R,c*R+k,c*R-k,c*R+3*k];delta=a.norm(T,k);x=seed;mons=x['actual_phase2_monomials'];
 def evC(v):
  assert not v['imag'];dd=v['real'];de=max([0]+[int(m[2])for m,q in dd]);acc=[a.Z,a.Z]
  for j in range(de,-1,-1):
   vals=[a.Z,a.Z]
   for m,q in dd:
    assert m[0]==0
    if m[2]==j:
     co=a.poly(a.C.from_dict({(0,int(m[3])):fmpq(q)}))
     for h in range(int(m[1])//2):co=a.mul(co,delta)
     vals[int(m[1])%2]=a.add(vals[int(m[1])%2],co)
   acc=[a.add(a.mul(a.mul(acc[1],a.poly(c)),delta),vals[0]),a.add(a.mul(acc[0],a.poly(c)),vals[1])]
  den={}
  for m,q in v['den']:assert m[0]==m[1]==m[2]==0;den[(0,int(m[3]))]=fmpq(q)
  D=a.C.from_dict(den);a.unit(D);return[a.mul(z,a.inv(a.poly(D)))for z in acc]
 # Full physical maps, including the inherited beta unit, before parity removal.
 Cimage=[a.Z,a.poly(c)];nimage=[a.Z,a.neg(a.norm(c*R,T))]
 # old n = u * (-C R/T), hence even image -c R/k.
 assert a.mul(nimage[1],delta)==a.neg(a.norm(c*R,k))
 assert a.sub(a.mul(a.poly(k),delta),a.poly(T))==a.Z
 assert a.add(a.mul(a.neg(a.norm(c*R,k)),a.poly(k)),a.poly(c*R))==a.Z
 assert a.sub(delta,a.O)==a.norm(t,k)
 assert a.add(delta,a.O)==a.norm((k+1)**2,k)
 nb=a.neg(a.norm(c*R,k));physical=[nb,a.sub(nb,a.O),a.add(nb,a.O),a.sub(nb,a.poly(a.C.constant(3)))]
 for v in physical:a.unit(v[0]);a.unit(v[1])
 bp=evC(beta_coordinate);beta_after_b=[a.mul(bp[1],delta),bp[0]]
 assert sum(bool(v[0]) for v in beta_after_b)==1
 for v in beta_after_b:
  if v[0]:a.unit(v[0]);a.unit(v[1])
 pairs=[]
 for row in x['actual_original15Q_coefficient_pairs']:
  nr=[]
  for v0,v1 in row:
   p=evC(v0);q=evC(v1);nr.append([a.add(p[0],a.mul(delta,q[1])),a.add(p[1],q[0])])
  pairs.append(nr)
 mixed=[(i,j)for i,row in enumerate(pairs)for j,v in enumerate(row)if v[0][0]and v[1][0]];print('PROPER_K0_C_RATIO_PAIR_SOURCE',a.products,a.maxdegrees,a.maxbits,'mixed',len(mixed),'seconds',time.monotonic()-st,flush=True)
 choices=[]
 if not mixed:
  for eps in itertools.product(range(2),repeat=4):
   par=[];good=True
   for row in pairs:
    ps={(e+sum(v*w for v,w in zip(eps,m)))%2 for pair,m in zip(row,mons)for e,v in enumerate(pair)if v[0]}
    if len(ps)>1:good=False;break
    par.append(next(iter(ps),0))
   if good:choices.append((sum(eps),eps,par))
 print('PARITY_CHOICES',len(choices),flush=True);assert choices,'FULL_U_QUADRATIC_EXTENSION_MUST_BE_KEPT_IF_NO_PARITY_SOLUTION';_,eps,par=min(choices);rows=[];scales=[]
 for row,pp in zip(pairs,par):
  vals=[]
  for pair,m in zip(row,mons):
   val=a.Z
   for e,p in enumerate(pair):
    if not p[0]:continue
    power=e+sum(v*w for v,w in zip(eps,m))-pp;assert power>=0 and power%2==0;factor=a.O
    for h in range(power//2):factor=a.mul(factor,delta)
    val=a.add(val,a.mul(p,factor))
   vals.append(val)
  D=a.o
  for p,d in vals:a.unit(d);D=a.pmul(D,d//D.gcd(d))
  polys=[a.pmul(p,D//d)for p,d in vals];G=a.z
  for p in polys:G=G.gcd(p)
  U=a.o
  if G:
   for f in a.units:
    while not G.is_constant()and not G%f:G=G//f;U=a.pmul(U,f)
  scale=a.norm(D,U);a.unit(scale[0]);a.unit(scale[1]);nr=[a.mul(v,scale)for v in vals]
  for p,d in nr:assert d==a.o
  rows.append(nr);scales.append(a.encode(scale))
 out={'actual_phase_u_weights':eps,'actual_row_u_parities':par,'actual_phase2_monomials':mons,'actual_original15Q_rows':[[a.encode(v)for v in row]for row in rows],'row_unit_scales':scales,'parameter_units':list(map(str,a.units))};print('PASS_PROPER_K0_C_RATIO_SOURCE',eps,par,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert eps==(0,0,0,1)
 out.update(actual_n_image=a.encode(nb),actual_beta_coefficient_pair_after_b_equals_u_bhat=list(map(a.encode,beta_after_b)),all_physical_unit_images_and_K_S0_zero_exact=True,all_original_Q_parity_maps_exact=True)
 return finish(out,a,st)

def unit_frame(fresh):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('c','k'));c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0,0];T=k*k+k+1;R=3*k*k+3*k+1;t=k*k+1;a.units=[c,c-1,k,k-1,k+1,T,t,R,c*R+k,c*R-k,c*R+3*k];x=fresh;old=[[a.decode(v)for v in row]for row in x['actual_original15Q_rows']];rows=[list(row)for row in old];W=[[a.O if i==j else a.Z for j in range(15)]for i in range(15)];rank=0;piv=[]
 while rank<10:
  choices=[]
  for i in range(rank,15):
   for j,v in enumerate(rows[i]):
    if j in piv or not v[0]:continue
    try:a.unit(v[0]);a.unit(v[1]);choices.append((len(v[0].to_dict())+len(v[1].to_dict()),i,j))
    except AssertionError:pass
  if not choices:break
  _,i,j=min(choices);rows[i],rows[rank]=rows[rank],rows[i];W[i],W[rank]=W[rank],W[i];inv=a.inv(rows[rank][j]);rows[rank]=[a.mul(v,inv)for v in rows[rank]];W[rank]=[a.mul(v,inv)for v in W[rank]]
  for i in range(15):
   if i==rank:continue
   factor=rows[i][j];rows[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(rows[i],rows[rank])];W[i]=[a.sub(v,a.mul(factor,w))for v,w in zip(W[i],W[rank])]
  piv.append(j);rank+=1;print('PROPER_K0_UNIT_PIVOT',rank,j,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 for i,row in enumerate(rows):
  for j,v in enumerate(row):assert a.total(a.mul(W[i][h],old[h][j])for h in range(15))==v
 b2only=[i for i,row in enumerate(rows)if[j for j,v in enumerate(row)if v[0]]==[9]];out={'rank':rank,'pivots':piv,'actual_frame':[[a.encode(v)for v in row]for row in rows],'positive_weights':[[a.encode(v)for v in row]for row in W],'b2_only_rows':b2only};assert rank==4 and piv==[5,4,1,2]
 for row in rows+W:
  for v in row:a.unit(v[1])
 out['all150_positive_original_Q_coefficients_exact']=True
 return finish(out,a,st)

def Gb_frame(fresh, source):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('c','k'));c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0,0];T=k*k+k+1;R=3*k*k+3*k+1;t=k*k+1;a.units=[c,c-1,k,k-1,k+1,T,t,R,c*R+k,c*R-k,c*R+3*k];x=fresh;s=source;old=[[a.decode(v)for v in row]for row in s['actual_original15Q_rows']];rows=[[a.decode(v)for v in row]for row in x['actual_frame']];W=[[a.decode(v)for v in row]for row in x['positive_weights']];q=k*k+2*k-1;h=3*k*k-1;U=4*T*(c-1)*(k+1)**2*k**7;assert rows[5][8]==a.poly(-U*q);assert rows[6][8]==a.poly(U*t*h/5);assert(9*k+3)*q-(3*k+7)*h==4;alpha=a.norm(-9*k-3,4*U);beta=a.norm(-5*(3*k+7),4*U*t);E=[a.add(a.mul(alpha,p),a.mul(beta,v))for p,v in zip(rows[5],rows[6])];EW=[a.add(a.mul(alpha,p),a.mul(beta,v))for p,v in zip(W[5],W[6])];assert E[8]==a.O;rows=rows[:4]+[E]+rows[4:];W=W[:4]+[EW]+W[4:]
 for i in range(len(rows)):
  if i==4:continue
  factor=rows[i][8];rows[i]=[a.sub(p,a.mul(factor,v))for p,v in zip(rows[i],E)];W[i]=[a.sub(p,a.mul(factor,v))for p,v in zip(W[i],EW)]
 rank=5;piv=x['pivots']+[8]
 while rank<10:
  choices=[]
  for i in range(rank,len(rows)):
   for j,v in enumerate(rows[i]):
    if j in piv or not v[0]:continue
    try:a.unit(v[0]);a.unit(v[1]);choices.append((len(v[0].to_dict())+len(v[1].to_dict()),i,j))
    except AssertionError:pass
  if not choices:break
  _,i,j=min(choices);rows[i],rows[rank]=rows[rank],rows[i];W[i],W[rank]=W[rank],W[i];iv=a.inv(rows[rank][j]);rows[rank]=[a.mul(v,iv)for v in rows[rank]];W[rank]=[a.mul(v,iv)for v in W[rank]]
  for i in range(len(rows)):
   if i==rank:continue
   factor=rows[i][j];rows[i]=[a.sub(p,a.mul(factor,v))for p,v in zip(rows[i],rows[rank])];W[i]=[a.sub(p,a.mul(factor,v))for p,v in zip(W[i],W[rank])]
  rank+=1;piv.append(j);print('PROPER_K0_EXTRA_UNIT_PIVOT',rank,j,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)
 for i,row in enumerate(rows):
  for j,v in enumerate(row):assert a.total(a.mul(W[i][h],old[h][j])for h in range(15))==v
 b2=[i for i,row in enumerate(rows)if[j for j,v in enumerate(row)if v[0]]==[9]];out={'rank':rank,'pivots':piv,'actual_frame':[[a.encode(v)for v in row]for row in rows],'positive_weights':[[a.encode(v)for v in row]for row in W],'b2_only_rows':b2,'actual_Gb_positive_pair':[a.encode(alpha),a.encode(beta)]};print('PASS_PROPER_K0_GB_UNIT_FRAME',rank,piv,'b2only',b2,a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert rank==5 and piv==[5,4,1,2,8]
 for row in rows+W:
  for v in row:a.unit(v[1])
 for v in(alpha,beta):a.unit(v[1])
 out['all160_positive_original_Q_coefficients_exact']=True
 return finish(out,a,st)

def open_phase(fresh, source):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('c','k'));c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0,0];T=k*k+k+1;R=3*k*k+3*k+1;t=k*k+1;G4=k**4+2*k**3+2*k*k+2*k-1;a.units=[c,c-1,k,k-1,k+1,T,t,R,c*R+k,c*R-k,c*R+3*k,G4];x=fresh;rows=[[a.decode(v)for v in row]for row in x['actual_frame']];mons=source['actual_phase2_monomials'];Frow=rows[15];assert[j for j,v in enumerate(Frow)if v[0]]==[0,3,6,9];assert Frow[6]==a.poly(-8*G4*(c-1)*k**4);a.unit(Frow[6][0]);F=[a.mul(a.neg(Frow[j]),a.inv(Frow[6]))for j in(9,3,0)];E=rows[4];assert E[8]==a.O;G=[a.neg(a.add(E[j],a.mul(E[6],v)))for j,v in zip((9,3,0),F)]

 def conv(P,Q):
  out=[a.Z for _ in range(len(P)+len(Q)-1)]
  for i,p in enumerate(P):
   for j,v in enumerate(Q):out[i+j]=a.add(out[i+j],a.mul(p,v))
  return out
 ph=[[a.Z,a.O],F,G,[a.O]];powers=[[[a.O],v,conv(v,v)]for v in ph];ctx=fmpq_mpoly_ctx.get(('c','S','k'));texts=[];records=[]
 for idx,row in enumerate(rows):
  out=[a.Z for _ in range(5)]
  for m,coef in zip(mons,row):
   if not coef[0]:continue
   vals=[a.O]
   for i,e in enumerate(m):vals=conv(vals,powers[i][e])
   for j,v in enumerate(vals):out[j]=a.add(out[j],a.mul(coef,v))
  if idx in(4,15):assert not any(v[0]for v in out)
  D=a.o
  for p,d in out:a.unit(d);D=a.pmul(D,d//D.gcd(d))
  pp=[a.pmul(p,D//d)for p,d in out];gg=a.z
  for p in pp:gg=gg.gcd(p)
  U=a.o
  if gg:
   for f in a.units:
    while not gg.is_constant()and not gg%f:gg=gg//f;U=a.pmul(U,f)
  scale=a.norm(D,U);a.unit(scale[0]);a.unit(scale[1]);pp=[p//U for p in pp]
  for p,v in zip(pp,out):assert a.mul(v,scale)==a.poly(p)
  poly=ctx.from_dict({(m[0],i,m[1]):v for i,p in enumerate(pp)for m,v in p.to_dict().items()})
  if poly:texts.append(str(poly));records.append({'frame_index':idx,'actual_raw_coefficients':list(map(a.encode,out)),'unit_scale':a.encode(scale)})
  print('PROPER_K0_ONE_S_ROW',idx,'degree',poly.degrees(),'terms',len(poly.to_dict()),a.maxdegrees,flush=True)
 out={'source_texts':texts,'source_records':records,'F_from_S':list(map(a.encode,F)),'G_from_S':list(map(a.encode,G)),'domain':'properK0S0,G4unit,bhat=1,physicalb=u*bhat','unit_D_c_text':str(c*(c-1)*(c*R+k)*(c*R-k)*(c*R+3*k))};print('PASS_PROPER_K0_G4_OPEN_ONE_PHASE',len(texts),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert len(texts)==13
 out['all16_phase_pullbacks_and_unit_normalizations_exact']=True
 return finish(out,a,st)

def closed_G4_source(fresh, source):
 signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));st=time.monotonic();a=Arithmetic();a.C=fmpq_mpoly_ctx.get(('c','k'));c,k=a.C.gens();a.z=a.C.constant(0);a.o=a.C.constant(1);a.Z=(a.z,a.o);a.O=(a.o,a.o);a.maxdegrees=[0,0];T=k*k+k+1;R=3*k*k+3*k+1;t=k*k+1;a.units=[c,c-1,k,k-1,k+1,T,t,R,c*R+k,c*R-k,c*R+3*k];x=fresh;rows=[[a.decode(v)for v in row]for row in x['actual_frame']];mons=source['actual_phase2_monomials'];E=rows[4];assert E[8]==a.O;G={(2,0):a.neg(E[0]),(1,0):a.neg(E[3]),(0,1):a.neg(E[6]),(0,0):a.neg(E[9])};ph=[{(1,0):a.O},{(0,1):a.O},G,{(0,0):a.O}]
 def mul(P,Q):
  out={}
  for m,v in P.items():
   for n,w in Q.items():at=tuple(i+j for i,j in zip(m,n));out[at]=a.add(out.get(at,a.Z),a.mul(v,w))
  return {m:v for m,v in out.items()if v[0]}
 powers=[[{(0,0):a.O},p,mul(p,p)]for p in ph];ctx=fmpq_mpoly_ctx.get(('c','S','F','k'));kk=ctx.gen(3);q=kk**4+2*kk**3+2*kk*kk+2*kk-1;texts=[];records=[]
 for idx,row in enumerate(rows):
  out={}
  for m,coef in zip(mons,row):
   if not coef[0]:continue
   vals={(0,0):a.O}
   for j,e in enumerate(m):vals=mul(vals,powers[j][e])
   for at,v in vals.items():out[at]=a.add(out.get(at,a.Z),a.mul(coef,v))
  out={m:v for m,v in out.items()if v[0]}
  if idx==4:assert not out
  if not out:continue
  D=a.o
  for p,d in out.values():a.unit(d);D=a.pmul(D,d//D.gcd(d))
  pp={m:a.pmul(v[0],D//v[1])for m,v in out.items()};g=a.z
  for p in pp.values():g=g.gcd(p)
  U=a.o
  if g:
   for f in a.units:
    while not g.is_constant()and not g%f:g=g//f;U=a.pmul(U,f)
  scale=a.norm(D,U);a.unit(scale[0]);a.unit(scale[1]);pp={m:p//U for m,p in pp.items()}
  for m,p in pp.items():assert a.mul(out[m],scale)==a.poly(p)
  poly=ctx.from_dict({(m[0],)+phase+(m[1],):v for phase,p in pp.items()for m,v in p.to_dict().items()});quot,closed=divmod(poly,q);assert poly==quot*q+closed;texts.append(str(closed));records.append({'frame_index':idx,'raw_polynomial_text':str(poly),'minpoly_division_quotient_text':str(quot),'unit_scale':a.encode(scale)})
 DC=c*(c-1)*(c*R+k)*(c*R-k)*(c*R+3*k);d=ctx.from_dict({(m[0],0,0,m[1]):v for m,v in DC.to_dict().items()})%q;out={'source_texts':texts,'records':records,'unit_D_c_text':str(d),'minpoly':str(q),'degree':4,'phasevariables':['c','S','F'],'F_NOT_solved_with_G4_inverse':True};print('PASS_PROPER_K0_G4_CLOSED_AFFINE_SOURCE',len(texts),a.products,a.maxdegrees,a.maxbits,time.monotonic()-st,flush=True)

 assert len(texts)==15
 out['all16_phase_pullbacks_and_unit_normalizations_exact']=True
 return finish(out,a,st)
