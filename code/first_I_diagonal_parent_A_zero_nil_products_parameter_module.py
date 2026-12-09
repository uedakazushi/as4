"""Positive b*other-nil pairings by units and monic parameter row division.
No mixed parameter polynomial is inverted. At most64 monic row divisions;
existing100degree/40000bit/100kterms/1mproducts/120s/600s/2GiB retained.
"""
import json,resource,signal,time
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_parent_A_zero_unit_source import AZeroArithmetic

def run():
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));a=AZeroArithmetic();z,o=a.Z,a.O;x=json.load(open(ROOT/'work/parent_A_zero_seven_beta_Q_source.json'));targets=json.load(open(ROOT/'work/parent_A_zero_other_nil_products.json'));mons=list(map(tuple,x['actual_phase2_monomials']));mi={m:j for j,m in enumerate(mons)};original=[];labels=[]
 for i,row in enumerate(x['actual_necessary_linear_parent_rows']):
  line=list(map(a.decode,row))
  for j in range(7):
   quad={}
   for k,v in enumerate(line):
    if v[0]:at=mi[tuple(int(p==j)+int(p==k)for p in range(7))];quad[at]=a.add(quad.get(at,z),v)
   original.append(quad);labels.append(['parent_row',i,j])
 for i,row in enumerate(x['actual_original15Q']):original.append({j:a.decode(v)for j,v in enumerate(row)if v['real']});labels.append(['originalQ',i])
 N=len(original);R=[dict(row)for row in original];W=[{i:o}for i in range(N)];T=[{j:a.decode(v)for j,v in enumerate(row)if v['real']}for row in targets['actual_six_phase2_target_rows']];originalT=[dict(row)for row in T];positive=[{}for _ in T];rank=0;piv=[];cache={};polydivisions=0;records=[];seen=set()
 def isunit(p):
  if not p:return False
  key=str(p)
  if key not in cache:
   try:a.unit(p);cache[key]=True
   except AssertionError:cache[key]=False
  return cache[key]
 def rowsub(A,B,c):
  out=dict(A)
  for j,v in B.items():out[j]=a.sub(out.get(j,z),a.mul(c,v))
  return{j:v for j,v in out.items()if v[0]}
 def rowscale(A,c):return{j:a.mul(v,c)for j,v in A.items()if v[0]and c[0]}
 def degree(p,var):return int(p.degrees()[var])
 def leading(p,var):
  d=degree(p,var);return a.C.from_dict({tuple(0 if j==var else e for j,e in enumerate(m)):q for m,q in p.to_dict().items()if m[var]==d})
 while rank<min(N,len(mons))and any(T):
  active={j for t in T for j in t};candidates=[]
  for i in range(rank,N):
   for j,v in R[i].items():
    if j in piv or not v[0]:continue
    n,d=v
    if isunit(n):candidates.append(((0 if j in active else 1,len(n.to_dict())+len(d.to_dict()),j,i),i,j))
  if candidates:
   _,i,j=min(candidates);R[rank],R[i]=R[i],R[rank];W[rank],W[i]=W[i],W[rank];iv=a.inv(R[rank][j]);R[rank]=rowscale(R[rank],iv);W[rank]=rowscale(W[rank],iv)
   for t,acc in zip(T,positive):
    factor=t.get(j,z)
    if factor[0]:
     new=rowsub(t,R[rank],factor);t.clear();t.update(new)
     for c,v in W[rank].items():acc[c]=a.add(acc.get(c,z),a.mul(factor,v))
   for i in range(rank+1,N):
    value=R[i].get(j,z)
    if value[0]:R[i]=rowsub(R[i],R[rank],value);W[i]=rowsub(W[i],W[rank],value)
   piv.append(j);rank+=1;print('A0_NIL_PRODUCTS_UNIT_PIVOT',rank,'target_terms',list(map(len,T)),'products',a.products,'degrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True);continue
  if polydivisions>=64:break
  # Find a monic-divisible parameter entry. Normalizing its leading
  # coefficient uses only declared units; the polynomial itself is retained.
  divisions=[]
  for order,var in enumerate((2,3,0,1)):
   for r in range(rank,N):
    for j,(num,den)in R[r].items():
     if j in piv or not num:continue
     d=degree(num,var)
     if d<1:continue
     lc=leading(num,var)
     if not isunit(lc):continue
     for i in range(rank,N):
      if i==r or j not in R[i]:continue
      nn,dd=R[i][j]
      if degree(nn,var)<d:continue
      sig=(var,j,r,i,str(R[r][j]),str(R[i][j]))
      if sig in seen:continue
      score=(0 if j in active else 1,order,d,len(num.to_dict())+len(nn.to_dict()),j,r,i);divisions.append((score,var,j,r,i,lc,sig))
  if not divisions:break
  _,var,j,r,i,lc,sig=min(divisions);seen.add(sig);B=R[r][j];unit=a.norm(B[1],lc);a.unit(unit[0]);a.unit(unit[1]);R[r]=rowscale(R[r],unit);W[r]=rowscale(W[r],unit);B=R[r][j];assert degree(B[1],var)==0 and a.norm(leading(B[0],var),B[1])==o
  A=R[i][j];factor=a.o;den=A[1]
  for f in a.units:
   if degree(f,var)<=0:continue
   while not den.is_constant()and not den%f:den=den//f;factor=a.pmul(factor,f)
  if factor!=a.o:R[i]=rowscale(R[i],a.poly(factor));W[i]=rowscale(W[i],a.poly(factor))
  A=R[i][j];assert degree(A[1],var)==0;olddegree=degree(A[0],var);q=z;rem=A;divdegree=degree(B[0],var);count=0;param=a.C.gens()[var]
  while rem[0]and degree(rem[0],var)>=divdegree:
   before=degree(rem[0],var);term=a.mul(a.norm(leading(rem[0],var),rem[1]),a.poly(param**(before-divdegree)));q=a.add(q,term);rem=a.sub(rem,a.mul(term,B));count+=1;assert count<=100;assert not rem[0]or degree(rem[0],var)<before
  assert q[0];R[i]=rowsub(R[i],R[r],q);W[i]=rowsub(W[i],W[r],q);assert R[i].get(j,z)==rem;polydivisions+=1;records.append({'variable':str(param),'column':j,'divisor_row':r,'dividend_row':i,'old_degree':olddegree,'new_degree':degree(rem[0],var),'actual_quotient':a.encode(q)});print('A0_NIL_PRODUCTS_MONIC_PARAMETER_DIVISION',polydivisions,str(param),'col',j,'degrees',olddegree,degree(rem[0],var),'products',a.products,'maxdegrees',a.maxdegrees,'seconds',time.monotonic()-st,flush=True)
  assert time.monotonic()-st<600
 success=not any(T)
 if success:
  for h,(target,weights)in enumerate(zip(originalT,positive)):
   for j in range(len(mons)):assert a.total(a.mul(w,original[i].get(j,z))for i,w in weights.items())==target.get(j,z),('ALL6X28_ORIGINAL_NIL_PRODUCT_COEFFICIENTS',h,j)
   for v in weights.values():a.unit(v[1])
 def encrow(row):return[[int(j),a.encode(v)]for j,v in sorted(row.items())]
 out={'status':'ALL_CLOSED_A0_BETA_TIMES_ALL_OTHER_NIL_PAIRINGS_POSITIVE_ORIGINAL_Q_PARENT_IDENTITIES'if success else'PARTIAL_A0_NIL_PRODUCTS_MONIC_PARAMETER_MODULE_NOT_A_PROOF','actual_source_labels':labels,'actual_target_labels':targets['actual_target_labels'],'unit_pivot_rank':rank,'actual_pivot_columns':piv,'monic_parameter_division_count':polydivisions,'actual_parameter_division_records':records,'actual_six_positive_target_weights':[encrow(w)for w in positive],'actual_six_target_remainders':[encrow(t)for t in T],'actual_remaining_rows':[encrow(row)for row in R[rank:]],'actual_remaining_positive_source_weights':[encrow(row)for row in W[rank:]],'all168_original_product_identity_coefficients_exact':success,'native_products':a.products,'native_max_degrees':a.maxdegrees,'native_max_coefficient_bits':a.maxbits,'seconds':time.monotonic()-st};signal.alarm(0);assert time.monotonic()-st<600;(ROOT/'work/parent_A_zero_nil_products_parameter_module.json').write_text(json.dumps(out,indent=2)+'\n');print('A0_NIL_PRODUCTS_PARAMETER_MODULE_RESULT',out['status'],'rank',rank,'divisions',polydivisions,'targetterms',list(map(len,T)),'products',a.products,'degrees',a.maxdegrees,'seconds',out['seconds'],flush=True);return out
if __name__=='__main__':run()
