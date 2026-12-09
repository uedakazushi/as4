"""Exact original Pf identities over QQ[s]/(s2+c1*s+1)[r].

Independent coefficient descent by the integral recurrence for s powers.
Clear only rational-number denominators. Native integer convolution,
all original phase/r coefficients and BOTH field components are checked.
1m polynomial products/24000degree/40000bit/100kterms,120s stages/600s/2GiB.
"""
import argparse,base64,gc,gzip,hashlib,json,math,resource,signal,time
from flint import fmpq,fmpq_poly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
SOURCE='certificates/first_I_diagonal_general_quadratic_parent_J_quotient_global_polynomial_seven_and_full495_source.json.gz'
CACHE='research_inputs/first_I_diagonal_general_quadratic_parent_rs_verified495_Pf_rows.json.gz'

def run(candidate_path):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));can=archive(candidate_path);gold=archive(SOURCE);src=gold['fresh_full495Pf_via_actual_unit_kernel'];c0,c1,lc=can['minimal_polynomial'];assert c0==lc==1
 for path,digest in gold['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest,path
 assert can['pinned_inputs'][SOURCE]==hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest();variables=can['field_metadata']['source_field_variables'];phasek=can['field_metadata']['target_phase_multiplier'];weights=can['weights'];used=sorted({variables[j][0]for wh in weights for j,co in wh});assert len(src['row_files'])==495
 if any(not(ROOT/src['row_files'][i]['path']).exists()for i in used):
  cache=archive(CACHE);assert cache['source_certificate_sha256']==hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest()
  for i in used:
   rec=src['row_files'][i];saved=cache['rows'][i];raw=base64.b64decode(saved['gzip_base64']);assert hashlib.sha256(raw).hexdigest()==rec['sha256'];p=ROOT/rec['path'];p.parent.mkdir(exist_ok=True,parents=True)
   if p.exists():assert p.read_bytes()==raw
   else:p.write_bytes(raw)
  del cache;gc.collect()
 powers=[(1,0),(0,1)]
 for b in range(2,101):
  a0,b0=powers[-1];powers.append((-b0,a0-c1*b0));assert max(abs(v).bit_length()for v in powers[-1])<=40000
 reduction_terms=0;reduction_bits=0
 def reduce(co):
  nonlocal reduction_terms,reduction_bits
  dd=[{},{}];assert len(co)<=100000
  for a,b,c in co:
   assert 0<=a<=100 and 0<=b<=100;c=fmpq(c);reduction_terms+=1
   for part in range(2):dd[part][a]=dd[part].get(a,fmpq(0))+c*powers[b][part]
  out=[]
  for part in range(2):
   q=fmpq_poly([dd[part].get(k,0)for k in range(max(dd[part],default=-1)+1)]);reduction_bits=max(reduction_bits,int(q.numer().height_bits()),int(q.denom()).bit_length());assert reduction_bits<=40000;out.append(q)
  return tuple(out)
 source={};Df=1
 for count,i in enumerate(used):
  signal.alarm(120);rec=src['row_files'][i];raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];row=json.loads(gzip.decompress(raw));source[i]={tuple(m):reduce(co)for m,co in row['actual_unit_normalized_phase_coefficients']}
  for pair in source[i].values():
   for q in pair:Df=math.lcm(Df,int(q.denom()));assert Df.bit_length()<=40000
 target=[{tuple(m):reduce(co)for m,co in src['actual_unit_normalized_original_P_L_targets'][j]}for j in [0,2]]
 for tar in target:
  for pair in tar.values():
   for q in pair:Df=math.lcm(Df,int(q.denom()));assert Df.bit_length()<=40000
 def from_coeff(co):
  out=[]
  for part in range(2):
   vals={a:fmpq(c)for a,b,c in co if b==part};assert all(0<=a<=1600 and b in[0,1]for a,b,c in co);out.append(fmpq_poly([vals.get(k,0)for k in range(max(vals,default=-1)+1)]))
  assert len({(a,b)for a,b,c in co})==len(co);return tuple(out)
 Wq=[{j:from_coeff(co)for j,co in wh}for wh in weights];Qq=tuple(fmpq_poly(list(map(fmpq,co)))for co in can['Q_in_r_field_coefficients']);Dw=1
 for pair in [Qq]+[pair for wh in Wq for pair in wh.values()]:
  for q in pair:Dw=math.lcm(Dw,int(q.denom()));assert Dw.bit_length()<=40000
 products=0;maximum_bits=0;maximum_degree=0;zero=fmpz_poly([])
 def bound(p):
  nonlocal maximum_bits,maximum_degree
  maximum_bits=max(maximum_bits,int(p.height_bits()));maximum_degree=max(maximum_degree,int(p.degree()));assert maximum_bits<=40000 and maximum_degree<=24000 and p.degree()+1<=100000;return p
 def mul(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def ipair(pair,D):return tuple(mul(q.numer(),fmpz_poly([D//int(q.denom())]))for q in pair)
 def fieldmul(A,B):
  a,b=A;c,d=B;p0=mul(a,c);p1=mul(b,d);p2=mul(bound(a+b),bound(c+d));return(bound(p0-p1),bound(p2-p0-(c1+1)*p1))
 W=[{j:ipair(pair,Dw)for j,pair in wh.items()}for wh in Wq];Q=ipair(Qq,Dw);rhs=[{},{}];print('NATIVE_CLOSED_FIELD_INPUT',can['case'],'originalsources',len(used),'sourcevariables',len(variables),'Qdegree',max(q.degree()for q in Q),'denominator_bits',[Dw.bit_length(),Df.bit_length()],'seconds',time.monotonic()-st,flush=True)
 for count,i in enumerate(used):
  signal.alarm(120);wi=[[(j,variables[j][1],pair)for j,pair in wh.items()if variables[j][0]==i]for wh in W]
  for m,pair in source[i].items():
   F=ipair(pair,Df)
   for h in range(2):
    for j,k,weight in wi[h]:
     mon=tuple(v+int(pos==k)for pos,v in enumerate(m))if k>=0 else m;a,b=fieldmul(weight,F);a0,b0=rhs[h].get(mon,(zero,zero));rhs[h][mon]=(bound(a0+a),bound(b0+b))
  assert time.monotonic()-st<600
  if count%32==31:print('NATIVE_CLOSED_FIELD_SOURCE_REPLAY',count+1,'of',len(used),'products',products,'bits',maximum_bits,'seconds',time.monotonic()-st,flush=True)
 for h in range(2):
  signal.alarm(120);lhs={}
  for m,pair in target[h].items():
   mon=tuple(v+int(pos==phasek)for pos,v in enumerate(m))if phasek>=0 else m;lhs[mon]=fieldmul(Q,ipair(pair,Df))
  for m in set(lhs)|set(rhs[h]):assert lhs.get(m,(zero,zero))==rhs[h].get(m,(zero,zero)),('nativeidentityfailed',h,m)
  print('NATIVE_ALL_PHASE_R_BOTH_FIELD_COMPONENTS_PASS',h,'seconds',time.monotonic()-st,flush=True)
 out={'status':'EXACT_ORIGINAL_QUADRATIC_PARENT_CLOSED_FIELD_POSITIVE_IDENTITIES','case':can['case'],'minimal_polynomial':can['minimal_polynomial'],'Q_in_r_field_coefficients':can['Q_in_r_field_coefficients'],'positive_weights':weights,'source_field_variables':variables,'target_phase_multiplier':phasek,'all_original_phase_r_and_both_field_components_exact':True,'independent_descent':'s^b=A_b+B_b*s;A_(b+1)=-B_b,B_(b+1)=A_b-c1*B_b','integer_polynomial_products':products,'maximum_native_degree':maximum_degree,'maximum_native_coefficient_bits':maximum_bits,'source_reduction_terms':reduction_terms,'source_reduction_max_bits':reduction_bits,'rational_denominator_clearing_bits':[Dw.bit_length(),Df.bit_length()],'source_certificate':SOURCE,'source_certificate_sha256':hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest(),'original_Pf_rows':{str(i):src['row_files'][i]for i in used},'candidate_sha256':hashlib.sha256((ROOT/candidate_path).read_bytes()).hexdigest(),'scope':'Only the displayed positive identities. Necessity uses actual P/beta units away Q;all closed poles require independent gluing. No AS4 completion claim.','seconds':time.monotonic()-st};assert time.monotonic()-st<600;signal.alarm(0);print('PASS_NATIVE_CLOSED_FIELD_IDENTITIES',can['case'],'products',products,'degree',maximum_degree,'bits',maximum_bits,'seconds',time.monotonic()-st,flush=True);return out
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--candidate',required=True);ap.add_argument('--save-to');a=ap.parse_args();out=run(a.candidate)
 if a.save_to:write_new_archive(ROOT/a.save_to,out)
