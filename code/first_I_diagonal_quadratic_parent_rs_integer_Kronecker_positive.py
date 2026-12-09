"""Exact bivariate positive identities via injective integer convolution.

Map r^a*s^b to T^(stride*a+b), with stride strictly exceeding every
input-product s degree. Clear only nonzero rational-number denominators.
This is formal polynomial encoding, not evaluation at a numerical point.
All495source rows are hash-linked to fixed160. Native1mproducts,24000
degree/40000bit/100kterms,120s per streamed original-Pf term/600s/2GiB.
"""
import argparse,base64,gc,gzip,hashlib,json,math,resource,signal,time
from pathlib import Path
from flint import fmpq,fmpq_poly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive

SOURCE='certificates/first_I_diagonal_general_quadratic_parent_J_quotient_global_polynomial_seven_and_full495_source.json.gz'
CANDIDATE='work/quadratic_parent_rs_packed_polynomial_weight_candidate.json.gz'
OUTPUT='research_inputs/first_I_diagonal_general_quadratic_parent_rs_positive_E_M_integer_Kronecker_weights.json.gz'
CACHE='research_inputs/first_I_diagonal_general_quadratic_parent_rs_verified495_Pf_rows.json.gz'

def run(candidate_path=CANDIDATE):
 st=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));gold=archive(SOURCE);src=gold['fresh_full495Pf_via_actual_unit_kernel'];record=archive(candidate_path)
 for path,digest in gold['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest,path
 if 'positive_weights'in record:candidate={'Q':record['Q_in_s'],'weights':record['positive_weights'],'pinned_inputs':{SOURCE:record['source_certificate_sha256']}}
 else:candidate=record
 Q=list(map(fmpq,candidate['Q']));weights=candidate['weights'];assert len(weights)==2;used=sorted({i for wh in weights for i,co in wh});assert len(src['row_files'])==495
 for path,digest in candidate['pinned_inputs'].items():assert hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==digest,path
 # Restore only bytes already hash-linked to the source160 proof object.
 if any(not(ROOT/src['row_files'][i]['path']).is_file()for i in used):
  cache=archive(CACHE);assert cache['source_certificate_sha256']==hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest();assert len(cache['rows'])==495
  for i in used:
   expected=src['row_files'][i];item=cache['rows'][i];assert item['path']==expected['path']and item['sha256']==expected['sha256'];raw=base64.b64decode(item['gzip_base64']);assert hashlib.sha256(raw).hexdigest()==expected['sha256'];target=ROOT/expected['path'];assert target.is_relative_to(ROOT/'work')
   if target.exists():assert target.read_bytes()==raw
   else:target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(raw)
  del cache;gc.collect()
 maxsF=max(b for i in [0,2]for m,co in src['actual_unit_normalized_original_P_L_targets'][i]for a,b,c in co);maxrF=0
 for i in used:
  rec=src['row_files'][i];raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];row=json.loads(gzip.decompress(raw))
  for m,co in row['actual_unit_normalized_phase_coefficients']:
   for a,b,c in co:maxsF=max(maxsF,b);maxrF=max(maxrF,a)
 maxsW=max(b for wh in weights for i,co in wh for a,b,c in co);maxrW=max(a for wh in weights for i,co in wh for a,b,c in co);targetS=max(b for i in [0,2]for m,co in src['actual_unit_normalized_original_P_L_targets'][i]for a,b,c in co);targetR=max(a for i in [0,2]for m,co in src['actual_unit_normalized_original_P_L_targets'][i]for a,b,c in co);sbound=max(maxsF+maxsW,len(Q)-1+targetS);rbound=max(maxrF+maxrW,targetR);stride=1
 while stride<=sbound:stride*=2
 degreebound=stride*rbound+sbound;assert degreebound<=24000;assert degreebound+1<=100000;print('INTEGER_KRONECKER_RS_INPUT','sources',len(used),'stride',stride,'bivariate_degree_bounds',[rbound,sbound],'univariate_bound',degreebound,'seconds',time.monotonic()-st,flush=True)
 products=0;maximum_bits=0;maximum_degree=0;zero=fmpz_poly([])
 def bound(poly):
  nonlocal maximum_bits,maximum_degree
  maximum_degree=max(maximum_degree,int(poly.degree()));maximum_bits=max(maximum_bits,int(poly.height_bits()));assert maximum_degree<=24000 and maximum_bits<=40000 and poly.degree()+1<=100000;return poly
 def multiply(a,b):
  nonlocal products
  products+=1;assert products<=1000000;return bound(a*b)
 def encode(co):
  pp={stride*a+b:fmpq(c)for a,b,c in co};assert len(pp)==len(co)
  return fmpq_poly([pp.get(k,0)for k in range(max(pp,default=-1)+1)])
 Wq=[{i:encode(co)for i,co in wh}for wh in weights];Dw=1
 for wh in Wq:
  for poly in wh.values():Dw=math.lcm(Dw,int(poly.denom()));assert Dw.bit_length()<=40000
 Wi=[{i:multiply(poly.numer(),fmpz_poly([Dw//int(poly.denom())]))for i,poly in wh.items()}for wh in Wq];Wq.clear();gc.collect()
 targetq=[{tuple(m):encode(co)for m,co in src['actual_unit_normalized_original_P_L_targets'][i]}for i in [0,2]];Df=1
 for th in targetq:
  for poly in th.values():Df=math.lcm(Df,int(poly.denom()))
 rhs=[{},{}]
 for count,i in enumerate(used):
  signal.alarm(120);rec=src['row_files'][i];raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];Fq={tuple(m):encode(co)for m,co in json.loads(gzip.decompress(raw))['actual_unit_normalized_phase_coefficients']};newDf=Df
  for poly in Fq.values():newDf=math.lcm(newDf,int(poly.denom()));assert newDf.bit_length()<=40000
  if newDf!=Df:
   factor=fmpz_poly([newDf//Df]);rhs=[{m:multiply(poly,factor)for m,poly in rh.items()}for rh in rhs];Df=newDf
  for m,poly in Fq.items():
   F=multiply(poly.numer(),fmpz_poly([Df//int(poly.denom())]))
   for h in range(2):
    if i in Wi[h]:rhs[h][m]=bound(rhs[h].get(m,zero)+multiply(Wi[h][i],F))
  assert time.monotonic()-st<600
  if count%16==15:print('INTEGER_KRONECKER_RS_REPLAY',count+1,'of',len(used),'products',products,'bits',maximum_bits,'seconds',time.monotonic()-st,flush=True)
 qq=fmpq_poly(Q);qint=multiply(qq.numer(),fmpz_poly([Dw]));assert qq.denom()==1
 for h in range(2):
  signal.alarm(120)
  for m,poly in targetq[h].items():
   T=multiply(poly.numer(),fmpz_poly([Df//int(poly.denom())]));assert rhs[h].get(m,zero)==multiply(qint,T),(h,m)
  assert all(m in targetq[h]or not poly for m,poly in rhs[h].items());print('EXACT_INTEGER_KRONECKER_ALL_QQ_RS_COEFFICIENTS_PASS',h,'products',products,'seconds',time.monotonic()-st,flush=True)
 out={'status':'EXACT_GENERAL_QUADRATIC_PARENT_POSITIVE_Q_PL_E_M_VIA_INJECTIVE_INTEGER_KRONECKER','Q_in_s':candidate['Q'],'positive_weights':weights,'all_two_times210_phase_and_every_r_s_coefficient_exact':True,'formal_Kronecker_encoding':'r^a*s^b -> T^(stride*a+b),stride>sdegreeofeveryinputproduct;injectiveonentireresidualsupport','stride':stride,'verified_bivariate_degree_bounds':[rbound,sbound],'verified_univariate_degree_bound':degreebound,'actual_native_max_univariate_degree':maximum_degree,'actual_native_max_coefficient_bits':maximum_bits,'native_integer_polynomial_products':products,'integer_denominator_clearing_bits':[Dw.bit_length(),Df.bit_length()],'source_certificate':SOURCE,'source_certificate_sha256':hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest(),'source_Pf_rows':{str(i):src['row_files'][i]for i in used},'candidate_sha256':hashlib.sha256((ROOT/candidate_path).read_bytes()).hexdigest(),'scope':'Originalgeneralquadratic+i parent,n!=-1,0,1,3,regularrs. All495source160necessaryPf andmainPunit implyE/MzeroawayQ(s)=0;thusoriginalThreeLnecessaryonthisopen. N1already158. ClosedQrootsnotyetcovered.','limits':'NoallclosedgeneralquadraticThreeLclaimyet;noAS4completeclaim. Finiteprofiles/packedsolveonlydiscoverweights;thisfullintegerpolynomialidentityistheevidence. Oldfmpqmpoly120sstoppreserved,notPASS.','seconds':time.monotonic()-st};assert time.monotonic()-st<600;signal.alarm(0);print('PASS_EXACT_BIVARIATE_QUADRATIC_PARENT_POSITIVE_IDENTITIES','products',products,'degree',maximum_degree,'bits',maximum_bits,'seconds',time.monotonic()-st,flush=True);return out

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--save',action='store_true');ap.add_argument('--candidate',default=CANDIDATE);ap.add_argument('--save-to',default=OUTPUT);a=ap.parse_args();out=run(a.candidate)
 if a.save:write_new_archive(ROOT/a.save_to,out)
