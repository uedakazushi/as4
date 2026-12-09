"""Hybrid modular profile / bounded large-integer candidate reconstruction.

A single exact integer-s solve supplies packed coefficient values. One
finite-field rational profile resolves carries. Only a full native
QQ[r,s] polynomial replay proves the resulting positive identities.
Matrix2mcells,explicit40000bit/100kterms/1mproducts,120s stages/600s/2GiB.
"""
import argparse,gc,gzip,hashlib,json,math,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpz
from first_I_diagonal_quadratic_parent_rs_s_interpolation_matrix import build
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive

PROFILE='work/quadratic_parent_rs_modular_rational_s_prime1000000007_points512.json.gz'
SOURCE='work/quadratic_parent_rs_unit_congruence_full495_first_complete.json'
OUTPUT='research_inputs/first_I_diagonal_general_quadratic_parent_rs_positive_E_M_hybrid_weights.json.gz'

def run(prefix_seconds=140):
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));prof=archive(PROFILE)
 for extra_prime in [1000000009,1000000021,1000000033]:
  extra_path=ROOT/f'work/quadratic_parent_rs_modular_rational_s_prime{extra_prime}_points272.json.gz'
  if extra_path.exists():
   other=archive(str(extra_path.relative_to(ROOT)));assert other['variables']==prof['variables']and other['pinned_inputs']==prof['pinned_inputs']and other['common_denominator_degree']==prof['common_denominator_degree']and other['numerator_degree']==prof['numerator_degree'];p0,p1=prof['p'],other['p'];inv0=pow(p0,-1,p1)
   crt=lambda a,b:a+p0*((b-a)%p1*inv0%p1)
   prof['actual_common_q_coefficients_mod_p']=[crt(a,b)for a,b in zip(prof['actual_common_q_coefficients_mod_p'],other['actual_common_q_coefficients_mod_p'])]
   prof['actual_numerator_coefficient_rows_mod_p']=[[crt(a,b)for a,b in zip(aa,bb)]for aa,bb in zip(prof['actual_numerator_coefficient_rows_mod_p'],other['actual_numerator_coefficient_rows_mod_p'])];prof['p']=p0*p1;print('PACKED_RS_TWO_MODULAR_PROFILES',p0,p1,flush=True)
 p=prof['p'];Dq=prof['common_denominator_degree'];Dn=prof['numerator_degree'];bits=min(300,36000//(max(Dq,Dn)+1));assert 80<=bits<=300;data=build();assert data['variables']==prof['variables']and data['pinned_inputs']==prof['pinned_inputs'];N=data['N'];assert N*N<=2000000
 B=int(sp.nextprime(1<<bits));qmod=prof['actual_common_q_coefficients_mod_p'];q_at=lambda x:sum(c*pow(x,k,p)for k,c in enumerate(qmod))%p
 while math.gcd(q_at(B),p)!=1:B=int(sp.nextprime(B+1))
 evalpath=ROOT/f'work/quadratic_parent_rs_packed_s_{bits}bit_exact_values.json.gz'
 if evalpath.exists():
  exact=archive(str(evalpath.relative_to(ROOT)));assert exact['s']==str(B)and exact['pinned_inputs']==data['pinned_inputs'];Xvals=exact['weights'];den=int(fmpz(exact['common_value_denominator']));prefix_seconds=max(prefix_seconds,exact['seconds_including_prefix'])
 else:
  signal.alarm(120);values=[q(B)for q in data['polys']];maxbits=0
  for c in values:maxbits=max(maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())
  assert maxbits<=40000
  A=fmpq_mat([[values[j]for j in row]for row in data['matrixids']]);T=fmpq_mat([[values[j]for j in row]for row in data['targetids']]);print('PACKED_RS_EXACT_QQ_INPUT',N,'s_bits',bits,'input_bits',maxbits,'seconds',time.monotonic()-st,flush=True);signal.alarm(120);X=A.solve(T,algorithm='dixon');Xvals=[];den=1
  for j in range(N):
   row=[]
   for h in range(2):
    c=X[j,h];maxbits=max(maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert maxbits<=40000;den=math.lcm(den,int(c.denominator));assert den.bit_length()<=40000;row.append(str(c))
   Xvals.append(row)
  exact={'status':'EXACT_SELECTED_QQ_SYSTEM_AT_ONE_PACKED_INTEGER_ONLY','s':str(B),'s_bits':bits,'maximum_bits':maxbits,'weights':Xvals,'common_value_denominator':str(fmpz(den)),'pinned_inputs':data['pinned_inputs'],'seconds_including_prefix':prefix_seconds+time.monotonic()-st};write_new_archive(evalpath,exact);print('PACKED_RS_EXACT_QQ_SOLVED','maxbits',maxbits,'common_den_bits',den.bit_length(),'seconds',time.monotonic()-st,flush=True);del A,T,X,values;gc.collect()
 signal.alarm(120);modulus=B*p;invB=pow(B%p,-1,p);value_scale=den%p*pow(q_at(B),-1,p)%p;assert value_scale
 # Recover and divide out the rational leading scalar. The modular profile
 # fixes its residue; continued fractions only discover the candidate.
 cn,cd=den,B**Dq;pn0,pn1,qn0,qn1=0,1,1,0;leading=None
 for step in range(256):
  if not cd:break
  aa,rr0=divmod(cn,cd);cn,cd=cd,rr0;pn0,pn1=pn1,aa*pn1+pn0;qn0,qn1=qn1,aa*qn1+qn0
  if qn1 and qn1%p and pn1%p*pow(qn1%p,-1,p)%p==value_scale:
   leading=fmpq(pn1,qn1);break
 assert leading,'packedleadingnormalizationnotreconstructed'
 normalized_value=fmpq(den)/leading
 print('PACKED_RS_LEADING_NORMALIZATION','step',step,'numeratorbits',abs(int(leading.numerator)).bit_length(),'denominatorbits',int(leading.denominator).bit_length(),flush=True)
 def combine(a,c):return a+B*((c-a)%p*invB%p)
 def rr(a,nb,db):
  if not a:return fmpq(0)
  r0,r1=modulus,a;t0,t1=0,1;limit=1<<nb
  while abs(r1)>limit:
   q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
  if t1<0:r1,t1=-r1,-t1
  if not t1 or t1>(1<<db)or math.gcd(r1,t1)!=1 or (r1-a*t1)%modulus:return None
  return fmpq(r1,t1)
 qcoeff=None
 for db in range(0,modulus.bit_length()-16,16):
  nb=modulus.bit_length()-db-3
  if nb<=0:continue
  value=normalized_value;candidate=[]
  for k in range(Dq+1):
   a=int(value.numerator)%B*pow(int(value.denominator)%B,-1,B)%B;res=combine(a,qmod[k]%p);c=rr(res,nb,db)
   if c is None:break
   candidate.append(c);value=(value-c)/B
  if len(candidate)==Dq+1 and not value:qcoeff=candidate;print('PACKED_RS_Q_RECONSTRUCTED','num_bits_bound',nb,'den_bits_bound',db,flush=True);break
 assert qcoeff is not None,'normalizedpackedqnotreconstructedwithinexistingbitbounds';assert qcoeff[-1]==1
 clear=math.lcm(*(int(c.denominator)for c in qcoeff));Q=[int((c*clear).numerator)for c in qcoeff];assert all((c*clear).denominator==1 for c in qcoeff);assert abs(int((normalized_value*clear).numerator)).bit_length()<=40000;assert Q[-1]
 (ROOT/'work/quadratic_parent_rs_packed_decoded_Q_candidate.json').write_text(json.dumps({'status':'RECONSTRUCTED_Q_CANDIDATE_ONLY','Q':list(map(str,Q)),'clear':str(fmpz(clear)),'leading':str(leading),'profile':PROFILE},indent=2)+'\n')
 # Once the common constant denominator is cleared, balanced CRT digits
 # recover every integer coefficient without an additional large solve.
 modrows=prof['actual_numerator_coefficient_rows_mod_p'];scale_num=clear%p;weights=[{},{}];maxcoefficientbits=0
 for j,(i,rshift,unused)in enumerate(data['variables']):
  for h in range(2):
   value0=fmpq(Xvals[j][h])*normalized_value*clear;co=None
   for num_db in [0,16,32,48,64,80,96,112,128,144,160,192,224,256]:
    num_nb=modulus.bit_length()-num_db-3
    if num_nb<=0:continue
    value=value0;coefficients=[]
    for k in range(Dn+1):
     aa=int(value.numerator)%B*pow(int(value.denominator)%B,-1,B)%B;cc=rr(combine(aa,scale_num*modrows[k][2*j+h]%p),num_nb,num_db)
     if cc is None:break
     coefficients.append(cc);value=(value-cc)/B
    if len(coefficients)==Dn+1 and not value:
     co={(rshift,k):c for k,c in enumerate(coefficients)if c};break
   assert co is not None,('normalizedpackednumeratornotdecoded',j,h)
   for c in co.values():maxcoefficientbits=max(maxcoefficientbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert maxcoefficientbits<=40000

   if co:
    target=weights[h].setdefault(i,{})
    for mon,c in co.items():target[mon]=target.get(mon,0)+c
  if j%128==127:print('PACKED_RS_NUMERATORS',j+1,'of',N,'seconds',time.monotonic()-st,flush=True)
 candidate_path=ROOT/'work/quadratic_parent_rs_packed_polynomial_weight_candidate.json.gz'
 candidate={'status':'PACKED_POLYNOMIAL_WEIGHTS_CANDIDATE_REQUIRING_FULL_NATIVE_REPLAY','Q':list(map(str,Q)),'weights':[[[i,[[a,b,str(c)]for(a,b),c in sorted(co.items())if c]]for i,co in sorted(wh.items())]for wh in weights],'pinned_inputs':data['pinned_inputs'],'prefix_seconds':prefix_seconds,'seconds':time.monotonic()-st}
 if not candidate_path.exists():write_new_archive(candidate_path,candidate)
 assert prefix_seconds+time.monotonic()-st<600;ctx=fmpq_mpoly_ctx.get(('r','s'));zero=ctx.constant(0);src=json.load(open(ROOT/SOURCE));rows={};used=sorted(set(weights[0])|set(weights[1]));signal.alarm(120)
 for i in used:
  rec=src['row_files'][i];raw=(ROOT/rec['path']).read_bytes();assert hashlib.sha256(raw).hexdigest()==rec['sha256'];rows[i]={tuple(m):ctx.from_dict({(a,b):fmpq(c)for a,b,c in co})for m,co in json.loads(gzip.decompress(raw))['actual_unit_normalized_phase_coefficients']}
 target=[{tuple(m):ctx.from_dict({(a,b):fmpq(c)for a,b,c in co})for m,co in src['actual_unit_normalized_original_P_L_targets'][i]}for i in [0,2]];q=ctx.from_dict({(0,k):fmpq(c)for k,c in enumerate(Q)if c});products=0;maxdegrees=[0,0];maxbits=maxcoefficientbits
 def bound(poly):
  nonlocal maxbits
  dd=poly.to_dict();assert len(dd)<=100000
  for j,d in enumerate(poly.degrees()):maxdegrees[j]=max(maxdegrees[j],int(d));assert d<=24000
  for c in dd.values():maxbits=max(maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())
  assert maxbits<=40000;return poly
 for h in range(2):
  signal.alarm(120);replay={}
  for i,co in weights[h].items():
   W=ctx.from_dict({mon:fmpq(c)for mon,c in co.items()if c})
   for m,F in rows[i].items():products+=1;assert products<=1000000;replay[m]=bound(replay.get(m,zero)+bound(W*F))
  assert all(replay.get(m,zero)==q*F for m,F in target[h].items());assert all(m in target[h]or not value for m,value in replay.items());print('PACKED_RS_FULL_QQ_RS_COEFFICIENT_REPLAY_PASS',h,'products',products,'degrees',maxdegrees,'bits',maxbits,'seconds',time.monotonic()-st,flush=True);assert prefix_seconds+time.monotonic()-st<600
 out={'status':'EXACT_GENERAL_QUADRATIC_PARENT_POSITIVE_COMMON_Q_PL_E_M_IDENTITIES','Q_in_s':list(map(str,Q)),'positive_weights':[[[i,[[a,b,str(c)]for(a,b),c in sorted(co.items())if c]]for i,co in sorted(wh.items())]for wh in weights],'variables':data['variables'],'all_two_times210_phase_and_all_r_s_coefficients_exact':True,'native_polynomial_products':products,'native_max_parameter_degrees':maxdegrees,'native_max_coefficient_bits':maxbits,'source_necessary_Pf_rows':{str(i):src['row_files'][i]for i in used},'source_scope':'NormalizedoriginalnecessaryPfworkingn!=-1,0,1,3;prior158n1glued. PunitandQ(s)unitimplyoriginalThreeLnecessary. Z6unitnotneededforopenQidentity. ClosedQrootsstillneedcoverage.','discovery':'Finite-fieldrationalprofileandoneboundedexactpackedintegerQQsolveonlydiscovercandidates;FULLnativeQQ[r,s]coefficientreplayaboveistheevidence.','pinned_inputs':data['pinned_inputs'],'prefix_discovery_seconds_charged':prefix_seconds,'seconds':time.monotonic()-st};write_new_archive(ROOT/OUTPUT,out);signal.alarm(0);print('SAVED_EXACT_POSITIVE_QUADRATIC_PARENT_IDENTITIES',OUTPUT,flush=True);return out

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--prefix-seconds',type=float,default=140);a=ap.parse_args();run(a.prefix_seconds)
