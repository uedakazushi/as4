from pathlib import Path
from fractions import Fraction
import runpy,struct,gzip,hashlib,json,subprocess,time,sys
readW=runpy.run_path('work/7714_convert_QQ_scaled_witness_to_physical_R5.py')['read_QQ_witness'];readM=runpy.run_path('work/7664_fixed_GF_matrix_codec.py')['decode_fixed_GF_matrix']
def transport(family,short_certificate,base,original_root,original_sha,endpoint,output_prefix):
 start=time.monotonic();C=json.load(open(short_certificate));assert C['status'].startswith('PASS_FULL_EXACT_QQ_');H=readW(C['short_witness']);M=readM(C['GF_input']);F=readM(base+'_GF_matrix.bin.gz');assert H['kappa']==M['kappa']==F['kappa'] and H['keys']==[c['key']for c in M['columns']]==[c['key']for c in F['columns']];assert C['GF_input_raw_sha256']==M['raw_sha256'];S=H['SF'];P=M['prime'];assert M['known_linear_factors']==F['known_linear_factors']==[[a%P,b%P]for a,b in S];assert all(c['known_unit_scale_exponents'][f]==0 for c in M['columns']for f in [3,4,5]);ns=H['sources'];targets=[];rawrecords=[]
 def record(h,delta):
  scale=Fraction(1)
  for(a,b),e in zip(S,delta):scale*=Fraction(b)**e
  coeff=[Fraction(n,h['den'])*scale for n in h['N']];den=__import__('math').lcm(*(q.denominator for q in coeff))if coeff else 1;N=[q.numerator*(den//q.denominator)for q in coeff];e=[a+b for a,b in zip(h['e'],delta)]if N else[0]*6
  return {'N':N,'den':den,'e':e}
 for t,T in enumerate(H['weights']):
  rawrow=[];qqrow=[]
  for j,h in enumerate(T['weights']):
   delta=[a-b for a,b in zip(M['columns'][j]['known_unit_scale_exponents'],M['columns'][ns+t]['known_unit_scale_exponents'])];rawrow.append(record(h,delta));d=[a+b-c for a,b,c in zip(delta,F['columns'][ns+t]['known_unit_scale_exponents'],F['columns'][j]['known_unit_scale_exponents'])];qqrow.append(record(h,d))
  rawrecords.append(rawrow);targets.append(qqrow)
 for row in rawrecords:
  for weight in row:
   for f in range(6):
    if f in [0,1 if endpoint==2 else 2] or not weight['e'][f]:continue
    for allowed in [0,1 if endpoint==2 else 2]:
     if S[f][0]*S[allowed][1]==S[allowed][0]*S[f][1]:weight['e'][allowed]+=weight['e'][f];weight['e'][f]=0;break
  assert all(all(e==0 for f,e in enumerate(w['e'])if f not in [0,1 if endpoint==2 else 2])for w in row)
 def emit(path,version,parent,records):
  raw=bytearray(struct.pack('<IIqIII',0x41533455,version,H['kappa'],F['rows'],ns,H['targets']))
  def string(s):s=str(s).encode();raw.extend(struct.pack('<I',len(s)));raw.extend(s)
  string(parent)
  if version==11:
   for w in F['word_rows']:raw.extend(struct.pack('<Q',w))
  for key in H['keys']:raw.extend(struct.pack('<I',key))
  for f in S:raw.extend(struct.pack('<qq',*f))
  for t,row in enumerate(records):
   raw.extend(struct.pack('<I',H['keys'][ns+t]))
   for w in row:
    raw.extend(struct.pack('<6q',*w['e']));string(w['den']);raw.extend(struct.pack('<I',len(w['N'])))
    for n in w['N']:string(n)
  Path(path).write_bytes(gzip.compress(raw,mtime=0));return hashlib.sha256(raw).hexdigest()
 Q=json.load(open(base+'_QQ_report.json'));QQ=output_prefix+'_full_QQ_witness.bin.gz';rawW=output_prefix+'_full_original_W11_witness.bin.gz';qsha=emit(QQ,7,Q['output_raw_sha256'],targets);rsha=emit(rawW,11,original_sha,rawrecords)
 with open('work/'+Path(output_prefix).name+'_QQ_check.txt','w')as f:subprocess.run(['work/7759_verify_QQ_identities',base+'_QQ_matrix.bin.gz',QQ,output_prefix+'_QQcheck',Q['output_raw_sha256'],qsha],stdout=f,stderr=subprocess.STDOUT,check=True)
 V=json.load(open(output_prefix+'_QQcheck_report.json'));assert V['QQ_polynomial_identities']==F['rows']*3
 with open('work/'+Path(output_prefix).name+'_integer_check.txt','w')as f:subprocess.run(['work/7776_signed_integer_constant_factor_verifier',original_root,rawW,output_prefix+'_ZZcheck',rsha,str(endpoint),str(H['kappa'])],stdout=f,stderr=subprocess.STDOUT,check=True)
 Z=json.load(open(output_prefix+'_ZZcheck_report.json'));assert Z['integer_polynomial_identities']==F['rows']*3 and Z['actual_target_numerator_plusone_rejections']==3 and Z['original_root_raw_sha256']==original_sha;Z.update(independent_QQ_full_coordinate_proof=V,signed_kappa=H['kappa'],source_membership_ring='QQ[tau,tau^-1,(tau-'+str(endpoint)+')^-1]',family=family,raw_W11_witness=rawW,raw_W11_witness_sha256=rsha,full_QQ_witness=QQ,full_QQ_witness_raw_sha256=qsha,candidate_row_equivalence_not_assumed=True,all_original_full_word_rows_checked=F['rows'],original_L_or_B_interpretation='Explicit original construction binding and AS inference are separate from these integer identities.',seconds_including_transport=time.monotonic()-start)
 Path('work/'+Path(output_prefix).name+'_full_source_identity_certificate.json').write_text(json.dumps(Z,indent=2)+'\n');print('FULL_ORIGINAL_KMINUS5_QQ_AND_ZZ_IDENTITIES_PASS',family,Z['integer_polynomial_identities'],Z['seconds_including_transport'],flush=True);return Z
if __name__=='__main__':
 family=sys.argv[1]
 if family=='L':transport('L','work/7777_kminus5_PL_short_QQ_slice_identity_certificate.json','/tmp/as4-research/7775_kminus5_original_PL','work/6319_three_L_residual_source.bin','c9c9873e392edc0e4b7f754383d4db4bf966fa13582ad702514aefb2e660db53',2,'/tmp/as4-research/7779_kminus5_L')
 elif family=='B':
  B=json.load(open('work/7776_kminus5_B_binding.json'));transport('B','work/7780_kminus5_B_short_QQ_slice_identity_certificate.json','/tmp/as4-research/7778_kminus5_original_B',B['source_root_path'],B['source_root_raw_sha256'],4,'/tmp/as4-research/7781_kminus5_B')
 else:raise AssertionError(family)
