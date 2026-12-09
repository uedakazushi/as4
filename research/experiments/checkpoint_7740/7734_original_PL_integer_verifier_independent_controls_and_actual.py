from pathlib import Path
from fractions import Fraction
import json,gzip,hashlib,struct,subprocess,runpy,sympy as S,math
read=runpy.run_path('work/7714_convert_QQ_scaled_witness_to_physical_R5.py')['read_QQ_witness'];W=read('/tmp/as4-research/7712_QQ_short_solve_control_dixon_witness.bin.gz');k,t=S.symbols('k tau');keys=[1,2,3,6000,6001,6002];cols=[{16:S.Integer(7),256:7*(k-5)},{16:3*t,256:3*(t-1)},{16:2*(k-5),256:2*t*(t-1)},{16:k-4},{256:t-1},{256:t-1}];raw=bytearray(struct.pack('<IIII',0x4153344B,0,3,3))
for key,C in zip(keys,cols):
 raw+=struct.pack('<II',key,len(C))
 for word,F in C.items():
  terms=S.Poly(F,k,t,domain='ZZ').terms();raw+=struct.pack('<QI',word,len(terms))
  for(a,b),n in terms:
   text=str(n).encode();raw+=struct.pack('<II',a|(b<<8),len(text))+text
prefix='/tmp/as4-research/7734_original_PL_integer_control';parent=prefix+'_AS4K.bin';Path(parent).write_bytes(raw);sha=hashlib.sha256(raw).hexdigest();wr=bytearray(struct.pack('<IIqIII',0x41533455,11,5,2,3,3))
def string(out,x):b=str(x).encode();out.extend(struct.pack('<I',len(b)));out.extend(b)
string(wr,sha);wr+=struct.pack('<QQ',16,256)
for key in keys:wr+=struct.pack('<I',key)
for f in W['SF']:wr+=struct.pack('<qq',*f)
checks=0
for ti,T in enumerate(W['weights']):
 wr+=struct.pack('<I',keys[3+ti]);g=[]
 for j,h in enumerate(T['weights']):
  den=h['den']*[7,3,2][j];N=h['N'];gg=math.gcd(den,*N)if N else den;den//=gg;N=[n//gg for n in N];e=h['e'];assert all(x==0 for x in e[2:]);wr+=struct.pack('<6q',*e);string(wr,den);wr+=struct.pack('<I',len(N))
  for n in N:string(wr,n)
  value=sum(S.Rational(n,den)*t**i for i,n in enumerate(N))*t**e[0]*(t-2)**e[1];g.append(value)
 for word in[16,256]:
  value=sum(g[j]*S.sympify(cols[j].get(word,0)).subs(k,5)for j in range(3))-S.sympify(cols[3+ti].get(word,0)).subs(k,5);assert S.cancel(value)==0;checks+=1
witness=prefix+'_witness.bin.gz';Path(witness).write_bytes(gzip.compress(wr,mtime=0));wsha=hashlib.sha256(wr).hexdigest();exe='work/7733_original_PL_fixed5_integer_source_witness_verifier';args=[exe,parent,witness,prefix,wsha];q=subprocess.run(args,capture_output=True,text=True);Path('work/7734_control_native.txt').write_text(q.stdout+q.stderr);assert q.returncode==0,q.stderr;R=json.load(open(prefix+'_report.json'));assert R['integer_polynomial_identities']==6 and R['actual_target_numerator_plusone_rejections']==3 and max(R['QQ_constant_denominator_LCM_bits'])>1;negative=[]
a=args.copy();a[4]='0'*64;a[3]=prefix+'_wrongWsha';q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append('wrong_witness_RAW_SHA')
for n in[1,8]:
 bad=prefix+'_witness_minus'+str(n)+'.gz';Path(bad).write_bytes(Path(witness).read_bytes()[:-n]);a=args.copy();a[2]=bad;a[3]=prefix+'_witness_minus'+str(n);q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append('witness_gzip_trailer_minus'+str(n))
bad=prefix+'_truncated_parent.bin';Path(bad).write_bytes(raw[:-1]);a=args.copy();a[1]=bad;a[3]=prefix+'_truncated_parent';q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append('truncated_original_AS4K')
# Change a genuine nonzero weight numerator while passing its new correct RAW hash.
b=bytearray(wr);at=28;length=struct.unpack('<I',b[at:at+4])[0];at+=4+length+16+24+96;changed=False
for ti in range(3):
 at+=4
 for j in range(3):
  at+=48;length=struct.unpack('<I',b[at:at+4])[0];at+=4+length;n=struct.unpack('<I',b[at:at+4])[0];at+=4
  for c in range(n):
   length=struct.unpack('<I',b[at:at+4])[0];at+=4
   if not changed and int(b[at:at+length])!=0:b[at+length-1:at+length]=b'1'if b[at+length-1:at+length]!=b'1'else b'2';changed=True
   at+=length
assert changed;bad=prefix+'_actual_changed_weight.gz';Path(bad).write_bytes(gzip.compress(b,mtime=0));a=args.copy();a[2]=bad;a[3]=prefix+'_actual_changed_weight';a[4]=hashlib.sha256(b).hexdigest();q=subprocess.run(a,capture_output=True,text=True);assert q.returncode and 'INTEGER_RESIDUAL' in q.stderr;negative.append('actual_weight_coefficient_changed_correct_new_hash')
b=bytearray(wr);b[8:16]=struct.pack('<q',7);bad=prefix+'_wrong_fixed_kappa.gz';Path(bad).write_bytes(gzip.compress(b,mtime=0));a=args.copy();a[2]=bad;a[3]=prefix+'_wrong_fixed_kappa';a[4]=hashlib.sha256(b).hexdigest();q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append('wrong_fixed_kappa_context')
R.update(status='PASS_ORIGINAL_AS4K_FIXED5_INTEGER_WITNESS_INDEPENDENT_SYMPY_RATIONAL_CLEARING_AND_NEGATIVES',independent_exact_Sympy_identities=checks,QQ_denominators_7_3_2_exercised=True,kappa_dependent_original_source_and_target=True,negative_controls=negative);Path('work/7734_original_PL_integer_control_certificate.json').write_text(json.dumps(R,indent=2)+'\n');print(R['status'],flush=True)
T=json.load(open('work/7731_original_PL_root_witness_transport.json'));root=json.load(open('work/6702_fresh_global_original_L_residual_binding.json'));prefix='/tmp/as4-research/7734_actual_original_PL_root_integer'
with open('work/7734_actual_original_PL_integer_check.txt','w')as log:subprocess.run([exe,'work/6319_three_L_residual_source.bin','/tmp/as4-research/7731_original_PL_full516_R5_witness.bin.gz',prefix,T['physical_witness_raw_sha256']],stdout=log,stderr=subprocess.STDOUT,check=True)
R=json.load(open(prefix+'_report.json'));assert R['integer_polynomial_identities']==1548 and R['actual_target_numerator_plusone_rejections']==3 and R['original_root_raw_sha256']==root['PL_residual_binary_sha256']and R['original_root_raw_bytes']==root['PL_residual_bytes'];R.update(independent_controls='work/7734_original_PL_integer_control_certificate.json',previous_independent_QQ_identity_check='work/7731_original_PL_full516_QQ_source_membership_certificate.json',frozen_original_source_binding='work/6702_fresh_global_original_L_residual_binding.json');Path('work/7734_actual_original_PL_integer_source_membership_certificate.json').write_text(json.dumps(R,indent=2)+'\n');print(R['status'],R['integer_polynomial_identities'],R['seconds'],flush=True)
