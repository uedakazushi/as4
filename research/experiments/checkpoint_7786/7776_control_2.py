from pathlib import Path
import sympy as S,struct,json,gzip,hashlib,subprocess
k,t=S.symbols('k tau');D=t*(t-2);keys=[1,2,3,8000,8001,8002];C=[{16:7*D,256:7*(k+5)*D},{16:3*t*D,256:3*(t-1)*D},{16:2*(k+5)*D,256:2*t*(t-1)*D},{16:k+6},{256:t-1},{256:t-1}];raw=bytearray(struct.pack('<IIII',0x4153344B,0,3,3))
for key,col in zip(keys,C):
 raw+=struct.pack('<II',key,len(col))
 for word,F in col.items():
  terms=S.Poly(F,k,t,domain='ZZ').terms();raw+=struct.pack('<QI',word,len(terms))
  for(a,b),n in terms:
   text=str(n).encode();raw+=struct.pack('<II',a|(b<<8),len(text))+text
sha=hashlib.sha256(raw).hexdigest();prefix='/tmp/as4-research/7776_signed_tau2_control';matrix=prefix+'_AS4K.bin';Path(matrix).write_bytes(raw);wr=bytearray(struct.pack('<IIqIII',0x41533455,11,-5,2,3,3))
def string(x):b=str(x).encode();wr.extend(struct.pack('<I',len(b)));wr.extend(b)
string(sha);wr+=struct.pack('<QQ',16,256)
for key in keys:wr+=struct.pack('<I',key)
for f in[(0,1),(-2,1),(-4,1),(16,5),(0,1),(-36,-24)]:wr+=struct.pack('<qq',*f)
weights=[[([1],7),([],1),([],1)],[([0,-1],7),([1],3),([],1)],[([0,-1],7),([1],3),([],1)]];checks=0
for ti,row in enumerate(weights):
 wr+=struct.pack('<I',keys[3+ti]);values=[]
 for N,den in row:
  e=[-1, -1, 0, 0, 0, 0]if N else[0]*6;wr+=struct.pack('<6q',*e);string(den);wr+=struct.pack('<I',len(N))
  for n in N:string(n)
  values.append(sum(S.Rational(n,den)*t**i for i,n in enumerate(N))/D)
 for word in[16,256]:
  residual=sum(values[j]*S.sympify(C[j].get(word,0)).subs(k,-5)for j in range(3))-S.sympify(C[3+ti].get(word,0)).subs(k,-5);assert S.cancel(residual)==0;checks+=1
witness=prefix+'_witness.bin.gz';Path(witness).write_bytes(gzip.compress(wr,mtime=0));wsha=hashlib.sha256(wr).hexdigest();exe='work/7776_signed_integer_constant_factor_verifier';args=[exe,matrix,witness,prefix,wsha,str(2),"-5"];q=subprocess.run(args,capture_output=True,text=True);Path('work/7776_tau2_control_native.txt').write_text(q.stdout+q.stderr);assert q.returncode==0,q.stderr;R=json.load(open(prefix+'_report.json'));assert R['integer_polynomial_identities']==6 and R['actual_target_numerator_plusone_rejections']==3 and max(R['QQ_constant_denominator_LCM_bits'])>1;negative=[]
a=args.copy();a[4]='0'*64;a[3]=prefix+'_wrongSHA';q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append('wrong_witness_RAW_SHA')
for n in[1,8]:
 bad=prefix+'_trailer'+str(n)+'.gz';Path(bad).write_bytes(Path(witness).read_bytes()[:-n]);a=args.copy();a[2]=bad;a[3]=prefix+'_trailer'+str(n);q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append('missing_witness_trailer'+str(n))
bad=prefix+'_truncated_AS4K.bin';Path(bad).write_bytes(raw[:-1]);a=args.copy();a[1]=bad;a[3]=prefix+'_truncated_AS4K';q=subprocess.run(a,capture_output=True,text=True);assert q.returncode;negative.append('truncated_original_source_input')
# The first nonzero source coefficient 1/7 is changed to2/7, with its new RAW hash.
b=bytearray(wr);at=28;n=struct.unpack('<I',b[at:at+4])[0];at+=4+n+16+24+96+4+48;n=struct.unpack('<I',b[at:at+4])[0];at+=4+n;assert struct.unpack('<I',b[at:at+4])[0]==1;at+=4;n=struct.unpack('<I',b[at:at+4])[0];at+=4;assert n==1 and b[at:at+1]==b'1';b[at:at+1]=b'2';bad=prefix+'_changed_weight.gz';Path(bad).write_bytes(gzip.compress(b,mtime=0));a=args.copy();a[2]=bad;a[3]=prefix+'_changed_weight';a[4]=hashlib.sha256(b).hexdigest();q=subprocess.run(a,capture_output=True,text=True);assert q.returncode and 'INTEGER_RESIDUAL' in q.stderr;negative.append('actual_weight_modified_correct_new_RAW_hash')
R.update(status='PASS_TAU_TAU4_INTEGER_WITNESS_INDEPENDENT_SYMPY_AND_RATIONAL_DENOMINATOR_CONTROLS',independent_Sympy_identities=checks,exercises_tau_and_tau4_poles=True,exercises_QQ_denominators7and3=True,kappa_dependent_source_and_target=True,negative_controls=negative);Path('work/7776_tau2_signed_integer_control_certificate.json').write_text(json.dumps(R,indent=2)+'\n');print(R['status'],flush=True)
