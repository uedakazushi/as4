"""Two protected shears isolate a unimodular pair in a known source relation."""
from pathlib import Path
import json,struct,gzip,hashlib,os,subprocess,time
exec(Path('work/7876_unit_row_projection_independent_controls.py').read_text().split('alpha=')[0])
start=time.monotonic();a=2*k+3;b=5*k+7;c=k+t+2;u=S.Integer(5);v=S.Integer(-2);assert S.expand(u*a+v*b)==1
V={16:k+t+1,64:k*k+t+5};W={16:t+5,64:k*t+3};Z={16:k*t+7,64:k*k+t+11};norm={10:{w:S.expand(b*V[w]+c*W[w])for w in V},20:{w:S.expand(-a*V[w]+c*Z[w])for w in V},30:{w:S.expand(-a*W[w]-b*Z[w])for w in V},6000:{16:k+t,64:k*t+7}}
units={10:2*k/t,20:-3*(k+1)/(t-2),30:5*(2*k+1),6000:S.Integer(1)};exps={10:[-1,1]+[0]*19,20:[0,0,1,0,0,0,-1]+[0]*14,30:[0]*18+[-1,0,0],6000:[0]*21};qinv={10:S.Rational(1,2),20:S.Rational(-1,3),30:S.Rational(1,5),6000:S.Integer(1)}
raw=struct.pack('<IIII',0x41533456,21,3,1)
for key,col in norm.items():
 raw+=struct.pack('<II',key,len(col))
 for w,N in sorted(col.items()):raw+=item(w,N,qinv[key],exps[key])
root='work/8377_kernel_pair_control_input.bin.gz';ih=save(root,raw);current=root;sha=ih;actual={key:{w:S.cancel(N/units[key])for w,N in col.items()}for key,col in norm.items()};negatives=[];steps=[]
# E subtracts the supplied coefficients.
first=(v/u)*units[10]/units[20];secondC=-u*units[20]/units[10]*b;secondR=-u*units[30]/units[10]*c
literal=[(20,{10:(S.Rational(4,15),[1,-1,-0,0,0,0,-1]+[0]*14,t-2)}),(10,{20:(S.Rational(15,2),[-1,1,-1,0,0,0,1]+[0]*14,b),30:(-S.Rational(25,2),[-1,1]+[0]*16+[1,0,0],c)})]
assert S.cancel(literal[0][1][10][0]*literal[0][1][10][2]*S.prod(f**e for f,e in zip(SF,literal[0][1][10][1]))-first)==0
assert S.cancel(literal[1][1][20][0]*literal[1][1][20][2]*S.prod(f**e for f,e in zip(SF,literal[1][1][20][1]))-secondC)==0
assert S.cancel(literal[1][1][30][0]*literal[1][1][30][2]*S.prod(f**e for f,e in zip(SF,literal[1][1][30][1]))-secondR)==0
parentfd=None
for i,(dest,weights)in enumerate(literal):
 prefix='work/8377_kernel_pair_step'+str(i);ops=struct.pack('<III',0x41533445,28,21)+txt(sha)+struct.pack('<III',1,dest,len(weights))
 for donor,(q,e,N)in weights.items():ops+=struct.pack('<I',donor)+item(0,N,q,e)
 ops+=struct.pack('<I',2**32-1)+txt('protected_source_donors_only');opfile=prefix+'_ops.bin.gz';oh=save(opfile,ops)
 def run(args,fds=(),okay=True):
  r=subprocess.run(args,pass_fds=fds,capture_output=True,text=True,timeout=60);assert(r.returncode==0)==okay,(args,r.stdout,r.stderr);return r
 fd=os.memfd_create('as4_unimodular_kernel_control',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);fds=[fd]+([]if parentfd is None else[parentfd]);run(['work/8014_raw_source_E',current,opfile,prefix,sha,oh,f'/proc/self/fd/{fd}'],fds);P=json.load(open(prefix+'_report.json'));out=os.pread(fd,os.fstat(fd).st_size,0);assert hashlib.sha256(out).hexdigest()==P['output_raw_sha256']
 run(['work/7978_source_E',current,opfile,f'/proc/self/fd/{fd}',prefix+'_V',sha,oh,P['output_raw_sha256'],'verify'],fds)
 os.close(fd);fd=os.memfd_create('as4_kernel_control_fresh_W',os.MFD_CLOEXEC|os.MFD_ALLOW_SEALING);fds=[fd]+([]if parentfd is None else[parentfd]);run(['work/7989_materialize_E_raw',current,opfile,f'/proc/self/fd/{fd}',sha,oh,P['output_raw_sha256'],prefix+'_W.json'],fds);assert os.pread(fd,len(out),0)==out
 oracle=prefix+'_oracle.gz';save(oracle,out);O,_,_=decode(oracle)
 for w in V:actual[dest][w]=S.cancel(actual[dest].get(w,0)-sum(q*N*S.prod(f**e for f,e in zip(SF,ex))*actual[d].get(w,0)for d,(q,ex,N)in weights.items()))
 for key,col in actual.items():
  for w in V:assert S.cancel(O[key].get(w,0)-col.get(w,0))==0
 run(['work/7978_source_E',current,opfile,f'/proc/self/fd/{fd}',prefix+'_bad_hash','0'*64,oh,P['output_raw_sha256'],'verify'],fds,False);negatives.append('step'+str(i)+'_wrong_parent_SHA')
 if parentfd is not None:os.close(parentfd)
 parentfd=fd;current=f'/proc/self/fd/{fd}';sha=P['output_raw_sha256'];steps.append(dict(actual_all_sources_and_target_Sympy_checked=True,actual_child_closed_before_fresh_W=True,output_raw_sha256=sha,source_AXPY_summands=len(weights)))
assert not O[10] and O[20] and O[30] and O[6000]
os.close(parentfd)
assert S.expand(u*a+v*(b+1))!=1;negatives.append('altered_Bezout_identity_rejected')
Path('work/8377_unimodular_kernel_zero_certificate.json').write_text(json.dumps(dict(status='PASS_TWO_PROTECTED_SHEARS_UNIMODULAR_KERNEL_ZERO_SOURCE_FULL_NATIVE_P_V_ACTUAL_DELETE_FRESH_W_AND_INDEPENDENT_SYMPY',steps=steps,negative_controls=negatives,source_relation='U_B a B + U_C b C + rest=0; u*a+v*b=1 with u a nonzero rational',first_shear='Cprime=C-(v/u)*(U_B/U_C)*B',second_shear='Bprime=B+(u*U_C/U_B)*b*Cprime+(u/U_B)*rest=0',unknown_polynomial_inverse_used=False,actual_research_matrix_operation_applied=False,seconds=time.monotonic()-start),indent=2)+'\n');print('UNIMODULAR_KERNEL_ZERO_CONTROLS_PASS',len(steps),len(negatives),flush=True)
