from pathlib import Path
import gzip,pickle,json,time,sys,os,subprocess,itertools
sys.path.insert(0,'work');sys.path.insert(0,'code')
from flint import fmpq_mpoly_ctx
from importlib import import_module
codec=import_module('2977_native_polynomial_binary');ctx=fmpq_mpoly_ctx.get(tuple(['v'+str(i)for i in range(12)]+['xi','eta']),ordering='lex');pc=fmpq_mpoly_ctx.get(('xi','eta'),ordering='lex');start=time.monotonic();mons=[]
for ix in itertools.combinations_with_replacement(range(12),3):
 m=[0]*12
 for j in ix:m[j]+=1
 mons.append(tuple(m))
mons.sort(reverse=True);where={m:i for i,m in enumerate(mons)};rows=[];vectors=[]
with gzip.open('work/2998_compressed_cubics.binary.gz','rb')as stream:
 hdr=pickle.load(stream)
 for i in range(hdr['basis_count']):
  packed,x,e,loc=pickle.load(stream);den,dim,width,exponents,nums=packed;assert dim==14 and width==1;groups={}
  for k,c in enumerate(nums):
   mon=exponents[k*14:(k+1)*14];groups.setdefault(tuple(mon[:12]),{})[tuple(mon[-2:])]=c
  vector=[str(pc.from_dict(groups[m]))if m in groups else'0'for m in mons];vectors.append('['+','.join(vector)+']');rows.append({'common_denominator':den,'xi_shift':x,'eta_shift':e,'localized_parameter_shifts':loc})
 assert pickle.load(stream)['roundtrips_exact']
source='ring R=(0,xi,eta),(zz),dp;short=0;option(redSB);module M='+','.join(vectors)+';print("CUBIC49_MODULE_INPUT_READY");module G=std(M);print("CUBIC49_MODULE_STD_COMPLETE");print(ncols(G));matrix A=M;matrix B=G;matrix U=lift(M,G);matrix E=A*U-B;int i,j;number q;for(i=1;i<=nrows(E);i++){for(j=1;j<=ncols(E);j++){if(E[i,j]!=0){ERROR("Bad module lift entry");}}}print("CUBIC49_MODULE_LIFT_COMPLETE");for(j=1;j<=ncols(B);j++){for(i=1;i<=nrows(B);i++){if(B[i,j]!=0){q=number(B[i,j]);printf("B_COEF %s %s %s %s",j,i,string(numerator(q)),string(denominator(q)));}}}for(j=1;j<=ncols(U);j++){for(i=1;i<=nrows(U);i++){if(U[i,j]!=0){q=number(U[i,j]);printf("U_COEF %s %s %s %s",j,i,string(numerator(q)),string(denominator(q)));}}}print("CUBIC49_MODULE_ALL_DONE");quit;\n';path=Path('work/3003_generic_cubic_coefficient_module.sing');path.write_text(source);Path('work/3003_generic_cubic_module_input.json').write_text(json.dumps({'monomials':[list(m)for m in mons],'rows':rows,'source_basis':'work/2998_compressed_cubics.binary.gz'},indent=2)+'\n');print('GENERIC_CUBIC_MODULE_SOURCE',path.stat().st_size,time.monotonic()-start,flush=True)
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 rr=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,text=True,capture_output=True,timeout=120);valid=rr.returncode==0 and not any(l.lstrip().startswith('?')for l in rr.stdout.splitlines());complete=valid and'CUBIC49_MODULE_ALL_DONE'in rr.stdout.splitlines();Path('work/3003_generic_cubic_coefficient_module.stdout').write_text(rr.stdout);out={'status':'EXACT_GENERIC_CUBIC49_MODULE_STD_LIFT_COMPLETE'if complete else'CAS_FAILURE_OR_INCOMPLETE','returncode':rr.returncode,'stdout_file':'work/3003_generic_cubic_coefficient_module.stdout','stderr':rr.stderr,'seconds':time.monotonic()-start};print(out,flush=True)
except subprocess.TimeoutExpired as e:out={'status':'TIMEOUT_NO_GENERIC_MODULE_BASIS','partial_stdout':str(e.stdout),'seconds':time.monotonic()-start};print(out,flush=True)
Path('work/3003_generic_cubic_coefficient_module.json').write_text(json.dumps(out,indent=2)+'\n')
