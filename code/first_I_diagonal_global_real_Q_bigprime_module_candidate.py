"""New 59bit prime via Singular Z/p coefficient RING, candidate only.
No primefieldsize hack: arithmetic is n_Zn overexplicitprime; native
full coefficient replay is mandatory. Max6primes/600swhole/120sstage/
2GiB/2mcells/100kterms/40000bit. Does not claim charzero proof.
"""
import argparse,json,os,resource,subprocess,time
from pathlib import Path
import sympy as sp
from first_I_reflected_regular_points import ROOT

def one(prime,prefix_seconds=0):
 st=time.monotonic();assert sp.isprime(prime)and prime.bit_length()<=59;resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));ids=json.load(open(ROOT/'work/global_real_Q_parameter_module_pruned_source_indices.json'));assert len(ids)==135;tag=f'global_real_Q_bigprime_module_{prime}';src=(ROOT/'code/first_I_diagonal_global_real_Q_parameter_module_finite_input.py').read_text().replace('p=1009;',f'p={prime};').replace("source['actual_columns']","[source['actual_columns'][j]for j in "+repr(ids)+']').replace('global_real_Q_parameter_module_finite.sing',tag+'.sing').replace('ring R=1009,',f'bigint modulePrime={prime};\\nring R=(integer,modulePrime),');exec(compile(src,tag+'_input','exec'),{'__name__':'__main__'});path=ROOT/f'work/{tag}.sing';sing=path.read_text();sing=sing[:sing.index('int t=timer;')]+f'''short=0;
int t=timer;matrix U;module B=liftstd(M,U);
print("BIGPRIME_MODULE_BASIS");print(size(B));print(nrows(U));print(ncols(U));print(timer-t);
matrix Z=lift(B,T);matrix W=U*Z;matrix Ck=matrix(M*W-T);
int ok=1;int ii;int jj;int md=0;int mt=0;
for(ii=1;ii<=nrows(Ck);ii++){{for(jj=1;jj<=ncols(Ck);jj++){{if(Ck[ii,jj]!=0){{ok=0;}}}}}}
print("BIGPRIME_ALL_ORIGINAL_COEFFICIENTS");print(ok);
for(ii=1;ii<=nrows(W);ii++){{for(jj=1;jj<=ncols(W);jj++){{md=max(md,deg(W[ii,jj]));mt=max(mt,size(W[ii,jj]));}}}}
print("BIGPRIME_WEIGHT_TOTALDEG_TERMS");print(md);print(mt);
if(ok==1){{write("work/{tag}_weights.txt",string(nrows(W))+","+string(ncols(W)));write("work/{tag}_weights.txt",string(W));print("BIGPRIME_FULL_WEIGHTS_WRITTEN");}}
quit;
''';path.write_text(sing);env=dict(os.environ);env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/tmp/as4-singular/usr/libexec/x86_64-linux-gnu/singular/MOD';report={'status':'NOT_COMPLETED','prime':prime,'prefix_seconds':prefix_seconds,'timeout_seconds':120,'memory_bytes':2*1024**3,'coefficient_ring':'Singular(integer,explicitprime);char()truncatedintnotused;nativefullFpcoefficientreplayrequired'}
 try:
  assert prefix_seconds+time.monotonic()-st<600
  with open(ROOT/f'work/{tag}.out','w')as out:r=subprocess.run(['/tmp/as4-singular/usr/bin/Singular','-q',str(path.relative_to(ROOT))],cwd=ROOT,env=env,stdout=out,stderr=subprocess.STDOUT,timeout=min(120,600-prefix_seconds-(time.monotonic()-st)))
  content=(ROOT/f'work/{tag}.out').read_text();report.update(status='FINITE_CANDIDATE_READY'if r.returncode==0 and'BIGPRIME_FULL_WEIGHTS_WRITTEN'in content and'?'not in content else'FAILED_NO_PROOF',returncode=r.returncode)
 except subprocess.TimeoutExpired:report['status']='TIMEOUT_NO_PROOF'
 finally:report['seconds']=time.monotonic()-st;(ROOT/f'work/{tag}_report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report),flush=True)
 return report
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--prime',type=int,default=int(sp.nextprime(1<<58)));ap.add_argument('--prefix-seconds',type=float,default=0);a=ap.parse_args();one(a.prime,a.prefix_seconds)
