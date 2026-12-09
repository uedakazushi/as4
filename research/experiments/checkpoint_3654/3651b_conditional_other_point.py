from pathlib import Path
import os,subprocess,time,json
source=Path('work/3642_conditional_reduced_Hilbert.py').read_text();exec(compile(source[:source.index('out=[]')],'fresh_reduced_conditional_data','exec'));st2=time.monotonic();ac=nmod_mpoly_ctx.get(tuple('w'+str(j)for j in free[:-1]),p,ordering='lex');av=ac.gens();one=ac.constant(1);qq=[q.compose(*av,one)for q in qr+pr];PP=P.compose(*sub).compose(*av,one);base=['ring r='+str(p)+',('+','.join('w'+str(j)for j in free[:-1])+',zz),dp;','short=0;','option(redSB);','ideal I='+','.join(str(q)for q in qq if q)+';','print("CONDITIONAL_GF_INPUT_READY");','ideal G=std(I);','ideal IB=G,zz;','ideal GB=std(IB);','print("BASE_FIXED_ZZ_VDIM="+string(vdim(GB)));','ideal J=G,zz*('+str(PP)+')-1;','ideal H=std(J);','print("PUNIT_VDIM="+string(vdim(H)));','print("CONDITIONAL_GF_DONE");','quit;'];Path('work/3651b_conditional_saturation.sing').write_text('\n'.join(base)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
try:
 with open('work/3651b_conditional_saturation.txt','w')as f:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q','work/3651b_conditional_saturation.sing'],stdout=f,stderr=subprocess.STDOUT,env=env,timeout=60)
except subprocess.TimeoutExpired:status='TIMEOUT_NO_ADOPTION'
else:
 txt=Path('work/3651b_conditional_saturation.txt').read_text();status='GF_COMPLETED_ONLY_NOT_QQ_PROOF'if r.returncode==0 and'?'not in txt and'CONDITIONAL_GF_DONE'in txt else'FAILED_NO_ADOPTION'
Path('work/3651b_conditional_saturation_report.json').write_text(json.dumps({'status':status,'seconds':time.monotonic()-st2},indent=2)+'\n');print(status,flush=True)
