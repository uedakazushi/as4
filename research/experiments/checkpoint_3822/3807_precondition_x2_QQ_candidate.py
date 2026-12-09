from pathlib import Path
import os,sys,json,subprocess,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
s=Path('work/3636_firstI_x_axis_exact_CAS.py').read_text();s=s[:s.index('for boundary,budget')];exec(compile(s,'original_axis_source','exec'));nc=fmpq_mpoly_ctx.get(('e0','e2','e10','v5','v7','v9','v1','v3','v4','v6','v8'));e0,e2,e10,u,w,rr,b1,b3,b4,b6,b8=nc.gens();one=nc.constant(1);vv=[e0+8*u-6*w,b1,e2/2-3*e0-32*u+16*w+6*rr,b3,b4,u,b6,w,b8,rr,e10+4*e0+35*u-16*w-4*rr,one];at=nc.constant(2);poly=[q.compose(*vv,at)for q in qs+phis];PP=P.compose(*vv,at);stem='work/3807_precondition_x2_QQ';lines=['ring r=0,('+','.join(nc.names())+',zz),dp;','short=0;','option(redSB);','ideal I='+','.join(str(q)for q in poly if q)+',zz*('+str(PP)+')-1;','print("PRECONDITIONED_QQ_INPUT");','ideal G=std(I);','print("PRECONDITIONED_QQ_GB_SIZE="+string(size(G)));','print("DIM="+string(dim(G)));','print("VDIM="+string(vdim(G)));','ideal L=e0,e2,e10;','reduce(L,G);','print("PRECONDITIONED_QQ_DONE");','quit;'];p=Path(stem+'.sing');p.write_text('\n'.join(lines)+'\n');tm=time.monotonic()
try:
 with open(stem+'.txt','w')as f:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=120)
except subprocess.TimeoutExpired:status='TIMEOUT_NO_QQ_PROOF'
else:
 txt=Path(stem+'.txt').read_text();status='STRICT_QQ_FINISHED'if r.returncode==0 and'?'not in txt and'error'not in txt.lower()and'PRECONDITIONED_QQ_DONE'in txt else'FAILED_REJECTED'
Path(stem+'_report.json').write_text(json.dumps({'status':status,'seconds':time.monotonic()-tm},indent=2)+'\n');print(status)
