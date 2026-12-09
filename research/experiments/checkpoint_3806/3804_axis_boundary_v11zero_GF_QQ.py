from pathlib import Path
import os,subprocess,json,time
s=Path('work/3636_firstI_x_axis_exact_CAS.py').read_text();s=s[:s.index('for boundary,budget')];exec(compile(s,'axis_original_setup','exec'));at=ctx.constant(2);poly=[q.compose(*v[:11],z,at)for q in qs+phis];PP=P.compose(*v[:11],z,at)
for char,budget in[(1009,30),(0,60)]:
 name='GF'if char else'QQ';stem='work/3804_axis_boundary_'+name;p=Path(stem+'.sing');lines=['ring r='+str(char)+',('+','.join('v'+str(j)for j in range(11))+',zz),dp;','short=0;','option(redSB);','ideal I='+','.join(str(q)for q in poly if q)+',zz*('+str(PP)+')-1;','print("BOUNDARY_INPUT");','ideal G=std(I);','print("BOUNDARY_GB");','G;','print("BOUNDARY_DONE");','quit;'];p.write_text('\n'.join(lines)+'\n');tm=time.monotonic()
 try:
  with open(stem+'.txt','w')as f:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=budget)
 except subprocess.TimeoutExpired:status='TIMEOUT_NO_PROOF'
 else:
  txt=Path(stem+'.txt').read_text();status='STRICT_FINISHED'if r.returncode==0 and'?'not in txt and'error'not in txt.lower()and'BOUNDARY_DONE'in txt else'FAILED_REJECTED'
 print(name,status,time.monotonic()-tm,flush=True)
