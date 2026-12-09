from pathlib import Path
import json,sys,time,os,subprocess
s=Path('work/3636_firstI_x_axis_exact_CAS.py').read_text();s=s[:s.index('for boundary,budget')];exec(compile(s,'axis_original_symbolic_setup','exec'));at=ctx.constant(2);polys=[q.compose(*v[:11],ctx.constant(1),at)for q in qs+phis];PP=P.compose(*v[:11],ctx.constant(1),at);lines=['ring r=1009,('+','.join('v'+str(j)for j in range(11))+',zz),dp;','short=0;','option(redSB);','ideal I='+','.join(str(q)for q in polys if q)+',zz*('+str(PP)+')-1;','print("GF_ORIGINAL_AXIS_NO3L_INPUT");','ideal G=std(I);','print("GF_GB_SIZE="+string(size(G)));','print("GF_DIM="+string(dim(G)));','print("GF_VDIM="+string(vdim(G)));','ideal L=v0-8*v5+6*v7,6*v0+2*v2+16*v5+4*v7-12*v9,-4*v0+v10-3*v5-8*v7+4*v9;','reduce(L,G);','print("GF_AXIS_NO3L_DONE");','quit;'];p=Path('work/3801_axis_unconditional_GF.sing');p.write_text('\n'.join(lines)+'\n');tm=time.monotonic()
try:
 with open('work/3801_axis_unconditional_GF.txt','w')as f:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],stdout=f,stderr=subprocess.STDOUT,env=env,timeout=90)
except subprocess.TimeoutExpired:status='TIMEOUT_DISCOVERY_NO_THEOREM'
else:
 txt=Path('work/3801_axis_unconditional_GF.txt').read_text();status='GF_DISCOVERY_ONLY'if r.returncode==0 and'?'not in txt and'error'not in txt.lower()and'GF_AXIS_NO3L_DONE'in txt else'FAILED_REJECTED'
Path('work/3801_axis_unconditional_GF_report.json').write_text(json.dumps({'status':status,'seconds':time.monotonic()-tm,'scope':'Onefinitefieldandfixedx2only; noQQnecessity/ambientclassification.'},indent=2)+'\n');print(status,flush=True)
