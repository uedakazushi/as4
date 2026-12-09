from pathlib import Path
s=Path('work/3807_precondition_x2_QQ_candidate.py').read_text();s=s[:s.index("stem='work/3807")];exec(compile(s,'preconditioned_x2_data','exec'));gg=nc.gens();zero=nc.constant(0);poly=[q.compose(zero,zero,zero,*gg[3:])for q in poly];PP=PP.compose(zero,zero,zero,*gg[3:]);stem='work/3812_x2_conditional_QQ';lines=['ring r=0,('+','.join(nc.names()[3:])+',zz),dp;','short=0;','option(redSB);','ideal I='+','.join(str(q)for q in poly if q)+',zz*('+str(PP)+')-1;','print("CONDITIONAL_QQ_INPUT");','ideal G=std(I);','print("CONDITIONAL_QQ_GB_SIZE="+string(size(G)));','print("DIM="+string(dim(G)));','print("VDIM="+string(vdim(G)));','print("CONDITIONAL_QQ_DONE");','quit;'];p=Path(stem+'.sing');p.write_text('\n'.join(lines)+'\n');tm=time.monotonic()
try:
 with open(stem+'.txt','w')as f:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(p)],env=env,stdout=f,stderr=subprocess.STDOUT,timeout=90)
except subprocess.TimeoutExpired:status='TIMEOUT_NO_QQ_PROOF'
else:
 txt=Path(stem+'.txt').read_text();status='STRICT_CONDITIONAL_QQ_FINISHED'if r.returncode==0 and'?'not in txt and'error'not in txt.lower()and'CONDITIONAL_QQ_DONE'in txt else'FAILED_REJECTED'
Path(stem+'_report.json').write_text(json.dumps({'status':status,'seconds':time.monotonic()-tm},indent=2)+'\n');print(status)
