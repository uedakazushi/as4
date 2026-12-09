from pathlib import Path
script=Path('work/3390_half_generic_point_module_GB.py').read_text();prefix=script[:script.index('env=os.environ.copy()')];exec(compile(prefix,'actual_relation_point_minors','exec'))
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def hom(p,at):
 terms=[]
 for m,c in p.to_dict().items():
  cc=c*fmpq(at)**int(m[0]);ex=sum(m[1:]);assert ex<=4
  if cc:terms.append('('+str(cc)+')*a^'+str(4-ex)+''.join('*'+var+('^'+str(int(e))if e!=1 else'')for var,e in zip(['u','v','w'],m[1:])if e))
 return '+'.join(terms)or'0'
reports=[]
for at in [0,1]:
 code='ring R=(0,ii),(a,u,v,w),dp;minpoly=ii^2+1;short=0;option(redSB);ideal I='+','.join('('+hom(a,at)+')+ii*('+hom(b,at)+')'for a,b in polys)+';ideal G=slimgb(I);print("DIM "+string(dim(G)));degree(G);print("HILB2 "+string(hilb(G,2)));quit;\n';name='work/3438_point_scheme_rho'+str(at);Path(name+'.sing').write_text(code)
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=30)
 except subprocess.TimeoutExpired:reports.append({'rho':at,'status':'TIMEOUT_NO_CONCLUSION'})
 else:Path(name+'.txt').write_text(r.stdout+'\n'+r.stderr);reports.append({'rho':at,'returncode':r.returncode,'summary':r.stdout});print('POINT_SCHEME',at,r.stdout,time.monotonic()-st,flush=True)
Path('work/3438_point_scheme_consistency.json').write_text(json.dumps({'status':'ADDITIONAL_EXACT_CLOSED_POINT_SCHEME_CONSISTENCY_NOT_GLOBAL_PROOF','records':reports,'seconds':time.monotonic()-st},indent=2)+'\n')
