from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'original_formIII_homogeneous_source_data','exec'))
from flint import fmpq_mpoly
model=json.loads(Path('work/3299_formIII_involution_candidates.json').read_text());vs=s.symbols('v:12');indices=[1,2,3,4,5,7,8,9];targets=[];Lforms=[]
for rec in model['ten_linear_conditions_on_both_candidates']:
 i=rec['coordinate']
 if i not in indices:continue
 a=s.sympify(rec['intercept_v10'],locals={'ell':ell});b=s.sympify(rec['slope_v11'],locals={'ell':ell});form=s.Poly(s.expand(ell**2*(vs[i]-a*vs[10]-b*vs[11])),*vs,ell,domain=s.QQ);L=ctx.from_dict({m:fmpq(str(c))for m,c in form.terms()});Lforms.append(str(L));targets.append(P*L*L)
sources=[p for ix,p in nn['sources']];assert len(sources)==495 and len(targets)==8
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';reports=[]
for prime,limit in [(32003,40),(0,90)]:
 code='ring R=('+str(prime)+',ell),('+','.join('v'+str(i)for i in range(12))+'),dp;short=0;option(redSB);ideal I='+','.join(ser(p,prime)for p in sources)+';ideal T='+','.join(ser(p,prime)for p in targets)+';degBound=5;ideal G=std(I);print("TRUNCATED_GB_SIZE "+string(size(G)));ideal N=reduce(T,G);int i;for(i=1;i<=ncols(T);i++){if(N[i]==0){print("TARGET_ZERO "+string(i));}else{print("TARGET_NONZERO "+string(i)+" "+string(size(N[i])));}}quit;\n';name='work/3310_homogeneous_'+str(prime);Path(name+'.sing').write_text(code);print('HOMOGENEOUS_TRUNCATED_GB_START',prime,'inputbytes',len(code),'limit',limit,time.monotonic()-start,flush=True)
 try:out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=limit)
 except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT\n');rec={'characteristic':prime,'status':'TIMEOUT_NO_CONCLUSION','limit':limit}
 else:Path(name+'.txt').write_text(out.stdout+'\nSTDERR\n'+out.stderr);rec={'characteristic':prime,'status':'TRUNCATED_GB_COMPLETED_GENERIC_FIELD_ONLY','returncode':out.returncode,'summary':[l for l in out.stdout.splitlines()if l.startswith(('TRUNCATED_','TARGET_'))],'errors':[l[:200]for l in out.stdout.splitlines()if l.lstrip().startswith('?')]};print('TRUNCATED_GB_OUTPUT',out.stdout[:2000],flush=True)
 reports.append(rec);Path('work/3310_formIII_truncated_homogeneous_GB.json').write_text(json.dumps({'status':'HOMOGENEOUS_DEGREE5_GENERIC_FIELD_MEMBERSHIP_DISCOVERY','plane_indices':indices,'cleared_plane_forms':Lforms,'results':reports,'all_closed_or_native_QQ_identity_proof':False,'seconds':time.monotonic()-start},indent=2)+'\n');print('TRUNCATED_HOMOGENEOUS_RESULT',rec,time.monotonic()-start,flush=True)
