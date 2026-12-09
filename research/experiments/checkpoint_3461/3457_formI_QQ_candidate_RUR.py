from pathlib import Path
prefix=Path('work/3450_formI_x1_t0_candidate_probe.py').read_text().split('prime=32003')[0];exec(compile(prefix,'fresh_first_form_kernel','exec'))
import gzip
from flint import fmpq_mpoly
data=json.loads(gzip.decompress(Path('work/3455_formI_x1_exact_quadric_witnesses.json.gz').read_bytes()));assert data['status']=='PASS_ALL66_ORIGINAL_FORMI_X1_QUADRATIC_QQ_IDENTITIES';quads=[c for b in data['blocks']for c in b['quadrics']]
def ser(p):return '+'.join('('+str(c)+')'+''.join('*v'+str(i)+('^'+str(int(e))if e!=1 else'')for i,e in enumerate(m)if e)for m,c in p.to_dict().items())or'0'
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';records=[]
for chart in ['one','zero']:
 variables='hh,'+','.join('v'+str(i)for i in range(12));code='ring R=0,('+variables+'),dp;short=0;option(redSB);ideal I='+','.join([ser(p)for p in pf]+[ser(fmpq_mpoly(q.replace('**','^'),nn['context']))for q in quads])+',hh*('+ser(P)+')-1,v11'+('-1'if chart=='one'else'')+';ideal G=slimgb(I);ideal T=reduce(I,G);int j;for(j=1;j<=size(T);j++){if(T[j]!=0){ERROR("bad source remainder");}}print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));if(dim(G)==0){print("VDIM "+string(vdim(G)));}for(j=1;j<=ncols(G);j++){print("GB "+string(G[j]));}'
 if chart=='one':code+='ring S=0,('+variables+'),lp;short=0;ideal L=fglm(R,G);print("LEX_SIZE "+string(size(L)));int j;for(j=1;j<=ncols(L);j++){print("LEX "+string(L[j]));}'
 code+='quit;\n';name='work/3457_formI_QQ_'+chart;Path(name+'.sing').write_text(code);print('START',chart,time.monotonic()-st,flush=True)
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=60)
 except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT\n');records.append({'chart':chart,'status':'TIMEOUT_NO_CONCLUSION'})
 else:Path(name+'.txt').write_text(r.stdout+'\n'+r.stderr);errors=[l for l in r.stdout.splitlines()if l.lstrip().startswith('?')];records.append({'chart':chart,'returncode':r.returncode,'summary':[l for l in r.stdout.splitlines()if l.startswith(('DIM ','SIZE ','VDIM ','LEX_SIZE '))],'errors':errors});print('RESULT',records[-1],time.monotonic()-st,flush=True)
Path('work/3457_formI_QQ_candidate_RUR.json').write_text(json.dumps({'status':'QQ_STANDARD_BASIS_CANDIDATE_DISCOVERY_REQUIRES_LITERAL_REPLAY_AND_AS_PROOF','projection':'b²+c²+a²','records':records,'seconds':time.monotonic()-st},indent=2)+'\n')
