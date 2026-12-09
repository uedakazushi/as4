from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('env=os.environ.copy()')[0]
exec(compile(prefix,'original_formIII_native_field_data','exec'))
import gzip,itertools
from flint import nmod_mat
prime=1000000007;point=int(sys.argv[1])if len(sys.argv)>1 else 3;literal=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_mixed_correction_two_empty.json.gz').read_bytes()));indices=list(range(5940));sp=list(g);sp[-1]=ctx.constant(point);source_pf=[p.compose(*sp)for ix,p in nn['sources']];PP=P.compose(*sp);qmons=list(itertools.combinations_with_replacement(range(12),2));sources=[source_pf[i//12]*g[i%12]for i in indices];targets=[PP*g[i]*g[j]for i,j in qmons]
def values(p):return {m[:12]:int(c.numerator)*pow(int(c.denominator),-1,prime)%prime for m,c in p.to_dict().items()}
ds=[values(p)for p in sources+targets];mons=sorted(set(m for dd in ds for m in dd));where={m:i for i,m in enumerate(mons)};nsrc=len(sources);M=nmod_mat(len(mons),len(ds),prime)
for j,dd in enumerate(ds):
 for m,c in dd.items():M[where[m],j]=c
print('FORMIII_QUADRATIC_MODULE_MATRIX_READY',point,len(mons),len(ds),time.monotonic()-start,flush=True);RR,rank=M.rref();pivotcols=[];j=0
for i in range(rank):
 while not RR[i,j]:j+=1
 pivotcols.append(j);j+=1
free=[j for j in range(nsrc,nsrc+78)if j not in pivotcols];target_pivots=[(i,c-nsrc)for i,c in enumerate(pivotcols)if c>=nsrc];source_pivots=[(i,c)for i,c in enumerate(pivotcols)if c<nsrc];print('FORMIII_QUADRATIC_MODULE_RREF',point,'source_rank',len(source_pivots),'quad_relation_dim',len(free),'totalrank',rank,time.monotonic()-start,flush=True)
QQ=nmod_mat(78,len(free),prime);WW=nmod_mat(nsrc,len(free),prime);quads=[]
for k,col in enumerate(free):
 QQ[col-nsrc,k]=1
 for i,t in target_pivots:QQ[t,k]=-RR[i,col]
 for i,c in source_pivots:WW[c,k]=RR[i,col]
 q={}
 for h,(i,j)in enumerate(qmons):
  co=int(QQ[h,k])
  if co:
   mon=[0]*12;mon[i]+=1;mon[j]+=1;q[tuple(mon)]=co
 quads.append(q)
AA=nmod_mat([[M[i,c]for row,c in source_pivots]for i in range(len(mons))],prime);BB=nmod_mat([[M[i,nsrc+j]for j in range(78)]for i in range(len(mons))],prime);WWsmall=nmod_mat([[WW[c,j]for j in range(len(free))]for row,c in source_pivots],prime);assert AA*WWsmall==BB*QQ;print('ALL_QUADRATIC_SOURCE_ONLY_GF_IDENTITIES_MATRIX_VERIFIED',point,len(free),time.monotonic()-start,flush=True)
def directser(dd):return '+'.join('('+str(c)+')'+''.join('*v'+str(j)+('^'+str(m[j])if m[j]!=1 else'')for j in range(12)if m[j])for m,c in dd.items()if c)or'0'
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD';reports=[]
for chart in ['v10_one','v10_zero']:
 script='ring R='+str(prime)+',(hh,'+','.join('v'+str(i)for i in range(12))+'),dp;short=0;option(redSB);ideal I='+','.join(directser(values(p.compose(*sp)))for p in pf15)+','+','.join(directser(q)for q in quads)+',hh*('+directser(values(PP))+')-1,'+('v10-1'if chart=='v10_one'else'v10')+';ideal G=slimgb(I);print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));if(dim(G)==0){print("VDIM "+string(vdim(G)));}int i;for(i=1;i<=ncols(G);i++){print("GB "+string(G[i]));}quit;\n';name='work/3306_lambda'+str(point)+'_'+chart;Path(name+'.sing').write_text(script)
 try:out=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=20)
 except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT20\n');rec={'chart':chart,'status':'TIMEOUT20_NO_CONCLUSION'}
 else:Path(name+'.txt').write_text(out.stdout+'\nSTDERR\n'+out.stderr);rec={'chart':chart,'status':'GF_POINT_GB_NOT_QQ_COVERAGE','returncode':out.returncode,'summary':[l for l in out.stdout.splitlines()if l.startswith(('DIM ','SIZE ','VDIM '))]};print('COLON_QUADRATIC_GF_GB',out.stdout[:1400],flush=True)
 reports.append(rec)
report={'status':'GF_POINT_SOURCE_IDENTITY_VERIFIED_QUADRATIC_COLON_DISCOVERY','lambda':point,'prime':prime,'source_original_indices':indices,'source_rank':len(source_pivots),'quad_relation_dimension':len(free),'target_pivot_quadratic_indices':[t for i,t in target_pivots],'quad_relations':[[[list(m),c]for m,c in q.items()]for q in quads],'source_identity_matrix_checked':True,'CAS_results':reports,'seconds':time.monotonic()-start};Path('work/3306_lambda'+str(point)+'_quadratic_module_GF.json').write_text(json.dumps(report,indent=2)+'\n');print('FORMIII_POINT_QUADRATIC_DISCOVERY_COMPLETE',point,len(free),reports,time.monotonic()-start,flush=True)
