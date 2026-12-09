from pathlib import Path
prefix=Path('work/3450_formI_x1_t0_candidate_probe.py').read_text().split('prime=32003')[0];exec(compile(prefix,'fresh_first_form_kernel','exec'))
import itertools,math,gzip
from flint import nmod_mat
from scalar_quarter_fixed_projection_kernel import PAIRS
prime=1009;frame_sign=[-1,-1,1,-1,1,1,-1,1,-1,-1,1,-1];row_sign=[frame_sign[i]*frame_sign[j]for i,j in PAIRS];sign=[row_sign[i]for i in rec['compact_free_rows']];assert len(sign)==12
assert all(not N[i,j]or row_sign[i]==sign[j]for i in range(66)for j in range(12));pfs=[p for ix,p in nn['sources']];pfsign=[math.prod(frame_sign[i]for i in ix)for ix,p in nn['sources']];Psign=math.prod(frame_sign[:6]);assert Psign==-1
def parity(m):return math.prod(sign[i]for i,e in enumerate(m)if e%2)
def vals(p):return{tuple(map(int,m)):int(c.numerator)*pow(int(c.denominator),-1,prime)%prime for m,c in p.to_dict().items()if int(c.numerator)%prime}
pd=vals(P);assert all(parity(m)==Psign for m in pd);qmons=list(itertools.combinations_with_replacement(range(12),2));qp=[Psign*sign[i]*sign[j]for i,j in qmons];sources={sg:[]for sg in [1,-1]};seen={sg:set()for sg in [1,-1]};source_keys={sg:[]for sg in [1,-1]};exactscale={sg:[]for sg in [1,-1]}
for i,p in enumerate(pfs):
 dd=vals(p)
 if not dd:continue
 assert all(parity(m)==pfsign[i]for m in dd);lead=min(dd);iv=pow(dd[lead],-1,prime);rational=p.to_dict()[lead]
 for j in range(12):
  sg=pfsign[i]*sign[j];shift={tuple(e+(k==j)for k,e in enumerate(m)):c*iv%prime for m,c in dd.items()};key=tuple(sorted(shift.items()))
  if key in seen[sg]:continue
  seen[sg].add(key);sources[sg].append(shift);source_keys[sg].append(i*12+j);exactscale[sg].append(str(1/rational))
print('ORIGINAL_DIAGONAL_INVOLUTION_PARITY',sign,'sourcecounts',{sg:len(sources[sg])for sg in sources},time.monotonic()-st,flush=True);records=[];allquads=[]
for sg in [1,-1]:
 ids=[k for k,p in enumerate(qp)if p==sg];targets=[]
 for k in ids:
  i,j=qmons[k];targets.append({tuple(e+(l==i)+(l==j)for l,e in enumerate(m)):c for m,c in pd.items()})
 ds=sources[sg]+targets;mons=sorted(set(m for dd in ds for m in dd));where={m:i for i,m in enumerate(mons)};ns=len(sources[sg]);M=nmod_mat(len(mons),len(ds),prime)
 for j,dd in enumerate(ds):
  for m,c in dd.items():M[where[m],j]=c
 print('PARITY_MATRIX_READY',sg,len(mons),ns,len(ids),time.monotonic()-st,flush=True);RR,rank=M.rref();piv=[];j=0
 for i in range(rank):
  while not RR[i,j]:j+=1
  piv.append(j);j+=1
 free=[j for j in range(ns,len(ds))if j not in piv];sp=[(i,j)for i,j in enumerate(piv)if j<ns];tp=[(i,j)for i,j in enumerate(piv)if j>=ns];Q=nmod_mat(len(ids),len(free),prime);W=nmod_mat(ns,len(free),prime)
 for k,col in enumerate(free):
  Q[col-ns,k]=1
  for i,j in tp:Q[j-ns,k]=-RR[i,col]
  for i,j in sp:W[j,k]=RR[i,col]
 A=nmod_mat([[M[i,j]for _,j in sp]for i in range(len(mons))],prime);WW=nmod_mat([[W[j,k]for k in range(len(free))]for _,j in sp],prime);B=nmod_mat([[M[i,ns+j]for j in range(len(ids))]for i in range(len(mons))],prime);assert A*WW==B*Q
 quads=[]
 for k in range(len(free)):
  q={qmons[ids[j]]:int(Q[j,k])for j in range(len(ids))if Q[j,k]};allquads.append(q);quads.append([[list(m),c]for m,c in q.items()])
 r={'parity':sg,'source_count':ns,'component_count':len(mons),'source_rank':len(sp),'quadratic_relation_dimension':len(free),'all_GF_source_products_verified':True,'source_keys':source_keys[sg],'source_exact_scales':exactscale[sg],'quadrics':quads};records.append(r);print('PARITY_COLON_DONE',sg,len(free),len(sp),time.monotonic()-st,flush=True)
out={'status':'GF_PARITY_P_COLON_SOURCE_IDENTITIES_NOT_QQ_PROOF','prime':prime,'projection':'b²+c²+a²','compact_coordinate_signs':sign,'records':records,'seconds':time.monotonic()-st};Path('work/3452_formI_parity_colon_GF.json.gz').write_bytes(gzip.compress(json.dumps(out).encode()))
env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
def ser(dd):return '+'.join('('+str(c)+')'+''.join('*v'+str(i)+('^'+str(int(e))if e!=1 else'')for i,e in enumerate(m)if e)for m,c in dd.items())or'0'
qpolys=[]
for quad in allquads:
 dd={}
 for (i,j),c in quad.items():m=[0]*12;m[i]+=1;m[j]+=1;dd[tuple(m)]=c
 qpolys.append(ser(dd))
cas=[]
for chart in ['one','zero']:
 code='ring R='+str(prime)+',(hh,'+','.join('v'+str(i)for i in range(12))+'),dp;short=0;option(redSB);ideal I='+','.join([ser(vals(p))for p in pf]+qpolys)+',hh*('+ser(pd)+')-1,v11'+('-1'if chart=='one'else'')+';ideal G=slimgb(I);print("DIM "+string(dim(G)));print("SIZE "+string(size(G)));if(dim(G)==0){print("VDIM "+string(vdim(G)));}int j;if(size(G)<150){for(j=1;j<=ncols(G);j++){print("GB "+string(G[j]));}}quit;\n';name='work/3452_formI_parity_colon_'+chart;Path(name+'.sing').write_text(code);print('COLON_CAS_START',chart,time.monotonic()-st,flush=True)
 try:r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',name+'.sing'],env=env,capture_output=True,text=True,timeout=25)
 except subprocess.TimeoutExpired as e:Path(name+'.txt').write_bytes((e.stdout or b'')+b'\nTIMEOUT\n');cas.append({'chart':chart,'status':'TIMEOUT25_NO_CONCLUSION'})
 else:Path(name+'.txt').write_text(r.stdout+'\n'+r.stderr);cas.append({'chart':chart,'status':'GF_GB_DISCOVERY_ONLY','returncode':r.returncode,'summary':r.stdout[:3000]});print('COLON_CAS_RESULT',chart,r.stdout[:2000],time.monotonic()-st,flush=True)
out['CAS']=cas;out['seconds']=time.monotonic()-st;Path('work/3452_formI_parity_colon_GF.json.gz').write_bytes(gzip.compress(json.dumps(out).encode()));print('DONE_FIRST_FORM_PARITY_COLON',time.monotonic()-st,flush=True)
