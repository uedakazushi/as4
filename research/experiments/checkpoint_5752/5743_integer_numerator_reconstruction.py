from pathlib import Path
import gzip,json,time,sys,math,hashlib
from flint import fmpq,fmpq_poly,fmpz_poly
st=time.monotonic();kind=sys.argv[1];assert kind in ['large','small','kernel'];large=kind=='large';kernel=kind=='kernel';base='work/5736_double_tau_denominator_CRT.json'if large else'work/5740_small_tau_denominator_CRT.json';base='work/5747_kernel_denominator_CRT.json'if kernel else base;lit=json.load(open(base));assert lit['status'].startswith('RECONSTRUCTED_QQ_COMMON_DENOMINATOR_PROPOSAL');D=fmpq_poly([fmpq(c)for c in lit['D_coefficients']]);LL=json.load(open('work/5722_double_tau_linear_RR.json'))['linear_forms']if large else[]
for row in LL:
 for c in row:
  den=fmpq_poly([fmpq(v)for v in c['d']]);D=(D//D.gcd(den))*den
scale=math.lcm(*(int(c.denominator)for c in D.coeffs()));D*=scale;g=math.gcd(*(int(c)for c in D.coeffs()));D/=g;Di=fmpz_poly([int(c)for c in D.coeffs()]);extra=int(sys.argv[2])if len(sys.argv)>2 else(8 if kernel else 14 if large else 24);n=Di.degree()+extra;raw='work/5746_small_kernel_samples'if kernel else'work/5721_double_tau_samples'if large else'work/5737_small_tau_samples';paths=sorted(Path(raw).glob('*.json.gz'),key=lambda p:int(p.name.split('.')[0]));assert len(paths)>n+3;nr,nc=(194,16)if kernel else(1128,5)if large else(194,4);chosen=paths[:n];heldpaths=paths[-3:];train=[json.load(gzip.open(p,'rt'))for p in chosen];held=[json.load(gzip.open(p,'rt'))for p in heldpaths];ats=[d['tau']for d in train];dvals=[int(Di(a))for a in ats];assert all(dvals)
xx=fmpz_poly([0,1]);M=fmpz_poly([1])
for a in ats:M*=xx-a
Md=M.derivative();ds=[int(Md(a))for a in ats];common=math.lcm(*(abs(d)for d in ds));bases=[(M//(xx-a))*(common//d)for a,d in zip(ats,ds)];key=hashlib.sha256('|'.join(map(str,D.coeffs())).encode()).hexdigest();dest=Path('work/5743_'+kind+'_numerator_chunks_'+str(n));dest.mkdir(exist_ok=True);maxdeg=-1;records=[]
print('NUMERATOR_INTERPOLATION_SETUP',kind,'Ddegree',D.degree(),'nodes',n,'sec',time.monotonic()-st,flush=True)
for start in range(0,nr,40):
 path=dest/(str(start)+'.json.gz');end=min(start+40,nr)
 if path.exists():
  chunk=json.load(gzip.open(path,'rt'));assert chunk['D_sha256']==key and chunk['nodes']==ats;maxdeg=max(maxdeg,chunk['max_degree']);records.append({'path':str(path),'start':start,'end':end});continue
 result=[]
 for i in range(start,end):
  row=[]
  for j in range(nc):
   values=[fmpq(d['Y'][i][j])*dv for d,dv in zip(train,dvals)];vden=math.lcm(*(int(v.denominator)for v in values));assert vden.bit_length()<5000,('INCOMPLETE_D_PROPOSAL',i,j,vden.bit_length());pol=fmpz_poly([])
   for basis,v in zip(bases,values):pol+=basis*(int(v.numerator)*(vden//int(v.denominator)))
   q=fmpq_poly(pol)/fmpq(common*vden);assert all(q(d['tau'])==fmpq(d['Y'][i][j])*Di(d['tau'])for d in held),('HELDOUT_FAIL',i,j,q.degree(),n);maxdeg=max(maxdeg,q.degree());row.append(list(map(str,q.coeffs())))
  result.append(row)
 chunk={'D_sha256':key,'nodes':ats,'start':start,'end':end,'numerators':result,'max_degree':maxdeg};tmp=path.with_suffix('.tmp')
 with gzip.GzipFile(str(tmp),'wb',mtime=0)as f:f.write(json.dumps(chunk,separators=(',',':')).encode())
 tmp.replace(path);records.append({'path':str(path),'start':start,'end':end});print('NUMERATOR_CHUNK',kind,end,'of',nr,'maxdegree',maxdeg,'seconds',time.monotonic()-st,flush=True)
out={'status':'COMPLETE_QQ_NUMERATOR_PROPOSAL_NOT_YET_ORIGINAL_SOURCE_IDENTITY','kind':kind,'D_coefficients':list(map(str,D.coeffs())),'D_sha256':key,'nodes':ats,'heldout_nodes':[d['tau']for d in held],'max_numerator_degree':maxdeg,'chunks':records,'seconds':time.monotonic()-st};Path('work/5743_'+kind+'_numerator_proposal.json').write_text(json.dumps(out,indent=2)+'\n');print('ALL_NUMERATOR_PROPOSALS_READY',kind,maxdeg,time.monotonic()-st,flush=True)
