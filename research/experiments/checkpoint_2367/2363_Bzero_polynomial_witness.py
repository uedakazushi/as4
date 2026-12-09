import sys,json,itertools,time,os,gzip,hashlib
from pathlib import Path
sys.path.insert(0,'code')
import sympy as s
from flint import nmod_mat,fmpq,fmpq_mat
from sympy.polys.modulargcd import _integer_rational_reconstruction
from scalar_quarter_native_pfaffians import native_pfaffians
D=int(os.environ.get('BZERO_COEFFICIENT_DEGREE','3'));G=int(os.environ.get('BZERO_MULTIPLIER_DEGREE','1'));p=1009;start=time.monotonic();r=json.load(open('work/2325_binary_t_kernel.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(c,locals={'t':t})for c in row]for row in r['kernel']]);remaining=[0,3,4,5,6,7,10,11];native=native_pfaffians(N[:,remaining],(t,),());ctx=native['context'];gen=ctx.gens();P=native['SS'];fw=[5,1,0,3,2,4,5,2,1,1,0,3];raw={}
for ix,q in native['sources']:
 if not q or sum(fw[j]for j in ix)%3:continue
 q=q/next(iter(q.to_dict().values()));raw[str(q)]=(q,ix)
base=list(raw.values());sources=[q*gen[8]**k for q,ix in base for k in range(D+1)];meta=[[list(ix),k]for q,ix in base for k in range(D+1)];originaltargets=[P*gen[j]for j in [0,2,5,7]];targets=[q*gen[8]**(2*k)for q in originaltargets for k in range(G+1)];dd=[q.to_dict()for q in sources];mons=sorted({m for q in sources+targets for m in q.to_dict()});mi={m:j for j,m in enumerate(mons)}
def row(dic,cols=None,modular=True):
 lookup=mi if cols is None else{mons[j]:k for k,j in enumerate(cols)};out=[0]*len(lookup)
 for m,c in dic.items():
  if m in lookup:out[lookup[m]]=int(c.numerator)*pow(int(c.denominator)%p,-1,p)%p if modular else c
 return out
print('BZERO_POLY_MATRIX',D,G,len(sources),len(mons),flush=True);E,rank=nmod_mat([row(q)for q in dd],p).rref();cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];tt=[row(q.to_dict())for q in targets];co=nmod_mat([[v[j]for j in cc]+[0]*(E.nrows()-rank)for v in tt],p);rem=nmod_mat(tt,p)-co*E;nullmat=nmod_mat([[int(rem[a*(G+1)+k,j])for k in range(G+1)]for a in range(4)for j in range(rem.ncols())],p);NN,nul=nullmat.nullspace();print('BZERO_POLY_GF_RANK',rank,'MULTIPLIER_NULLITY',nul,flush=True)
if not nul:
 Path('work/2363_Bzero_polynomial_D'+str(D)+'.json').write_text(json.dumps({'scope':'GF_ONLY','D':D,'G':G,'rank':rank,'multipliers':[]},indent=2)+'\n');sys.exit(0)
vectors=[[int(NN[j,k])for j in range(G+1)]for k in range(nul)];vector=min(vectors,key=lambda v:max(j for j,c in enumerate(v)if c));iv=pow(next(c for c in reversed(vector)if c),-1,p);vector=[c*iv%p for c in vector];rat=[_integer_rational_reconstruction(c,p,s.ZZ)for c in vector];assert all(c is not None for c in rat);g=sum((gen[8]**(2*j)*fmpq(int(c.numerator),int(c.denominator))for j,c in enumerate(rat)),ctx.constant(0));targets=[q*g for q in originaltargets];print('BZERO_PROPOSED_MULTIPLIER',str(g),flush=True);del E,nullmat,NN,rem
order=sorted(range(len(sources)),key=lambda j:len(dd[j]));ET,rank2=nmod_mat([row(dd[j],cc)for j in order],p).transpose().rref();assert rank2==rank;rr=[order[next(j for j in range(ET.ncols())if ET[k,j])]for k in range(rank)];del ET;QB=fmpq_mat([row(dd[j],cc,False)for j in rr]).transpose();QT=fmpq_mat([row(q.to_dict(),cc,False)for q in targets]).transpose();sol=QB.solve(QT,algorithm='dixon');assert QB*sol==QT;identities=[]
for j,target in enumerate(targets):
 answer=ctx.constant(0);terms=[]
 for k in range(rank):
  co=sol[k,j]
  if co:answer+=sources[rr[k]]*co;terms.append([rr[k],str(co)])
 assert answer==target,j;identities.append(terms);print('BZERO_ORIGINAL_QQ_POLYNOMIAL_IDENTITY_PASS',j,flush=True)
report={'status':'PASS','scope':'EXACT originalQQ[t,v] P*A_i identitiesonBzero,genericboundaryexclusionafterP/localizedmultiplier;JexchangesA/D','remaining_original_coordinates':remaining,'target_local_coordinates':[0,2,5,7],'parameter_multiplier':str(g),'source_coefficient_degree':D,'source_count':len(sources),'source_metadata':meta,'selected_rank':rank,'identities':identities,'source_hashes':{str(i):hashlib.sha256(str(sources[i]).encode()).hexdigest()for terms in identities for i,c in terms},'elapsed_seconds':time.monotonic()-start};out=Path('work/2363_Bzero_polynomial_D'+str(D)+'_witness.json.gz');out.write_bytes(gzip.compress(json.dumps(report,indent=2).encode(),9,mtime=0));summary={k:v for k,v in report.items()if k not in ['identities','source_hashes','source_metadata']};Path('work/2363_Bzero_polynomial_D'+str(D)+'.json').write_text(json.dumps(summary,indent=2)+'\n');print('PASS GENERIC_BZERO_P_FOUR_A_LINEAR_IDENTITIES',summary,flush=True)
