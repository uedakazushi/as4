from pathlib import Path
prefix=Path('work/3130_second_colon49_generic_fiber_rank.py').read_text().split('prime=1000000007;point=(3,5)')[0]
exec(compile(prefix,'native_global_sources','exec'))
from exact_DLC_parameter_polynomial import make_DLC_Laurent_space
from flint import fmpq,nmod_mat
import hashlib
Laurent,zero,one,decode=make_DLC_Laurent_space(ctx);PFX=594
old_description=json.loads(Path('work/2979_source_description.json').read_text());oldC=[decode(v)for v in old_description['compressed_cubic_rows']];assert len(oldC)==16
old_sources=[]
for p in [p for ix,p in nn['sources']]:
 ep=int(p.term_content().monoms()[0][-1]);old_sources.append(Laurent(p//g[-1]**ep))
old_sources.extend(C*Laurent(g[j])for C in oldC for j in range(12));old_sources.extend(Laurent(p)for p in Q13);assert len(old_sources)==700
basis=[]
with gzip.open('work/2979_native_basis609.binary.gz','rb')as st:
 seed=pickle.load(st)
 for i in range(PFX):
  rec,x,e=pickle.load(st);basis.append(Laurent(codec.unpack_polynomial(rec,ctx),x,e))
pivot_records=seed['summary']['pivots'][:PFX]
def decpivot(p):return tuple(map(int,p['monomial']))if p['kind']=='coordinate'else{'weights':[(tuple(map(int,m)),decode(q))for m,q in p['weights']]}
pivots=[decpivot(p)for p in pivot_records]
def value(r,p):return r.coefficient(p)if isinstance(p,tuple)else sum((q*r.coefficient(m)for m,q in p['weights']),zero)
assert all(not(value(b,p)-one)for b,p in zip(basis,pivots));assert sum(p['kind']=='functional'for p in pivot_records)==1
known_zero=set(range(495))|{495+i*12+11 for i in range(16)}
for n in seed['summary']['basis_DAG'][:PFX]:
 if n.get('origin')=='source':known_zero.add(n['source'])
# A zero-source relation is safe only when all reducers are in the selected prefix.
for n in seed['summary'].get('zero_relations',[]):
 if 'source'in n and all(int(j)<PFX for j,c in n.get('reductions',[])):known_zero.add(n['source'])
pool=[];pooldesc=[]
for i,p in enumerate(old_sources):
 if i not in known_zero:pool.append(p);pooldesc.append({'kind':'old700_source','index':i})
raw17=cubics[-1]
for j in range(12):pool.append(Laurent(raw17*g[j]));pooldesc.append({'kind':'newraw17_times_variable','index':j})
initial_count=len(pool);allQ=[(i,fmpq_mpoly(n['divided_equation'],ctx))for i,n in enumerate(extra['nonzero_chart_equations'])if n['compact_degree']==4];assert len(allQ)==472
forms=[g[3]-g[5],g[1]-g[10]+(3-g[-2])*g[9]+2*(g[-1]+g[-2])*g[11],g[4]-g[10]+2*g[9]+(g[-2]+g[-1])*g[11],g[7]-g[10]-2*g[9]-3*g[-2]*g[11],g[8]-(g[-2]-3)*g[9]-(2*g[-1]-3*g[-2])*g[11]]
rho,t=s.symbols('rho t',real=True);model=json.loads(Path('work/2887_reduced_B_model.json').read_text())
def param(expr):return ctx.from_dict({(0,)*12+tuple(map(int,m)):fmpq(str(c))for m,c in s.Poly(s.cancel(expr),xi,eta,domain=s.QQ).terms()})
for j in [0,2,5,6,10]:
 expr=s.cancel(s.sympify(model['coordinates'][j],locals={'xi':xi,'eta':eta,'rho':rho}).subs(rho,xi+2*t));scale=eta if j==0 else s.Integer(1);forms.append(param(scale)*g[j]-param(s.cancel(scale*s.diff(expr,t)))*g[9]-param(s.cancel(scale*expr.subs(t,0)))*g[11])
targets=[Laurent(nn['SS']*f)for f in forms];prime=1000000007;point=(3,5);inverses={}
def specialized(p):
 d={}
 for m,c in p.to_dict().items():
  den=int(c.denominator)
  if den not in inverses:inverses[den]=pow(den,-1,prime)
  cp=tuple(map(int,m[:12]));d[cp]=(d.get(cp,0)+int(c.numerator)*inverses[den]*pow(point[0],int(m[-2]),prime)*pow(point[1],int(m[-1]),prime))%prime
 return {m:c for m,c in d.items()if c}
values=[specialized(r.p)for r in basis+pool]+[specialized(p)for i,p in allQ]+[specialized(r.p)for r in targets];mons=sorted(set(m for dd in values for m in dd));where={m:i for i,m in enumerate(mons)};A=nmod_mat(len(mons),len(values),prime)
for j,dd in enumerate(values):
 for m,c in dd.items():A[where[m],j]=c
R,rank=A.rref();pc=[];j=0
for i in range(rank):
 while not R[i,j]:j+=1
 pc.append(j);j+=1
qstart=PFX+initial_count;qend=qstart+len(allQ);added=[]
for j in pc:
 if qstart<=j<qend:
  ix,p=allQ[j-qstart];pool.append(Laurent(p));pooldesc.append({'kind':'extra_global_quartic','equation_index':ix});added.append(ix)
member=[qend+j not in pc for j in range(len(targets))];summary={'status':'SMALL594_NECESSARY_SOURCE_POOL_SELECTED_BY_GF_ONLY_NOT_QQ_MEMBERSHIP','prefix':PFX,'prefix_functional_count':1,'known_old_sources_zero_mod_prefix':len(known_zero),'initial_source_pool':initial_count,'extra_Q_selected_at_point':added,'total_source_pool':len(pool),'GF_point':point,'GF_prime':prime,'GF_source_rank':sum(j<qend for j in pc),'GF_residual_rank':sum(j<qend for j in pc)-PFX,'GF_ten_P_linear_membership':member,'pool_descriptors':pooldesc,'target_forms':[str(f)for f in forms],'known_seed_sha256':hashlib.sha256(Path('work/2979_native_basis609.binary.gz').read_bytes()).hexdigest(),'prefix_pivots':pivot_records,'seconds':time.monotonic()-start}
Path('work/3139_small594_source_pool.json').write_text(json.dumps(summary,indent=2,default=int)+'\n')
with gzip.open('work/3139_small594_source_pool.binary.gz','wb',compresslevel=1)as st:
 pickle.dump(summary,st,protocol=5)
 for r in pool+targets:pickle.dump((codec.pack_polynomial(r.p),r.x,r.e,r.loc),st,protocol=5)
 pickle.dump({'complete':True},st,protocol=5)
print({k:summary[k]for k in ['status','initial_source_pool','extra_Q_selected_at_point','total_source_pool','GF_source_rank','GF_residual_rank','GF_ten_P_linear_membership','seconds']},flush=True)
