import sympy as s,time
from flint import nmod_mat,fmpq,fmpq_mat
from exact_polynomial_span import polynomial_hash,verify_polynomial_span

def direct_span(sources,targets,max_primes=0,prefer_sparse=False):
 start=time.monotonic();R=sources[0].ring;mons=sorted({m for p in sources+targets for m in p.monoms()});mi={m:j for j,m in enumerate(mons)}
 def rows(polys,columns=None,modular=False):
  lookup=mi if columns is None else{mons[j]:k for k,j in enumerate(columns)};size=len(lookup);out=[]
  for p in polys:
   rr=[0]*size
   for mon,c in p.items():
    if mon in lookup:rr[lookup[mon]]=int(c.numerator)*pow(int(c.denominator)%1009,-1,1009)%1009 if modular else fmpq(int(c.numerator),int(c.denominator))
   out.append(rr)
  return out
 E,rank=nmod_mat(rows(sources,modular=True),1009).rref();cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];del E
 order=sorted(range(len(sources)),key=lambda j:len(sources[j]));ET,r2=nmod_mat(rows([sources[j]for j in order],cc,True),1009).transpose().rref();assert r2==rank
 rr=[order[next(j for j in range(ET.ncols())if ET[k,j])]for k in range(rank)];del ET
 print('DIRECT_QQ_SELECTED',rank,'TARGETS',len(targets),'SECONDS',time.monotonic()-start,flush=True)
 B=fmpq_mat(rows([sources[j]for j in rr],cc)).transpose();T=fmpq_mat(rows(targets,cc)).transpose();sol=B.solve(T,algorithm='dixon');assert B*sol==T
 print('DIRECT_QQ_SOLVED','SECONDS',time.monotonic()-start,flush=True)
 identities=[]
 for j,target in enumerate(targets):
  answer=R.zero;terms=[]
  for k in range(rank):
   co=sol[k,j]
   if co:
    answer+=R.domain.convert(s.Rational(str(co)))*sources[rr[k]];terms.append({'source':rr[k],'coefficient':str(co)})
  assert answer==target;identities.append(terms)
 used={r['source']for terms in identities for r in terms};report={'status':'PASS','source_count':len(sources),'target_hashes':[polynomial_hash(p)for p in targets],'source_hashes':{str(j):polynomial_hash(sources[j])for j in used},'identities':identities,'discovery_primes':[1009],'modular_rank_not_an_assumption':True,'exact_solver':'FLINT fmpq_mat.solve dixon'};verify_polynomial_span(sources,targets,report);print('DIRECT_QQ_ALL_IDENTITIES_VERIFIED',len(targets),'SECONDS',time.monotonic()-start,flush=True);return report
