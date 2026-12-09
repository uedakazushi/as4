"""Produce QQ polynomial identities with modular row selection and CRT recovery.

Finite fields only propose a coefficient vector. The output is accepted solely
when every claimed identity is verified as an exact QQ polynomial equality.
Replaying the sparse certificate requires no modular rank assumption.
"""
import hashlib
import sympy as s
from flint import nmod_mat
from sympy.polys.modulargcd import _integer_rational_reconstruction

def polynomial_hash(p):return hashlib.sha256(str(p).encode()).hexdigest()

def certify_polynomial_span(sources,targets,max_primes=12,prefer_sparse=False):
 assert sources and targets;R=sources[0].ring;assert R.domain==s.QQ
 mons=sorted({m for p in sources+targets for m in p.monoms()});idx={m:j for j,m in enumerate(mons)}
 def sparse(p):
  out=[]
  for m,co in p.terms():
   q=s.QQ.to_sympy(co);out.append((idx[m],int(q.p),int(q.q)))
  return out
 sr=[sparse(p)for p in sources];tr=[sparse(p)for p in targets]
 def modular_rows(rows,p,columns=None):
  lookup=None if columns is None else{j:k for k,j in enumerate(columns)};size=len(mons)if columns is None else len(columns);result=[]
  for row in rows:
   rr=[0]*size
   for j,a,b in row:
    if lookup is None:rr[j]=a*pow(b%p,-1,p)%p
    elif j in lookup:rr[lookup[j]]=a*pow(b%p,-1,p)%p
   result.append(rr)
  return result
 prime=1009;M=nmod_mat(modular_rows(sr,prime),prime);E,rank=M.rref();del M
 cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];del E
 # Pivot columns restrict injectively to the row space. Select original rows
 # on this smaller matrix;avoid full dense Python copies of both transposes.
 order=sorted(range(len(sr)),key=lambda j:len(sr[j])) if prefer_sparse else list(range(len(sr)))
 MM=nmod_mat(modular_rows([sr[j] for j in order],prime,cc),prime);ET,rankT=MM.transpose().rref();del MM;assert rank==rankT
 rr=[order[next(j for j in range(ET.ncols())if ET[k,j])]for k in range(rank)];del ET;selected=[sr[j]for j in rr]
 print('SPAN_SELECTED',len(sources),len(mons),'RANK',rank,'TARGETS',len(targets),flush=True);crt=None;modulus=1;used=[]
 for iteration in range(max_primes):
  if iteration:prime=1000000007 if iteration==1 else int(s.nextprime(prime))
  B=nmod_mat(modular_rows(selected,prime,cc),prime);rhs=nmod_mat(modular_rows(tr,prime,cc),prime).transpose()
  try:solution=B.transpose().solve(rhs)
  except(ZeroDivisionError,ValueError):print('SPAN_SKIP_SINGULAR',prime,flush=True);continue
  raw=solution.tolist();target_rows=modular_rows(tr,prime)
  for target in range(len(targets)):
   rem=list(target_rows[target])
   for k,row in enumerate(selected):
    co=int(raw[k][target])
    if co:
     for j,a,b in row:rem[j]=(rem[j]-co*a*pow(b%prime,-1,prime))%prime
   assert not any(rem),('Selected rows failed to span target in a new prime',prime,target)
  flat=[int(raw[k][j])for k in range(rank)for j in range(len(targets))]
  if crt is None:crt=flat;modulus=prime
  else:
   inverse=pow(modulus%prime,-1,prime);crt=[a+modulus*((b-a)*inverse%prime)for a,b in zip(crt,flat)];modulus*=prime
  used.append(prime);co=[_integer_rational_reconstruction(int(a),int(modulus),s.ZZ)for a in crt]
  if any(c is None for c in co):print('SPAN_CRT',len(used),'BITS',modulus.bit_length(),'RECONSTRUCTION_PENDING',flush=True);continue
  answers=[];verified=0
  for j,target in enumerate(targets):
   answer=R.zero;terms=[]
   for k in range(rank):
    c=co[k*len(targets)+j]
    if c:answer+=c*sources[rr[k]];terms.append({'source':rr[k],'coefficient':str(c)})
   if answer==target:verified+=1
   answers.append(terms)
  print('SPAN_CRT',len(used),'BITS',modulus.bit_length(),'EXACT_VERIFIED',verified,'OF',len(targets),flush=True)
  if verified==len(targets):
   report={'status':'PASS','source_count':len(sources),'target_hashes':[polynomial_hash(p)for p in targets],'source_hashes':{str(j):polynomial_hash(sources[j])for terms in answers for j in{r['source']for r in terms}},'identities':answers,'discovery_primes':used,'modular_rank_not_an_assumption':True};verify_polynomial_span(sources,targets,report);return report
 raise AssertionError('No verified rational identity recovered within bounded prime budget')

def verify_polynomial_span(sources,targets,report):
 assert report['status']=='PASS'and report['source_count']==len(sources)and len(report['identities'])==len(targets)
 assert report['target_hashes']==[polynomial_hash(p)for p in targets]
 for j,h in report['source_hashes'].items():assert polynomial_hash(sources[int(j)])==h
 R=sources[0].ring
 for target,terms in zip(targets,report['identities']):
  answer=R.zero
  for rec in terms:answer+=R.domain.from_sympy(s.Rational(rec['coefficient']))*sources[rec['source']]
  assert answer==target,'Exact QQ polynomial identity failed'
 return True
