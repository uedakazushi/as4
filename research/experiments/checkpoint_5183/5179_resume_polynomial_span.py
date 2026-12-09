"""Working CRT span recovery with persistent row selection and per-prime solutions.
Accepted identities are checked on every original QQ monomial.
"""
from pathlib import Path
import json,time,math
import sympy as S
from flint import nmod_mat
from exact_polynomial_span import polynomial_hash,verify_polynomial_span

def recover(sources,target,prefix,max_primes=16):
 st=time.monotonic();R=sources[0].ring;mons=sorted({m for q in sources+[target]for m in q});mi={m:j for j,m in enumerate(mons)}
 def sparse(q):
  return[(mi[m],int(S.QQ.to_sympy(co).p),int(S.QQ.to_sympy(co).q))for m,co in q.items()]
 sr=[sparse(q)for q in sources];tr=sparse(target);selection=Path(prefix+'_selection.json')
 def rows(data,p,cols=None):
  lookup=None if cols is None else{j:k for k,j in enumerate(cols)};size=len(mons)if cols is None else len(cols);out=[]
  for row in data:
   rr=[0]*size
   for j,a,b in row:
    if lookup is None:rr[j]=a*pow(b%p,-1,p)%p
    elif j in lookup:rr[lookup[j]]=a*pow(b%p,-1,p)%p
   out.append(rr)
  return out
 if selection.exists():
  sel=json.loads(selection.read_text());assert sel['source_count']==len(sources)and sel['target_hash']==polynomial_hash(target)and sel['monomials']==[list(m)for m in mons]
  rr,cc=sel['rows'],sel['columns'];rank=len(rr);print('SPAN_RESUME_SELECTION',rank,time.monotonic()-st,flush=True)
 else:
  M=nmod_mat(rows(sr,1009),1009);E,rank=M.rref();del M;cc=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];del E;print('SPAN_COLUMN_SELECTION',rank,time.monotonic()-st,flush=True)
  order=sorted(range(len(sr)),key=lambda j:len(sr[j]));M=nmod_mat(rows([sr[j]for j in order],1009,cc),1009);ET,rk=M.transpose().rref();del M;assert rk==rank;rr=[order[next(j for j in range(ET.ncols())if ET[k,j])]for k in range(rank)];del ET
  sel={'source_count':len(sources),'target_hash':polynomial_hash(target),'monomials':mons,'rows':rr,'columns':cc};selection.write_text(json.dumps(sel)+'\n');print('SPAN_PERSISTED_SELECTION',rank,time.monotonic()-st,flush=True)
 selected=[sr[j]for j in rr];crt=None;modulus=1;used=[];prime=1009
 def reconstruct(a,m):
  bound=math.isqrt(m//2);r0,r1=m,a;s0,s1=0,1
  while abs(r1)>bound:q=r0//r1;r0,r1=r1,r0-q*r1;s0,s1=s1,s0-q*s1
  if s1 and abs(s1)<=bound and math.gcd(r1,s1)==1:return S.QQ(r1,s1)
  return None
 for iteration in range(max_primes):
  if iteration:prime=1000000007 if iteration==1 else int(S.nextprime(prime))
  cache=Path(prefix+'_p'+str(prime)+'.json')
  if cache.exists():data=json.loads(cache.read_text());assert data['prime']==prime and len(data['solution'])==rank;flat=data['solution']
  else:
   M=nmod_mat(rows(selected,prime,cc),prime);rhs=nmod_mat(rows([tr],prime,cc),prime).transpose();solution=M.transpose().solve(rhs);flat=[int(solution[k,0])for k in range(rank)];del M,rhs,solution
   rem=rows([tr],prime)[0]
   for co,row in zip(flat,selected):
    if co:
     for j,a,b in row:rem[j]=(rem[j]-co*a*pow(b%prime,-1,prime))%prime
   assert not any(rem),('MODULAR_TARGET_NOT_SPANNED',prime)
   cache.write_text(json.dumps({'prime':prime,'solution':flat})+'\n')
  if crt is None:crt=flat;modulus=prime
  else:
   inv=pow(modulus%prime,-1,prime);crt=[a+modulus*((b-a)*inv%prime)for a,b in zip(crt,flat)];modulus*=prime
  used.append(prime);co=[reconstruct(a,modulus)for a in crt];pending=sum(q is None for q in co);print('SPAN_CRT_PERSISTED',len(used),modulus.bit_length(),'pending',pending,'seconds',time.monotonic()-st,flush=True)
  if pending:continue
  answer=R.zero;terms=[]
  for k,q in enumerate(co):
   if q:answer+=q*sources[rr[k]];terms.append({'source':rr[k],'coefficient':str(q)})
  print('SPAN_EXACT_QQ_EQUAL',answer==target,'terms',len(terms),time.monotonic()-st,flush=True)
  if answer!=target:continue
  cert={'status':'PASS','source_count':len(sources),'target_hashes':[polynomial_hash(target)],'source_hashes':{str(j):polynomial_hash(sources[j])for j in{t['source']for t in terms}},'identities':[terms],'discovery_primes':used,'modular_rank_not_an_assumption':True};verify_polynomial_span(sources,[target],cert);return cert
 return None
