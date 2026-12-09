from pathlib import Path
from fractions import Fraction
from flint import nmod_mat
import json,hashlib,time,sys,gzip,struct
start=time.monotonic();degree=int(sys.argv[1]);assert degree in [0,1,2,3,4]
D=json.load(open('work/7467_exact_virtual_point_operator_cache.json'));P=1000000007;words=D['virtual_ambient_words'];monos=[(a,d-a)for d in range(degree+1)for a in range(d+1)];nm=len(monos);nv=len(words)*nm
h=Path('work/7347_exact_closed_point_independent_control.py').read_text();exec(h[h.index('def decodepoint('):h.index('\ndef encode(')])
def mod(q):
 q=Fraction(q);assert q.denominator%P;return q.numerator%P*pow(q.denominator,-1,P)%P
blocks=[];cases=[]
for case in D['cases']:
 path=case['base_point_cache'];assert hashlib.file_digest(open(path,'rb'),'sha256').hexdigest()==case['base_point_compressed_sha256']
 K,T,ns,nt,values,pwords=decodepoint(path);assert(K,T)==(case['kappa'],case['tau']);assert(ns,nt)==(634,3)
 sv=[K,T,T-2,T-4,K*K-K*T+2*K+1,K-1,K+1,(K+5)*T-6*K+6,(5*K+1)*T+6*K-6,K-2,2*K-1,K-8,8*K-1,K-3,3*K-1];assert all(f%P for f in sv)
 B={int(w):mod(q)for w,q in case['virtual_source_values'].items()};L={int(k):mod(q)for k,q in case['multipliers'].items()};keys=list(values);mv=[pow(K,a,P)*pow(T,b,P)%P for a,b in monos]
 A=nmod_mat([[(mod(values[key].get(w,0))-L.get(key,0)*B.get(w,0))%P for w in words]for key in keys],P)
 # Exactly preserve the row span over this admissible finite field before Kronecker expansion.
 R,rank=A.rref();small=[]
 for i in range(rank):small.append([int(R[i,j])*m%P for j in range(len(words))for m in mv])
 blocks.extend(small);cases.append(dict(kappa=K,tau=T,finite_source_and_target_row_rank=rank))
 print('POINT_CONSTRAINT',degree,K,T,'rank',rank,'accumulated',len(blocks),flush=True)
A=nmod_mat(blocks,P);print('BEGIN_NULLSPACE',degree,A.nrows(),A.ncols(),flush=True);N,dim=A.nullspace();kernel=[[[i,int(N[i,j])]for i in range(nv)if N[i,j]]for j in range(dim)]
r=dict(status='EXACT_FINITE_POINT_NECESSARY_BOUNDED_COVECTOR_CONSTRAINTS',degree=degree,prime=P,variables=nv,word_rows=words,monomials=monos,constraint_rows=A.nrows(),rank=nv-dim,nullity=dim,complete_modular_kernel=kernel,points=cases,operator_cache_sha256=hashlib.file_digest(open('work/7467_exact_virtual_point_operator_cache.json','rb'),'sha256').hexdigest(),seconds=time.monotonic()-start,all_point_and_QQ_denominators_admissible=True,scope='Necessary constraints on global rational polynomial row covectors of the specified degree for exact virtual transformation. Zero nullity rules out this bounded QQ space by rational rank specialization; a positive modular kernel is not a global identity. Full stream binding and ancestry independently required. No AS classification conclusion.')
Path(f'work/7470_virtual_point_degree{degree}_constraints.json').write_text(json.dumps(r,indent=2)+'\n');print('BOUNDED_COVECTOR_CONSTRAINT_RESULT',degree,'rank',nv-dim,'nullity',dim,'seconds',r['seconds'],flush=True)
