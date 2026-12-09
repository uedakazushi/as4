import sys,json
from pathlib import Path
ns={};exec(Path('work/2110_squared_reduced_necessity.py').read_text().split('degree=int(sys.argv[1])')[0],ns);R=ns['R'];q=ns['q'];raw=ns['raw'];normalize=ns['normalize'];D=ns['D'];g=ns['g'];s=ns['s'];from flint import nmod_mat
from exact_polynomial_span_blocks import support_blocks,certify_polynomial_span_blocks
degree=int(sys.argv[1]);sources=[pp*q**e for e in range(degree+1) for pp in raw];base=normalize(D['SS']*g[1]**2);targets=[base*q**e for e in range(degree+1)];prime=1009;residuals=[{} for _ in targets]
for ii,jj,pieces in support_blocks(sources,targets):
 ss=[sources[j] for j in ii];mons=sorted({m for pp in ss+pieces for m in pp});mi={m:j for j,m in enumerate(mons)}
 def row(pp):
  out=[0]*len(mons)
  for m,co in pp.items():out[mi[m]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
  return out
 E,rank=nmod_mat([row(pp) for pp in ss],prime).rref();piv=[next(j for j in range(E.ncols()) if E[k,j]) for k in range(rank)];T=[row(pp) for pp in pieces];coeff=nmod_mat([[rr[j] for j in piv]+[0]*(E.nrows()-rank) for rr in T],prime);rem=nmod_mat(T,prime)-coeff*E
 print('ANNIHILATOR_BLOCK',degree,len(ii),len(mons),rank,flush=True)
 for k,j in enumerate(jj):
  for col,m in enumerate(mons):
   if rem[k,col]:residuals[j][m]=int(rem[k,col])
mons=sorted({m for pp in residuals for m in pp});A=nmod_mat([[residuals[j].get(m,0) for j in range(len(targets))] for m in mons],prime);X,nullity=A.nullspace();polys=[]
for col in range(nullity):
 co=[int(X[j,col]) for j in range(len(targets))];co=[a if a<prime//2 else a-prime for a in co];pp=sum((a*q**e for e,a in enumerate(co)),R.zero);polys.append(pp)
print('ANNIHILATOR_GF',degree,nullity,[str(pp) for pp in polys],flush=True);report={'degree':degree,'prime':prime,'GF_candidates':[str(pp) for pp in polys]}
if polys:
 try:report['QQ_witness']=certify_polynomial_span_blocks(sources,[base*polys[0]],max_primes=16);print('ANNIHILATOR_ORIGINAL_QQ_PASS',str(polys[0]),flush=True)
 except Exception as error:report['QQ_unresolved']=type(error).__name__+':'+str(error)[-400:];print(report['QQ_unresolved'],flush=True)
Path(f'work/2111_squared_parameter_annihilator_D{degree}.json').write_text(json.dumps(report,indent=2)+'\n')
