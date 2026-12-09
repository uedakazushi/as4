import sys,json,time
from pathlib import Path
prefix=Path('work/1850_native_character_span.py').read_text().split("print('CHARACTER_BLOCK_INPUT'",1)[0];exec(prefix)
# Character-zero parameter ansatz,including 1,x²,y²,z²,xyz and even quartics.
fm=[]
for dd in range(5):
 for mult in combinations_with_replacement(range(3),dd):
  pp=ctx.constant(1);ww=0;exp=[0,0,0]
  for j in mult:pp*=gens[9+j];ww^=weights[9+j];exp[j]+=1
  if ww==0:fm.append((exp,pp))
base_targets=targets;nf=len(fm);targets=[p*q for p in base_targets for exp,q in fm];prime=1009;start=time.monotonic();mons=sorted({m for p in sources+targets for m in p.to_dict()});mi={m:j for j,m in enumerate(mons)}
def modrow(p):
 row=[0]*len(mons)
 for m,co in p.to_dict().items():row[mi[m]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
 return row
print('ANNIHILATOR_START',degree,block,'sources',len(sources),'mons',len(mons),'ansatz',len(fm),'targets',jj,flush=True)
M=nmod_mat([modrow(p) for p in sources],prime);E,rank=M.rref();del M;piv=[next(j for j in range(E.ncols()) if E[k,j]) for k in range(rank)];T=[modrow(p) for p in targets];coeff=nmod_mat([[rr[j] for j in piv]+[0]*(E.nrows()-rank) for rr in T],prime);rem=nmod_mat(T,prime)-coeff*E;del E,T,coeff
W=nmod_mat([[rem[k*nf+f,l] for k in range(len(jj)) for l in range(rem.ncols())] for f in range(nf)],prime);N,nullity=W.transpose().nullspace();basis=[[int(N[j,k]) for j in range(nf)] for k in range(nullity)];print('ANNIHILATOR_GF_RESULT',degree,block,'kernel_dimension',nullity,'basis',basis,'seconds',round(time.monotonic()-start,2),flush=True)
report={'source_multiplier_degree':degree,'character_block':block,'prime':prime,'target_indices':jj,'parameter_ansatz_exponents':[m for m,p in fm],'GF_kernel_basis':basis,'scope':'Finite field discovery only,NO characteristiczero annihilator or exclusion assertion.'};Path('work/1852_annihilator_D'+str(degree)+'_B'+str(block)+'.json').write_text(json.dumps(report,indent=2)+'\n')
