import sys,json,time
from pathlib import Path
sys.path.insert(0,'code')
exec(Path('work/1841_three_full_primitive_input.py').read_text())
from itertools import combinations_with_replacement
from flint import nmod_mat
from sympy.polys.rings import ring
from exact_polynomial_span import certify_polynomial_span,verify_polynomial_span
raw_sources=sources;raw_labels=labels;degree=int(sys.argv[1]);sources=[];labels=[]
for dd in range(degree+1):
 for mult in combinations_with_replacement(range(3),dd):
  factor=ctx.constant(1)
  for j in mult:factor*=gens[9+j]
  for lab,p in zip(raw_labels,raw_sources):sources.append(p*factor);labels.append(dict(lab,parameter_multiplier=list(mult)))
parent={}
def root(m):
 parent.setdefault(m,m)
 while parent[m]!=m:parent[m]=parent[parent[m]];m=parent[m]
 return m
for p in sources:
 mm=list(p.to_dict());rr=root(mm[0])
 for m in mm[1:]:parent[root(m)]=rr
sg={}
for j,p in enumerate(sources):sg.setdefault(root(next(iter(p.to_dict()))),[]).append(j)
tg={}
for j,p in enumerate(targets):
 for mon,co in p.to_dict().items():tg.setdefault(root(mon),{}).setdefault(j,{})[mon]=co
blocks=[(sg.get(rr,[]),sorted(td),[ctx.from_dict(td[j]) for j in sorted(td)]) for rr,td in tg.items()];blocks.sort(key=lambda a:len(a[0]));print('NATIVE_PRIMITIVE_BLOCKS','degree',degree,'sources',len(sources),'shapes',[(len(ii),jj) for ii,jj,pp in blocks],flush=True)
prime=1009;members=set(range(9));reports=[];started=time.monotonic()
for block,(ii,jj,pieces) in enumerate(blocks):
 if not ii:members.difference_update(jj);continue
 mons=sorted({m for k in ii for m in sources[k].to_dict()}|{m for p in pieces for m in p.to_dict()});mi={m:j for j,m in enumerate(mons)}
 def modrow(p):
  row=[0]*len(mons)
  for m,co in p.to_dict().items():row[mi[m]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
  return row
 print('NATIVE_GF_START',block,len(ii),len(mons),'seconds',round(time.monotonic()-started,2),flush=True)
 M=nmod_mat([modrow(sources[k]) for k in ii],prime);E,rank=M.rref();del M;piv=[next(j for j in range(E.ncols()) if E[k,j]) for k in range(rank)];T=[modrow(p) for p in pieces];coeff=nmod_mat([[rr[j] for j in piv]+[0]*(E.nrows()-rank) for rr in T],prime);rem=nmod_mat(T,prime)-coeff*E
 for k,j in enumerate(jj):
  if any(rem[k,l] for l in range(rem.ncols())):members.discard(j)
 reports.append({'sources':len(ii),'monomials':len(mons),'GF_rank':rank});print('NATIVE_GF_DONE',block,reports[-1],'remaining_members',sorted(members),'seconds',round(time.monotonic()-started,2),flush=True);del E,T,coeff,rem
print('NATIVE_PRIMITIVE_MEMBERS',sorted(members),flush=True)
report={'degree':degree,'modular_members':sorted(members),'GF_support_blocks':reports,'source_labels':labels,'primitive_input_metadata':json.load(open('work/1841_three_full_primitive_metadata.json')),'status':'discovery_only'}
if members:
 R,*_=ring(list(s.symbols('v:9'))+list(params),s.QQ)
 def poly(p):return R.from_dict({m:s.QQ.convert(co) for m,co in p.to_dict().items()})
 certificates=[]
 for block,(ii,jj,pieces) in enumerate(blocks):
  keep=[k for k,j in enumerate(jj) if j in members]
  if not keep:continue
  print('NATIVE_EXACT_BLOCK_START',block,len(ii),'targets',[jj[k] for k in keep],flush=True)
  ss=[poly(sources[k]) for k in ii];tt=[poly(pieces[k]) for k in keep];cert=certify_polynomial_span(ss,tt,max_primes=32,prefer_sparse=True);verify_polynomial_span(ss,tt,cert);certificates.append({'block':block,'source_indices':ii,'target_indices':[jj[k] for k in keep],'target_fragment_native_polynomials':[str(pieces[k]) for k in keep],'QQ_certificate':cert});print('NATIVE_EXACT_BLOCK_PASS',block,flush=True);del ss,tt
 report['exact_block_certificates']=certificates;report['status']='partial_global_QQ_identities_PASS';print('NATIVE_PRIMITIVE_EXACT_PASS',sorted(members),flush=True)
Path('work/1846_three_primitive_D'+str(degree)+'_span.json').write_text(json.dumps(report,indent=2,default=int)+'\n')
