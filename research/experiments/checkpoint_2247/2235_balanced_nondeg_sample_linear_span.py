import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from flint import nmod_mat
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span_blocks import certify_polynomial_span_blocks
records=[]
for name,vals in [('vzero',(0,0)),('vzero',(1,1)),('vone',(0,0,0,0)),('vone',(1,2,1,2))]:
 rec=json.load(open('work/2234_balanced_nondeg_'+name+'_compact.json'));par=s.symbols(' '.join(rec['parameters']),real=True);ll=dict(zip(rec['parameters'],par));N=s.Matrix([[s.sympify(co,locals=ll).subs(dict(zip(par,vals)))for co in row]for row in rec['kernel']]);dummy=s.Symbol('dummy',real=True);native=native_pfaffians(N,(dummy,),());R,*_=ring(s.symbols('v:12'),s.QQ)
 def conv(pp):
  dd={}
  for mon,co in pp.to_dict().items():assert not mon[-1];dd[tuple(int(e)for e in mon[:12])]=s.QQ.convert(co)
  return R.from_dict(dd)
 raw={}
 for ix,pp in native['sources']:
  if pp:q=conv(pp);q=q/next(iter(q.values()));raw[str(q)]=q
 sources=list(raw.values());P=conv(native['SS']);targets=[P*v for v in R.gens];prime=1000000007;mons=sorted({m for pp in sources+targets for m in pp});mi={m:j for j,m in enumerate(mons)}
 def row(pp):
  out=[0]*len(mons)
  for mon,co in pp.items():out[mi[mon]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
  return out
 print('SAMPLE_INPUT',name,vals,len(sources),len(mons),'Pterms',len(P),flush=True);E,rank=nmod_mat([row(pp)for pp in sources],prime).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];TT=[row(pp)for pp in targets];coeff=nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in TT],prime);rem=nmod_mat(TT,prime)-coeff*E;X,nullity=rem.transpose().nullspace();B=nmod_mat([[X[j,k]for j in range(12)]for k in range(nullity)],prime);BB,rr=B.rref();relations=[]
 for k in range(rr):
  co=[_integer_rational_reconstruction(int(BB[k,j]),prime,s.ZZ)for j in range(12)];assert all(c is not None for c in co);relations.append(sum((R.domain.convert(c)*R.gens[j]for j,c in enumerate(co)),R.zero))
 print('SAMPLE_LINEAR_DISCOVERY',name,vals,rank,nullity,list(map(str,relations)),flush=True);report={'scope':'Fixedsampleonly;GFdiscoveryuntiloriginalQQreplay','chart':name,'parameters':list(vals),'GF_source_rank':rank,'linear_relations':list(map(str,relations)),'source_count':len(sources)}
 if relations:
  try:report['QQ_witness']=certify_polynomial_span_blocks(sources,[P*L for L in relations],max_primes=16);print('SAMPLE_ORIGINAL_QQ_LINEAR_PASS',name,vals,flush=True)
  except Exception as error:report['QQ_unresolved']=type(error).__name__+':'+str(error)[-400:];print(report['QQ_unresolved'],flush=True)
 records.append(report);Path('work/2235_balanced_nondeg_sample_linear_span.json').write_text(json.dumps(records,indent=2)+'\n')
