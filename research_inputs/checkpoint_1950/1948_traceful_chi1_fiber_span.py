import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from flint import nmod_mat
from sympy.polys.rings import ring
from scalar_quarter_native_pfaffians import native_pfaffians
from exact_polynomial_span import certify_polynomial_span
rec=json.load(open('work/1943_traceful_compact_chi1.json'));t=s.Symbol('t',real=True);N=s.Matrix([[s.sympify(co,locals={'t':t}).subs(t,2) for co in row] for row in rec['kernel']]);D=native_pfaffians(N,(t,),());
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
a,b,c,d=Y;direct=reconstruct([a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+2*d*d+a*a]);assert N==direct['kernel'];DR=direct['polynomial_ring'];assert D['unit_denominator_exponents']==[0]
for ix,pp in D['sources']:
 assert DR.from_dict({mon[:-1]:s.QQ.convert(co) for mon,co in pp.to_dict().items()})==direct['pfaffian_function'](ix)
print('INDEPENDENT_N12_ALL495_NATIVE_PFAFFIAN_CONTROLS_PASS',flush=True)
ctx=D['context'];gens=ctx.gens();sources=[p for ix,p in D['sources'] if p];targets=[D['SS']*gens[j] for j in range(12)];mons=sorted({m for p in sources+targets for m in p.monoms()});idx={m:j for j,m in enumerate(mons)};prime=1009

def dense(p):
 row=[0]*len(mons)
 for mon,co in p.to_dict().items():row[idx[mon]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
 return row
M=nmod_mat([dense(p) for p in sources],prime);E,rank=M.rref();del M;rows=[[int(c) for c in row] for row in E.tolist()[:rank]];del E;piv=[next(j for j,c in enumerate(row) if c) for row in rows];members=[]
for j,target in enumerate(targets):
 rem=dense(target)
 for pivot,row in zip(piv,rows):
  co=rem[pivot]
  if co:rem=[(a-co*b)%prime for a,b in zip(rem,row)]
 if not any(rem):members.append(j)
print('GF_COEFFICIENT_SPAN',len(sources),'monomials',len(mons),'rank',rank,'Pvi_members',members,flush=True);report={'scope':'GF1009fiberdiscoveryONLY','source_count':len(sources),'rank':rank,'members':members}
if members:
 R,*_=ring(list(s.symbols('v:12'))+[t],s.QQ)
 def convert(p):return R.from_dict({m:s.QQ.convert(co) for m,co in p.to_dict().items()})
 try:report['exact_QQ']=certify_polynomial_span(list(map(convert,sources)),[convert(targets[j]) for j in members],max_primes=14,prefer_sparse=True)
 except Exception as e:report['QQ_unresolved']=str(e)
Path('work/1948_traceful_chi1_t2_span.json').write_text(json.dumps(report,indent=2)+'\n')
