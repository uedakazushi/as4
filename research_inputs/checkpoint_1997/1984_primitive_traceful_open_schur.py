import sys,json,math
sys.path.insert(0,'code')
from pathlib import Path
from itertools import combinations
from functools import lru_cache
import sympy as s
from flint import fmpq,fmpq_mpoly_ctx
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_nonreduced_211_cas import replay
kind=sys.argv[1];param=s.Symbol('t' if kind=='old' else'r',real=True);path='work/1943_traceful_compact_chi1.json' if kind=='old' else'work/1981_trace_normalized_kernel.json';rec=json.load(open(path));N=s.Matrix([[s.sympify(co,locals={str(param):param}) for co in row] for row in rec['kernel']]);active=[0,2,3,4,6,7,9,10,11];names=['v'+str(j) for j in active]+[str(param),'h'];ctx=fmpq_mpoly_ctx.get(tuple(names),ordering='lex');gg=ctx.gens();p=gg[9];hh=gg[10];F=s.QQ.frac_field(param);coeffs=[[F.from_sympy(co) for co in row] for row in N.tolist()];clear=0
for row in coeffs:
 for co in row:
  assert len(co.denom)==1;mon,dc=next(iter(co.denom.items()));clear=max(clear,mon[0])
C=[[ctx.constant(0) for j in range(12)] for i in range(12)]
for row,(i,j) in enumerate(PAIRS):
 terms={}
 for col,co in enumerate(coeffs[row]):
  if col in [5,8]:continue
  monD,dc=next(iter(co.denom.items()))
  for monP,nc in co.numer.items():
   ex=[0]*11
   if col!=1:ex[active.index(col)]=1
   ex[9]=monP[0]+clear-monD[0];assert ex[9]>=0;value=nc/dc;key=tuple(ex);terms[key]=terms.get(key,fmpq(0))+fmpq(int(value.numerator),int(value.denominator))
 C[i][j]=ctx.from_dict(terms);C[j][i]=-C[i][j]
assert C[0][2]==p**clear
@lru_cache(None)
def pf(ix):
 if not ix:return ctx.constant(1)
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),ctx.constant(0))
known=p*(p-1)*(p+1) if kind=='old' else p*(p-1)*(p-2);raw=[pf(tuple(range(6))+(i,j)) for i,j in combinations(range(6,12),2)];rawSS=pf(tuple(range(6)));removed=[]
def primitive(pp):
 original=pp;factor=ctx.constant(1)
 while pp:
  divisor=pp.gcd(known)
  if divisor.total_degree()==0:break
  pp=pp//divisor;factor*=divisor
 assert pp*factor==original;removed.append(str(factor));return pp
borders=[primitive(pp) for pp in raw if pp];P=primitive(rawSS);sat=hh*known*P-1

def fmt(pp):
 den=1
 for co in pp.to_dict().values():den=math.lcm(den,int(co.denominator))
 value=pp*den;assert all(int(co.denominator)==1 for co in value.to_dict().values());return str(value)
script='ring scalarQuarterRing=0,('+','.join(names)+'),dp;\nideal I='+','.join(map(fmt,borders+[sat]))+';\n';script+='ideal G=slimgb(I);if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Original primitive equation");}}print("PRIMITIVE_TRACEFUL_OPEN_DISCOVERY_PASS");quit;\n';Path(f'work/1984_primitive_open_{kind}.sing').write_text(script);print('PRIMITIVE_INPUT_READY',kind,'Cclear',clear,'removed',removed,'termsraw',sum(len(pp.to_dict()) for pp in raw),'termsprimitive',sum(len(pp.to_dict()) for pp in borders),'bytes',len(script),flush=True)
try:
 out=replay(script,'primitive_traceful_open_'+kind,'scalar_quarter_Kronecker_samples_discovery','PRIMITIVE_TRACEFUL_OPEN_DISCOVERY_PASS',timeout=90,return_stdout=True);stdout=out.pop('stdout');out['computed_unit']='IS_UNIT' in stdout
 if not out['computed_unit']:out['GB']=stdout.split('GB_BEGIN')[1].split('GB_END')[0]
 print('PRIMITIVE_RESULT',kind,out['computed_unit'],len(out.get('GB','')),flush=True)
except Exception as e:out={'unresolved':type(e).__name__+':'+str(e)[-500:]};print('PRIMITIVE_UNRESOLVED',kind,out,flush=True)
out.update({'kind':kind,'known_parameter_units':str(known),'C_denominator_clear_exponent':clear,'removed_known_unit_contents':removed,'scope':'Full normalizedcandidatechart;QQunitwouldexcludegenericD1only,S1andtracelessboundariesmustbehandledbytheirexistingcertificates. Nootherparameterfactorsdivided.'});Path(f'work/1984_primitive_open_{kind}.json').write_text(json.dumps(out,indent=2)+'\n')
