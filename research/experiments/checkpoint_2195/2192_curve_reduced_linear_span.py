import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from flint import nmod_mat
from sympy.polys.rings import ring
from sympy.polys.modulargcd import _integer_rational_reconstruction
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_fixed_projection_kernel import PAIRS
from exact_polynomial_span_blocks import certify_polynomial_span_blocks
degree=int(sys.argv[1]);target_degree=int(sys.argv[2]);which=sys.argv[3];character=1 if which=='even'else-1;t=s.Symbol('t',real=True);rec=json.load(open('work/2191_curve_global_reduced_kernel.json'));N=s.Matrix([[s.sympify(co,locals={'t':t})for co in row]for row in rec['kernel']]);DIM=N.cols;sgn=[1,-1,1,1,-1,1,1,1,-1,1,-1,-1];vc=rec['new_coordinate_characters'];odd=[7]if which=='even'else[j for j,c in enumerate(vc)if c==-1]
for row,(i,j)in enumerate(PAIRS):
 for col in range(DIM):
  if N[row,col]:assert sgn[i]*sgn[j]==vc[col]
data=native_pfaffians(N,(t,),());R,*_=ring(list(s.symbols('v:'+str(DIM)))+[t],s.QQ);q=R.gens[-1]
def conv(pp):return R.from_dict({tuple(int(e)for e in mon):R.domain.convert(co)for mon,co in pp.to_dict().items()})
raw={};ratios=[]
for ix,pp in data['sources']:
 if not pp or s.prod(sgn[j]for j in ix)!=character:continue
 old=conv(pp);m=min(mon[-1]for mon in old);normalized=R.from_dict({mon[:-1]+(mon[-1]-m,):co for mon,co in old.items()});co=next(iter(normalized.values()));normalized=normalized/co;assert old==co*q**m*normalized
 if str(normalized)not in raw:raw[str(normalized)]=normalized;ratios.append({'t_exponent':m,'constant':str(co)})
P=conv(data['SS']);sources=[pp*q**e for e in range(degree+1)for pp in raw.values()];target_labels=[(j,e)for j in odd for e in range(target_degree+1)];targets=[P*R.gens[j]*q**e for j,e in target_labels];mons=sorted({m for pp in sources+targets for m in pp});mi={m:j for j,m in enumerate(mons)};prime=1000000007
print('GLOBAL_CURVE_LINEAR_INPUT',degree,len(raw),len(sources),len(mons),len(targets),flush=True)
def row(pp):
 out=[0]*len(mons)
 for mon,co in pp.items():out[mi[mon]]=int(co.numerator)*pow(int(co.denominator)%prime,-1,prime)%prime
 return out
E,rank=nmod_mat([row(pp)for pp in sources],prime).rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];TT=[row(pp)for pp in targets];coef=nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in TT],prime);rem=nmod_mat(TT,prime)-coef*E;XX,nullity=rem.transpose().nullspace();B=nmod_mat([[XX[j,k]for j in range(len(targets))]for k in range(nullity)],prime);BB,rr=B.rref();relations=[]
for k in range(rr):
 coeff=[_integer_rational_reconstruction(int(BB[k,j]),prime,s.ZZ)for j in range(len(targets))];assert all(c is not None for c in coeff);relations.append(sum((R.domain.convert(c)*R.gens[j]*q**e for c,(j,e)in zip(coeff,target_labels)),R.zero))
report={'scope':'Wholecurve t!=0 ONLY;rows normalized ONLY by verified QQ constants and powers of t. No other parameter factor inverted. GF until original QQ identity replay.','degree':degree,'original_odd_raw_count':len(raw),'source_count':len(sources),'source_t_unit_ratios':ratios,'modular_rank':rank,'relations':list(map(str,relations))};path=Path(f'work/2192_curve_reduced_linear_{which}_D{degree}_T{target_degree}.json');path.write_text(json.dumps(report,indent=2)+'\n');print('GLOBAL_CURVE_LINEAR_GF',rank,nullity,list(map(str,relations)),flush=True)
if relations:
 from sympy.polys.matrices import DomainMatrix as DM
 coeffrows=[]
 for L in relations:
  co=[s.Integer(0)]*DIM
  for mon,c in L.items():
   assert sum(mon[:DIM])==1
   j=next(j for j in range(DIM)if mon[j]);co[j]+=s.QQ.to_sympy(c)*t**mon[-1]
  coeffrows.append(co)
 MM=DM.from_Matrix(s.Matrix(coeffrows).T).convert_to(s.QQ.frac_field(t));_,independent=MM.rref();chosen=[relations[j]for j in independent]
 report['selected_polynomial_row_indices']=list(independent)
 try:report['QQ_witness']=certify_polynomial_span_blocks(sources,[P*L for L in chosen],max_primes=16);report['QQ_relations']=list(map(str,chosen));print('GLOBAL_CURVE_ORIGINAL_QQ_LINEAR_IDENTITIES_PASS',list(map(str,chosen)),flush=True)
 except Exception as error:report['QQ_unresolved']=type(error).__name__+':'+str(error)[-400:];print(report['QQ_unresolved'],flush=True)
 path.write_text(json.dumps(report,indent=2)+'\n')
