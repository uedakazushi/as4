"""Fresh original global columns, Laurent descent and integer export without caches.
Only constant column rescalings are read as literals; every resulting coefficient
is recomputed from the pinned original kernel and necessary quadrics.
"""
from pathlib import Path
import json,gzip,itertools,functools,struct,time,sys
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
st=time.monotonic();root=Path.cwd();family=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));quad=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'));lit=json.loads(gzip.decompress(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_unconditional_generic_exhaustion_descent_literal.json.gz').read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(j) for j in range(12))+('x','y','t'),ordering='lex');variables=ctx.gens();v=variables[:12];x,y,t=variables[12:];zero=ctx.constant(0);one=ctx.constant(1);N=[[fmpq_mpoly(c,ctx) for c in row] for row in family['global_kernel_numerator']];assert all(N[family['compact_free_rows'][i]][j]==(one if i==j else zero) for i in range(12) for j in range(12));C=[[zero for j in range(12)] for i in range(12)]
weights=lit['mu6_weights'];a=lit['V_x_powers'];b=lit['V_t_powers'];ac=lit['character_x_roots'];bc=lit['character_t_roots'];frame=[5,1,0,3,2,4,5,2,1,1,0,3]
for row,(i,j) in enumerate(itertools.combinations(range(12),2)):
 C[i][j]=sum((N[row][k]*v[k] for k in range(12)),zero);C[j][i]=-C[i][j]
 for k,poly in enumerate(N[row]):
  for ex in poly.monoms():assert (2*ex[12]+4*ex[13]+3*ex[14]+weights[k]-frame[i]-frame[j])%6==0
@functools.cache
def pf(ix):
 if not ix:return one
 return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:]) for j in range(1,len(ix))),zero)
Q=[fmpq_mpoly(s,ctx) for s in quad['known_six_quadrics']+[r['quadric'] for r in quad['records']]+[quad['reflected_quadric']]];assert len(Q)==15;P=pf(tuple(range(6)));L=[sum((fmpq_mpoly(c,ctx)*v[j] for j,c in enumerate(row)),zero) for row in family['linear_rows']];reflection=json.load(open(quad['parent_six_input']));JV=[sum((fmpq_mpoly(c,ctx)*v[j] for j,c in enumerate(row)),zero) for row in reflection['reflection_T']];assert P.compose(*JV,y,x,t)==P and L[2].compose(*JV,y,x,t)==L[0]/2
sources=[q*v[i]*v[j] for q in Q for i in range(12) for j in range(i,12)]+[pf(ix) for ix in itertools.combinations(range(12),8)];assert len(sources)==1665;print('FRESH_ORIGINAL_ALL1665_COLUMNS_THREE_TARGETS_AND_REFLECTION',time.monotonic()-st,flush=True)
path=Path(sys.argv[1] if len(sys.argv)>1 else 'work/4697_fresh_original_invariant_ZZ.bin');countcoeff=0;records=[]
with path.open('wb') as f:
 f.write(struct.pack('<IIII',0x4153344B,0,1665,2));ci=0
 for key,poly in enumerate(sources+[P*q for q in L]):
  if key==1665:continue
  items=[];char=None
  for ex,c in poly.to_dict().items():
   wt=(sum(weights[j]*ex[j] for j in range(12))+2*ex[12]+4*ex[13]+3*ex[14])%6
   if char is None:char=wt
   assert char==wt
   A=ex[12]-ex[13]+sum(a[j]*ex[j] for j in range(12));B=ex[14]+sum(b[j]*ex[j] for j in range(12));assert (A-ac[char])%3==0 and (B-bc[char])%2==0
   inv=(ex[13],(A-ac[char])//3,(B-bc[char])//2);row=sum(ex[j]<<(4*j) for j in range(12));items.append((row,inv,c))
  assert items;mins=tuple(min(ex[j] for row,ex,c in items) for j in range(3));meta={'source_key':key,'character':int(char),'removed_invariant_monomial':list(map(int,mins)),'root_scaling':[ac[char],bc[char]]};assert meta==lit['Laurent_descent_column_data'][ci];assert key==lit['column_keys'][ci];ratio=fmpq(lit['nonzero_rational_column_scalings'][ci]);assert ratio;groups={}
  for row,ex,c in items:
   ee=tuple(int(ex[j]-mins[j]) for j in range(3));assert all(0<=e<256 for e in ee);packed=ee[0]|ee[1]<<8|ee[2]<<16;co=ratio*c;assert co.denominator==1;dd=groups.setdefault(row,{});dd[packed]=dd.get(packed,0)+int(co)
  groups={row:{m:c for m,c in dd.items() if c} for row,dd in groups.items()};groups={row:dd for row,dd in groups.items() if dd};f.write(struct.pack('<II',key,len(groups)))
  for row,dd in sorted(groups.items()):
   f.write(struct.pack('<QI',row,len(dd)))
   for mon,co in sorted(dd.items()):text=str(co).encode();f.write(struct.pack('<II',mon,len(text)));f.write(text);countcoeff+=1
  ci+=1
  if ci%250==0:print('FRESH_ORIGINAL_INTEGER_DESCENT_EXPORTED',ci,countcoeff,time.monotonic()-st,flush=True)
 assert ci==1667
report={'status':'PASS_FRESH_ORIGINAL_ALL1665_SOURCES_TWO_TARGETS_INTEGER_DESCENT_NO_CACHES','source_columns':1665,'target_keys':[1666,1667],'all_original_linear_targets_defined':3,'all_N_mu6_weights':True,'all_column_Laurent_descent':True,'reflection_P_fixed_and_L2_to_L0_half':True,'all_integer_coefficients':countcoeff,'seconds':time.monotonic()-st};path.with_suffix('.source_report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],report['seconds'],flush=True)
