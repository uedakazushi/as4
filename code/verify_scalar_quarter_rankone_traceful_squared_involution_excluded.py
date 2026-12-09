"""Exclude all F0-lift objects on the entire squared diagonal curve."""
import json,math
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import PAIRS
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y
from sympy.polys.matrices import DomainMatrix
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_traceful_squared_involution_excluded';t=s.Symbol('t',real=True);a,b,c,d=Y;data0=reconstruct_unit_kernel([a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+t*d*d+a*a],(t,),(t,));free=[0,1,2,3,4,5,6,7,10,11,13,15];field=s.QQ.frac_field(t);minor=DomainMatrix.from_Matrix(data0['kernel'][free,:]).convert_to(field);assert s.factor(minor.det().as_expr())==16384/t**3
N=(data0['kernel']*minor.inv().to_Matrix()).applyfunc(s.cancel);assert N[free,:]==s.eye(12);assert (N*data0['kernel'][free,:]-data0['kernel']).applyfunc(s.cancel)==s.zeros(66,12);assert all(s.fraction(co)[1].is_number for co in N)
h=[1,-1,1,-1,-1,1,1,-1,-1,-1,-1,1];ch=[h[PAIRS[j][0]]*h[PAIRS[j][1]] for j in free];odd=[j for j,c in enumerate(ch) if c==-1];even=[j for j,c in enumerate(ch) if c==1];assert len(odd)==7
for row,(i,j) in enumerate(PAIRS):
 for col in range(12):
  if N[row,col]:assert h[i]*h[j]==ch[col]
evenN=N.copy()
for j in odd:evenN[:,j]=s.zeros(66,1)
assert not native_pfaffians(evenN,(t,),())['SS']
for j in even:N[:,j]=s.zeros(66,1)
data=native_pfaffians(N,(t,),());assert data['unit_denominator_exponents']==[0];raw=[pp for ix,pp in data['sources'] if pp];P=data['SS'];v=data['context'].gens();hvar=s.Symbol('h');variables=[s.Symbol('v'+str(j)) for j in odd]+[t,hvar]
def fmt(pp):
 dd=pp.to_dict();den=math.lcm(*[int(c.denominator) for c in dd.values()]);return str(pp*den)
polys={}
for pp in raw:
 co=next(iter(pp.to_dict().values()));monic=pp/co;polys[str(monic)]=pp
script='ring scalarQuarterRing=0,('+','.join(map(str,variables))+'),dp;\nideal I='+','.join(fmt(pp) for pp in polys.values())+',h*t*('+fmt(P)+')-1;\n'
script+='ideal G=slimgb(I);ideal RI=reduce(I,G);for(int i=1;i<=ncols(RI);i++){if(RI[i]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)!=0){ERROR("Unitcontrol");}print("SQUARED_FODD_GLOBAL_QQ_UNIT_PASS");quit;\n'
unit=replay(script,'all_t_nonzero_Fodd_QQ_unit',SLUG,'SQUARED_FODD_GLOBAL_QQ_UNIT_PASS',timeout=60)
report={'status':'PASS','scope':'ENTIRE q=c²+t*d²+a² curve overU0minus, t!=0,whoseF0=diag(1,1,-1,-1) lifts to a graded automorphism;includesD1anddiagonalscalar/tracelessendpointvalues.','conclusion':'No rank-six cyclic candidate in the F0-odd eigenspace at anyt!=0. F0-evenSSPfidenticallyzero. Hence no AS4 objects with the natural F0 lift anywhere on this curve.',
 'full_uniform_kernel_dimension':12,'compact_free_rows':free,'compact_minor':'16384/t³','kernel_polynomial':True,'full_eigencharacters':ch,'odd_coordinates':odd,'even_coordinates':even,
 'strict_QQ_unit':unit,'original_Pf_generator_count':len(polys),'saturation':'h*t*P-1,onlytandP inverted;no t+/-1 or anyotherparameterfactor excluded.',
 'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['F0-liftinghypothesisnotremoved;generalD1stillopen.','Otherprojectionpencils/rankdrops/onepoint/fatdouble/empty/globalclassification/auditsremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ALL_SQUARED_DIAGONAL_F0_LIFTS_EXCLUDED_ALL_t_NONZERO',flush=True)
