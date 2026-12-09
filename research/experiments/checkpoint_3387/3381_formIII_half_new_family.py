from pathlib import Path
prefix=Path('work/3294_formIII_generic_field_GB.py').read_text().split('nn=native_pfaffians')[0];exec(compile(prefix,'original_kernel_half_candidate','exec'))
from scalar_quarter_fixed_projection_kernel import PAIRS
meta=json.loads(Path('work/3380_formIII_half_plus_plane_CAS.json').read_text());Z=s.Matrix([[s.sympify(c)for c in row]for row in meta['kernel_map']]);rho=s.Symbol('rho');free=s.Matrix([2-4*rho,-2,0,rho,s.Rational(1,2),0,s.Rational(3,4),1,s.Rational(1,2)]);v=(Z*free).applyfunc(s.cancel);Nhalf=N.subs(ell,s.Rational(1,2));C=s.zeros(12)
for co,(i,j)in zip(Nhalf*v,PAIRS):C[i,j]=co;C[j,i]=-co
CC=s.Matrix([[s.Poly(c,rho,domain=s.QQ).as_expr()for c in row]for row in C.tolist()]);cols=s.Matrix([[CC[i,j]for k in [0]]for i,j in PAIRS]);nn=native_pfaffians(cols,(rho,),());g=nn['context'].gens();subs=list(g);subs[0]=nn['context'].constant(1);pf=[p.compose(*subs)for ix,p in nn['sources']];assert not any(pf);P=nn['SS'].compose(*subs);Pv=s.factor(s.sympify(str(P),locals={'rho':rho}));print('EXACT_HALF_NEW_WEAK_FAMILY','v',list(v),'P',Pv,time.monotonic()-start,flush=True)
A=C[:6,:6];B=C[:6,6:];X=(-B.T*A.inv()).applyfunc(s.cancel)
rec={'status':'EXACT_QQ_ORIGINAL_HALF_NEW_PUNIT_FAMILY_NOT_AS_OR_EXHAUSTION_YET','lambda':'1/2','rho':'rho','v':list(map(str,v)),'P':str(Pv),'all495_original_Pf_zero':True,'normalized_SS_to_wedge_graph':[[str(s.factor(c))for c in row]for row in X.tolist()],'seconds':time.monotonic()-start};Path('work/3381_formIII_half_new_family.json').write_text(json.dumps(rec,indent=2,default=int)+'\n')
