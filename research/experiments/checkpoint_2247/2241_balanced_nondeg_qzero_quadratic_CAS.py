import sys,json,itertools,math
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
records=json.load(open('work/2239_balanced_nondeg_degree_five_span.json'));assert len(records['records'])==6 and all('QQ_witness'in r for r in records['records']);targets=[q for r in records['records']for q in r['quadratic_relations']];x,y=s.symbols('x y',real=True);rec=json.load(open('work/2234_balanced_nondeg_vzero_compact.json'));N=s.Matrix([[s.sympify(co,locals={'x':x,'y':y}).subs({x:0,y:0})for co in row]for row in rec['kernel']]);data=native_pfaffians(N,(x,),())
def fmt(pp):
 if not pp:return'0'
 den=math.lcm(*[int(co.denominator)for co in pp.to_dict().values()]);return str(pp*den)
vars=list(s.symbols('v:12'))+[s.Symbol('h')]
def fmt_sym(expr):return str(s.Poly(s.sympify(expr),*vars,domain=s.QQ).clear_denoms()[1].as_expr()).replace('**','^')
raw=[data['pfaffian'](tuple(range(6))+(j,k))for j,k in itertools.combinations(range(6,12),2)];P=data['SS'];script='ring balancedQzeroQuadraticsRing=0,('+','.join(map(str,vars))+'),dp;\nideal I='+','.join([fmt(pp)for pp in raw if pp]+[fmt_sym(q)for q in targets])+',h*('+fmt(P)+')-1;\nideal G=slimgb(I);ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}print("BALANCED_NONDEG_QZERO_ORIGINAL_QUADRATICS_QQ_PASS");quit;\n';Path('work/2241_balanced_nondeg_qzero_quadratic.sing').write_text(script);print('START_ORIGINAL_QUADRATIC_REDUCED_QQ',len(targets),flush=True)
try:
 rr=replay(script,'balanced_nondeg_qzero_with_quadratic_laws_QQ','scalar_quarter_Kronecker_samples_discovery','BALANCED_NONDEG_QZERO_ORIGINAL_QUADRATICS_QQ_PASS',timeout=60,return_stdout=True);txt=rr.pop('stdout');rr['unit']='IS_UNIT'in txt;rr['output']=txt;print(txt[-20000:],flush=True)
except Exception as er:rr={'status':'UNRESOLVED','reason':type(er).__name__+':'+str(er)[-400:]};print(rr,flush=True)
Path('work/2241_balanced_nondeg_qzero_quadratic_CAS.json').write_text(json.dumps(rr,indent=2)+'\n')
