import sys,json,math,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_native_pfaffians import native_pfaffians
from scalar_quarter_nonreduced_211_cas import replay
kind=sys.argv[1] if len(sys.argv)>1 else 'GF';char=0 if kind=='QQ' else 1009;t=s.Symbol('t',real=True);old=json.load(open('work/2133_unbalanced_double_main_compact.json'));N=s.Matrix([[s.sympify(co,locals={'t':t}).subs(t,1)for co in row]for row in old['kernel']]);report=json.load(open('work/2183_curve_t1_linear_necessity.json'));assert report['QQ_witness']['status']=='PASS';v=s.symbols('v:12');linear=[s.sympify(co,locals={str(x):x for x in v})for co in report['linear_relations']];A=s.linear_eq_to_matrix(linear,v)[0];B=s.Matrix.hstack(*A.nullspace());assert B.shape==(12,10) and A*B==s.zeros(2,10);N=N*B;dummy=s.Symbol('dummy');data=native_pfaffians(N,(dummy,),());P=data['SS'];raw=[data['pfaffian'](tuple(range(6))+(j,k))for j,k in itertools.combinations(range(6,12),2)]
def fmt(pp):
 dd=pp.to_dict();assert all(not mon[-1]for mon in dd);den=math.lcm(*[int(co.denominator)for co in dd.values()]);return str(pp*den)
script='ring curveReducedRing='+str(char)+',('+','.join('v'+str(j)for j in range(10))+',h),dp;\nideal I='+','.join(fmt(pp)for pp in raw if pp)+',h*('+fmt(P)+')-1;\nideal G=slimgb(I);ideal RI=reduce(I,G);for(int j=1;j<=ncols(RI);j++){if(RI[j]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}print("CURVE_T1_REDUCED_DISCOVERY_PASS");quit;\n';Path('work/2186_curve_t1_reduced_'+kind+'.sing').write_text(script);print('REDUCED_T1_INPUT',kind,len(script),flush=True)
try:
 r=replay(script,'curve_t1_two_linear_reduced_'+kind,'scalar_quarter_Kronecker_samples_discovery','CURVE_T1_REDUCED_DISCOVERY_PASS',timeout=30,return_stdout=True);txt=r.pop('stdout');r['unit']='IS_UNIT' in txt;r['output']=txt;print('REDUCED_T1_RESULT',kind,txt[-3500:],flush=True)
except Exception as error:r={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-350:]};print(r,flush=True)
r['field']=kind;r['scope']='Onlyfixedt=1aftertwoORIGINALQQnecessarylinearconditions;GFremainsdiscoveryonly. NewvariablesaretheorderednullspacebasisB,notold12coordinates.';r['basis_to_original']=B.tolist();Path('work/2186_curve_t1_reduced_'+kind+'.json').write_text(json.dumps(r,indent=2,default=str)+'\n')
