import sys,json,itertools
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_nonreduced_211_cas import replay
a,b,c,d=Y;D=reconstruct([a*c,a*d,b*d-a*a,c*d-a*b,d*d,b*b+c*c]);R=D['polynomial_ring'];v=D['symbols'];h=s.Symbol('h');variables=list(v)+[h]
def fmt(pp):return s.sstr(s.Poly(pp.as_expr() if hasattr(pp,'as_expr') else pp,*variables,domain=s.QQ).clear_denoms()[1].as_expr()).replace('**','^')
raw=[D['pfaffian_function'](tuple(range(6))+(j,k)) for j,k in itertools.combinations(range(6,12),2)];script='ring scalarQuarterRing=0,('+','.join(map(str,variables))+'),dp;\nideal I='+','.join(fmt(pp) for pp in raw if pp)+','+fmt(h*D['SS_Pfaffian']-1)+';\nideal G=slimgb(I);ideal RI=reduce(I,G);for(int i=1;i<=ncols(RI);i++){if(RI[i]!=0){ERROR("Originalsource");}}if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}print("U3_SECOND_SCHUR_QQ_DISCOVERY_PASS");quit;\n'
Path('work/2127_unbalanced_triple_second_Schur.sing').write_text(script)
try:
 rr=replay(script,'unbalanced_triple_second_Schur_QQ','scalar_quarter_Kronecker_samples_discovery','U3_SECOND_SCHUR_QQ_DISCOVERY_PASS',timeout=40,return_stdout=True);out=rr.pop('stdout');rr['unit']='IS_UNIT' in out;rr['output']=out;print('U3_SECOND',out[-2500:],flush=True)
except Exception as error:rr={'status':'UNRESOLVED','reason':type(error).__name__+':'+str(error)[-400:]};print(rr,flush=True)
Path('work/2127_unbalanced_triple_second_Schur.json').write_text(json.dumps(rr,indent=2)+'\n')
