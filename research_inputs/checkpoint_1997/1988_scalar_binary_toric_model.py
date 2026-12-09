import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from verify_cy_three_commutators_reduction import tensor_quad
import scalar_quarter_fixed_projection_cas as CAS
from scalar_quarter_nonreduced_211_cas import replay as actual
a,b,c,d=Y;U=[a*a,b*b,a*c,b*d,a*d-b*c,c*d];old=[a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+d*d];sub={a:(a+b)/2,b:(a-b)/(2*s.I),c:(c+d)/2,d:(c-d)/(2*s.I)}
A=s.Matrix.hstack(*[tensor_quad(q) for q in U]);B=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(sub,simultaneous=True))) for q in old]);assert A.rank()==B.rank()==A.row_join(B).rank()==6
D=reconstruct(U);print('TORIC_S0_KERNEL',D['kernel'].cols,D['free_rows'],'SS',s.factor(D['SS_Pfaffian']),flush=True)
def discovery(script,name,subdir,marker,timeout=60):
 old='if(reduce(poly(1),G)!=1){ERROR("Unit control");}';new='if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}';assert old in script
 rr=actual(script.replace(old,new),name,subdir,marker,timeout=timeout,return_stdout=True);out=rr.pop('stdout');rr['computed_unit']='IS_UNIT' in out
 if not rr['computed_unit']:rr['GB']=out.split('GB_BEGIN')[1].split('GB_END')[0]
 return rr
CAS.replay=discovery
try:r=CAS.necessary_chart(D,{},[],'scalar_binary_toric_S0','scalar_quarter_Kronecker_samples_discovery','TORIC_S0_FIXED_DISCOVERY_PASS',timeout=60);print('TORIC_S0_RESULT',r['computed_unit'],len(r.get('GB','')),flush=True)
except Exception as e:r={'unresolved':type(e).__name__+':'+str(e)[-500:]};print('TORIC_S0_UNRESOLVED',r,flush=True)
r.update({'quadric_projection':list(map(str,U)),'full_kernel_dimension':D['kernel'].cols,'free_rows':D['free_rows'],'SS':str(s.factor(D['SS_Pfaffian'])),'scope':'FullfixedS0projection(standardbinomialtoriccoordinates);ASclassificationnotyetclaimed.'});Path('work/1988_scalar_binary_toric_model.json').write_text(json.dumps(r,indent=2)+'\n')
