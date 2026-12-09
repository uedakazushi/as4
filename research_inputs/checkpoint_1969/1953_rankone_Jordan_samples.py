import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
import scalar_quarter_fixed_projection_cas as CAS
from scalar_quarter_nonreduced_211_cas import replay as actual
chi=int(sys.argv[1]);a,b,c,d=Y;Q=[a*b,a*d,a*a+b*b,b*c,b*d+a*c,c*c-c*d+chi*a*a];D=reconstruct(Q);print('JORDAN_KERNEL',chi,D['kernel'].cols,flush=True)
def discovery(script,name,subdir,marker,timeout=60):
 old='if(reduce(poly(1),G)!=1){ERROR("Unit control");}';new='if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}';assert old in script
 rr=actual(script.replace(old,new),name,subdir,marker,timeout=timeout,return_stdout=True);out=rr.pop('stdout');rr['computed_unit']='IS_UNIT' in out
 if not rr['computed_unit']:rr['GB']=out.split('GB_BEGIN')[1].split('GB_END')[0]
 return rr
CAS.replay=discovery
try:r=CAS.necessary_chart(D,{},[],f'Jordan_chi{chi}','scalar_quarter_Kronecker_samples_discovery','JORDAN_FIXED_DISCOVERY_PASS',timeout=60);print('JORDAN_RESULT',chi,r['computed_unit'],len(r.get('GB','')),flush=True)
except Exception as e:r={'unresolved':type(e).__name__+':'+str(e)[-400:]};print('JORDAN_UNRESOLVED',chi,r,flush=True)
r.update({'chi':chi,'quadrics':list(map(str,Q)),'kernel_dimension':D['kernel'].cols,'free_rows':D['free_rows']});Path(f'work/1953_rankone_Jordan_chi{chi}.json').write_text(json.dumps(r,indent=2)+'\n')
