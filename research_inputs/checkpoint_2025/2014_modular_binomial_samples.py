import sys,json
sys.path.insert(0,'code')
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
import scalar_quarter_fixed_projection_cas as CAS
from scalar_quarter_nonreduced_211_cas import replay as actual
chi=int(sys.argv[1]);tau=int(sys.argv[2]);a,b,c,d=Y;Q=[a*a,b*b,a*c-a*d,a*c-b*c,tau*a*c-b*d,c*d+chi*a*b];D=reconstruct(Q);print('BINOMIAL_FIXED_KERNEL',chi,tau,D['kernel'].cols,D['free_rows'],flush=True)
def discovery(script,name,subdir,marker,timeout=60):
 old='if(reduce(poly(1),G)!=1){ERROR("Unit control");}';new='if(reduce(poly(1),G)==0){print("IS_UNIT");}else{print("GB_BEGIN");print(G);print("GB_END");}';assert old in script
 r=actual(script.replace(old,new).replace('ring r=0,','ring r=1009,'),name,subdir,marker,timeout=timeout,return_stdout=True);out=r.pop('stdout');r['computed_unit']='IS_UNIT' in out
 if not r['computed_unit']:r['GB']=out.split('GB_BEGIN')[1].split('GB_END')[0]
 return r
CAS.replay=discovery
try:r=CAS.necessary_chart(D,{},[],f'binomial_chi{chi}_tau{tau}','scalar_quarter_Kronecker_samples_discovery','BINOMIAL_FIXED_DISCOVERY_PASS',timeout=60);print('BINOMIAL_RESULT',chi,tau,r['computed_unit'],len(r.get('GB','')),r.get('GB','')[-600:],flush=True)
except Exception as e:r={'unresolved':type(e).__name__+':'+str(e)[-400:]};print('BINOMIAL_UNRESOLVED',chi,tau,r,flush=True)
r.update({'chi':chi,'tau':tau,'quadrics':list(map(str,Q)),'kernel_dimension':D['kernel'].cols,'free_rows':D['free_rows'],'SS':str(s.factor(D['SS_Pfaffian'])),'scope':'Onlythisfixedbinomialprojectionorbit;globalparameterconclusionnotyetclaimed.'});Path(f'work/2014_modular_binomial_chi{chi}_tau{tau}.json').write_text(json.dumps(r,indent=2)+'\n')
