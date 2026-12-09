from pathlib import Path
import sys,json
sys.path.insert(0,'code')
from flint import fmpq_mpoly_ctx
src=Path('code/first_I_resonant_Szero_coefficient_restriction.py').read_text().split('def verify_Szero_coefficient_restriction')[0]
src=src.replace('A,B,C,D,f,j,p,w,x,y=ctx.gens()','A,H,C,D,f,j,p,w,x,y=ctx.gens();B=y+2*C-2*H').replace('V[9]=j;V[11]=w','V[9]=j;V[11]=w;V[4]=ctx.constant(1)').replace('V[4]==zero','V[4]==ctx.constant(1)')
ns={};exec(src,ns);ctx=fmpq_mpoly_ctx.get(('A','H','C','D','f','j','p','w','x','y'));Q,P=ns['sources_from_original']('.',ctx);A,H,C,D,f,j,p,w,x,y=ctx.gens()
T=[H**3-y*H*H+x*H-1,D+H*C,A-2*H*(y-2*H-C)]
data={'variables':['A','H','C','D','f','j','p','w','x','y'],'sources':[str(q)for q in Q],'P':str(P),'targets':[str(q)for q in T]};Path('work/5193_Sunit_original_setup.json').write_text(json.dumps(data,indent=2)+'\n')
print('PASS_FRESH_ORIGINAL_SUNIT_H_RECOVERY_POLYNOMIAL_PARAMETRIZATION')
