from pathlib import Path
import sys,json,gzip,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,'code')
from first_I_resonant_Szero_coefficient_restriction import sources_from_original
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_resonant_Szero_coefficient_restriction.json'));lit=json.loads(gzip.decompress(Path(D['identity_literals']).read_bytes()));ctx=fmpq_mpoly_ctx.get(tuple(lit['variables']));A,B,C,D,f,j,p,w,x,y=ctx.gens();raw,P=sources_from_original('.',ctx);G=raw[-1];sources=[fmpq_mpoly(q.replace("**","^"),ctx)for q in lit['sources']];coef=[fmpq_mpoly(q.replace("**","^"),ctx)for q in lit['coefficients']];total=sum((q*a for q,a in zip(sources,coef)),ctx.constant(0));Q,rem=divmod(total-w*w*P*(x*y-17)*(x*y-33),G);assert not rem
images=[A,2*C,C,D,f,j,p,w,x,y];H0=lambda q:q.compose(*images);K=16*x**3+16*y**3-3*x*x*y*y-90*x*y+125
res=H0(Q+2*w*w*P);answer=H0(total+w*w*P*K)
print('H0_GAMMA_QUOTIENT_PLUS_2W2P',len(res),str(res)[:500],flush=True);print('GLOBAL_W2P_K_RESIDUAL',len(answer),time.monotonic()-st,flush=True)
Path('work/5327_Hzero_global_K_probe.json').write_text(json.dumps({'quotient_plus_2w2P_H0_zero':not bool(res),'global_W2P_K_identity_zero':not bool(answer),'quotient_residual':str(res),'seconds':time.monotonic()-st},indent=2)+'\n')
