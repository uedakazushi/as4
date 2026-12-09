from pathlib import Path
import json,sys,time,itertools
from flint import fmpq_mpoly_ctx,fmpq_mat
sys.path.insert(0,'code')
from first_I_tzero_Szero_Hunit_exclusion import fresh_Szero_sources
st=time.monotonic();old,Q,Phi,P=fresh_Szero_sources('.');ctx=fmpq_mpoly_ctx.get(('r','s'));r,s=ctx.gens();mods=[r*r-2,s*s-3];zero=ctx.constant(0);one=ctx.constant(1)
def red(q):
 for m in mods:q=divmod(q,m)[1]
 return q
h=2+s;inv=2-s;u=26+15*s;uinv=(9-5*s)/18;assert red(h*inv)==one and red((u+1)*uinv)==one and red(h**3)==u
x=red((u+4)*inv/3);y=red((4*u+1)*inv*inv/3);f=red(3*r*u*uinv);assert x==y==5
im=[2*h,zero,-one,h,f,red(f*inv*inv),red(2*f*inv),red(2*h*(h+y)),x,y];assert all(not red(q.compose(*im))for q in Q+Phi);PP=red(P.compose(*im));assert PP==red(-96*u*(u-1)*uinv)
basis=[one,s,r,r*s];where={(0,0):0,(0,1):1,(1,0):2,(1,1):3};M=fmpq_mat(4,4)
for j,b in enumerate(basis):
 for m,c in red(PP*b).to_dict().items():M[where[m],j]=c
norm=M.det();assert norm
report={'status':'PASS_FRESH_ORIGINAL_KFAMILY_N5_AS_SEED_COORDINATES_AND_PUNIT','h':'2+s','s_square':3,'r_square':2,'x':str(x),'y':str(y),'normalized_V_model':[str(q)for q in im],'P':str(PP),'P_full_QQ_rank4_algebra_norm':str(norm),'all30_original_Q_Phi_zero':True,'all_r_and_s_conjugates_simultaneously_verified':True,'AS_uses_pinned_entire_original_n5_all8_candidate_AS_theorem':True,'seconds':time.monotonic()-st};Path('work/5345_Szero_K_n5_seed.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2),flush=True)
