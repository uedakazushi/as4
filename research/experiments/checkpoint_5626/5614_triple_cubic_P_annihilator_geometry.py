from pathlib import Path
exec(Path('work/5613_triple_cubic_P_linear_annihilator_probe.py').read_text().split('A=nmod_mat')[0])
from flint import nmod_mpoly_ctx,nmod_mpoly
A=nmod_mat([ev(q)for q in sources],p);R,r=A.rref();print('SOURCE_RREF',r,time.monotonic()-st,flush=True);piv=[next(j for j in range(R.ncols())if R[i,j])for i in range(r)];RB=nmod_mat([[R[i,j]for j in range(R.ncols())]for i in range(r)],p);T=nmod_mat([ev(q)for q in targets],p);Cp=nmod_mat([[T[i,j]for j in piv]for i in range(12)],p);res=T-Cp*RB;NN,n=res.transpose().nullspace();L=nmod_mat([[NN[i,j]for i in range(12)]for j in range(n)],p);LL,nr=L.rref();print('ANNIHILATOR_L',nr,[[int(LL[i,j])for j in range(12)]for i in range(nr)],time.monotonic()-st,flush=True);L=nmod_mat([[LL[i,j]for j in range(12)]for i in range(nr)],p);K,dim=L.nullspace();nc=nmod_mpoly_ctx.get(tuple('z'+str(j)for j in range(dim)),p);zs=nc.gens();vv=[sum((int(K[i,j])*zs[j]for j in range(dim)),nc.constant(0))for i in range(12)];out=nc.constant(0)
for ex,co in P.to_dict().items():
 term=nc.constant(int(co.numerator)*pow(int(co.denominator),-1,p)*pow(at,int(ex[12]),p)%p)
 for j in range(12):
  if ex[j]:term*=vv[j]**int(ex[j])
 out+=term
report={'status':'GF_DISCOVERY_ONLY_P_TIMES_LINEAR_ANNIHILATOR_AND_RESTRICTED_P','t':at,'prime':p,'source_rank':r,'linear_annihilator_rref':[[int(L[i,j])for j in range(12)]for i in range(nr)],'linear_annihilator_space_dimension':nr,'remaining_vector_dimension':dim,'P_restricted':str(out),'P_restricted_zero':not out,'seconds':time.monotonic()-st};Path('work/5614_triple_cubic_P_annihilator_geometry.json').write_text(json.dumps(report,indent=2)+'\n');print('RESTRICTED_P',str(out),time.monotonic()-st,flush=True)
