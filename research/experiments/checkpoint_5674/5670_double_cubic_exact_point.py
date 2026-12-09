from pathlib import Path
import sys,time,json,gzip,itertools
sys.path.insert(0,'code')
import importlib.util
spec=importlib.util.spec_from_file_location('double_model','work/5668_double_cubic_fixed_xy_model.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
build_triple_tau_original_model=mod.build_double_cubic_sample_model
from flint import fmpq,fmpq_poly,fmpq_mat,nmod_mat,fmpq_mpoly_ctx
st=time.monotonic();m=build_triple_tau_original_model('.');src=m['normalized_sources'];pp=m['normalized_P'];tc=m['tc'];targets=[pp*tc.gen(j)for j in range(12)];mons=sorted({ex[:12]for q in src+targets for ex in q.monoms()});assert len(mons)==1360;wh={ex:i for i,ex in enumerate(mons)};prime=1009
def vec(q,at):
    out={}
    for ex,c in q.to_dict().items():
        i=wh[ex[:12]];out[i]=out.get(i,fmpq(0))+c*at**int(ex[12])
    return {i:c for i,c in out.items()if c}
dest=Path('work/5670_double_point_witnesses');dest.mkdir(exist_ok=True)
for tag,at in [('tau9',fmpq(9))]:
    begin=time.monotonic();sv=[vec(q,at)for q in src];bv=[vec(q,at)for q in targets]
    def mod(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
    AM=nmod_mat([[mod(v.get(i,fmpq(0)))for i in range(1360)]for v in sv],prime)
    RR,r=AM.rref();monrows=[next(j for j in range(1360)if RR[i,j])for i in range(r)];TT,rt=AM.transpose().rref();cols=[next(j for j in range(1665)if TT[i,j])for i in range(rt)];assert r==rt
    A=fmpq_mat(1360,r);B=fmpq_mat(1360,12)
    for j,k in enumerate(cols):
        for i,c in sv[k].items():A[i,j]=c
    for j,v in enumerate(bv):
        for i,c in v.items():B[i,j]=c
    AA=fmpq_mat([[A[i,j]for j in range(r)]for i in monrows]);BB=fmpq_mat([[B[i,j]for j in range(12)]for i in monrows]);print('RESIDUAL_POINT_SELECTED',tag,'rank',r,time.monotonic()-begin,flush=True)
    X=AA.solve(BB,algorithm='dixon');assert AA*X==BB;E=B-A*X;R,er=E.rref();piv=[next(j for j in range(12)if R[i,j])for i in range(er)];free=[j for j in range(12)if j not in piv];K=fmpq_mat(12,len(free))
    for j,k in enumerate(free):
        K[k,j]=1
        for i,pv in enumerate(piv):K[pv,j]=-R[i,k]
    assert E*K==fmpq_mat(1360,len(free));LR,lr=K.transpose().rref();L=fmpq_mat([[LR[i,j]for j in range(12)]for i in range(lr)]);Y=X*L.transpose();assert A*Y==B*L.transpose()
    lp=[next(j for j in range(12)if L[i,j])for i in range(lr)];lf=[j for j in range(12)if j not in lp];ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(len(lf))));W=ctx.gens();z=ctx.constant(0);images=[(-sum((L[lp.index(k),j]*W[lf.index(j)]for j in lf),z)if k in lp else W[lf.index(k)])for k in range(12)]
    def restrict(q):
        out=z
        for ex,c in q.to_dict().items():
            term=ctx.constant(c*at**int(ex[12]))
            for i,e in enumerate(ex[:12]):
                if e:term*=images[i]**int(e)
            out+=term
        return out
    qs=[restrict(q)for q in m['normalized_Q']];p=restrict(pp);cc=[q*w for q in qs for w in W];cmons=sorted({ex for q in cc+[p]for ex in q.monoms()});C=fmpq_mat([[q.to_dict().get(ex,fmpq(0))for q in cc]for ex in cmons]);aug=fmpq_mat([[C[i,j]for j in range(len(cc))]+[p.to_dict().get(ex,fmpq(0))]for i,ex in enumerate(cmons)]);CR,cr=aug.rref();cp=[next(j for j in range(len(cc)+1)if CR[i,j])for i in range(cr)];ok=len(cc)not in cp;co=[fmpq(0)]*len(cc)
    if ok:
        for i,j in enumerate(cp):co[j]=CR[i,len(cc)]
        assert sum((q*c for q,c in zip(cc,co)),z)==p
    report={'status':'PASS_EXACT_RESIDUAL_POINT_P_SQUARED_NILPOTENCE'if ok else'PARTIAL_LINEAR_NECESSITIES_CUBIC_MEMBERSHIP_FAILED','tau':str(at),'prime_for_selection_only':prime,'selected_source_columns':cols,'selected_monomial_rows':monrows,'source_selected_rank':r,'linear_forms':[[str(L[i,j])for j in range(12)]for i in range(lr)],'Y':[[str(Y[i,j])for j in range(lr)]for i in range(r)],'linear_pivot_columns':lp,'linear_free_columns':lf,'cubic_coefficients':list(map(str,co))if ok else None,'cubic_rows':len(cmons),'cubic_source_columns':len(cc),'cubic_augmented_rank':cr,'seconds':time.monotonic()-begin}
    with gzip.GzipFile(str(dest/(tag+'.json.gz')),'wb',mtime=0)as out:out.write(json.dumps(report,separators=(',',':')).encode())
    print(report['status'],tag,'linear_count',lr,'cubic_rank',cr,'seconds',report['seconds'],flush=True)
print('DOUBLE_POINT_EXACT_QQ_DONE',time.monotonic()-st,flush=True)
