"""Bounded discovery: actual polynomial minors at every remaining QQ factor.

600s/2GiB,8primes,128evaluations;no rational matrix inversions.
A finite nonzero minor will be lifted using a separate exact QQ
irreducibility certificate,never by finite point sampling alone.
"""
import itertools,json,resource,signal,time
from flint import fmpz_poly,nmod_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_xy_one_threeL_nine_source import source
from first_I_cyclotomic_closed_point_lift import pivots


def monomials(n,d):return [tuple(w.count(j)for j in range(n))for w in itertools.combinations_with_replacement(range(n),d)]

def finite_matrix(Q,Pf,mons,mons2,p,t):
    where={m:j for j,m in enumerate(mons)};rows=[]
    for q in Pf:rows.append({where[m]:int(c.num(t))%p for m,c in q.items()})
    for q in Q:
        evaluated=[(m,int(c.num(t))%p)for m,c in q.items()]
        for shift in mons2:rows.append({where[tuple(a+b for a,b in zip(m,shift))]:c for m,c in evaluated})
    return nmod_mat([[row.get(j,0)for row in rows]for j in range(len(mons))],p)


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive('certificates/first_I_xy_one_flat_closure_exhaustion.json.gz');E=fmpz_poly(old['squarefree_source_localization_polynomial']);factors=[q for q,e in E.factor()[1]if q.degree()>1 or -q[0]//q[1]not in[0,2,4]];Q,Pf,P,spec=source();assert all(c.den==fmpz_poly([1])for q in Q+Pf for c in q.values());mons=monomials(9,4);mons2=monomials(9,2);out=[];calls=0
    for index,f in enumerate(factors):
        found=None;attempts=[]
        for p in[1009,1013,1019,1021,1031,1033,1061,1069]:
            fp=nmod_poly([int(c)%p for c in f.coeffs()],p)
            if fp.degree()!=f.degree():continue
            for tt,e in sorted(fp.roots(),key=lambda a:int(a[0])):
                t=int(tt)
                if t in[0,2,4]:continue
                calls+=1;assert calls<=128;M=finite_matrix(Q,Pf,mons,mons2,p,t);cols=pivots(M);rows=pivots(nmod_mat([[M[i,j]for j in cols]for i in range(495)],p).transpose());brows=[i for i,m in enumerate(mons)if not m[8]];BM=nmod_mat([[M[i,j]for j in range(1170)]for i in brows],p);bc=pivots(BM);ranks=[len(cols),len(bc)];attempts.append({'p':p,'T':t,'ranks':ranks});print('FACTOR_MINOR_ATTEMPT',index,'degree',f.degree(),'p',p,'T',t,'ranks',ranks,'seconds',time.monotonic()-start,flush=True)
                if ranks!=[471,330]:continue
                det=int(nmod_mat([[M[i,j]for j in cols]for i in rows],p).det());bdet=int(nmod_mat([[M[i,j]for j in bc]for i in brows],p).det());assert det and bdet;found={'p':p,'T':t,'source_minor_rows':rows,'source_minor_columns':cols,'source_minor_determinant':det,'boundary_minor_columns':bc,'boundary_minor_determinant':bdet};break
            if found:break
        out.append({'factor_coefficients':list(map(int,f.coeffs())),'degree':f.degree(),'witness':found,'attempts':attempts});path=ROOT/'work/first_I_xy_one_original_closed_minor_probe.json';path.write_text(json.dumps({'status':'FINITE_DISCOVERY_NOT_YET_QQ_IRREDUCIBILITY_LIFT','fresh_source_sha256':spec['fresh_source_sha256'],'factors':out,'finite_evaluations':calls},indent=2)+'\n')
    signal.alarm(0);print('PROBE_DONE','covered',sum(r['witness']is not None for r in out),'of',len(out),'seconds',time.monotonic()-start,flush=True)


if __name__=='__main__':compute()
