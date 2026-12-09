"""Bounded matrix selection for the saved positive nine-variable prefix.

Discovery only;the cached positive prefix is replayed independently before
use in a closed-value theorem.Matrix dimensions never exceed495x1170.
"""
import itertools,json,time
from flint import fmpz_poly,nmod_mat
from first_I_reflected_regular_points import ROOT
from first_I_univariate_fraction import UF
from first_I_xy_one_threeL_nine_source import source
from first_I_cyclotomic_closed_point_lift import pivots


def compute():
    start=time.monotonic();Q,Pf,P,spec=source();folder=ROOT/'work/first_I_xy_one_threeL_positive_graded_basis';basis=[]
    for name in['Q2','S3','S4']:
        r=json.loads((folder/(name+'.json')).read_text());basis += [{tuple(m):UF(fmpz_poly(c[0]),fmpz_poly(c[1]))for m,c in row}for row in r['basis']]
    priority=[1,4,6,5,3,0,2,7,8];key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)));mons=sorted([tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),4)],key=key,reverse=True);where={m:j for j,m in enumerate(mons)};divides=lambda a,b:all(x<=y for x,y in zip(a,b));heads=[max(g,key=key)for g in basis];sample=None
    for p in[1009,1013,1019]:
        for t in[9,5,3,1,7,11,13,17]:
            if all(int(c.den(t))%p for g in basis for c in g.values()):sample=p,t;break
        if sample:break
    assert sample;p,t=sample;ev=lambda c:int(c.num(t))%p*pow(int(c.den(t))%p,-1,p)%p;fb=[{m:ev(c)for m,c in g.items()if ev(c)}for g in basis];rows=[]
    for m in mons:
        j=next((j for j,h in enumerate(heads)if divides(h,m)),None)
        if j is None:continue
        shift=tuple(x-y for x,y in zip(m,heads[j]));row=[0]*len(mons)
        for mon,c in fb[j].items():row[where[tuple(x+y for x,y in zip(mon,shift))]]=c
        assert row[where[m]]==1;rows.append(row)
    RR,rank=nmod_mat(rows,p).rref();assert rank==len(rows);pivotcols=[next(j for j in range(len(mons))if RR[i,j])for i in range(rank)];normal=[j for j in range(len(mons))if j not in pivotcols];Frows=nmod_mat([[ev(q[m])if m in q else 0 for m in mons]for q in Pf],p);coeff=nmod_mat([[Frows[i,j]for j in pivotcols]for i in range(len(Pf))],p);tail=nmod_mat([[RR[i,j]for j in normal]for i in range(rank)],p);NF=nmod_mat([[Frows[i,j]for j in normal]for i in range(len(Pf))],p)-coeff*tail;selected=pivots(NF.transpose());assert len(selected)<=40;print('BULK_FINITE_NINE_SELECTION','prefix_rank',rank,'normal',len(normal),'selectedPf',len(selected),'seconds',time.monotonic()-start,flush=True);return {'status':'FINITE_SELECTION_ONLY','source_sha256':spec['fresh_source_sha256'],'proper_sample':{'p':p,'tau':t},'prefix_degree4_rank':rank,'normal_monomials':[mons[j]for j in normal],'selected_original_Pf_indices':selected,'prefix_basis':basis}


if __name__=='__main__':
    r=compute();r.pop('prefix_basis');p=ROOT/'work/first_I_xy_one_nine_bulk_finite_selection.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
