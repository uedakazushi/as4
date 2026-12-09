"""Second actual rank/boundary atlas,selected across the old261degree pole.

Finite discovery only:8primes,128points,matrices atmost495x1170.
Q2/S3 prefix is reused;S4 is not used in this different source selection.
"""
import itertools,json,resource,signal,time
from flint import fmpz_poly,nmod_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_univariate_fraction import UF
from first_I_xy_one_threeL_nine_source import source
from first_I_cyclotomic_closed_point_lift import pivots


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=json.loads((ROOT/'work/first_I_xy_one_threeL_cached_block_basis/report.json').read_text());D=fmpz_poly([1])
    for record in old['records']:
        ps=[fmpz_poly(a[k])for a in record['row_clears']for k in['content','denominator']]+[fmpz_poly(a['row_denominator'])for a in record['all_integer_positive_rows']]
        for p in ps:
            if p.degree()>0:p=p//p.gcd(p.derivative());D=D//D.gcd(p)*p
    factor=next(p for p,e in D.factor()[1]if p.degree()==261);fixed=archive('research_inputs/first_I_xy_one_threeL_positive_prefix_and_bulk_selection_WIP.json.gz');prefix=fixed['records'][:2];basis=[{tuple(m):UF(fmpz_poly(c[0]),fmpz_poly(c[1]))for m,c in row}for r in prefix for row in r['basis']];pole_polys=[fmpz_poly(a[k])for r in prefix for a in r['row_clears']for k in['content','denominator']]+[fmpz_poly(a['row_denominator'])for r in prefix for a in r['all_integer_positive_rows']];Q,Pf,P,spec=source();assert spec['fresh_source_sha256']==fixed['source_sha256'];priority=[1,4,6,5,3,0,2,7,8];key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)));mons=sorted([tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),4)],key=key,reverse=True);where={m:j for j,m in enumerate(mons)};heads=[max(q,key=key)for q in basis];divides=lambda a,b:all(x<=y for x,y in zip(a,b));mons2=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),2)];raw=Pf+[{tuple(a+b for a,b in zip(m,shift)):c for m,c in q.items()}for q in Q for shift in mons2];labels=[['Pf',j]for j in range(495)]+[['Q',j,list(m)]for j in range(15)for m in mons2];assert len(raw)==1170;attempts=0;result=None
    for p in[1009,1013,1019,1021,1031,1033,1061,1069]:
        fp=nmod_poly([int(c)%p for c in factor.coeffs()],p)
        if fp.degree()!=261:continue
        for t in range(1,p):
            if t in[2,4]or fp(t)or any(not int(q(t))%p for q in pole_polys):continue
            if any(not int(c.den(t))%p for q in basis for c in q.values()):continue
            attempts+=1;assert attempts<=128;ev=lambda c:int(c.num(t))%p*pow(int(c.den(t))%p,-1,p)%p;fb=[{m:ev(c)for m,c in q.items()if ev(c)}for q in basis];rows=[]
            for m in mons:
                j=next((j for j,h in enumerate(heads)if divides(h,m)),None)
                if j is None:continue
                shift=tuple(a-b for a,b in zip(m,heads[j]));row=[0]*len(mons)
                for mon,c in fb[j].items():row[where[tuple(a+b for a,b in zip(mon,shift))]]=c
                rows.append(row)
            RR,rank=nmod_mat(rows,p).rref();assert rank==430;pivotcols=[next(j for j in range(495)if RR[i,j])for i in range(rank)];normal=[j for j in range(495)if j not in pivotcols];assert len(normal)==65;affine=[i for i,j in enumerate(normal)if mons[j][8]==0];other=[i for i in range(65)if i not in affine];assert len(affine)==18
            F=nmod_mat([[ev(q[m])if m in q else 0 for m in mons]for q in raw],p);NF=nmod_mat([[F[i,j]for j in normal]for i in range(1170)],p)-nmod_mat([[F[i,j]for j in pivotcols]for i in range(1170)],p)*nmod_mat([[RR[i,j]for j in normal]for i in range(430)],p);AF=nmod_mat([[NF[i,j]for j in affine]for i in range(1170)],p);first=pivots(AF.transpose())
            if len(first)!=18:continue
            inverse=nmod_mat([[NF[i,j]for j in affine]for i in first],p).inv();firstR=inverse*nmod_mat([[NF[i,j]for j in range(65)]for i in first],p);remaining=nmod_mat([[NF[i,j]for j in other]for i in range(1170)],p)-AF*nmod_mat([[firstR[i,j]for j in other]for i in range(18)],p);second=pivots(remaining.transpose())
            if len(second)!=23:continue
            sub=nmod_mat([[remaining[i,j]for j in range(47)]for i in second],p);secondcols=pivots(sub);assert len(secondcols)==23;result={'status':'GUIDED_FINITE_SELECTION_ONLY','source_sha256':spec['fresh_source_sha256'],'proper_guided_point':{'p':p,'tau':t,'old261factor_zero':True},'old261factor_coefficients':list(map(int,factor.coeffs())),'prefix_degree4_rank':430,'normal_degree4_monomials':[mons[j]for j in normal],'first_block_source_labels':[labels[i]for i in first],'first_block_column_order':[mons[normal[j]]for j in affine+other],'first_block_affine_rank':18,'second_block_source_labels':[labels[i]for i in second],'second_block_column_order':[mons[normal[other[j]]]for j in secondcols+[j for j in range(47)if j not in secondcols]],'second_block_rank':23,'bounded_point_attempts':attempts};break
        if result:break
    assert result;signal.alarm(0);print('GUIDED_NINE_SOURCE_SELECTION',result['proper_guided_point'],'first',result['first_block_source_labels'],'second',result['second_block_source_labels'],'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    r=compute();p=ROOT/'research_inputs/first_I_xy_one_nine_guided_selection_WIP.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
