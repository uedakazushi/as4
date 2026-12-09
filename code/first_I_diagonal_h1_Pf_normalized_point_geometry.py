"""Exact two-parameter h1 four-point geometry after Pfaffian normalization of the original relation basis.

600s/2GiB,120s stages,fielddegree100bothparameters/40000bits/1mproducts.
"""
import itertools,json,signal,time
from flint import nmod_mat
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_h1_Pf_normalized_relations import run as point_plane
from first_I_primitive_tower_rows import primitive,inverse,encode
import gzip,hashlib


def run():
    start=time.monotonic();B,F,E,Q,up,um,R,W,rho,sample,point,source,P=point_plane();one,zero=Q.one,Q.zero;signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));print('ACTUAL_POINT_PLANE_RHO_DEGREES',source['actual_rho_max_degrees'],flush=True);updates=0
    def add(a,b):
        nonlocal updates
        out=dict(a)
        for m,c in b.items():
            v=out.get(m,zero)+c;updates+=1;assert updates<=1000000
            if v:out[m]=v
            else:out.pop(m,None)
        return out
    def scale(a,c):return{m:x*c for m,x in a.items()if x*c}
    def mul(a,b):
        nonlocal updates
        out={}
        for ma,ca in a.items():
            for mb,cb in b.items():
                m=tuple(x+y for x,y in zip(ma,mb));v=out.get(m,zero)+ca*cb;updates+=1;assert updates<=1000000
                if v:out[m]=v
                else:out.pop(m,None)
        assert len(out)<=100000 and all(sum(m)<=8 for m in out);return out
    psi=[{(0,0):one},{(1,0):one},{(0,1):one},{(0,0):rho}];M=[[{}for j in range(6)]for i in range(4)]
    for i in range(4):
        for j in range(6):
            for k in range(4):
                if R[j][4*i+k]:M[i][j]=add(M[i][j],scale(psi[k],R[j][4*i+k]))
    wedge={():{(0,0):one}}
    for i in range(4):
        new={}
        for cols in itertools.combinations(range(6),i+1):
            q={}
            for k,j in enumerate(cols):
                if wedge.get(cols[:k]+cols[k+1:])and M[i][j]:q=add(q,scale(mul(wedge[cols[:k]+cols[k+1:]],M[i][j]),Q(-1 if(i+k)%2 else 1)))
            if q:new[cols]=q
        wedge=new;print('EXACT_DIAGONAL_POINT_EXTERIOR',i+1,len(wedge),'seconds',time.monotonic()-start,'fielddegrees',B.max_degrees,'products',B.multiplications,flush=True)
    polynomials=list(wedge.values());cache={'status':'EXACT_WEDGE_DISCOVERY_CACHE_NOT_INDEPENDENT_REPLAY','rho':encode(rho),'polynomials':[[[list(m),encode(c)]for m,c in q.items()]for q in polynomials]};
    with gzip.open(ROOT/'work/first_I_diagonal_h1_Pf_normalized_wedge_cache.json.gz','wt')as out:json.dump(cache,out)
    mons=sorted({m for q in polynomials for m in q},key=lambda m:(-sum(m),-m[0],-m[1]));mod=nmod_mat([[sample(q.get(m,zero))for m in mons]for q in polynomials],point['p']);rr,rank=mod.transpose().rref();selected=[next(j for j in range(rr.ncols())if rr[i,j])for i in range(rank)];print('DIAGONAL_POINT_PLANE_POLYNOMIAL_RANK',rank,'monomials',len(mons),'seconds',time.monotonic()-start,flush=True);rowtrace=[];rows=[primitive(dict(polynomials[j]),B,rowtrace)[0]for j in selected];print('PRIMITIVE_POINT_ROWS_READY',len(rows),'degrees',B.max_degrees,'seconds',time.monotonic()-start,flush=True)
    signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))))
    for k in range(rank):
        m=next(m for m in mons if any(q.get(m)for q in rows[k:]));hit=next(j for j in range(k,rank)if sample(rows[j].get(m,zero)));rows[k],rows[hit]=rows[hit],rows[k];inv=inverse(rows[k][m],B,Q,rowtrace);rows[k]=scale(rows[k],inv)
        for j in range(k+1,rank):
            c=rows[j].get(m)
            if c:rows[j]=primitive(add(rows[j],scale(rows[k],-c)),B,rowtrace)[0]
        print('EXACT_DIAGONAL_POINT_POLYNOMIAL_ELIM',k,'monomial',m,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True)
    report={'status':'EXACT_DIAGONAL_H1_POINT_PLANE_POLYNOMIALS_AND_ELIMINATION_NO_CYCLE_YET','seconds':time.monotonic()-start,'rank':rank,'source_count':len(polynomials),'monomial_count':len(mons),'base_max_degrees':B.max_degrees,'base_products':B.multiplications,'primitive_row_scalars':rowtrace,'rows':[[[list(m),encode(c)]for m,c in q.items()]for q in rows]};(ROOT/'work/first_I_diagonal_h1_Pf_normalized_point_geometry_report.json').write_text(json.dumps(report,indent=2)+'\n');return B,F,E,Q,up,um,R,W,rho,sample,point,source,P,polynomials,rows


if __name__=='__main__':
    start=time.monotonic()
    try:run()
    except Exception as e:(ROOT/'work/first_I_diagonal_h1_Pf_normalized_point_geometry_STOP.json').write_text(json.dumps({'status':'BOUNDED_DIAGONAL_H1_POINT_GEOMETRY_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
