#!/usr/bin/env python3
"""Marker-reduced kernels of the newly generated lower-degree pencil.

Discovery of small frames; all-closed spanning and marker consequences are
separate obligations. 288 scalar unknowns and600seconds,with no cap increase.
"""
import json,math,signal,time
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point

PC=fmpq_mpoly_ctx.get(('k','tau'));Z=PC.constant(0);O=PC.constant(1)

def kernel(E,n,points):
    normalized=[];contents=[]
    for row in E:
        g=Z
        for p in row:g=g.gcd(p)
        contents.append(str(g));normalized.append([p//g for p in row]if g else[Z]*8)
    bounds=sorted([(K,L)for K in range(13)for L in range(5)if (K+1)*(L+1)<=41],key=lambda q:((q[0]+1)*(q[1]+1),sum(q),q))
    trials=[]
    for K,L in bounds:
        start=time.monotonic();unknowns=[(j,a,b)for j in range(7)for a in range(K+1)for b in range(L+1)];assert len(unknowns)<=288
        cols=[];rs=set()
        for j,a,b in unknowns:
            d={(i,c+a,e+b):v for i,row in enumerate(normalized)for(c,e),v in row[j].to_dict().items()};cols.append(d);rs.update(d)
        rows=sorted(rs);A=fmpq_mat([[dd.get(r,0)for dd in cols]for r in rows]);R,rank=A.rref();piv=[next(j for j in range(len(cols))if R[i,j])for i in range(rank)];free=[j for j in range(len(cols))if j not in piv];vectors=[];finite=[[]for p in points]
        for j in free:
            co={j:fmpq(1)}
            for i,h in enumerate(piv):
                if R[i,j]:co[h]=-R[i,j]
            den=math.lcm(*(int(c.denominator)for c in co.values()));d=[{}for i in range(7)]
            for h,c in co.items():i,a,b=unknowns[h];d[i][a,b]=int(c*den)
            v=[PC.from_dict(dd)for dd in d];g=Z
            for p in v:g=g.gcd(p)
            assert g;v=[p//g for p in v];values=[[pt.scalar(str(p))for p in v]for pt in points]
            if all(nmod_mat(finite[i]+[value],pt.p).rank()==len(vectors)+1 for i,(pt,value)in enumerate(zip(points,values))):
                vectors.append(v)
                for i,value in enumerate(values):finite[i].append(value)
            if len(vectors)==n:break
        trials.append({'bounds':[K,L],'unknowns':len(cols),'independent_vectors':len(vectors)})
        print('THREE_ROOT_KERNEL_BOUND',n,K,L,'variables',len(cols),'rank',len(vectors),'seconds',time.monotonic()-start,flush=True)
        if len(vectors)==n:
            F=[[vectors[h][i]for h in range(n)]for i in range(7)]
            for row in E:
                for h in range(n):assert not sum((p*F[i][h]for i,p in enumerate(row)),Z)
            return F,{'trials':trials,'removed_row_contents':contents}
    raise RuntimeError('288-unknown bivariate kernel ranges exhausted')

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_three_roots_reduced_kernels';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped kernel stage'
    def expired(a,b):raise TimeoutError('600-second three-root polynomial kernel stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    geom=archive('research_inputs/first_I_low_degree_positive_pencil_discovery.json.gz');ctx=fmpq_mpoly_ctx.get(('k','tau','u'));k,t=PC.gens();factors=[(k+1,-O),(k**3-k*k*t+3*k*k-k*t-k-3,-k*k+3*k*t+1),(k*((k+1)*t-8*k-4),8*k-2)];points=[Point(299,981),Point(741,473)];records=[]
    try:
        for i,(D,B)in enumerate(factors):
            N=-B;E=[]
            for row in geom['matrix_E6x8']:
                rr=[]
                for text in row:
                    p=fmpq_mpoly(text,ctx);d=p.to_dict();assert all(e[2]<=1 for e in d);rr.append(PC.from_dict({e[:2]:c for e,c in d.items()if not e[2]})*D+PC.from_dict({e[:2]:c for e,c in d.items()if e[2]})*N)
                E.append(rr)
            n=[3,3,4][i];reduced=[[row[0]*N+row[1]*D]+row[2:]for row in E];V,info=kernel(reduced,n,points);F=[[N*c for c in V[0]],[D*c for c in V[0]]]+V[1:];assert len(F)==8
            for row in E:
                for h in range(n):assert not sum((p*F[j][h]for j,p in enumerate(row)),Z)
            rec={'root_index':i,'root_numerator':str(N),'root_denominator':str(D),'dimension':n,'kernel_coefficients':[[str(p)for p in row]for row in F],'recipe':info};records.append(rec);(scratch/f'root{i}.json').write_text(json.dumps(rec,indent=2)+'\n');print('EXACT_SMALL_KNOWN_ROOT_KERNEL',i,'seconds',time.monotonic()-start,flush=True)
    except BaseException as e:(scratch/'report.json').write_text(json.dumps({'status':'BOUNDED_SMALL_KERNEL_STOP','error':str(e),'records':records,'seconds':time.monotonic()-start},indent=2)+'\n');raise
    signal.alarm(0);report={'status':'EXACT_SMALL_THREE_ROOT_POLYNOMIAL_KERNELS_NOT_ALL_CLOSED_SPAN','records':records,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report

if __name__=='__main__':run()
