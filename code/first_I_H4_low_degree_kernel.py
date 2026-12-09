#!/usr/bin/env python3
"""Finite exact linear syzygy search for a small H4 five-column frame."""
import hashlib,json,math,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_pencil_boundary_field import SOURCE

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_H4_low_degree_kernel';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'kernel.json').exists(),'do not repeat completed bounded kernel search'
    def expired(signum,frame):raise TimeoutError('600-second low-degree H4 kernel search')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);pc=fmpq_mpoly_ctx.get(('k','tau'));uc=fmpq_mpoly_ctx.get(('k','tau','u'));k,t=pc.gens();H=fmpq_mpoly(next(r['H']for r in archive('research_inputs/first_I_pencil_gate_points_discovery.json')['records']if r['label']=='H4'),pc);geom=archive(SOURCE);un=2-8*k;ud=k*((k+1)*t-8*k-4);E=[];normalized=[]
    for row in geom['matrix_E6x8']:
        rr=[]
        for s in row:
            d=fmpq_mpoly(s,uc).to_dict();rr.append(pc.from_dict({e[:2]:c for e,c in d.items()if e[2]==0})*ud+pc.from_dict({e[:2]:c for e,c in d.items()if e[2]==1})*un)
        E.append(rr);g=pc.constant(0)
        for c in rr:g=g.gcd(c)
        normalized.append([pc.constant(0)]*8 if not g or not(g%H)else[c//g for c in rr])
    points=[Point(548,410),Point(37,973,1013)];cache={};attempts=[]
    for K,T in[(0,0),(1,0),(1,1),(2,1),(3,1),(3,2),(4,2),(5,2),(5,3),(6,3),(7,3),(8,3)]:
        assert time.monotonic()-start<600;unknowns=[(j,a,b)for j in range(8)for a in range(K+1)for b in range(T+1)];assert len(unknowns)<=288;columns=[];rowset=set()
        for j,a,b in unknowns:
            key=j,a,b
            if key not in cache:
                mon=k**a*t**b;dd={}
                for i,row in enumerate(normalized):
                    rem=(row[j]*mon)%H
                    for e,c in rem.to_dict().items():dd[i,tuple(map(int,e))]=c
                cache[key]=dd
            columns.append(cache[key]);rowset.update(cache[key])
        rows=sorted(rowset);assert len(rows)<=5000;A=fmpq_mat([[dd.get(row,0)for dd in columns]for row in rows]);R,rank=A.rref();pivot=[next(j for j in range(len(unknowns))if R[i,j])for i in range(rank)];free=[j for j in range(len(unknowns))if j not in pivot];vectors=[]
        for j in free:
            v=[-R[i,j]for i in range(rank)]+[R[0,0]*0]*0;co={j:1}
            for i,col in enumerate(pivot):
                if R[i,j]:co[col]=-R[i,j]
            clear=math.lcm(*(int(c.denominator)if hasattr(c,'denominator')else 1 for c in co.values()));ints={col:int(c*clear)for col,c in co.items()};content=math.gcd(*(abs(c)for c in ints.values()));polys=[pc.constant(0)for _ in range(8)]
            for col,c in ints.items():h,a,b=unknowns[col];polys[h]+=pc.from_dict({(a,b):c//content})
            vectors.append(polys)
        selected=[];values=[[]for pt in points]
        for vec in sorted(vectors,key=lambda v:sum(len(p.to_dict())for p in v)):
            at=[[pt.scalar(str(p))for p in vec]for pt in points]
            if all(nmod_mat(values[i]+[at[i]],pt.p).rank()==len(selected)+1 for i,pt in enumerate(points)):
                selected.append(vec)
                for i in range(2):values[i].append(at[i])
            if len(selected)==5:break
        attempts.append({'k_degree':K,'tau_degree':T,'rows':len(rows),'unknowns':len(unknowns),'linear_rank':rank,'nullity':len(free),'independent_both_witnesses':len(selected)});print('H4_LOW_DEGREE_KERNEL',attempts[-1],'seconds',time.monotonic()-start,flush=True)
        if len(selected)==5:
            N=[[selected[j][i]for j in range(5)]for i in range(8)]
            for row in E:
                for j in range(5):f=sum((c*N[i][j]for i,c in enumerate(row)),pc.constant(0));q,r=divmod(f,H);assert not r and q*H==f
            assert time.monotonic()-start<600;signal.alarm(0);report={'status':'EXACT_LOW_DEGREE_H4_KERNEL_FRAME','kernel_coefficients':[[str(c)for c in row]for row in N],'all30_original_components_divisible_by_H4':True,'rank5_at_both_field_witnesses':True,'H4':str(H),'attempts':attempts,'source_sha256':hashlib.sha256((ROOT/SOURCE).read_bytes()).hexdigest()};(scratch/'kernel.json').write_text(json.dumps(report,indent=2)+'\n');return report
    raise RuntimeError('finite degree288-unknown kernel search exhausted')

if __name__=='__main__':run()
