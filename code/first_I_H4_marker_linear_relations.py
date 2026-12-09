#!/usr/bin/env python3
"""Bounded exact discovery of two new marker-linear equations on H4.

Only a positive original-quadric relation modulo H4 is accepted. No AS
conclusion is inferred from a finite-field rank or the linear search alone.
"""
import itertools,json,math,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_mat,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_H4_marker_linear_relations';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'discovery.json').exists(),'do not repeat completed finite stage'
    def expired(a,b):raise TimeoutError('600-second H4 marker-linear stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);profile=archive('research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz')['normalized_source_profile'];pc=fmpq_mpoly_ctx.get(('k','tau'));k,t=pc.gens();H=fmpq_mpoly(profile['H4'],pc);wc=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(5))+('k','tau'));v=wc.gens()[:5];wk,wt=wc.gens()[-2:]
    def embed(c):return wc.from_dict({(0,)*5+e:a for e,a in c.to_dict().items()})
    marker=[fmpq_mpoly(s,pc)for s in profile['kernel_coefficients'][1]];common=pc.constant(0)
    for c in marker:common=common.gcd(c)
    constants=[c//common for c in marker];assert all(int(c.total_degree())==0 for c in constants)and constants[0];c0=constants[0];images=list(v);images[0]=v[0]-sum((embed(c//c0)*v[j]for j,c in enumerate(constants)if j),wc.constant(0))
    def poly(r):return wc.from_dict({tuple(m)+tuple(e):c for m,s in r['coefficients']for e,c in fmpq_mpoly(s,pc).to_dict().items()})
    transformed=[poly(r).compose(*(images+[wk,wt]))for r in profile['quadrics']]
    def groups(f):
        dd={}
        for e,c in f.to_dict().items():dd.setdefault(e[:5],{})[e[5:]]=c
        return {m:pc.from_dict(d)for m,d in dd.items()}
    restricted=[];contents=[]
    for f in transformed:
        dd={m:c%H for m,c in groups(f).items()if m[0]==0};g=pc.constant(0)
        for c in dd.values():g=g.gcd(c)
        assert g and g%H;restricted.append({m:c//g for m,c in dd.items()if c});contents.append(g)
    L=pc.constant(1)
    for g in contents:L=L*g//L.gcd(g)
    points=[Point(548,410),Point(37,973,1013)]
    for pt in points:
        for g in contents:pt.nonzero(str(g),'marker_zero_restriction_content')
    cache={};attempts=[];found=None
    for K,T in[(0,0),(1,0),(1,1),(2,1),(3,1),(3,2),(4,2),(5,2),(6,2),(7,2),(8,2),(9,2),(10,2),(11,2),(12,2)]:
        unknowns=[(j,a,b)for j in range(7)for a in range(K+1)for b in range(T+1)];assert len(unknowns)<=288;columns=[];rowset=set()
        for j,a,b in unknowns:
            key=j,a,b
            if key not in cache:
                dd={}
                for m,c in restricted[j].items():
                    for e,x in((c*k**a*t**b)%H).to_dict().items():dd[m,tuple(map(int,e))]=x
                cache[key]=dd
            columns.append(cache[key]);rowset.update(cache[key])
        rows=sorted(rowset);assert len(rows)<=5000;A=fmpq_mat([[dd.get(r,0)for dd in columns]for r in rows]);R,rank=A.rref();piv=[next(j for j in range(len(unknowns))if R[i,j])for i in range(rank)];free=[j for j in range(len(unknowns))if j not in piv];equations=[];vectors=[];finite=[[]for p in points]
        for col in free:
            coeff={col:fmpq(1)}
            for i,j in enumerate(piv):
                if R[i,col]:coeff[j]=-R[i,col]
            den=math.lcm(*(int(c.denominator)for c in coeff.values()));co=[pc.constant(0)for j in range(7)]
            for j,c in coeff.items():q,a,b=unknowns[j];co[q]+=pc.from_dict({(a,b):int(c*den)})
            weights=[w*(L//g)for w,g in zip(co,contents)];full=sum((embed(w)*f for w,f in zip(weights,transformed)),wc.constant(0));gs={m:c%H for m,c in groups(full).items()};assert all(not c for m,c in gs.items()if not m[0]);line={tuple(a-int(i==0)for i,a in enumerate(m)):c for m,c in gs.items()if c};g=pc.constant(0)
            for c in line.values():g=g.gcd(c)
            if not g:continue
            assert g%H;line={m:c//g for m,c in line.items()};lv=[line.get(tuple(int(i==j)for i in range(5)),pc.constant(0))for j in range(5)];assert set(line)<=set(tuple(int(i==j)for i in range(5))for j in range(5))
            at=[[pt.scalar(str(c))for c in lv]for pt in points]
            if all(nmod_mat(finite[i]+[r],pt.p).rank()==len(equations)+1 for i,(pt,r)in enumerate(zip(points,at))):
                for pt in points:pt.nonzero(str(g),'new_marker_linear_content')
                equations.append(list(map(str,lv)));vectors.append({'original_Q_weights':list(map(str,weights)),'linear_content':str(g)})
                for i,r in enumerate(at):finite[i].append(r)
            if len(equations)==2:break
        rec={'k_degree':K,'tau_degree':T,'unknowns':len(unknowns),'rows':len(rows),'rank':int(rank),'new_independent_linears':len(equations)};attempts.append(rec);print('H4_MARKER_LINEAR_SYZYGY',rec,'seconds',time.monotonic()-start,flush=True)
        if len(equations)==2:found=equations,vectors;break
    assert found,'finite288-variable marker-linear search exhausted';assert time.monotonic()-start<600;signal.alarm(0)
    report={'status':'EXACT_TWO_NEW_H4_MARKER_LINEAR_QUADRIC_RELATIONS_NOT_AS_EXCLUSION','marker_common_factor':str(common),'marker_constants':list(map(str,constants)),'old_v_images':list(map(str,images)),'transformed_primitive_quadrics':list(map(str,transformed)),'marker_zero_restriction_contents':list(map(str,contents)),'new_linears':found[0],'positive_relations':found[1],'all_original_quadric_relations_exact_mod_H4':True,'independent_at_both_field_witnesses':True,'attempts':attempts};(scratch/'discovery.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
