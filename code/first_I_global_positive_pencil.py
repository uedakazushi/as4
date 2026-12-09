#!/usr/bin/env python3
"""Fresh low-degree polynomial relations among original marker-zero quadrics.

Do not extend the old high-degree kernel search. Rebuild the five positive
pencil relations first;288 scalar unknowns,5000 equations,600seconds.
"""
import json,math,signal,time
from flint import fmpq,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_three_roots_unit_frames import inputs,rf

PC=fmpq_mpoly_ctx.get(('k','tau'));Z=PC.constant(0);O=PC.constant(1)
def groups(text,ctx):
    d={}
    for e,c in fmpq_mpoly(text,ctx).to_dict().items():d.setdefault(e[:8],{})[e[8:]]=c
    return {m:PC.from_dict(q)for m,q in d.items()}
def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_global_positive_pencil';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped global pencil stage'
    def expired(a,b):raise TimeoutError('600-second new global positive pencil stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');ctx=fmpq_mpoly_ctx.get(('m0','m1')+tuple('s'+str(i)for i in range(6))+('k','tau'));_,_,units=inputs(scratch);Q=[];restr=[];contents=[];qscale=[];points=[Point(299,981),Point(741,473)]
    for text in geom['adapted_quadrics']:
        q=groups(text,ctx);g=Z
        for c in q.values():g=g.gcd(c)
        assert g and units.test(rf(g).num)is not None;qscale.append(str(g));q={m:c//g for m,c in q.items()};Q.append(q);r={m:c for m,c in q.items()if not m[0]and not m[1]};g=Z
        for c in r.values():g=g.gcd(c)
        g=g or O;contents.append(g);restr.append({m:c//g for m,c in r.items()})
    lcm=O
    for c in contents:lcm=lcm*c//lcm.gcd(c)
    attempts=[];selected=None
    bounds=sorted([(K,L)for K in range(9)for L in range(4)if (K+1)*(L+1)<=19],key=lambda q:((q[0]+1)*(q[1]+1),sum(q),q))
    try:
        for K,L in bounds:
            unknowns=[(j,a,b)for j in range(15)for a in range(K+1)for b in range(L+1)];assert len(unknowns)<=288;cols=[];rs=set()
            for j,a,b in unknowns:d={(m,c+a,e+b):v for m,p in restr[j].items()for(c,e),v in p.to_dict().items()};cols.append(d);rs.update(d)
            rows=sorted(rs);assert len(rows)<=5000;M=fmpq_mat([[d.get(r,0)for d in cols]for r in rows]);R,rank=M.rref();piv=[next(j for j in range(len(cols))if R[i,j])for i in range(rank)];free=[j for j in range(len(cols))if j not in piv];weights=[];finite=[[]for pt in points]
            for j in free:
                co={j:fmpq(1)}
                for i,h in enumerate(piv):
                    if R[i,j]:co[h]=-R[i,j]
                D=math.lcm(*(int(c.denominator)for c in co.values()));d=[{}for i in range(15)]
                for h,c in co.items():i,a,b=unknowns[h];d[i][a,b]=int(c*D)
                v=[PC.from_dict(dd)*(lcm//c)for dd,c in zip(d,contents)];g=Z
                for p in v:g=g.gcd(p)
                if g:v=[p//g for p in v]
                values=[[pt.scalar(str(p))for p in v]for pt in points]
                if all(nmod_mat(finite[i]+[value],pt.p).rank()==len(weights)+1 for i,(pt,value)in enumerate(zip(points,values))):
                    weights.append(v)
                    for i,value in enumerate(values):finite[i].append(value)
                if len(weights)==5:break
            attempts.append({'degree_bounds':[K,L],'unknowns':len(cols),'rows':len(rows),'rank':int(rank),'independent_relations':len(weights)});print('GLOBAL_SMALL_POSITIVE_PENCIL',attempts[-1],'seconds',time.monotonic()-start,flush=True)
            if len(weights)==5:selected=weights;break
        assert selected,'288-unknown global pencil ranges exhausted'
        out=[];pencil=[];ec=fmpq_mpoly_ctx.get(('k','tau','u'))
        for weights in selected:
            rel={}
            for w,q in zip(weights,Q):
                for m,c in q.items():rel[m]=rel.get(m,Z)+w*c
            rel={m:c for m,c in rel.items()if c};assert all(m[0]or m[1]for m in rel);row=[ec.constant(0)for j in range(8)]
            for m,c in rel.items():
                ex=list(m);j=0 if ex[0] else 1;ex[j]-=1;col=next(h for h,e in enumerate(ex)if e);row[col]+=ec.from_dict({(a,b,int(j==0)):v for(a,b),v in c.to_dict().items()})
            content=ec.constant(0)
            for c in row:content=content.gcd(c)
            assert content and int(content.degrees()[2])==0;row=[c//content for c in row];cp=PC.from_dict({e[:2]:c for e,c in content.to_dict().items()});out.append({'weights':list(map(str,weights)),'linear_row_content':str(cp),'content_is_declared_unit':units.test(rf(cp).num)is not None});pencil.append(list(map(str,row)))
        pencil.append(['1','-u']+['0']*6);report={'status':'EXACT_FIVE_FRESH_GLOBAL_POSITIVE_RELATIONS_REQUIRE_CLOSED_REPLAY','source_Q_contents':qscale,'primitive_source_quadrics':[[[list(map(int,m)),str(c)]for m,c in sorted(q.items())]for q in Q],'relations':out,'matrix_E6x8':pencil,'attempts':attempts,'seconds':time.monotonic()-start};signal.alarm(0);(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report
    except BaseException as e:(scratch/'report.json').write_text(json.dumps({'status':'BOUNDED_FRESH_GLOBAL_PENCIL_STOP','error':str(e),'attempts':attempts,'seconds':time.monotonic()-start},indent=2)+'\n');raise

if __name__=='__main__':run()
