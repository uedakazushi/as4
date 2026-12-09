#!/usr/bin/env python3
"""Finite discovery on remaining critical self-cells using positive LEFT columns.
Does not evaluate singular monic quartics or infer any char0 upper bound.
"""
import json,signal,time
from flint import fmpz_poly,fmpz_mpoly,nmod_poly,nmod_mat
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_E_pair_intersection import build
from first_I_E_regular_field import Context
from first_I_double_cubic_generic_exclusion import Division
from first_I_graph_positive_quartic_basis import table
from first_I_intrinsic_cubic_kernel import witness


def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_remaining_critical_positive_frame_probe';scratch.mkdir(exist_ok=True);assert not(scratch/'report.json').exists()
    result={'status':'FINITE_DISCOVERY_ONLY','records':[]}
    def expired(a,b):raise TimeoutError('600-second finite self-cell discovery')
    def alarm():signal.signal(signal.SIGALRM,expired);signal.alarm(max(1,int(600-(time.monotonic()-start))))
    alarm()
    try:
        C=Context(scratch);E=Division(C.candidate);extra=json.loads((scratch/'raw/work/5894_double_surface_conditional_source_report.json').read_text())
        rawunits=C.S21+C.model['parameter_contents']+extra['extra_parameter_contents']+[C.model['embedding_common_denominator'],C.a0w['common_denominator'],C.geom['coordinate_D']]
        def fibre(P,k,p):
            cc=[0]*(int(P.degrees()[1])+1)
            for(a,b),c in P.to_dict().items():cc[b]=(cc[b]+int(c)*pow(k,a,p))%p
            return nmod_poly(cc,p)
        for ix in range(3,14):
            elim=build(ix,ix);alarm();H,R=[fmpz_mpoly(s,PC)for s in elim['equations']];cell={'index':ix,'elimination':elim,'fields':[]};result['records'].append(cell)
            for field in elim['factors']:
                g=fmpz_poly(field['field_polynomial'])
                if g in[fmpz_poly([0,1]),fmpz_poly([-1,1]),fmpz_poly([1,1])]:continue
                record={'degree':g.degree(),'field_polynomial':list(map(int,g.coeffs())),'failures':[]};cell['fields'].append(record);found=False
                for p in [1009,1013,1019,1021,1031,1033,1039,1049,1051,1061,1063,1069]:
                    for k,_ in nmod_poly(g.coeffs(),p).roots():
                        k=int(k);d=fibre(H,k,p).gcd(fibre(R,k,p))
                        if d.degree()!=1:continue
                        tau=-int(d[0])*pow(int(d[1]),-1,p)%p;pt=Point(k,tau,p)
                        try:
                            for u in rawunits:pt.nonzero(u,'original_and_chart_unit')
                            G=[{m:pt.fraction(c.encode(),'normalized_first37_coefficient')for m,c in q.items()}for q in E.G[:37]]
                            T=table(G,4,E.key);mons,where,steps=T;std=[m for m,s in zip(mons,steps)if s is None];assert len(std)==66
                            def rem(poly):
                                v=[poly.get(m,0)for m in mons]
                                for row,step in enumerate(steps):
                                    a=v[row]
                                    if not a or step is None:continue
                                    v[row]=0
                                    for at,b in step[2]:v[at]=(v[at]-a*b)%p
                                return [v[where[m]]for m in std]
                            rows=[]
                            for relation in C.literal['completed_relations']:
                                q={}
                                for j,shift,c in relation['lower_generator_coefficients']:
                                    a=pt.fraction(c,'old_positive_left_coefficient')
                                    for m,b in G[j].items():at=tuple(x+y for x,y in zip(m,shift));q[at]=(q.get(at,0)+a*b)%p
                                rows.append(rem(q))
                            oldrank=int(nmod_mat(rows,p).rank());i,j=17,5;lcm=tuple(max(a,b)for a,b in zip(E.LM[i],E.LM[j]));q={}
                            for h,sign in [(i,1),(j,-1)]:
                                shift=tuple(a-b for a,b in zip(lcm,E.LM[h]))
                                for m,c in G[h].items():at=tuple(a+b for a,b in zip(m,shift));q[at]=(q.get(at,0)+sign*c)%p
                            newrank=int(nmod_mat(rows+[rem(q)],p).rank())
                            try:cubic=witness(pt,C.geom)
                            except AssertionError as ex:cubic={'status':'PENCIL_RANK_OR_COLLISION_GATE','error':str(ex)}
                            record.update(point=[p,k,tau],old_positive_left_rank=oldrank,new_positive_left_rank=newrank,intrinsic_cubic=cubic);found=True
                            print('FINITE_CRITICAL_SELF_LEFT_FRAME',ix,'field',g.degree(),'point',[p,k,tau],'ranks',oldrank,newrank,'cubic',cubic['status'],'seconds',time.monotonic()-start,flush=True);break
                        except AssertionError as ex:record['failures'].append({'point':[p,k,tau],'error':str(ex)[:200]})
                    if found:break
                if not found:record['status']='NO_REGULAR_FINITE_WITNESS'
            (scratch/'progress.json').write_text(json.dumps(result,indent=2)+'\n')
        result['status']='FINITE_SELF_CELL_PROBES_COMPLETE_NO_CHAR0_CLAIM';return result
    except BaseException as e:result.update(status='BOUNDED_FINITE_PROBE_STOP',error=str(e));raise
    finally:signal.alarm(0);result['seconds']=time.monotonic()-start;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':run()
