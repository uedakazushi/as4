#!/usr/bin/env python3
"""Intersect oldquartic/newmarker identity poles with both reflected curves.

Discovery only:600seconds,all resultant sizes<=32. The chosen kernel frame
must separately span;its actual nminor and chart polynomial are recorded.
"""
import json,math,signal,time
from flint import fmpq_mpoly,fmpz_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_three_roots_unit_frames import inputs,rf
from first_I_three_root_marker_powers import PC as QC
from exact_parameter_fraction import PC
from first_I_uniform_cubic_rank import Units

def integer(p):
    D=math.lcm(*(int(c.denominator)for c in p.to_dict().values()))if p else 1
    return PC.from_dict({e:int(c*D)for e,c in p.to_dict().items()})
def univariate(R):
    assert R and all(not b for a,b in R.to_dict())
    return fmpz_poly([int(R.to_dict().get((a,0),0))for a in range(int(R.degrees()[0])+1)])
def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_two_marker_identity_atlas';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped identity atlas'
    def expired(a,b):raise TimeoutError('600-second two-identity atlas stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);_,gates,U=inputs(scratch);old=archive('research_inputs/first_I_three_root_gluing_stopped.json.gz')['records']['scalar_probe']['extra_factors'];new=archive('research_inputs/first_I_marker_powers_discovery.json.gz');frames=archive('research_inputs/first_I_old_kernel_minors_discovery.json.gz');records=[]
    try:
        for rec in new['records']:
            if rec['status']!='EXACT_GENERIC_MARKER_POWER_ALL_ROWS':continue
            ri=rec['root_index'];frame=frames['records'][ri];B=integer(fmpq_mpoly(frame['gcd'],QC));_,bf=B.factor();chart=[str(f)for f,e in bf if U.test(f)is None];assert len(chart)==1;unit=Units(list(map(str,U.atoms))+chart);selected=None
            for m in sorted(frame['minor_records'],key=lambda x:len(x['minor'])):
                p=integer(fmpq_mpoly(m['minor'],QC))
                if unit.test(p)is not None:selected=m;break
            assert selected,'no single kernel minor supported on declared units and its frame chart'
            oldbad=[fmpz_mpoly(p,PC)for p,x in old.items()if any(s.startswith('kernel'+str(ri)+'_')for s in x['uses'])and U.test(fmpz_mpoly(p,PC))is None]
            newbad=[]
            for text in[rec['common_denominator']]+rec['source_Q_contents']:
                q=integer(fmpq_mpoly(text,QC));assert q;part,res=U.strip(q);c,ff=res.factor()
                for f,e in ff:
                    if str(f)not in list(map(str,newbad)):newbad.append(f)
            entry={'root':ri,'kernel_frame_chart':chart[0],'spanning_minor':selected,'old_pole_factors':list(map(str,oldbad)),'new_pole_factors':list(map(str,newbad)),'pairs':[]};print('IDENTITY_ATLAS_ROOT',ri,'old',len(oldbad),'new',len(newbad),'seconds',time.monotonic()-start,flush=True)
            for H in oldbad:
                RF={}
                for curve in[15,38]:
                    F=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],PC);dk=int(F.degrees()[0]);F=PC.from_dict({(dk-a,b):c for(a,b),c in F.to_dict().items()});assert int(H.degrees()[1])+int(F.degrees()[1])<=32;RF[curve]=univariate(H.resultant(F,'tau'))
                for P in newbad:
                    assert int(H.degrees()[1])+int(P.degrees()[1])<=32;R=H.resultant(P,'tau');item={'old_factor':str(H),'new_factor':str(P),'curves':[]}
                    if not R:item['common_curve_factor']=True;print('ATLAS_COMMON_POLE_COMPONENT',ri,H.degrees(),P.degrees(),flush=True)
                    else:
                        r=univariate(R)
                        for curve in[15,38]:
                            g=r.gcd(RF[curve]);unit_test=U.test(PC.from_dict({(a,0):int(c)for a,c in enumerate(g.coeffs())if c}));item['curves'].append({'curve':curve,'projection_gcd':list(map(int,g.coeffs())),'known_unit_test':unit_test,'projection_gcd_degree':g.degree()});print('ATLAS_POLE_INTERSECTION',ri,H.degrees(),P.degrees(),curve,'gcd',g.degree(),'knownunit',unit_test is not None,'seconds',time.monotonic()-start,flush=True)
                    entry['pairs'].append(item)
                    (scratch/'partial.json').write_text(json.dumps({'records':records+[entry]},indent=2)+'\n')
            records.append(entry)
    except BaseException as e:(scratch/'report.json').write_text(json.dumps({'status':'BOUNDED_TWO_MARKER_ATLAS_STOP','error':str(e),'records':records,'seconds':time.monotonic()-start},indent=2)+'\n');raise
    signal.alarm(0);report={'status':'EXACT_TWO_MARKER_POLE_INTERSECTIONS_REQUIRE_REPLAY','records':records,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');return report
if __name__=='__main__':run()
