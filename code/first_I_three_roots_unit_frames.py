#!/usr/bin/env python3
"""Small exact unit Gaussian kernel frames on already-excluded pole open.

The localization adds only S21,T,D4,H4,H6 and the three known ratio infinity
and collision gates. No old arbitrary quartic-weight denominator is added.
300s,complexity16384,no unsupported pivot division.
"""
import json,math,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_uniform_cubic_rank import Units,generate
from exact_parameter_fraction import RF,PC,ZERO,ONE

def inputs(scratch):
    qc=fmpq_mpoly_ctx.get(('k','tau'));k,t=qc.gens();O=qc.constant(1)
    factors=[(k+1,-O),(k**3-k*k*t+3*k*k-k*t-k-3,-k*k+3*k*t+1),(k*((k+1)*t-8*k-4),8*k-2)]
    gates=[str(a)for a,b in factors]+[str(a*d-b*c)for i,(a,b)in enumerate(factors)for c,d in factors[:i]]
    gates += [r['H']for r in archive('research_inputs/first_I_pencil_gate_points_discovery.json')['records']if r['label']in['H4','H6']]
    gates += ['k^4-k^3*tau+2*k^3-6*k^2-k*tau+2*k+1']
    texts=generate(scratch/'units')['S21_factors']+[r['polynomial']for r in archive('research_inputs/first_I_A0_scalar_factors.json')['factors']]+gates
    return factors,gates,Units(texts)

def rf(q):
    D=math.lcm(*(int(c.denominator)for c in q.to_dict().values()))if q else 1
    return RF(PC.from_dict({e:int(c*D)for e,c in q.to_dict().items()}),PC.constant(D))

def frame(E,units,goal,deadline):
    rows=[{j:c for j,c in enumerate(row)if c}for row in E];history=[]
    for step in range(goal):
        assert time.monotonic()<deadline,'300-second small unit frame cap'
        choices=sorted((sum(c.complexity()for c in row.values()),i,j)for i,row in enumerate(rows)for j,c in row.items()if units.test(c.num)is not None and units.test(c.den)is not None)
        assert choices,('no supported unit in small frame',step)
        _,i,j=choices[0];pivot=rows[i][j];normal={h:c/pivot for h,c in rows[i].items()};history.append({'row':i,'column':j,'pivot':pivot.encode(),'normalized_pivot_row':{str(h):c.encode()for h,c in normal.items()}})
        for h,row in enumerate(rows):
            if h==i:continue
            a=row.pop(j,ZERO)
            if not a:continue
            for col,c in normal.items():
                if col==j:continue
                new=row.get(col,ZERO)-a*c;assert new.complexity()<=16384,'coefficient complexity16384'
                if new:row[col]=new
                else:row.pop(col,None)
        rows[i]={};print('SMALL_ROOT_UNIT_FRAME',step+1,'of',goal,flush=True)
    assert all(not row for row in rows),'rank greater than expected kernel dimension'
    piv=[r['column']for r in history];free=[j for j in range(8)if j not in piv];F=[[ZERO for h in free]for j in range(8)]
    for h,j in enumerate(free):F[j][h]=ONE
    for rec in reversed(history):
        j=rec['column'];normal={int(h):RF.decode(c)for h,c in rec['normalized_pivot_row'].items()}
        for h in range(len(free)):F[j][h]=-sum((c*F[col][h]for col,c in normal.items()if col!=j),ZERO)
    for row in E:
        for h in range(len(free)):assert not sum((c*F[j][h]for j,c in enumerate(row)),ZERO)
    return F,history,free

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_three_roots_unit_frames';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'report.json').exists(),'do not repeat completed/stopped unit frame'
    def expired(a,b):raise TimeoutError('300-second small-root unit-frame stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(300);factors,gates,units=inputs(scratch);geom=archive('research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz');qc=fmpq_mpoly_ctx.get(('k','tau'));ctx=fmpq_mpoly_ctx.get(('k','tau','u'));records=[]
    try:
        for i,(D,B)in enumerate(factors):
            E=[]
            for row in geom['matrix_E6x8']:
                rr=[]
                for text in row:
                    d=fmpq_mpoly(text,ctx).to_dict();rr.append(rf(qc.from_dict({e[:2]:c for e,c in d.items()if not e[2]})*D-qc.from_dict({e[:2]:c for e,c in d.items()if e[2]})*B))
                E.append(rr)
            F,history,free=frame(E,units,[5,5,4][i],start+300);records.append({'root_index':i,'unit_history':history,'free_columns':free,'kernel_fractions':[[c.encode()for c in row]for row in F]});(scratch/f'root{i}.json').write_text(json.dumps(records[-1],indent=2)+'\n')
    except BaseException as e:(scratch/'report.json').write_text(json.dumps({'status':'BOUNDED_SMALL_ROOT_UNIT_FRAME_STOP','error':str(e),'records':records,'seconds':time.monotonic()-start},indent=2)+'\n');raise
    signal.alarm(0);report={'status':'EXACT_THREE_ROOT_UNIT_KERNEL_FRAMES_ON_DECLARED_OPEN','additional_parameter_gates':gates,'unit_atoms':list(map(str,units.atoms)),'records':records,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
