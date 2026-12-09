#!/usr/bin/env python3
"""New positive quartic frames on the four rational coefficient graphs.

First37 positive forms plus the actual four lower combinations are used;
the old quartic forms are never divided on their pole. Native rref4x66
has120seconds;indexed S check300seconds;whole stage600seconds.
"""
import argparse,hashlib,itertools,json,math,os,signal,subprocess,time
from pathlib import Path
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive,prepare
from exact_parameter_fraction import RF,PC,ZERO
from first_I_tau24_A0_probe import ep,up,Z,ONE

GRAPHS={'L2':([2,2],[0,1]),'L2_reciprocal':([2,2],[1]),'L21':([-1,6,-1],[0,1]),'D4':([1,2,-6,2,1],[0,1,0,1])}
LITERAL='research/experiments/checkpoint_6064/6063_four_quartic_membership_state.json.gz'


def specialized_generators(graph):
    A,B=map(fmpz_poly,GRAPHS[graph]);qc=fmpq_mpoly_ctx.get(('k','tau'));x=fmpz_poly([0,1]);cache={}
    def text(s):
        if s not in cache:
            p=fmpq_mpoly(s,qc);D=max((int(b)for a,b in p.to_dict()),default=0);cden=math.lcm(*(int(c.denominator)for c in p.coeffs()))if p else 1
            num=sum((int(c*cden)*x**int(a)*A**int(b)*B**(D-int(b))for(a,b),c in p.to_dict().items()),Z)
            cache[s]=RF(ep(num),ep(cden*B**D))
        return cache[s]
    candidate=archive('research/experiments/checkpoint_6055/6051_compact_GB_candidate_degree4.json.gz')
    priority=candidate['variable_priority'];key=lambda m:(sum(m),tuple(-m[j]for j in reversed(priority)))
    G=[]
    for raw in candidate['generators'][:37]:
        original_head=max((tuple(m)for m,s in raw),key=key)
        assert text(next(s for m,s in raw if tuple(m)==original_head)),('original first37 head vanishes on graph',graph)
        row={tuple(m):text(s)for m,s in raw};row={m:c for m,c in row.items()if c};assert row
        lm=max(row,key=key);assert lm==original_head;lead=row[lm];G.append({m:c/lead for m,c in row.items()})
    literal=archive(LITERAL)
    return A,B,text,G,priority,key,literal


def table(G,degree,key):
    mons=sorted({tuple(ix.count(j)for j in range(9))for ix in itertools.combinations_with_replacement(range(9),degree)},key=key,reverse=True)
    where={m:i for i,m in enumerate(mons)};heads=[max(q,key=key)for q in G];steps=[]
    for i,m in enumerate(mons):
        j=next((j for j,h in enumerate(heads)if all(a<=b for a,b in zip(h,m))),None)
        if j is None:steps.append(None);continue
        shift=tuple(a-b for a,b in zip(m,heads[j]));tail=[]
        for mon,c in G[j].items():
            if mon==heads[j]:continue
            at=where[tuple(a+b for a,b in zip(mon,shift))];assert at>i;tail.append((at,c))
        steps.append((j,shift,tail))
    return mons,where,steps


def reduce(q,T,encode_trace=False):
    mons,where,steps=T;coeff=[q.get(m,ZERO)for m in mons];trace=[];count=0
    for i,step in enumerate(steps):
        c=coeff[i]
        if not c or step is None:continue
        j,shift,tail=step;coeff[i]=ZERO
        if encode_trace:trace.append([j,list(shift),c.encode()])
        for at,b in tail:
            value=coeff[at]-c*b;assert value.complexity()<=16384,'graph RF complexity16384';coeff[at]=value
        count+=1
    return {m:c for m,c in zip(mons,coeff)if c},trace,count


def run(graph,resume_input_path=False):
    start=time.monotonic();scratch=ROOT/('work/first_I_graph_positive_quartic_'+graph);scratch.mkdir(exist_ok=True)
    spent=0
    if resume_input_path:
        previous=json.loads((scratch/'report.json').read_text());assert previous['status']=='BOUNDED_GRAPH_POSITIVE_QUARTIC_STOP'and '6054_completed_degree4_relations.json.gz.parts.json'in previous['error']
        assert 'positive_quartic_residuals'not in previous and not(scratch/'input.txt').exists()
        spent=previous['seconds'];assert spent<600;(scratch/'report.json').rename(scratch/'stopped_before_input_path_fix.json')
    assert not(scratch/'report.json').exists(),'do not repeat a completed/stopped graph stage'
    def expired(a,b):raise TimeoutError('600-second graph positive-quartic stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(math.ceil(600-spent))
    result={'status':'GRAPH_POSITIVE_QUARTIC_WIP','graph':graph}
    try:
        A,B,text,G,priority,key,literal=specialized_generators(graph);assert len(G)==37
        def encode(q):return [[list(m),c.encode()]for m,c in sorted(q.items(),key=lambda r:key(r[0]),reverse=True)]
        T=table(G,4,key);mons,where,steps=T;standard=[m for m,s in zip(mons,steps)if s is None];assert len(standard)==66
        H=[];reductions=[]
        for i,rec in enumerate(literal['completed_relations']):
            q={}
            for j,shift,c in rec['lower_generator_coefficients']:
                assert j<37;v=text(c['n'])/text(c['d'])if isinstance(c,dict)else text(c[0])/text(c[1])
                for m,b in G[j].items():
                    at=tuple(a+b for a,b in zip(m,shift));value=q.get(at,ZERO)+v*b
                    if value:q[at]=value
                    else:q.pop(at,None)
            residual,trace,count=reduce(q,T,True);assert residual
            H.append(residual);reductions.append({'source_lower_index':i,'positive_reduction_trace':trace,'residual':encode(residual)})
            print('GRAPH_QUARTIC_POSITIVE_RESIDUAL',graph,i,'terms',len(residual),'seconds',time.monotonic()-start,flush=True)
        result.update(first37_basis=[encode(q)for q in G],positive_quartic_residuals=reductions)
        assert len(H)==4
        rows=[];clears=[]
        for q in H:
            D=ONE
            for c in q.values():d=up(c.den);D=D//D.gcd(d)*d
            row=[up(q[m].num)*(D//up(q[m].den))if m in q else Z for m in standard];g=Z
            for c in row:g=g.gcd(c)
            assert g;rows.append([c//g for c in row]);clears.append({'denominator':list(map(int,D.coeffs())),'content':list(map(int,g.coeffs()))})
        env=os.environ.copy();lib='/tmp/as4-singular/usr/lib/x86_64-linux-gnu/libflint.so.17.0.0';env['LD_LIBRARY_PATH']=str(Path(lib).parent)+os.pathsep+env.get('LD_LIBRARY_PATH','');binary=scratch/'rref'
        subprocess.run(['g++','-O2','-std=c++17','-I/tmp/as4-singular/usr/include',str(ROOT/'code/first_I_bounded_univariate_rref.cpp'),lib,'-lgmp','-o',str(binary)],env=env,check=True,timeout=30)
        def line(p):return str(len(p.coeffs()))+' '+' '.join(map(str,p.coeffs()))+'\n'
        inp=scratch/'input.txt';dest=scratch/'output.txt';inp.write_text('4 70\n'+''.join(line(p)for i,row in enumerate(rows)for p in row+[ONE if i==j else Z for j in range(4)]))
        p=subprocess.run([str(binary),str(inp),str(dest)],env=env,capture_output=True,text=True,timeout=min(120,600-(time.monotonic()-start)));(scratch/'native.out').write_text(p.stdout+p.stderr);assert p.returncode==0,p.stderr
        def read(s):a=list(map(int,s.split()));assert a[0]==len(a)-1;return fmpz_poly(a[1:])
        lines=dest.read_text().splitlines();assert lines[0]=='4 70 4';D=read(lines[1]);flat=list(map(read,lines[2:]));assert len(flat)==280;out=[flat[i*70:(i+1)*70]for i in range(4)];quartics=[]
        for i,row in enumerate(out):
            for j in range(66):assert row[j]==sum((row[66+h]*rows[h][j]for h in range(4)),Z),'all integer positive graph rref identities'
            head=next(j for j,a in enumerate(row[:66])if a);assert row[head]==D;quartics.append({m:RF(ep(c),ep(D))for m,c in zip(standard,row)if c})
        result.update(quartic_rref_basis=[encode(q)for q in quartics],quartic_source_clears=clears,quartic_rref_denominator=list(map(int,D.coeffs())),
            quartic_integer_transformation=[[list(map(int,p.coeffs()))for p in row[66:]]for row in out],all264_integer_change_entries_exact=True)
        G+=quartics;heads=[max(q,key=key)for q in G];tables={d:table(G,d,key)for d in[3,4]};std={str(d):sum(s is None for s in tables[d][2])for d in tables};assert std=={'3':48,'4':62},std
        pairs=[]
        for i in range(len(G)):
            for j in range(i):
                lcm=tuple(max(a,b)for a,b in zip(heads[i],heads[j]));degree=sum(lcm)
                if degree<=4 and any(min(a,b)for a,b in zip(heads[i],heads[j])):pairs.append((i,j,lcm,degree))
        Sstart=time.monotonic();Sreport=[]
        for at,(i,j,lcm,degree)in enumerate(pairs):
            assert time.monotonic()-Sstart<300,'300-second graph indexed S cap'
            q={}
            for h,sign in[(i,1),(j,-1)]:
                shift=tuple(a-b for a,b in zip(lcm,heads[h]))
                for m,c in G[h].items():
                    mon=tuple(a+b for a,b in zip(m,shift));v=q.get(mon,ZERO)+sign*c
                    if v:q[mon]=v
                    else:q.pop(mon,None)
            rem,tr,count=reduce(q,tables[degree]);assert time.monotonic()-Sstart<300,'300-second graph indexed S cap';assert not rem,('actual graph S remainder',graph,i,j)
            Sreport.append({'pair':[i,j],'lcm':list(lcm),'degree':degree,'exact_zero':True,'steps':count})
            if(at+1)%10==0:print('GRAPH_INDEXED_S_PASS',graph,at+1,'of',len(pairs),'seconds',time.monotonic()-start,flush=True)
        pins=['research/experiments/checkpoint_6055/6051_compact_GB_candidate_degree4.json.gz',LITERAL,'code/first_I_bounded_univariate_rref.cpp','certificates/first_I_Q3_reduced_open_rank.json.gz','certificates/first_I_four_support_curves_generic_exclusion.json.gz']
        result.update(status='EXACT_GRAPH_POSITIVE41_TRUNCATED_BASIS_Q4RANK433',tau_numerator=list(map(int,A.coeffs())),tau_denominator=list(map(int,B.coeffs())),all_S_pairs=Sreport,standard_monomial_counts=std,
            pinned_inputs={p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},seconds=spent+time.monotonic()-start)
    except BaseException as e:
        result.update(status='BOUNDED_GRAPH_POSITIVE_QUARTIC_STOP',error=str(e),seconds=spent+time.monotonic()-start);(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');raise
    signal.alarm(0);(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],graph,'seconds',time.monotonic()-start,flush=True);return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('graph',choices=list(GRAPHS));ap.add_argument('--resume-input-path',action='store_true');a=ap.parse_args();run(a.graph,a.resume_input_path)
