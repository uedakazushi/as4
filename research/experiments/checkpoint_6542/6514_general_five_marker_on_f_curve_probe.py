"""Finite diagnostics for the two-parameter conditional five-space.

These are discovery tests. No closed-parameter or characteristic-zero theorem
is inferred from ranks or membership at these finite evaluation points.
"""
from pathlib import Path
import hashlib,itertools,json,math,struct,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat

started=time.monotonic()
model_path=Path('work/5936_five_after_quadric_K_model.json')
marker_path=Path('work/5940_five_all258_three_PL.json')
model=json.loads(model_path.read_text()); marker_data=json.loads(marker_path.read_text())
ctx=fmpq_mpoly_ctx.get(tuple('w'+str(i)for i in range(5))+('k','tau'))
V=list(ctx.gens()[:5])
Q=[fmpq_mpoly(s,ctx)for s in model['quadrics']]
Phi=[fmpq_mpoly(s,ctx)for s in model['Phi33']]
P=fmpq_mpoly(model['P'],ctx)
markers=[fmpq_mpoly(s,ctx)for s in marker_data['target_linears'][:2]]
sources=[q*V[i]*V[j]for q in Q for i in range(5)for j in range(i,5)]+Phi
targets=[P*m for m in markers]
assert len(sources)==258

def record(p):
    if not p:return {},{'QQ_scale':'1','k_power_divided':0,'tau_power_divided':0},(0,0,0)
    den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den
    content=math.gcd(*(abs(int(c))for c in p.to_dict().values()))
    shift_k=int(min(e[5]for e in p.monoms()));shift_tau=int(min(e[6]for e in p.monoms()))
    out={};degree=0
    for e,c in p.to_dict().items():
        word=sum(int(a)<<(4*j)for j,a in enumerate(e[:5]));a=e[5]-shift_k;b=e[6]-shift_tau
        assert 0<=a<256 and 0<=b<256
        out.setdefault(word,{})[int(a)|(int(b)<<8)]=int(c)//content
        degree=max(degree,a+b)
    return out,{'QQ_scale':str(den)+'/'+str(content),'k_power_divided':shift_k,'tau_power_divided':shift_tau},(degree,len(p),len(out))

records=[record(p)for p in sources+targets]
columns=[r[0]for r in records];rows=sorted(set().union(*(set(c)for c in columns)))
assert len(rows)==70
order=sorted(range(258),key=lambda j:(records[j][2],j));trials=[];frame=None
for prime,k,tau in [(1000000007,3,158*pow(33,-1,1000000007)%1000000007),(1000000009,3,158*pow(33,-1,1000000009)%1000000009)]:
    def evaluate(dd):return sum(c*pow(k,e&255,prime)*pow(tau,e>>8,prime)for e,c in dd.items())%prime
    values=[{r:evaluate(dd)for r,dd in c.items()}for c in columns]
    rr,rank=nmod_mat([[values[j].get(r,0)for j in order]for r in rows],prime).rref()
    selected=[order[next(j for j in range(258)if rr[i,j])]for i in range(rank)]
    rt,trank=nmod_mat([[values[j].get(r,0)for r in rows]for j in selected],prime).rref();assert trank==rank
    minor=[rows[next(j for j in range(len(rows))if rt[i,j])]for i in range(rank)]
    A=nmod_mat([[values[j].get(r,0)for j in selected]for r in minor],prime)
    B=nmod_mat([[values[j].get(r,0)for j in [258,259]]for r in minor],prime)
    X=A.inv()*B
    passed=nmod_mat([[values[j].get(r,0)for j in selected]for r in rows],prime)*X==nmod_mat([[values[j].get(r,0)for j in [258,259]]for r in rows],prime)
    trial={'prime':prime,'k':k,'tau':tau,'actual_source_rank_at_point':rank,'all70rows_both_targets_in_actual_source_span':passed}
    trials.append(trial);print('FINITE_ONLY',trial,flush=True)
    if passed and frame is None:frame=(selected,minor)

report={'status':'FINITE_TWO_PARAMETER_CONDITIONAL_FIVE_MARKER_DIAGNOSTIC_ONLY','source_input_sha256':{str(p):hashlib.sha256(p.read_bytes()).hexdigest()for p in [model_path,marker_path]},'rational_curve_probe':{'curve':'5*k^3-6*k^2*tau+6*k^2+7*k*tau-8*k-7','k':'3','tau':'158/33'},'trials':trials,'source_count':258,'all_word_rows':70,'limitations':['Finite tests do not prove characteristic-zero membership or an upper rank bound.','Five-space is conditional on the original and additional linear necessities and K.','Two-variable gcd one does not imply a closed cover.'],'seconds':time.monotonic()-started}
if frame is not None:
    selected,minor=frame;out=Path('work/6514_general_five_two_marker_actual_frame.bin');keys=selected+[100000,100001]
    with out.open('wb')as f:
        f.write(struct.pack('<IIII',0x41533447,len(selected),len(rows),2));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<'+'Q'*len(minor),*minor))
        for j in selected+[258,259]:
            col=columns[j];f.write(struct.pack('<I',len(col)))
            for r,dd in sorted(col.items()):
                f.write(struct.pack('<QI',r,len(dd)))
                for ex,c in sorted(dd.items()):
                    bs=str(c).encode();f.write(struct.pack('<II',ex,len(bs)));f.write(bs)
    report['selected_source_keys']=selected;report['minor_word_rows']=minor;report['all_word_rows_list']=rows
    report['frame_sha256']=hashlib.sha256(out.read_bytes()).hexdigest();report['frame_bytes']=out.stat().st_size
    report['selected_source_unit_scales']=[records[j][1]for j in selected];report['target_unit_scales']=[records[j][1]for j in [258,259]]
Path('work/6514_general_five_marker_degree4_probe.json').write_text(json.dumps(report,indent=2)+'\n')
print(report['status'],report['seconds'],flush=True)
