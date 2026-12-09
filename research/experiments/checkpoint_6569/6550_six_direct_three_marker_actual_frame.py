"""Explore direct P*M_i degree-four identities in the original flat six.
Finite diagnostics select actual sources; no positive theorem before all-row
integer identities and their exact coefficient domains are checked.
"""
from pathlib import Path
import hashlib,json,math,struct,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat

started=time.monotonic();ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));V=list(ctx.gens()[:6]);d=json.load(open('work/5906_conditional_six_free_model.json'));m=json.load(open('work/5907_six_free_marker_tests.json'));Q=[fmpq_mpoly(s,ctx)for s in d['quadrics']];Phi=[fmpq_mpoly(s,ctx)for s in d['Phi33']];P=fmpq_mpoly(d['P'],ctx);M=[fmpq_mpoly(s,ctx)for s in m['marker_linears']]
sources=[q*V[i]*V[j]for q in Q for i in range(6)for j in range(i,6)]+Phi;targets=[P*p for p in M];ns=len(sources);nt=len(targets);assert(ns,nt)==(348,3)
def record(p):
    if not p:return {},{'QQ_scale':'1','k_tau_unit_shift':[0,0]},(0,0,0)
    den=math.lcm(*(int(c.denominator)for c in p.to_dict().values()));p*=den;content=math.gcd(*(abs(int(c))for c in p.to_dict().values()));shift=[int(min(e[i]for e in p.monoms()))for i in[6,7]];out={};degree=0
    for e,c in p.to_dict().items():
        assert sum(e[:6])==4;word=sum(int(a)<<(4*j)for j,a in enumerate(e[:6]));a=int(e[6])-shift[0];b=int(e[7])-shift[1];assert a<256 and b<256;out.setdefault(word,{})[a|(b<<8)]=int(c)//content;degree=max(degree,a+b)
    return out,{'QQ_scale':str(den)+'/'+str(content),'k_tau_unit_shift':shift},(degree,len(p),len(out))
records=[record(p)for p in sources+targets];columns=[r[0]for r in records];rows=sorted(set().union(*(set(c)for c in columns)));assert len(rows)==126
order=sorted(range(ns),key=lambda j:(records[j][2],j));trials=[];frame=None
for prime,k,tau,label in [(1000000007,8,9,'generic8_9'),(1000000009,3,17,'generic3_17'),(1000000007,2,pow(2,-1,1000000007),'k2_tauhalf'),(1000000009,2,6*pow(7,-1,1000000009)%1000000009,'k2_tau6over7'),(1000000007,500000003,17,'k_minus_half')]:
    def ev(dd):return sum(c*pow(k,e&255,prime)*pow(tau,e>>8,prime)for e,c in dd.items())%prime
    values=[{r:ev(dd)for r,dd in c.items()}for c in columns];rr,rank=nmod_mat([[values[j].get(r,0)for j in order]for r in rows],prime).rref();selected=[order[next(j for j in range(ns)if rr[i,j])]for i in range(rank)]
    rt,rank2=nmod_mat([[values[j].get(r,0)for r in rows]for j in selected],prime).rref();assert rank2==rank;minor=[rows[next(j for j in range(len(rows))if rt[i,j])]for i in range(rank)]
    A=nmod_mat([[values[j].get(r,0)for j in selected]for r in minor],prime);B=nmod_mat([[values[j].get(r,0)for j in range(ns,ns+nt)]for r in minor],prime);X=A.inv()*B
    lhs=nmod_mat([[values[j].get(r,0)for j in selected]for r in rows],prime)*X;rhs=nmod_mat([[values[j].get(r,0)for j in range(ns,ns+nt)]for r in rows],prime)
    individual=[all(lhs[i,h]==rhs[i,h]for i in range(len(rows)))for h in range(nt)];trial={'label':label,'prime':prime,'k':k,'tau':tau,'source_rank':rank,'all126_rows_target_membership_diagnostic':individual};trials.append(trial);print('FINITE_SIX_DIRECT_MARKERS_ONLY',trial,flush=True)
    if all(individual)and frame is None:frame=(selected,minor)
r={'status':'FINITE_SIX_DIRECT_THREE_PM_DIAGNOSTIC_AND_ACTUAL_SOURCE_FRAME_NOT_MEMBERSHIP_PROOF','source_count':ns,'target_count':nt,'all_word_rows':126,'trials':trials,'scope':'Original flat-six frame conditional; no K assumption in these target identities. All-row characteristic-zero verification and domain/sourcebinding mandatory.'}
if frame:
    selected,minor=frame;path=Path('work/6550_six_direct_three_marker_actual_frame.bin');keys=selected+[100000+i for i in range(nt)]
    with path.open('wb')as f:
        f.write(struct.pack('<IIII',0x41533447,len(selected),len(rows),nt));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<'+'Q'*len(minor),*minor))
        for j in selected+list(range(ns,ns+nt)):
            col=columns[j];f.write(struct.pack('<I',len(col)))
            for row,dd in sorted(col.items()):
                f.write(struct.pack('<QI',row,len(dd)))
                for e,c in sorted(dd.items()):bs=str(c).encode();f.write(struct.pack('<II',e,len(bs)));f.write(bs)
    r.update(selected_source_keys=selected,source_unit_scales=[records[j][1]for j in selected],target_unit_scales=[records[j][1]for j in range(ns,ns+nt)],minor_word_rows=minor,frame_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),frame_bytes=path.stat().st_size)
r['seconds']=time.monotonic()-started;Path('work/6550_six_direct_three_marker_actual_frame.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
