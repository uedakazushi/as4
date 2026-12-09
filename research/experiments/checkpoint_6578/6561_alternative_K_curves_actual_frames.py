"""Actual quartic P*K source frames on the two remaining K curves.

The rational parametrizations cover every closed point: gcd(A,B)=1 is
checked. Only QQ, k and powers of the nonzero curve denominator are used.
"""
from pathlib import Path
import hashlib,json,math,struct,sys,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
started=time.monotonic();label=sys.argv[1];assert label in['F1','F2'];pc=fmpq_mpoly_ctx.get(('k','tau'));k,tau=pc.gens();x=fmpq_poly([0,1]);A=x if label=='F1'else x*(x*x+1);B=(x-1)**2 if label=='F1'else x**4+2*x**3-6*x*x+2*x+1;assert A.gcd(B).degree()==0
old=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));ctx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k',));V=list(ctx.gens()[:6]);lit=json.load(open('work/5935_six_marker_rank_one_pencil.json'));model=json.load(open('work/5906_conditional_six_free_model.json'));Dk=k*(k+fmpq(1,2));Ktilde=old.constant(0)
for j,c in enumerate(lit['K_coefficients']):
    n,d=fmpq_mpoly(c['n'],pc),fmpq_mpoly(c['d'],pc);Ktilde+=old.from_dict({(0,)*6+e:v for e,v in(n*(Dk//d)).to_dict().items()})*old.gen(j)
Q=[fmpq_mpoly(s,old)for s in model['quadrics']];Phi=[fmpq_mpoly(s,old)for s in model['Phi33']];P=fmpq_mpoly(model['P'],old);W=list(old.gens()[:6]);sources=[q*W[i]*W[j]for q in Q for i in range(6)for j in range(i,6)]+Phi;target=P*Ktilde
def record(p):
    if not p:return{}, {'QQscale':'1','k_power_divided':0,'A_power_multiplied':0},(0,0,0)
    mt=int(p.degrees()[7]);groups={}
    for e,c in p.to_dict().items():
        assert sum(e[:6])==4
        groups[e[:6]]=groups.get(e[:6],fmpq_poly([]))+c*x**int(e[6])*B**int(e[7])*A**(mt-int(e[7]))
    groups={e:p for e,p in groups.items()if p}
    if not groups:return{}, {'QQscale':'1','k_power_divided':0,'A_power_multiplied':mt},(0,0,0)
    den=math.lcm(*(int(c.denominator)for p in groups.values()for c in p));gg=math.gcd(*(abs(int(c*den))for p in groups.values()for c in p));shift=min(i for p in groups.values()for i,c in enumerate(p)if c);out={};terms=0;degree=0
    for e,p in groups.items():
        row=sum(int(a)<<(4*j)for j,a in enumerate(e));dd={}
        for i,c in enumerate(p):
            if c:assert i-shift<256;dd[i-shift]=int(c*den)//gg;terms+=1;degree=max(degree,i-shift)
        out[row]=dd
    return out,{'QQscale':str(den)+'/'+str(gg),'k_power_divided':shift,'A_power_multiplied':mt},(degree,terms,len(out))
records=[record(p)for p in sources+[target]];columns=[r[0]for r in records];ns=len(sources);rows=sorted(set().union(*(set(c)for c in columns)));assert len(rows)==126;order=sorted(range(ns),key=lambda j:(records[j][2][1],records[j][2][0],records[j][2][2],j));trials=[];frame=None
for prime,point in[(1000000007,(-pow(3,-1,1000000007))%1000000007),(1000000009,3),(1000000007,8)]:
    def ev(dd):return sum(c*pow(point,i,prime)for i,c in dd.items())%prime
    values=[{r:ev(dd)for r,dd in col.items()}for col in columns];rr,rank=nmod_mat([[values[j].get(r,0)for j in order]for r in rows],prime).rref();selected=[order[next(j for j in range(ns)if rr[i,j])]for i in range(rank)];rt,rank2=nmod_mat([[values[j].get(r,0)for r in rows]for j in selected],prime).rref();assert rank2==rank;minor=[rows[next(j for j in range(len(rows))if rt[i,j])]for i in range(rank)]
    A0=nmod_mat([[values[j].get(r,0)for j in selected]for r in minor],prime);B0=nmod_mat([[values[ns].get(r,0)]for r in minor],prime);X=A0.inv()*B0;passed=nmod_mat([[values[j].get(r,0)for j in selected]for r in rows],prime)*X==nmod_mat([[values[ns].get(r,0)]for r in rows],prime);trials.append({'prime':prime,'k':point,'actual_source_rank':rank,'all126row_target_membership_diagnostic':passed});print('FINITE_CURVE_PK_ONLY',label,trials[-1],flush=True)
    if passed and frame is None:frame=(selected,minor)
report={'status':'UNIVARIATE_ACTUAL_CURVE_PK_FRAME_DISCOVERY_ONLY','curve':label,'curve_tau_numerator_coefficients':list(map(str,B.coeffs())),'curve_tau_denominator_coefficients':list(map(str,A.coeffs())),'parametrization_coefficient_gcd_degree':0,'trials':trials,'source_count':ns,'all_word_rows':126,'scope':'All126row integer check/sourcebinding/actual denominator cover mandatory; no closed AS or K necessity conclusion yet.'}
if frame:
    selected,minor=frame;prefix=Path('work/6561_'+label+'_PK_actual_frame');keys=selected+[100000]
    with prefix.with_suffix('.bin').open('wb')as f:
        f.write(struct.pack('<IIII',0x41533447,len(selected),len(rows),1));f.write(struct.pack('<'+'I'*len(keys),*keys));f.write(struct.pack('<'+'Q'*len(minor),*minor))
        for j in selected+[ns]:
            col=columns[j];f.write(struct.pack('<I',len(col)))
            for r,dd in sorted(col.items()):
                f.write(struct.pack('<QI',r,len(dd)))
                for i,c in sorted(dd.items()):bs=str(c).encode();f.write(struct.pack('<II',i,len(bs)));f.write(bs)
    report.update(selected_actual_source_keys=selected,actual_source_unit_scales=[records[j][1]for j in selected],target_unit_scale=records[-1][1],matrix_sha256=hashlib.sha256(prefix.with_suffix('.bin').read_bytes()).hexdigest(),matrix_bytes=prefix.with_suffix('.bin').stat().st_size)
report['seconds']=time.monotonic()-started;Path('work/6561_'+label+'_PK_actual_frame.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],label,report['seconds'],flush=True)
