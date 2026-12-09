#!/usr/bin/env python3
"""Finite degree15 number-field PA0 via a bounded constant QQ Dixon system.

This is not the stopped QQ(k) fill search or a Groebner computation. All
coefficients are reduced in QQ[k]/g before elimination. NF preprocessing
has60s, block dimension<=5000 and coefficient bits<=4096, Dixon has300s.
The original495 field-polynomial rows must all replay exactly.
"""
import json,time,itertools
from pathlib import Path
from flint import fmpq_poly,fmpz_poly,fmpq,fmpq_mat,nmod_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_tau24_A0_probe import source_data,Z
from first_I_reflected_regular_points import ROOT,archive

def run(scratch,curve=15):
    start=time.monotonic();sources,target,spec=source_data(scratch)
    pc=fmpq_mpoly_ctx.get(('k','tau'));s=archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1];co={}
    for (a,b),v in fmpq_mpoly(s,pc).to_dict().items():assert v.denominator==1;co[a]=co.get(a,0)+int(v)*24**b
    g=fmpz_poly([co.get(i,0)for i in range(max(co)+1)]);g//=g.content()
    cc,fs=g.factor();assert int(cc)==1 and list(fs)==[(g,1)];d=g.degree();assert d==curve
    G=fmpq_poly(g)/g.leading_coefficient();zero=fmpq_poly([]);one=fmpq_poly([1]);x=fmpq_poly([0,1])
    def reduce(q):return fmpq_poly(q)%G
    p,k=(1009,650)if curve==15 else (1013,516);assert int(g(k))%p==0
    M=nmod_mat([[int(s.get(i,Z)(k))%p for s in sources]for i in range(495)],p);R,rk=M.rref();cols=[next(j for j in range(M.ncols())if R[i,j])for i in range(rk)]
    aug=nmod_mat([row+[int(target.get(i,Z)(k))%p]for i,row in enumerate(M.tolist())],p);assert aug.rank()==rk
    N=nmod_mat([[M[i,j]for i in range(495)]for j in cols],p);RR,r=N.rref();assert r==rk;ids=[next(j for j in range(495)if RR[i,j])for i in range(rk)]
    raw=[{i:reduce(v)for i,v in s.items()}for s in sources];tg={i:reduce(v)for i,v in target.items()}
    rows=[{j:raw[c][i]for j,c in enumerate(cols)if raw[c].get(i,zero)}for i in ids];rhs=[tg.get(i,zero)for i in ids]
    active=set(range(rk));available=set(range(rk));support=[{i for i,row in enumerate(rows)if j in row}for j in range(rk)];history=[];pre=time.monotonic()
    print('FINITE_NF_RANK',rk,'block_before',rk*d,'seconds',pre-start,flush=True)
    while len(active)*d>4500:
        if time.monotonic()-pre>60:raise TimeoutError('NF preprocessing60s; no proof')
        candidates=[]
        for i in sorted(active,key=lambda i:len(rows[i]))[:24]:
            for j,v in rows[i].items():candidates.append(((len(rows[i])-1)*(len(support[j])-1),v.degree(),i,j))
        for j in sorted(available,key=lambda j:len(support[j]))[:24]:
            for i in sorted(support[j],key=lambda i:len(rows[i]))[:2]:candidates.append(((len(rows[i])-1)*(len(support[j])-1),rows[i][j].degree(),i,j))
        cost,degree,i,j=min(candidates);gg,inv,other=rows[i][j].xgcd(G);assert gg.degree()==0;inv/=gg[0]
        rr={c:(v*inv)%G for c,v in rows[i].items()if c!=j};tt=(rhs[i]*inv)%G
        for h in list(support[j]):
            if h==i:continue
            factor=rows[h].pop(j);rhs[h]=(rhs[h]-factor*tt)%G
            for c,v in rr.items():
                nv=(rows[h].get(c,zero)-factor*v)%G
                if nv:rows[h][c]=nv;support[c].add(h)
                elif c in rows[h]:del rows[h][c];support[c].discard(h)
        for c in rows[i]:support[c].discard(i)
        support[j].clear();active.remove(i);available.remove(j);history.append((j,tt,rr))
        if len(history)%25==0:print('FINITE_NF_PIVOTS',len(history),'remaining',len(active),'seconds',time.monotonic()-pre,flush=True)
    ai=sorted(active);ac=sorted(available);n=len(ai);size=n*d;assert size<=5000 and n==len(ac)
    def bits(q):return max([int(q.denom()).bit_length()]+[abs(int(v)).bit_length()for v in q.numer().coeffs()])
    maxbits=max(bits(v)for i in ai for v in list(rows[i].values())+[rhs[i]]);assert maxbits<=4096,('NF coefficient gate',maxbits)
    print('FINITE_QQ_BLOCK_START',size,'entry_bits',maxbits,'seconds',time.monotonic()-start,flush=True)
    A=fmpq_mat(size,size);B=fmpq_mat(size,1)
    for ii,i in enumerate(ai):
        for t,v in enumerate(rhs[i].coeffs()):B[ii*d+t,0]=v
        for jj,j in enumerate(ac):
            v=rows[i].get(j,zero)
            if not v:continue
            for col in range(d):
                for t,c in enumerate(v.coeffs()):
                    if c:A[ii*d+t,jj*d+col]=c
                v=(v*x)%G
        if ii%50==0:print('FINITE_QQ_BLOCK_ROWS',ii,'seconds',time.monotonic()-start,flush=True)
    # Caller caps the whole process; the separate spawned solve is bounded.
    import multiprocessing
    context=multiprocessing.get_context('fork');receiver,sender=context.Pipe(False)
    def solve_child():
        X=A.solve(B,algorithm='dixon');sender.send([[str(X[i,0])for i in range(size)]])
    process=context.Process(target=solve_child);process.start();sender.close()
    if not receiver.poll(300):process.terminate();process.join();raise TimeoutError('finite QQ Dixon300s; no proof')
    values=receiver.recv()[0];process.join(5);assert process.exitcode==0
    Y={j:fmpq_poly([fmpq(v)for v in values[h*d:(h+1)*d]])for h,j in enumerate(ac)}
    for j,t,row in reversed(history):Y[j]=(t-sum((v*Y[c]for c,v in row.items()),zero))%G
    print('FINITE_QQ_BLOCK_SOLVED','seconds',time.monotonic()-start,flush=True)
    for i in range(495):
        result=sum((raw[c].get(i,zero)*Y[j]for j,c in enumerate(cols)),zero)%G
        assert result==tg.get(i,zero),('original495 NF polynomial row',i)
    record={'status':'EXACT_ORIGINAL_PA0_ALL495_IN_DEGREE'+str(curve)+'_TAU24_FIELD','field_polynomial':list(map(int,g.coeffs())),'selected_sources':cols,'weights':[[str(c)for c in Y[j].coeffs()]for j in range(rk)],'all495_original_rows':True,'block_size':size,'block_coefficient_bits':maxbits,'seconds':time.monotonic()-start};(scratch/'report.json').write_text(json.dumps(record,indent=2)+'\n');print(record['status'],time.monotonic()-start,flush=True);return record

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--curve',type=int,default=15,choices=[15,38]);a=ap.parse_args();run(ROOT/('work/first_I_tau24_finite_linear'+(''if a.curve==15 else '_38')),a.curve)
