#!/usr/bin/env python3
"""Exact small QQ residual solve and left annihilator at tau2.

Uses292 selected columns in493 original residual rows;no field solver gate
is enlarged. Full original-source identities still require prefix reversal.
"""
import json,signal,struct,time
from pathlib import Path
from flint import fmpq,fmpq_mat
from first_I_reflected_regular_points import ROOT


def read_constant(path):
    data=Path(path).read_bytes();pos=0
    def u32():
        nonlocal pos
        x=struct.unpack_from('<I',data,pos)[0];pos+=4;return x
    def u64():
        nonlocal pos
        x=struct.unpack_from('<Q',data,pos)[0];pos+=8;return x
    assert u32()==0x4153344B;assert u32()==0;ns,nt=u32(),u32();cols={}
    for j in range(ns+nt):
        key,n=u32(),u32();col={}
        for i in range(n):
            row=u64();nterms=u32();assert nterms==1 and u32()==0
            size=u32();v=int(data[pos:pos+size]);pos+=size;assert v;col[row]=v
        cols[key]=col
    assert pos==len(data);return ns,nt,cols


def run():
    start=time.monotonic();signal.signal(signal.SIGALRM,lambda a,b:(_ for _ in()).throw(TimeoutError('120-second constant residual lift')));signal.alarm(120)
    work=ROOT/'work/first_I_simple_xy_one_tau2_residual_lift';work.mkdir(exist_ok=True);assert not(work/'report.json').exists()
    old=ROOT/'work/first_I_simple_xy_one_prefix_tau2';ns,nt,cols=read_constant(old/'prescribed828_state.bin');assert(ns,nt)==(837,3)
    trace=[tuple(map(int,line.split()))for line in(old/'residual_pivots.txt').read_text().splitlines()[1:]]
    assert len(trace)==292;keys,rows=map(list,zip(*trace));assert len(set(keys))==len(set(rows))==292
    allrows=sorted({r for q in cols.values()for r in q});assert len(allrows)==493
    A=fmpq_mat([[cols[k].get(r,0)for k in keys]for r in rows]);B=fmpq_mat([[cols[k].get(r,0)for k in[1665,1667]]for r in rows])
    X=A.solve(B);large=fmpq_mat([[cols[k].get(r,0)for k in keys]for r in allrows]);rhs=fmpq_mat([[cols[k].get(r,0)for k in[1665,1667]]for r in allrows]);assert large*X==rhs
    bad=fmpq_mat(X);bad[0,0]+=1;assert large*bad!=rhs
    _,_,final=read_constant(old/'residual_state.bin');R=next(iter(final[1666]));assert R not in rows
    rhsrow=fmpq_mat([[-cols[k].get(R,0)]for k in keys]);values=A.transpose().solve(rhsrow)
    lam={R:fmpq(1)};lam.update({r:values[i,0]for i,r in enumerate(rows)if values[i,0]})
    for key,col in cols.items():
        v=sum((lam.get(r,fmpq(0))*c for r,c in col.items()),fmpq(0))
        if key<1665 or key in[1665,1667]:assert not v
        else:assert key==1666 and v;obstruction=v
    with(work/'weights.txt').open('w')as out:
        out.write('292\n')
        for i,k in enumerate(keys):out.write(f'{k} {X[i,0]} {X[i,1]}\n')
    with(work/'lambda.txt').open('w')as out:
        out.write(str(len(lam))+'\n')
        for r,c in sorted(lam.items()):out.write(f'{r} {c}\n')
    report={'status':'EXACT_TAU2_RESIDUAL_TWO_POSITIVE_MEMBERSHIPS_AND_PL1_OBSTRUCTION',
        'selected_columns':keys,'selected_rows':rows,'all493_rows_exact':True,
        'positive_weights':[[str(X[i,j])for j in range(2)]for i in range(292)],
        'residual_left_annihilator':{str(r):str(c)for r,c in lam.items()},
        'all837_source_columns_annihilated_exact':True,'PL1_nonzero_value':str(obstruction),
        'actual_changed_weight_rejected':True,'seconds':time.monotonic()-start,
        'limits':['Original positive weights and original-source left functional require reversing the828 prefix.','Degree4 nonmembership is not a counterexample AS algebra or failure of higher-degree necessity.']}
    signal.alarm(0);(work/'report.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',report['seconds'],flush=True)
    return report


if __name__=='__main__':run()
