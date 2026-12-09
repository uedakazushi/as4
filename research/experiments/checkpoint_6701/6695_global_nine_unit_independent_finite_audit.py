"""Ordinary finite Gaussian replay, independent of integer primitive steps.
This audit is diagnostic only, not a characteristic-zero necessity proof.
"""
from pathlib import Path
import json,struct,sys,time
from fractions import Fraction
started=time.monotonic();rawpath,residualpath,pivotpath,reportpath,prefix=sys.argv[1:6];prime=1000000007;k=int(sys.argv[6])if len(sys.argv)>6 else 8;tau=int(sys.argv[7])if len(sys.argv)>7 else 9;powers={}
def read(path):
    raw=Path(path).read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',raw);assert magic==0x4153344B;pos=16;cols={};keys=[]
    for _ in range(ns+nt):
        key,nr=struct.unpack_from('<II',raw,pos);pos+=8;col={};keys.append(key)
        for _ in range(nr):
            row,nn=struct.unpack_from('<QI',raw,pos);pos+=12;value=0
            for _ in range(nn):
                e,nc=struct.unpack_from('<II',raw,pos);pos+=8;co=int(raw[pos:pos+nc]);pos+=nc;assert e>>16==0
                if e not in powers:powers[e]=pow(k,e&255,prime)*pow(tau,e>>8,prime)%prime
                value=(value+co*powers[e])%prime
            if value:col[row]=value
        cols[key]=col
    assert pos==len(raw);return ns,nt,keys,cols
ns,nt,keys,C=read(rawpath);_,_,rkeys,Expected=read(residualpath);tokens=list(map(int,Path(pivotpath).read_text().split()));_,count=tokens[:2];assert len(tokens)==2+2*count;targetkeys=keys[ns:];meta=json.load(open(reportpath));assert len(meta['target_unit_scales'])==nt
for step in range(count):
    key,row=tokens[2+2*step:4+2*step];assert key in C and row in C[key],'PRESCRIBED_PIVOT_VANISHED';iv=pow(C[key][row],-1,prime);pivot={r:v*iv%prime for r,v in C[key].items()};del C[key]
    for j,col in C.items():
        c=col.get(row,0)
        if not c:continue
        for r,v in pivot.items():
            vv=(col.get(r,0)-c*v)%prime
            if vv:col[r]=vv
            elif r in col:del col[r]
    if(step+1)%100==0:print('INDEPENDENT_FINITE_PREFIX_REPLAY',step+1,time.monotonic()-started,flush=True)
for key in rkeys:
    actual,expected=C[key],Expected[key]
    if key in targetkeys:
        unit=next(u for u in meta['target_unit_scales']if u['key']==key);c=Fraction(unit['QQscalar']);scale=c.numerator*pow(c.denominator,-1,prime)%prime
        if 'unit_factors'in meta:
            expected_units=['k','tau','tau-2','tau-4','k^2-k*tau+2*k+1','k-1','k+1','(k+5)*tau-6*k+6','(5*k+1)*tau+6*k-6'];assert meta['unit_factors']==expected_units
            for value,power in zip([k,tau,tau-2,tau-4,k*k-k*tau+2*k+1,k-1,k+1,(k+5)*tau-6*k+6,(5*k+1)*tau+6*k-6],unit['factor_powers']):scale=scale*pow(value,int(power),prime)%prime
        else:scale=scale*pow(k,int(unit['k_power']),prime)*pow(tau,int(unit['tau_power']),prime)%prime
        assert scale and{r:v*scale%prime for r,v in actual.items()}==expected,('TARGET_SCALE_OR_ALLROW_MISMATCH',key)
    elif actual or expected:
        assert set(actual)==set(expected),('SOURCE_SUPPORT_MISMATCH',key);row=min(actual);scale=expected[row]*pow(actual[row],-1,prime)%prime;assert scale and all(expected[r]==scale*v%prime for r,v in actual.items()),('SOURCE_ALLROW_MISMATCH',key)
assert all(key in rkeys or not col for key,col in C.items()),'NONZERO_SOURCE_DISAPPEARED'
r={'status':'PASS_INDEPENDENT_FINITE_ALL_SOURCE_AND_TARGET_PREFIX_AUDIT_NOT_CHAR0_NECESSITY','prime':prime,'kappa_global_coefficient':k,'tau_active_global_coefficient':tau,'unit_pivots':count,'all_residual_columns_checked':len(rkeys),'actual_target_scales_all_word_rows_exact':targetkeys,'seconds':time.monotonic()-started,'scope':'Diagnostic only. Exact characteristic-zero unit operations and membership identities are separate obligations.'};Path(prefix+'.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
