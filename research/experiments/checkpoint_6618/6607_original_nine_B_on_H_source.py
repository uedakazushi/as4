"""Restrict actual original sources to the distinguished pilot-rankdrop curve.
H=(k+5)tau-6k+6=0, tau=6(k-1)/(k+5); numerator/denominator
coprime, so no finite closed point of H is lost. Construction only.
"""
from pathlib import Path
import hashlib,json,math,struct,sys,time
from flint import fmpq,fmpq_poly
started=time.monotonic();path=Path(sys.argv[1])if len(sys.argv)>1 else Path('work/6602_original_nine_all495_Pf_flat_B_source.bin');prefix=sys.argv[2]if len(sys.argv)>2 else'work/6607_original_nine_H_allPf_B';data=path.read_bytes();magic,_,ns,nt=struct.unpack_from('<IIII',data);assert magic==0x4153344B and nt==3;x=fmpq_poly([0,1]);A=x+5;B=6*(x-1);assert A.gcd(B).degree()==0;pos=16;norms=[];counts=[];out=Path(prefix+'_source.bin');powersA={0:fmpq_poly([1])};powersB={0:fmpq_poly([1])};powersX={0:fmpq_poly([1])}
def power(cache,p,n):
    if n not in cache:cache[n]=p**n
    return cache[n]
with out.open('wb')as f:
    f.write(struct.pack('<IIII',magic,0,ns,nt))
    for j in range(ns+nt):
        key,nr=struct.unpack_from('<II',data,pos);pos+=8;raw=[];mt=0
        for _ in range(nr):
            row,nn=struct.unpack_from('<QI',data,pos);pos+=12;terms=[]
            for _ in range(nn):
                e,nc=struct.unpack_from('<II',data,pos);pos+=8;c=int(data[pos:pos+nc]);pos+=nc;assert e>>16==0;aa=e&255;bb=e>>8;mt=max(mt,bb);terms.append((aa,bb,c))
            raw.append((row,terms))
        cols={}
        for row,terms in raw:
            p=fmpq_poly([])
            for a,b,c in terms:p+=c*power(powersX,x,a)*power(powersB,B,b)*power(powersA,A,mt-b)
            if p:cols[row]=p
        if not cols:
            f.write(struct.pack('<II',key,0));norms.append({'key':key,'zero_after_restriction_no_division':True});counts.append(0);continue
        den=math.lcm(*(int(c.denominator)for p in cols.values()for c in p));g=math.gcd(*(abs(int(c*den))for p in cols.values()for c in p));shift=min(i for p in cols.values()for i,c in enumerate(p)if c)
        f.write(struct.pack('<II',key,len(cols)))
        for row,p in sorted(cols.items()):
            nn=sum(bool(c)for c in p);f.write(struct.pack('<QI',row,nn))
            for i,c in enumerate(p):
                if c:
                    assert i-shift<256;bs=str(int(c*den)//g).encode();f.write(struct.pack('<II',i-shift,len(bs)));f.write(bs)
        norms.append({'key':key,'QQscale':str(den)+'/'+str(g),'k_power_divided':shift,'k_plus_five_power_multiplied':mt});counts.append(len(cols))
        if j%300==0:print('H_ORIGINAL_SOURCE_COLUMN',j,time.monotonic()-started,flush=True)
assert pos==len(data)
r={'status':'EXACT_ORIGINAL_NINE_B_H_CURVE_SOURCE_ONLY_NOT_NECESSITY','input_path':str(path),'input_sha256':hashlib.sha256(data).hexdigest(),'curve':'(k+5)*tau-6*k+6=0','tau_numerator_coefficients':list(map(str,B.coeffs())),'tau_denominator_coefficients':list(map(str,A.coeffs())),'numerator_denominator_gcd_degree':0,'all_normalizers_only_QQ_k_and_curve_denominator_units':norms,'source_count':ns,'target_count':nt,'source_nonzero_count':sum(c>0 for c in counts[:ns]),'target_nonzero_rows':counts[ns:],'output_sha256':hashlib.sha256(out.read_bytes()).hexdigest(),'output_bytes':out.stat().st_size,'scope':'Original L3 still assumed; no B membership/AS classification. H rankdrop is not inverted.','seconds':time.monotonic()-started};Path(prefix+'_report.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],r['output_bytes'],flush=True)
