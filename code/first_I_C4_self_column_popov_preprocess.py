#!/usr/bin/env python3
"""Distinct exact column-unit normalization followed by polynomial row reduction.
Original618 field fixes which column factors may be divided. No native gate changes.
"""
import hashlib,json,math,signal,time
from flint import fmpq_poly,fmpz_poly
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();src=ROOT/'work/first_I_C4_self_popov';dest=ROOT/'work/first_I_C4_self_column_popov';dest.mkdir(exist_ok=True)
    assert not(dest/'report.json').exists(),'preserve bounded stage'
    def expired(a,b):raise TimeoutError('120-second column/row preprocessing cap')
    signal.signal(signal.SIGALRM,expired);signal.alarm(120)
    result={'status':'COLUMN_ROW_PREPROCESSING_WIP'}
    try:
        lines=(src/'input.txt').read_text().splitlines();assert lines[0].startswith('32 31 ')
        rows=[[fmpz_poly([])for j in range(32)]for i in range(31)]
        for line in lines[1:]:
            i,j,a,c=map(int,line.split());ls=list(rows[i][j].coeffs());ls+=[0]*max(0,a+1-len(ls));ls[a]=c;rows[i][j]=fmpz_poly(ls)
        elim=json.loads((ROOT/'work/first_I_E_pair_27_27/resultant.json').read_text());g=fmpz_poly(next(a['field_polynomial']for a in elim['factors']if a['degree']==618))
        scales=[]
        for j in range(32):
            scale=fmpz_poly([])
            for row in rows:scale=scale.gcd(row[j])
            assert scale and scale.gcd(g).degree()==0,'each divided column factor is a field unit';scales.append(scale)
            for row in rows:
                q,r=divmod(row[j],scale);assert not r and q*scale==row[j];row[j]=q
        rows=[[fmpq_poly(a.coeffs())for a in row]for row in rows];original=[row[:]for row in rows];z=fmpq_poly([]);one=fmpq_poly([1]);x=fmpq_poly([0,1]);change=[[one if i==j else z for j in range(31)]for i in range(31)]
        def lead(row):
            d=max(int(a.degree())for a in row);assert d>=0;return d,max(j for j,a in enumerate(row)if a.degree()==d)
        ops=[]
        while True:
            info=[lead(row)for row in rows];seen={};collision=None
            for i,(d,j)in enumerate(info):
                if j in seen:collision=seen[j],i;break
                seen[j]=i
            if collision is None:break
            a,b=collision
            if info[a][0]>info[b][0]:a,b=b,a
            da,j=info[a];db,_=info[b];m=fmpq_poly([rows[b][j][db]/rows[a][j][da]])*x**(db-da)
            rows[b]=[v-m*u for v,u in zip(rows[b],rows[a])];change[b]=[v-m*u for v,u in zip(change[b],change[a])];ops.append([b,a,str(m)]);assert len(ops)<=10000
            for row in [rows[b],change[b]]:
                for a in row:
                    assert a.degree()<=80
                    for c in a.coeffs():assert max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())<=4096
        for i,row in enumerate(rows):
            for j,v in enumerate(row):assert v==sum((change[i][a]*original[a][j]for a in range(31)),z)
        integer=[];clears=[]
        for row in rows:
            den=math.lcm(*(int(c.denominator)for a in row for c in a.coeffs()));rr=[fmpz_poly([int(c*den)for c in a.coeffs()])for a in row];content=0
            for a in rr:
                for c in a.coeffs():content=math.gcd(content,int(c))
            assert content;integer.append([a//content for a in rr]);clears.append([den,content])
        deg=max(int(a.degree())for row in integer for a in row);bits=max(abs(int(c)).bit_length()for row in integer for a in row for c in a.coeffs())
        result.update(status='EXACT_COLUMN_ROW_NATIVE_ELIGIBLE'if deg<=40 and bits<=512 else'EXACT_COLUMN_ROW_NATIVE_INELIGIBLE',maximum_k_degree=deg,maximum_coefficient_bits=bits,operations=ops,column_unit_scales=[list(map(int,a.coeffs()))for a in scales],transformation=[[[str(c)for c in a.coeffs()]for a in row]for row in change],row_clears=clears,all992_exact_change_entries=True,source_input_sha256=hashlib.sha256((src/'input.txt').read_bytes()).hexdigest())
        entries=[(i,j,a,int(c))for i,row in enumerate(integer)for j,P in enumerate(row)for a,c in enumerate(P.coeffs())if c];(dest/'input.txt').write_text(f'32 31 {len(entries)}\n'+''.join(f'{i} {j} {a} {c}\n'for i,j,a,c in entries));result['native_input_sha256']=hashlib.sha256((dest/'input.txt').read_bytes()).hexdigest()
        print(result['status'],'operations',len(ops),'degree',deg,'bits',bits,'seconds',time.monotonic()-start,flush=True);return result
    except BaseException as e:result.update(status='BOUNDED_COLUMN_ROW_PREPROCESSING_STOP',error=str(e));raise
    finally:signal.alarm(0);result['seconds']=time.monotonic()-start;(dest/'report.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':run()
