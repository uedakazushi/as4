#!/usr/bin/env python3
"""New bounded exact polynomial row preprocessing for C4 self-cell.
600s whole, 10000 row operations, degree80 and4096bit arithmetic guards.
This never changes the native32/40/512bit input gates.
"""
import hashlib,json,math,signal,time
from flint import fmpq_poly,fmpz_poly
from exact_parameter_fraction import PC
from first_I_reflected_regular_points import ROOT,archive
from flint import fmpz_mpoly


def run():
    start=time.monotonic();work=ROOT/'work/first_I_C4_self_popov';work.mkdir(exist_ok=True)
    assert not(work/'report.json').exists(),'preserve completed/stopped preprocessing'
    def expired(a,b):raise TimeoutError('600-second polynomial preprocessing cap')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600)
    result={'status':'EXACT_POLYNOMIAL_PREPROCESSING_WIP','operations':0}
    try:
        atlas=archive('certificates/first_I_global_AS_coefficient_support.json.gz');hs=atlas['finite_residual_factored_polynomial'][27];rs=next(a['reciprocal_primitive_factor']for a in atlas['primitive_reciprocal_factors']if a['polynomial']==hs)
        H,R=fmpz_mpoly(hs,PC),fmpz_mpoly(rs,PC);assert H.degrees()[1]==R.degrees()[1]==17
        def coeffs(P):
            out=[]
            for b in range(18):
                dd={a:int(c)for(a,t),c in P.to_dict().items()if t==b};out.append(fmpz_poly([dd.get(a,0)for a in range(max(dd,default=-1)+1)]))
            return out
        h,r=coeffs(H),coeffs(R);z=fmpq_poly([]);one=fmpq_poly([1]);x=fmpq_poly([0,1]);rows=[]
        for q in [h,r]:
            for shift in range(15):rows.append([fmpq_poly(q[j-shift].coeffs())if 0<=j-shift<18 else z for j in range(32)])
        extra=[r[17]*h[j]-h[17]*r[j]for j in range(17)];content=fmpz_poly([])
        for a in extra:content=content.gcd(a)
        assert content
        extra=[a//content for a in extra];rows.append([z]*15+[fmpq_poly(a.coeffs())for a in extra]);assert len(rows)==31 and all(len(a)==32 for a in rows)
        original=[row[:]for row in rows];change=[[one if i==j else z for j in range(31)]for i in range(31)]
        def lead(row):
            d=max(int(a.degree())for a in row);assert d>=0
            return d,max(j for j,a in enumerate(row)if int(a.degree())==d)
        def guards(row):
            for a in row:
                assert a.degree()<=80,'preprocess degree80'
                for c in a.coeffs():assert max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())<=4096,'preprocess4096bit'
        operations=[]
        while True:
            info=[lead(row)for row in rows];seen={};collision=None
            for i,(d,j)in enumerate(info):
                if j in seen:collision=(seen[j],i);break
                seen[j]=i
            if collision is None:break
            a,b=collision
            if info[a][0]>info[b][0]:a,b=b,a
            da,pos=info[a];db,_=info[b];mult=fmpq_poly([rows[b][pos][db]/rows[a][pos][da]])*x**(db-da)
            rows[b]=[v-mult*u for v,u in zip(rows[b],rows[a])];change[b]=[v-mult*u for v,u in zip(change[b],change[a])]
            guards(rows[b]);guards(change[b]);operations.append([b,a,str(mult)]);assert len(operations)<=10000,'10000 row-operation cap'
            if len(operations)%50==0:print('EXACT_POPOV_ROW_OPERATIONS',len(operations),'maxdegree',max(lead(row)[0]for row in rows),'seconds',time.monotonic()-start,flush=True)
        for i,row in enumerate(rows):
            for j,v in enumerate(row):assert v==sum((change[i][a]*original[a][j]for a in range(31)),z),'all992 exact transformed polynomial entries'
        integer=[];clears=[]
        for row in rows:
            den=math.lcm(*(int(c.denominator)for a in row for c in a.coeffs()));rr=[fmpz_poly([int(c*den)for c in a.coeffs()])for a in row];g=0
            for a in rr:
                for c in a.coeffs():g=math.gcd(g,int(c))
            assert g;integer.append([a//g for a in rr]);clears.append([den,g])
        maxdegree=max(int(a.degree())for row in integer for a in row);maxbits=max(abs(int(c)).bit_length()for row in integer for a in row for c in a.coeffs())
        result.update(status='EXACT_PREPROCESSING_NATIVE_ELIGIBLE'if maxdegree<=40 and maxbits<=512 else'EXACT_PREPROCESSING_NATIVE_INELIGIBLE',operations=len(operations),row_operation_trace=operations,original_extra_content=list(map(int,content.coeffs())),transformation=[[[str(c)for c in a.coeffs()]for a in row]for row in change],row_clears=clears,maximum_native_k_degree=maxdegree,maximum_native_coefficient_bits=maxbits,all992_integer_polynomial_identities_exact=True)
        entries=[(i,j,a,int(c))for i,row in enumerate(integer)for j,P in enumerate(row)for a,c in enumerate(P.coeffs())if c]
        (work/'input.txt').write_text(f'32 31 {len(entries)}\n'+''.join(f'{i} {j} {a} {c}\n'for i,j,a,c in entries))
        result['native_input_sha256']=hashlib.sha256((work/'input.txt').read_bytes()).hexdigest()
        print(result['status'],'operations',len(operations),'degree',maxdegree,'bits',maxbits,'seconds',time.monotonic()-start,flush=True);return result
    except BaseException as e:result.update(status='BOUNDED_PREPROCESSING_STOP',error=str(e));raise
    finally:
        signal.alarm(0);result['seconds']=time.monotonic()-start;(work/'report.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':run()
