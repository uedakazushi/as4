#!/usr/bin/env python3
"""Bounded exact symbolic post-A0 pencil gate discovery;no AS claim."""
import hashlib,json,math,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly_ctx,fmpz_mpoly
from first_I_reflected_regular_points import ROOT,archive

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_pencil_quotient_probe';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'quotient_pair.json').exists(),'do not rerun unchanged completed probe'
    def expired(signum,frame):raise TimeoutError('600-second symbolic pencil quotient probe')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);source='research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz';g=archive(source);qc=fmpq_mpoly_ctx.get(('k','tau','u'));zc=fmpz_mpoly_ctx.get(('k','tau','u'));pc=fmpz_mpoly_ctx.get(('k','tau'));E=[];row_constants=[]
    for row in g['matrix_E6x8']:
        rr=[fmpq_mpoly(s,qc)for s in row];den=math.lcm(*(int(c.denominator)for f in rr for c in f.to_dict().values()));E.append([zc.from_dict({e:int(c*den)for e,c in f.to_dict().items()})for f in rr]);row_constants.append(den)
    assert all(not E[5][j]for j in range(2,8));a,b=E[5][:2];first=[b*E[i][0]-a*E[i][1]for i in range(5)]
    product=fmpz_mpoly('(k+1)*u-1',zc)*fmpz_mpoly('(k^3-k^2*tau+3*k^2-k*tau-k-3)*u-k^2+3*k*tau+1',zc)*fmpz_mpoly('k*((k+1)*tau-8*k-4)*u+8*k-2',zc)**2
    def determinant(matrix):
        A=[[v for v in row]for row in matrix];old=zc.constant(1);sign=1;n=len(A)
        for k in range(n-1):
            if not A[k][k]:at=next(i for i in range(k+1,n)if A[i][k]);A[k],A[at]=A[at],A[k];sign=-sign
            pivot=A[k][k]
            for i in range(k+1,n):
                for j in range(k+1,n):value=pivot*A[i][j]-A[i][k]*A[k][j];q,r=divmod(value,old);assert not r and q*old==value;A[i][j]=q
                A[i][k]=zc.constant(0)
            old=pivot;print('PENCIL5_BAREISS_STEP',k,'seconds',time.monotonic()-start,flush=True)
        return sign*A[-1][-1]
    records=[];primitive=[]
    for cols in[(2,3,4,5),(2,3,4,6)]:
        det=determinant([[first[i]]+[E[i][j]for j in cols]for i in range(5)]);q,r=divmod(det,product);assert not r and q*product==det and q and int(q.degrees()[2])<=2
        coeff=[pc.constant(0)for j in range(3)]
        for(aa,bb,uu),c in q.to_dict().items():coeff[int(uu)]+=pc.from_dict({(int(aa),int(bb)):int(c)})
        content=pc.constant(0)
        for f in coeff:content=content.gcd(f)
        assert content;cc=[f//content for f in coeff];prim=zc.from_dict({(int(a),int(b),j):int(c)for j,f in enumerate(cc)for(a,b),c in f.to_dict().items()});assert prim*fmpz_mpoly(str(content),zc)==q;primitive.append(prim);records.append({'columns':[0,1]+list(cols),'raw_integer_quotient':str(q),'parameter_content':str(content),'primitive_quotient':str(prim)})
        print('EXACT_PENCIL_QUOTIENT',cols,'raw_degrees',q.degrees(),'primitive_degrees',prim.degrees(),'seconds',time.monotonic()-start,flush=True)
    r={'status':'EXACT_TWO_PENCIL_QUOTIENTS_FACTORIZATION_PENDING','records':records,'cleared_original_row_integer_constants':row_constants,'known_root_product':str(product),'source_sha256':hashlib.sha256((ROOT/source).read_bytes()).hexdigest(),'warning':'Selected-minor resultant zeros need further analysis;no AS exclusion follows from this probe.'};(scratch/'quotient_pair.json').write_text(json.dumps(r,indent=2)+'\n')
    R=primitive[0].resultant(primitive[1],'u');assert R and all(not e[2]for e in R.to_dict());R2=pc.from_dict({(int(a),int(b)):int(c)for(a,b,u),c in R.to_dict().items()});factorizations=[]
    for name,p in[('quotient0_content',fmpz_mpoly(records[0]['parameter_content'],pc)),('quotient1_content',fmpz_mpoly(records[1]['parameter_content'],pc)),('primitive_pair_resultant',R2)]:
        c,fs=p.factor();pcheck=pc.constant(int(c))
        for f,e in fs:pcheck=pcheck*f**e
        assert pcheck==p;fac={'label':name,'degrees':list(map(int,p.degrees())),'content':str(c),'factors':[{'polynomial':str(f),'exponent':int(e),'degrees':list(map(int,f.degrees()))}for f,e in fs]};factorizations.append(fac);print('EXACT_PENCIL_GATE_FACTORS',name,[(list(map(int,f.degrees())),int(e))for f,e in fs],'seconds',time.monotonic()-start,flush=True)
    assert time.monotonic()-start<600;signal.alarm(0);r.update(status='EXACT_TWO_PENCIL_QUOTIENTS_AND_FULL_GATE_FACTORIZATIONS',primitive_pair_resultant=str(R2),factorizations=factorizations);(scratch/'factorization_complete.json').write_text(json.dumps(r,indent=2)+'\n');return r

if __name__=='__main__':run()
