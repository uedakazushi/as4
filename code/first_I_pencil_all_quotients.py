#!/usr/bin/env python3
"""All15 exact pencil quotients and common-gate elimination on F15/F38."""
import hashlib,itertools,json,math,signal,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly_ctx,fmpz_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_unit_lift_probe import generate

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_pencil_all_quotients';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'all_quotients.json').exists(),'do not repeat unchanged completed quotient stage'
    def expired(signum,frame):raise TimeoutError('600-second all-pencil-quotient stage')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);source='research/experiments/checkpoint_5972/5966_eight_one_flag_pencil.json.gz';src_hash=hashlib.sha256((ROOT/source).read_bytes()).hexdigest();prior=json.loads((ROOT/'work/first_I_pencil_quotient_probe/quotient_pair.json').read_text());assert prior['source_sha256']==src_hash;qc=fmpq_mpoly_ctx.get(('k','tau','u'));zc=fmpz_mpoly_ctx.get(('k','tau','u'));pc=fmpz_mpoly_ctx.get(('k','tau'));g=archive(source);E=[];constants=[]
    for row in g['matrix_E6x8']:
        rr=[fmpq_mpoly(s,qc)for s in row];den=math.lcm(*(int(c.denominator)for f in rr for c in f.to_dict().values()));E.append([zc.from_dict({e:int(c*den)for e,c in f.to_dict().items()})for f in rr]);constants.append(den)
    assert constants==prior['cleared_original_row_integer_constants'];a,b=E[5][:2];first=[b*E[i][0]-a*E[i][1]for i in range(5)];product=fmpz_mpoly(prior['known_root_product'],zc);cache={tuple(r['columns']):r for r in prior['records']}
    def determinant(M):
        A=[[v for v in row]for row in M];old=zc.constant(1);sign=1
        for k in range(4):
            if not A[k][k]:at=next(i for i in range(k+1,5)if A[i][k]);A[k],A[at]=A[at],A[k];sign=-sign
            pivot=A[k][k]
            for i in range(k+1,5):
                for j in range(k+1,5):v=pivot*A[i][j]-A[i][k]*A[k][j];q,r=divmod(v,old);assert not r and q*old==v;A[i][j]=q
                A[i][k]=zc.constant(0)
            old=pivot
        return sign*A[4][4]
    def primitive(f):
        cs=math.gcd(*(abs(int(c))for c in f.to_dict().values()));p=f//cs
        return-p if p.leading_coefficient()<0 else p
    units=generate(scratch/'units')['S21_factors'];unitset={str(primitive(fmpz_mpoly(s,pc)))for s in units};records=[];prims=[];nonunit_contents=[]
    for cols in itertools.combinations(range(2,8),4):
        full=(0,1)+cols
        if full in cache:r=cache[full];q=fmpz_mpoly(r['raw_integer_quotient'],zc);content=fmpz_mpoly(r['parameter_content'],pc);prim=fmpz_mpoly(r['primitive_quotient'],zc)
        else:
            det=determinant([[first[i]]+[E[i][j]for j in cols]for i in range(5)]);q,rem=divmod(det,product);assert not rem and q*product==det and int(q.degrees()[2])<=2;coeff=[pc.constant(0)for j in range(3)]
            for(aa,bb,uu),c in q.to_dict().items():coeff[int(uu)]+=pc.from_dict({(int(aa),int(bb)):int(c)})
            content=pc.constant(0)
            for f in coeff:content=content.gcd(f)
            assert content;cc=[f//content for f in coeff];prim=zc.from_dict({(int(aa),int(bb),j):int(c)for j,f in enumerate(cc)for(aa,bb),c in f.to_dict().items()});assert prim*fmpz_mpoly(str(content),zc)==q
            r={'columns':list(full),'raw_integer_quotient':str(q),'parameter_content':str(content),'primitive_quotient':str(prim)}
        c,fs=content.factor();bad=[str(primitive(f))for f,e in fs if str(primitive(f))not in unitset];nonunit_contents.extend(bad);r=dict(r,parameter_content_S21_unit=not bad);records.append(r);prims.append(prim)
    assert all(int(q.degrees()[2])==2 for q in prims),'homogeneous degree2 Sylvester convention requires adjustment'
    report={'status':'ALL15_PENCIL_QUOTIENTS_EXACT_COMMON_GATE_PENDING','records':records,'source_sha256':src_hash,'nonunit_parameter_content_factors':sorted(set(nonunit_contents))};(scratch/'all_quotients.json').write_text(json.dumps(report,indent=2)+'\n');print('ALL15_QUOTIENTS',len(records),'nonunit_contents',report['nonunit_parameter_content_factors'],'seconds',time.monotonic()-start,flush=True)
    pairs=[];common=pc.constant(0)
    for j in range(1,15):
        r=prims[0].resultant(prims[j],'u')
        if not r:continue
        assert all(not e[2]for e in r.to_dict());p=pc.from_dict({(int(a),int(b)):int(c)for(a,b,u),c in r.to_dict().items()});c,fs=p.factor();remaining=pc.constant(1)
        for f,e in fs:
            if str(primitive(f))not in unitset:remaining=remaining*f**e
        common=common.gcd(remaining);pairs.append({'second_quotient_index':j,'full_resultant':str(p),'after_S21_unit_factors':str(remaining)});print('PAIR_PENCIL_GATE',j,'residual_degrees',remaining.degrees(),'common_degrees',common.degrees(),'seconds',time.monotonic()-start,flush=True)
    report.update(pair_resultants=pairs,common_gate_polynomial=str(common),status='ALL15_PENCIL_QUOTIENTS_AND_PAIR_RESULTANTS_EXACT');(scratch/'pair_resultants.json').write_text(json.dumps(report,indent=2)+'\n')
    # A common parameter point of all pair gates must lie in every exact
    # elimination polynomial. This step is necessary only,not AS exclusion.
    eliminations=[]
    for curve in[15,38]:
        F=fmpz_mpoly(archive('certificates/first_I_A0_source_diagnostic.json')['Pf_witness_denominator_after_S21']['factor_polynomials'][[15,38].index(curve)+1],pc);dk=int(F.degrees()[0]);F=pc.from_dict({(dk-int(a),int(b)):c for(a,b),c in F.to_dict().items()});gcd=fmpz_poly([]);details=[]
        for pair in pairs:
            rr=F.resultant(fmpz_mpoly(pair['after_S21_unit_factors'],pc),'tau');assert all(not b for a,b in rr.to_dict());R=fmpz_poly([int(rr.to_dict().get((i,0),0))for i in range(int(rr.degrees()[0])+1)]);assert R;gcd=gcd.gcd(R);details.append({'pair_index':pair['second_quotient_index'],'elimination_resultant':list(map(int,R.coeffs()))});print('PENCIL_COMMON_ELIMINATION',curve,pair['second_quotient_index'],'gcd_degree',gcd.degree(),'seconds',time.monotonic()-start,flush=True)
            if gcd.degree()==0:break
        c,fs=gcd.factor();eliminations.append({'curve':curve,'gcd':list(map(int,gcd.coeffs())),'gcd_factors':[{'polynomial':list(map(int,f.coeffs())),'exponent':int(e),'degree':f.degree()}for f,e in fs],'details':details})
    assert time.monotonic()-start<600;signal.alarm(0);report.update(status='EXACT_ALL15_PENCIL_GATE_ELIMINATION_DISCOVERY_NOT_AS_EXCLUSION',eliminations=eliminations);(scratch/'elimination_complete.json').write_text(json.dumps(report,indent=2)+'\n');return report

if __name__=='__main__':run()
