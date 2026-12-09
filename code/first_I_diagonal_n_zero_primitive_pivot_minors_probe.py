"""Exact content and constant-pivot reduction of the original n0 minor blocks.

Polynomial contents are divided EXACTLY and retained as determinant factors;
no parameter factor is silently inverted.120s reduction/native,600s whole,
2GiB,entrydegree100/40000bits,final scalar1600/250000bits,order250 unchanged.
"""
import json,math,os,resource,signal,struct,subprocess,time,hashlib
from flint import fmpq,fmpq_poly,fmpq_mat,fmpz,fmpz_poly
from first_I_reflected_regular_points import ROOT
from first_I_diagonal_n_zero_constant_pivot_minors_probe import decode


def reduce_case(rec):
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=decode(ROOT/rec['input']);M=[row.copy()for row in old];rows=list(range(len(M)));cols=rows[:];trace=[];scalar=fmpq(1);content=fmpq_poly([1]);parity=0;products=0
    def bound(q):
        assert q.degree()<=100 and all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in q.coeffs());return q
    def gcd(values):
        g=None
        for q in values:
            if not q:continue
            g=q if g is None else g.gcd(q)
            if g.degree()==0:return fmpq_poly([1])
        assert g is not None;return g/g.leading_coefficient()
    while rows:
        counts={j:sum(j in M[i]for i in rows)for j in cols};choices=[((len(M[i])-1)*(counts[j]-1),len(M[i])+counts[j],abs(int(q[0].numerator)).bit_length(),i,j)for i in rows for j,q in M[i].items()if q.degree()==0]
        if choices:
            *cost,i,j=min(choices);pivot=M[i][j][0];parity^=(rows.index(i)+cols.index(j))%2;scalar*=pivot;trace.append({'kind':'constant_pivot','row':i,'column':j,'pivot':str(pivot)});rr=[k for k in rows if k!=i and j in M[k]];cc=[(l,q/pivot)for l,q in M[i].items()if l!=j]
            for k in rr:
                left=M[k][j]
                for l,right in cc:
                    products+=1;assert products<=1000000;q=bound(M[k].get(l,fmpq_poly([]))-left*right)
                    if q:M[k][l]=q
                    else:M[k].pop(l,None)
                M[k].pop(j)
            rows.remove(i);cols.remove(j);M[i]={};continue
        changed=False
        for i in rows:
            g=gcd(M[i].values())
            if g.degree()>0:
                for j,q in list(M[i].items()):assert not q%g;M[i][j]=bound(q//g)
                content*=g;trace.append({'kind':'row_content','row':i,'factor':list(map(str,g.coeffs()))});changed=True
        for j in cols:
            g=gcd(M[i][j]for i in rows if j in M[i])
            if g.degree()>0:
                for i in rows:
                    if j in M[i]:q=M[i][j];assert not q%g;M[i][j]=bound(q//g)
                content*=g;trace.append({'kind':'column_content','column':j,'factor':list(map(str,g.coeffs()))});changed=True
        assert content.degree()<=1600 and all(abs(int(c.numerator)).bit_length()<=250000 and int(c.denominator).bit_length()<=250000 for c in content.coeffs())
        if not changed:break
    scalar*=(-1)**parity;assert len(rows)==len(cols)<=250;R=[[M[i].get(j,fmpq_poly([]))for j in cols]for i in rows];A=fmpq_mat([[row.get(j,fmpq_poly([]))(3)for j in range(len(old))]for row in old]);C=fmpq_mat([[q(3)for q in row]for row in R]);assert A.det()==scalar*content(3)*C.det();folder=ROOT/'work/first_I_diagonal_n_zero_primitive_pivot_minor_proposals';folder.mkdir(exist_ok=True);label=rec['label']+'_weight'+str(rec['weight']);file=folder/(label+'.bin');values=R or[[fmpq_poly([1])]];clears=[];n=len(values)
    with file.open('wb')as out:
        out.write(struct.pack('<IIII',0x4153344B,1,n,0))
        for j in range(n):
            den=1
            for row in values:
                for c in row[j].coeffs():den=math.lcm(den,int(c.denominator))
            g=0
            for row in values:
                for c in (row[j]*den).coeffs():assert c.denominator==1;g=math.gcd(g,abs(int(c)))
            assert g;scale=fmpq(den,g);clears.append(str(scale));records=[(i,row[j]*scale)for i,row in enumerate(values)if row[j]];out.write(struct.pack('<II',j,len(records)))
            for i,q in records:
                assert all(c.denominator==1 for c in q.coeffs());terms=[(e,int(c))for e,c in enumerate(q.coeffs())if c];out.write(struct.pack('<QI',i,len(terms)))
                for e,c in terms:ss=str(c).encode();out.write(struct.pack('<II',e,len(ss)));out.write(ss)
    record={'status':'EXACT_PRIMITIVE_CONTENT_AND_CONSTANT_PIVOT_REDUCTION','label':label,'original_input':rec['input'],'original_input_sha256':hashlib.sha256((ROOT/rec['input']).read_bytes()).hexdigest(),'original_order':len(old),'reduced_order':len(rows),'native_order':n,'empty_residual_uses_determinant_one':not rows,'determinant_constant_scalar':str(scalar),'determinant_polynomial_content':list(map(str,content.coeffs())),'all_exact_reduction_steps':trace,'residual_original_rows':rows,'residual_original_columns':cols,'residual_column_clearing_scalars':clears,'input':str(file.relative_to(ROOT)),'input_sha256':hashlib.sha256(file.read_bytes()).hexdigest(),'exact_integer_determinant_at3':str(A.det()),'products':products,'seconds':time.monotonic()-start};(folder/(label+'.reduction.json')).write_text(json.dumps(record,indent=2)+'\n');print('N_ZERO_PRIMITIVE_REDUCTION',label,'orders',len(old),len(rows),'contentdegree',content.degree(),'seconds',record['seconds'],flush=True);signal.alarm(0);return record


def run():
    start=time.monotonic();records=json.loads((ROOT/'work/first_I_diagonal_n_zero_original_minor_proposals/inputs.json').read_text());folder=ROOT/'work/first_I_diagonal_n_zero_primitive_pivot_minor_proposals';env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu';reports=[]
    for rec in records:
        assert time.monotonic()-start<600;r=reduce_case(rec);label=r['label'];result=folder/(label+'.json');log=folder/(label+'.out');assert not result.exists()and not log.exists()
        def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
        with log.open('w')as out:
            try:proc=subprocess.run([str(ROOT/'work/nzero_exact_polynomial_minor'),str(ROOT/r['input']),str(result)],env=env,stdout=out,stderr=subprocess.STDOUT,timeout=min(120,600-(time.monotonic()-start)),preexec_fn=limits);rr={'returncode':proc.returncode}
            except subprocess.TimeoutExpired:rr={'status':'DECLARED120_SECOND_PRIMITIVE_NATIVE_STOP'}
        if rr.get('returncode')==0:
            z=json.loads(result.read_text());P=fmpq_poly([fmpq(c)for c in z['coefficients']])*fmpq(r['determinant_constant_scalar'])*fmpq_poly([fmpq(c)for c in r['determinant_polynomial_content']]);scale=fmpq(1)
            for c in r['residual_column_clearing_scalars']:scale*=fmpq(c)
            P/=scale;assert P.degree()<=1600 and all(c.denominator==1 and abs(int(c.numerator)).bit_length()<=250000 for c in P.coeffs());PP=fmpz_poly([int(c)for c in P.coeffs()]);fac=PP.factor();product=fmpz_poly([fac[0]])
            for q,e in fac[1]:product*=q**e
            assert product==PP;rr.update(status='EXACT_ORIGINAL_INTEGER_MINOR_PROPOSAL_AFTER_PRIMITIVE_REDUCTION',degree=PP.degree(),integer_coefficients=list(map(str,PP.coeffs())),content=str(fac[0]),factors=[[list(map(str,q.coeffs())),e]for q,e in fac[1]])
        rr.update(label=label,reduced_order=r['reduced_order']);reports.append(rr);(folder/'stage_report.json').write_text(json.dumps({'status':'EXACT_PRIMITIVE_PROPOSALS_NOT_YET_ADOPTED','records':reports,'seconds':time.monotonic()-start},indent=2)+'\n');print('N_ZERO_PRIMITIVE_MINOR',label,rr.get('status'),'degree',rr.get('degree'),'seconds',time.monotonic()-start,flush=True)
    return reports

if __name__=='__main__':run()
