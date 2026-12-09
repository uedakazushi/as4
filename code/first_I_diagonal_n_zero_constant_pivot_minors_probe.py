"""Different bounded representation: exact constant-pivot Schur reduction.

120s/2GiB per block;entry degree100/40000bits unchanged.
Reduced native orders<=250,input2m coefficients,final scalar1600/250000bits.
All pivots are constant units over QQ[s];no parameter divisor is inverted.
"""
import hashlib,json,math,os,resource,signal,struct,subprocess,time
from flint import fmpq,fmpq_poly,fmpq_mat,fmpz,fmpz_poly
from first_I_reflected_regular_points import ROOT


def decode(path):
    with path.open('rb')as f:
        r32=lambda:struct.unpack('<I',f.read(4))[0];r64=lambda:struct.unpack('<Q',f.read(8))[0];assert r32()==0x4153344B;r32();n=r32();assert r32()==0;M=[{}for _ in range(n)]
        for j in range(n):
            r32();nr=r32()
            for _ in range(nr):
                i=r64();nt=r32();dd={}
                for _ in range(nt):e=r32();ln=r32();dd[e]=fmpq(f.read(ln).decode())
                M[i][j]=fmpq_poly([dd.get(e,0)for e in range(max(dd)+1)])
        assert not f.read(1);return M


def reduce_case(rec):
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));original=decode(ROOT/rec['input']);M=[row.copy()for row in original];rows=list(range(len(M)));cols=rows[:];trace=[];scalar=fmpq(1);parity=0;products=0
    def bound(q):
        assert q.degree()<=100 and all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in q.coeffs());return q
    while rows:
        counts={j:sum(j in M[i]for i in rows)for j in cols};candidates=[((len(M[i])-1)*(counts[j]-1),len(M[i])+counts[j],abs(int(a[0].numerator)).bit_length(),i,j)for i in rows for j,a in M[i].items()if a.degree()==0]
        if not candidates:break
        *cost,i,j=min(candidates);pivot=M[i][j][0];rp=rows.index(i);cp=cols.index(j);parity^=(rp+cp)%2;scalar*=pivot;trace.append({'row':i,'column':j,'constant_pivot':str(pivot)});rr=[k for k in rows if k!=i and j in M[k]];cc=[(l,a/pivot)for l,a in M[i].items()if l!=j]
        for k in rr:
            left=M[k][j]
            for l,right in cc:
                products+=1;assert products<=1000000;q=bound(M[k].get(l,fmpq_poly([]))-left*right)
                if q:M[k][l]=q
                else:M[k].pop(l,None)
            M[k].pop(j)
        rows.remove(i);cols.remove(j);M[i]={}
    scalar*=(-1)**parity;assert len(rows)==len(cols)<=250;R=[[M[i].get(j,fmpq_poly([]))for j in cols]for i in rows];old=fmpq_mat([[a.get(j,fmpq_poly([]))(3)for j in range(len(original))]for a in original]);new=fmpq_mat([[a(3)for a in row]for row in R]);assert old.det()==scalar*new.det();folder=ROOT/'work/first_I_diagonal_n_zero_constant_pivot_minor_proposals';folder.mkdir(exist_ok=True);label=rec['label']+'_weight'+str(rec['weight']);file=folder/(label+'.bin');clears=[]
    with file.open('wb')as out:
        n=len(rows);out.write(struct.pack('<IIII',0x4153344B,1,n,0))
        for j in range(n):
            den=1
            for row in R:
                for c in row[j].coeffs():den=math.lcm(den,int(c.denominator))
            clears.append(str(den));records=[(i,row[j]*den)for i,row in enumerate(R)if row[j]];out.write(struct.pack('<II',cols[j],len(records)))
            for i,a in records:
                assert all(c.denominator==1 for c in a.coeffs());terms=[(e,int(c))for e,c in enumerate(a.coeffs())if c];out.write(struct.pack('<QI',i,len(terms)))
                for e,c in terms:ss=str(c).encode();out.write(struct.pack('<II',e,len(ss)));out.write(ss)
    out={'status':'EXACT_CONSTANT_PIVOT_SCHUR_REDUCTION','label':label,'original_input':rec['input'],'original_input_sha256':hashlib.sha256((ROOT/rec['input']).read_bytes()).hexdigest(),'original_order':len(original),'reduced_order':len(rows),'constant_pivot_trace':trace,'constant_determinant_scalar':str(scalar),'residual_original_rows':rows,'residual_original_columns':cols,'residual_column_clears':clears,'input':str(file.relative_to(ROOT)),'input_sha256':hashlib.sha256(file.read_bytes()).hexdigest(),'products':products,'exact_determinant_at3_crosscheck':str(old.det()),'seconds':time.monotonic()-start};(folder/(label+'.reduction.json')).write_text(json.dumps(out,indent=2)+'\n');print('N_ZERO_CONSTANT_REDUCTION',label,'orders',len(original),len(rows),'seconds',out['seconds'],flush=True);signal.alarm(0);return out


def run():
    start=time.monotonic();records=json.loads((ROOT/'work/first_I_diagonal_n_zero_exact_minor_proposals/inputs.json').read_text());folder=ROOT/'work/first_I_diagonal_n_zero_constant_pivot_minor_proposals';env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu';reports=[]
    for rec in records:
        if time.monotonic()-start>=600:break
        r=reduce_case(rec);label=r['label'];result=folder/(label+'.json');log=folder/(label+'.out');assert not result.exists()and not log.exists()
        def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
        with log.open('w')as out:
            try:proc=subprocess.run([str(ROOT/'work/nzero_exact_polynomial_minor'),str(ROOT/r['input']),str(result)],stdout=out,stderr=subprocess.STDOUT,env=env,timeout=min(120,600-(time.monotonic()-start)),preexec_fn=limit);rr={'returncode':proc.returncode}
            except subprocess.TimeoutExpired:rr={'status':'DECLARED120_SECOND_REDUCED_NATIVE_STOP'}
        if rr.get('returncode')==0:
            data=json.loads(result.read_text());A=fmpz_poly([fmpz(c)for c in data['coefficients']]);assert A and A.degree()<=1600 and max(abs(int(c)).bit_length()for c in A.coeffs())<=250000;fac=A.factor();product=fmpz_poly([fac[0]])
            for q,e in fac[1]:product*=q**e
            assert product==A;rr.update(status='EXACT_REDUCED_DETERMINANT_FACTOR_PROPOSAL',degree=A.degree(),factors=[[list(map(str,q.coeffs())),e]for q,e in fac[1]],content=str(fac[0]))
        rr.update(label=label,reduced_order=r['reduced_order']);reports.append(rr);(folder/'stage_report.json').write_text(json.dumps({'status':'EXACT_REDUCED_PROPOSALS_NOT_YET_ADOPTED','records':reports,'seconds':time.monotonic()-start},indent=2)+'\n');print('N_ZERO_REDUCED_MINOR',rr,flush=True)
    return reports

if __name__=='__main__':run()
