"""Different exact native representation: parity-balance to T=t^2.

Constant-pivot residual orders131/130/130 stay below250;entrydegree100,
40000bits,120s/native,2GiB,and finalscalar1600/250000bits are unchanged.
Every entry identity is checked;all constant content and t powers retained.
"""
import json,math,os,resource,signal,struct,subprocess,time,hashlib
from flint import fmpq,fmpq_poly,fmpq_mat,fmpz,fmpz_poly
from first_I_diagonal_n_zero_constant_pivot_minors_probe import decode
from verify_first_I_diagonal_n_zero_conditional_boundary_minors import parity
from first_I_reflected_regular_points import ROOT


def prepare(w):
    folder=ROOT/'work/first_I_diagonal_n_zero_constant_pivot_minor_proposals';label='original1132_weight'+str(w);rec=json.loads((folder/(label+'.reduction.json')).read_text());A=decode(ROOT/rec['input']);n=len(A);assert n<=250;rp,cp,eps=parity(A);k=sum(rp)-sum(cp);B=[{}for _ in range(n)]
    for i,row in enumerate(A):
        for j,q in row.items():
            d={}
            for e,c in enumerate(q.coeffs()):
                if c:new=e-rp[i]+cp[j];assert new>=0 and new%2==0;d[new//2]=c
            b=fmpq_poly([d.get(e,0)for e in range(max(d)+1)]);assert b.degree()<=100
            # Full coefficient identity t^(cp_j) Aij=t^(rp_i) Bij(t^2).
            left=q*fmpq_poly([0,1])**cp[j];d2=[fmpq(0)]*(2*b.degree()+1)
            for e,c in enumerate(b.coeffs()):d2[2*e]=c
            right=fmpq_poly(d2)*fmpq_poly([0,1])**rp[i];assert left==right;B[i][j]=b
    primitive=[]
    for j in range(n):
        g=0
        for row in B:
            for c in row.get(j,fmpq_poly([])).coeffs():assert c.denominator==1;g=math.gcd(g,abs(int(c)))
        assert g;primitive.append(str(g))
        for row in B:
            if j in row:row[j]/=g;assert all(c.denominator==1 for c in row[j].coeffs())
    outdir=ROOT/'work/first_I_diagonal_n_zero_balanced_original_minor_proposals';outdir.mkdir(exist_ok=True);file=outdir/(label+'.bin');bound=0
    with file.open('wb')as out:
        out.write(struct.pack('<IIII',0x4153344B,1,n,0))
        for j in range(n):
            records=[(i,row[j])for i,row in enumerate(B)if j in row];bound+=max(q.degree()for i,q in records);out.write(struct.pack('<II',j,len(records)))
            for i,q in records:
                terms=[(e,int(c))for e,c in enumerate(q.coeffs())if c];out.write(struct.pack('<QI',i,len(terms)))
                for e,c in terms:assert e<=100 and abs(c).bit_length()<=40000;ss=str(c).encode();out.write(struct.pack('<II',e,len(ss)));out.write(ss)
    info={'status':'EXACT_FULL_ENTRY_PARITY_BALANCE_TO_T_AND_INTEGER_COLUMN_CONTENT','label':label,'constant_reduction_record':rec,'row_parities':rp,'column_parities':cp,'net_t_power':k,'determinant_parity':eps,'integer_column_contents':primitive,'balanced_input':str(file.relative_to(ROOT)),'balanced_input_sha256':hashlib.sha256(file.read_bytes()).hexdigest(),'balanced_T_degree_bound':bound,'native_order':n,'all_original_polynomial_entry_identities_checked':True};(outdir/(label+'.input.json')).write_text(json.dumps(info,indent=2)+'\n');print('N_ZERO_BALANCED_ORIGINAL_PREPARED',label,n,'Tbound',bound,'nettpower',k,flush=True);return info


def run():
    start=time.monotonic();folder=ROOT/'work/first_I_diagonal_n_zero_balanced_original_minor_proposals';env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu';reports=[]
    for w in range(3):
        assert time.monotonic()-start<600;rec=prepare(w);label=rec['label'];result=folder/(label+'.json');log=folder/(label+'.out');assert not result.exists()and not log.exists()
        def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
        with log.open('w')as out:
            try:proc=subprocess.run([str(ROOT/'work/nzero_exact_polynomial_minor'),str(ROOT/rec['balanced_input']),str(result)],env=env,stdout=out,stderr=subprocess.STDOUT,timeout=min(120,600-(time.monotonic()-start)),preexec_fn=limits);rr={'returncode':proc.returncode}
            except subprocess.TimeoutExpired:rr={'status':'DECLARED120_SECOND_BALANCED_NATIVE_STOP'}
        if rr.get('returncode')==0:
            z=json.loads(result.read_text());Q=fmpq_poly([fmpq(c)for c in z['coefficients']]);a=[fmpq(0)]*(2*Q.degree()+1)
            for e,c in enumerate(Q.coeffs()):a[2*e]=c
            P=fmpq_poly(a);k=rec['net_t_power'];t=fmpq_poly([0,1])
            if k>=0:P*=t**k
            else:assert not P%(t**(-k));P//=t**(-k)
            old=rec['constant_reduction_record'];P*=fmpq(old['constant_determinant_scalar'])*math.prod(int(c)for c in rec['integer_column_contents']);P/=math.prod(int(c)for c in old['residual_column_clears']);assert P and P.degree()<=1600 and all(c.denominator==1 and abs(int(c.numerator)).bit_length()<=250000 for c in P.coeffs());p=fmpz_poly([int(c)for c in P.coeffs()]);fac=p.factor();product=fmpz_poly([fac[0]])
            for q,e in fac[1]:product*=q**e
            assert product==p;rr.update(status='EXACT_ORIGINAL_MINOR_PROPOSAL_FROM_BALANCED_T_MATRIX',degree=p.degree(),original_integer_coefficients=list(map(str,p.coeffs())),content=str(fac[0]),factors=[[list(map(str,q.coeffs())),e]for q,e in fac[1]])
        rr.update(label=label,native_order=rec['native_order']);reports.append(rr);(folder/'stage_report.json').write_text(json.dumps({'status':'BALANCED_ORIGINAL_MINOR_PROPOSALS_NOT_YET_ADOPTED','records':reports,'seconds':time.monotonic()-start},indent=2)+'\n');print('N_ZERO_BALANCED_ORIGINAL_RESULT',label,rr.get('status'),'degree',rr.get('degree'),'seconds',time.monotonic()-start,flush=True)
    return reports

if __name__=='__main__':run()
