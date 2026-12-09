"""Bounded exact native determinant proposals for the n0 source block atlas.

600s whole,<=120s/2GiB per native step,order<=250 unchanged.
Actual input coefficientdegree<=100/40000bits,2m integer coefficients;
final scalar determinant degree<=1600/250000bits.No original1132 matrix is
sent through the250 gate;its constant-pivot reduction remains separate.
"""
import hashlib,itertools,json,math,os,resource,struct,subprocess,time
from pathlib import Path
from flint import fmpq,fmpz,fmpq_poly,fmpz_poly
from first_I_diagonal_n_zero_polynomial_source import construct
from first_I_reflected_regular_points import ROOT,archive


def prepare():
    B,Q,Pf,P,_=construct();u=B.gens()[:9];raw=[q*u[i]*u[j]for q in Q for i in range(9)for j in range(i,9)]+Pf;dd=[]
    for q in raw:
        out={}
        for m,c in q.to_dict().items():
            key=tuple(map(int,m[:9]));out.setdefault(key,{})[int(m[9])]=c
        dd.append({m:fmpq_poly([a.get(j,0)for j in range(max(a)+1)])for m,a in out.items()})
    r=archive('certificates/first_I_diagonal_n_zero_original_classification_open.json.gz');mons=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),4)];bm=[m for m in mons if not m[8]];ww=[0,2,1,0,1,1,2,2,0];sw=r['exact_old_indexed471_vanishing']['all_source_weights'];folder=ROOT/'work/first_I_diagonal_n_zero_exact_minor_proposals';folder.mkdir(exist_ok=True);cases=[]
    for label,rows,cols in [('conditional471',[mons[j]for j in r['new_indexed_conditional471_minor']['monomial_row_indices']],r['new_indexed_conditional471_minor']['source_column_indices']),('boundary330',[bm[j]for j in r['new_indexed_boundary330_minor']['monomial_row_indices']],r['new_indexed_boundary330_minor']['full1170_source_column_indices'])]:
        rw=[sum(a*b for a,b in zip(m,ww))%3 for m in rows];cw=[sw[j]for j in cols];parity=(sum(a>b for i,a in enumerate(rw)for b in rw[i+1:])+sum(a>b for i,a in enumerate(cw)for b in cw[i+1:]))%2
        for w in range(3):
            rr=[m for m,x in zip(rows,rw)if x==w];cc=[j for j,x in zip(cols,cw)if x==w];n=len(rr);assert n==len(cc)and 1<=n<=250;file=folder/f'{label}_weight{w}.bin';clears=[];count=0;degreebound=0
            with file.open('wb')as out:
                out.write(struct.pack('<IIII',0x4153344B,1,n,0))
                for col in cc:
                    values=[dd[col].get(m,fmpq_poly([]))for m in rr];den=1
                    for a in values:
                        for c in a.coeffs():den=math.lcm(den,int(c.denominator))
                    clears.append(str(den));records=[(j,(a*den))for j,a in enumerate(values)if a];out.write(struct.pack('<II',col,len(records)));degreebound+=max((a.degree()for j,a in records),default=0)
                    for j,a in records:
                        terms=[(e,int(c))for e,c in enumerate(a.coeffs())if c];out.write(struct.pack('<QI',j,len(terms)));count+=len(terms);assert count<=2000000
                        for e,c in terms:
                            assert e<=100 and abs(c).bit_length()<=40000;ss=str(c).encode();out.write(struct.pack('<II',e,len(ss)));out.write(ss)
            assert degreebound<=1600;cases.append({'label':label,'weight':w,'order':n,'input':str(file.relative_to(ROOT)),'input_sha256':hashlib.sha256(file.read_bytes()).hexdigest(),'input_integer_coefficients':count,'column_clearing_scalars':clears,'original_block_permutation_parity':parity,'det_degree_bound':degreebound})
    (folder/'inputs.json').write_text(json.dumps(cases,indent=2)+'\n');return cases


def run():
    start=time.monotonic();cases=prepare();env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu';reports=[];folder=ROOT/'work/first_I_diagonal_n_zero_exact_minor_proposals'
    for rec in cases:
        elapsed=time.monotonic()-start
        if elapsed>=600:reports.append({'status':'WHOLE600_SECOND_STOP'});break
        label=rec['label']+'_weight'+str(rec['weight']);result=folder/(label+'.json');log=folder/(label+'.out');assert not result.exists()and not log.exists(),'do not retry identical completed/stopped determinant proposal';begin=time.monotonic()
        def limit():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
        with log.open('w')as out:
            try:proc=subprocess.run([str(ROOT/'work/nzero_exact_polynomial_minor'),str(ROOT/rec['input']),str(result)],env=env,stdout=out,stderr=subprocess.STDOUT,timeout=min(120,600-elapsed),preexec_fn=limit);rr={'returncode':proc.returncode}
            except subprocess.TimeoutExpired:rr={'status':'DECLARED120_SECOND_NATIVE_DETERMINANT_STOP'}
        if rr.get('returncode')==0:
            saved=json.loads(result.read_text());A=fmpz_poly([fmpz(c)for c in saved['coefficients']]);assert A and A.degree()<=1600 and max(abs(int(c)).bit_length()for c in A.coeffs())<=250000;fac=A.factor();product=fmpz_poly([fac[0]])
            for q,e in fac[1]:product*=q**e
            assert product==A;rr.update({'status':'EXACT_FFLU_DETERMINANT_AND_FACTOR_PROPOSAL','degree':A.degree(),'max_coefficient_bits':max(abs(int(c)).bit_length()for c in A.coeffs()),'content':str(fac[0]),'factors':[[list(map(str,q.coeffs())),e]for q,e in fac[1]]})
        rr.update(label=label,seconds=time.monotonic()-begin);reports.append(rr);(folder/'stage_report.json').write_text(json.dumps({'status':'NATIVE_EXACT_PROPOSALS_NOT_YET_ADOPTED','reports':reports,'seconds':time.monotonic()-start},indent=2)+'\n');print('N_ZERO_MINOR_PROPOSAL',rr,flush=True)
    return reports

if __name__=='__main__':run()
