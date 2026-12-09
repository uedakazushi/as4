"""Original pre-threeL QQ[s] source and bounded constant-pivot determinant.

Originalmatrix1365x1665 stays source data.The >250 weighted blocks are NOT
sent to native:only their exact constant-pivot reductions may enter it.
600s whole,120s/native,2GiB,entrydegree100/40000bits unchanged.
"""
import functools,hashlib,itertools,json,math,os,resource,signal,struct,subprocess,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,fmpq_poly,fmpz,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_original_finite_source import source as finite_source
from first_I_diagonal_n_zero_constant_pivot_minors_probe import reduce_case


def prepare():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');B=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('s',));*v,s=B.gens();zero=B.constant(0);pc=fmpq_mpoly_ctx.get(('x','y','t'));qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
    def par(text):return fmpq_mpoly(text,pc).compose(zero,zero,s)
    C=[[zero]*12 for _ in range(12)]
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=sum((par(a)*b for a,b in zip(row,v)),zero);C[j][i]=-C[i][j]
    @functools.cache
    def pf(ix):
        if not ix:return B.constant(1)
        return sum(((-1 if j%2==0 else 1)*C[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),zero)
    Q=[fmpq_mpoly(text,qc).compose(*(v+[zero,zero,s]))for text in qd['known_six_quadrics']+[q['quadric']for q in qd['records']]+[qd['reflected_quadric']]];raw=[q*v[i]*v[j]for q in Q for i in range(12)for j in range(i,12)]+[pf(ix)for ix in itertools.combinations(range(12),8)];ww=[0,2,2,1,0,1,1,0,2,2,1,0];dd=[];weights=[]
    for q in raw:
        terms=q.to_dict();assert len(terms)<=100000;ws={int(sum(a*b for a,b in zip(m,ww))%3)for m,c in terms.items()};assert len(ws)<=1;weights.append(next(iter(ws))if ws else None);out={}
        for m,c in terms.items():assert sum(m[:12])==4 and int(m[12])<=100 and abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000;key=tuple(map(int,m[:12]));out.setdefault(key,{})[int(m[12])]=c
        dd.append({m:fmpq_poly([a.get(j,0)for j in range(max(a)+1)])for m,a in out.items()})
    # Actual generator diag(1,-1,1,-1) sends t to -t before imposing3L.
    vb=[0,1,0,1,1,0,1,0,1,0,0,1];fb=[1,1,0,1,0,0,1,0,1,1,0,1];components=0
    for i,j in itertools.combinations(range(12),2):
        for m,c in C[i][j].to_dict().items():assert(int(m[12])+sum(int(a)*b for a,b in zip(m[:12],vb))-fb[i]-fb[j])%2==0;components+=1
    qpar=[]
    for q in Q:
        parities={int((int(m[12])+sum(int(a)*b for a,b in zip(m[:12],vb)))%2)for m,c in q.to_dict().items()};assert len(parities)==1;qpar.append(next(iter(parities)))
    assert{int((int(m[12])+sum(int(a)*b for a,b in zip(m[:12],vb)))%2)for m,c in pf(tuple(range(6))).to_dict().items()}=={1}
    gw=[0,1,0,1];specs=[[(0,1,0),(1,0,0)],[(0,3,0),(3,0,0)],[(1,3,0),(3,1,0),(0,0,0)],[(2,3,0),(3,2,0)],[(3,3,0),(0,2,0),(2,0,0)],[(1,1,0),(2,2,0),(1,2,1),(2,1,1)]]+[[(a,b,0),(b,a,0)]for a,b in itertools.combinations(range(4),2)]
    assert all((gw[a]+gw[b]+e-fb[i])%2==0 for i,row in enumerate(specs)for a,b,e in row)
    symmetry={'status':'EXACT_ORIGINAL_nZERO_T_SIGN_GENERATOR_SYMMETRY_BEFORE_THREEL','generator':'diag(1,-1,1,-1)','parameter_action':'t->-t','top_sign_weights':vb,'frame_sign_weights':fb,'all_actual_C_polynomial_components_checked':components,'all15_Q_joint_parities':qpar,'actual_P_joint_parity':1,'all_actual_frame_term_signs_checked':True,'conclusion':'Original mainPunit necessary schemes at t and -t are isomorphic,by an actual generator change;allPunitAS/isomorphism conclusions transfer.'}
    fcols,targets,mons,packed=finite_source(1009,0,3)
    def mod(c):return int(c.numerator)%1009*pow(int(c.denominator)%1009,-1,1009)%1009
    assert all({m:mod(q(3))for m,q in row.items()if mod(q(3))}=={m:int(c)for m,c in col.items()if c}for row,col in zip(dd,fcols));r=archive('certificates/first_I_diagonal_n_zero_original_classification_open.json.gz')['new_indexed_original1132_minor'];rows=[mons[j]for j in r['monomial_row_indices']];cols=r['source_column_indices'];rw=[sum(a*b for a,b in zip(m,ww))%3 for m in rows];cw=[weights[j]for j in cols];folder=ROOT/'work/first_I_diagonal_n_zero_original_minor_proposals';folder.mkdir(exist_ok=True);records=[]
    for w in range(3):
        rr=[m for m,x in zip(rows,rw)if x==w];cc=[j for j,x in zip(cols,cw)if x==w];n=len(rr);assert n==len(cc);file=folder/f'original1132_weight{w}.bin';clears=[];bound=0;count=0
        with file.open('wb')as out:
            out.write(struct.pack('<IIII',0x4153344B,1,n,0))
            for j in cc:
                values=[dd[j].get(m,fmpq_poly([]))for m in rr];den=1
                for q in values:
                    for c in q.coeffs():den=math.lcm(den,int(c.denominator))
                clears.append(str(den));rowsrc=[(i,q*den)for i,q in enumerate(values)if q];bound+=max((q.degree()for i,q in rowsrc),default=0);out.write(struct.pack('<II',j,len(rowsrc)))
                for i,q in rowsrc:
                    assert all(c.denominator==1 for c in q.coeffs());terms=[(e,int(c))for e,c in enumerate(q.coeffs())if c];count+=len(terms);assert count<=2000000;out.write(struct.pack('<QI',i,len(terms)))
                    for e,c in terms:ss=str(c).encode();out.write(struct.pack('<II',e,len(ss)));out.write(ss)
        records.append({'label':'original1132','weight':w,'order':n,'input':str(file.relative_to(ROOT)),'input_sha256':hashlib.sha256(file.read_bytes()).hexdigest(),'column_clearing_scalars':clears,'det_degree_bound':bound,'actual_source_rows':rr,'actual_source_columns':cc,'no_large_native_matrix':True})
    (folder/'source_symmetries.json').write_text(json.dumps(symmetry,indent=2)+'\n');(folder/'inputs.json').write_text(json.dumps(records,indent=2)+'\n');signal.alarm(0);print('N_ZERO_ORIGINAL_SOURCE_BLOCKS',[q['order']for q in records],'degreebounds',[q['det_degree_bound']for q in records],'seconds',time.monotonic()-start,flush=True);return records


def run():
    start=time.monotonic();records=prepare();env=os.environ.copy();env['LD_LIBRARY_PATH']='/tmp/as4-singular/usr/lib/x86_64-linux-gnu';folder=ROOT/'work/first_I_diagonal_n_zero_constant_pivot_minor_proposals';reports=[]
    for rec in records:
        assert time.monotonic()-start<600;r=reduce_case(rec);label=r['label'];assert r['reduced_order']<=250;result=folder/(label+'.json');log=folder/(label+'.out');assert not result.exists()and not log.exists()
        def limits():resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3))
        with log.open('w')as out:
            try:proc=subprocess.run([str(ROOT/'work/nzero_exact_polynomial_minor'),str(ROOT/r['input']),str(result)],env=env,stdout=out,stderr=subprocess.STDOUT,timeout=min(120,600-(time.monotonic()-start)),preexec_fn=limits);rr={'returncode':proc.returncode}
            except subprocess.TimeoutExpired:rr={'status':'DECLARED120_SECOND_ORIGINAL_REDUCED_NATIVE_STOP'}
        if rr.get('returncode')==0:
            z=json.loads(result.read_text());q=fmpz_poly([fmpz(c)for c in z['coefficients']]);assert q and q.degree()<=1600 and max(abs(int(c)).bit_length()for c in q.coeffs())<=250000;fac=q.factor();product=fmpz_poly([fac[0]])
            for a,e in fac[1]:product*=a**e
            assert product==q;rr.update(status='EXACT_ORIGINAL_REDUCED_MINOR_FACTOR_PROPOSAL',degree=q.degree(),content=str(fac[0]),factors=[[list(map(str,a.coeffs())),e]for a,e in fac[1]])
        rr.update(label=label,reduced_order=r['reduced_order']);reports.append(rr);(ROOT/'work/first_I_diagonal_n_zero_original_minor_proposals/stage_report.json').write_text(json.dumps({'status':'UNADOPTED_ORIGINAL_SOURCE_DETERMINANT_PROPOSALS','records':reports,'seconds':time.monotonic()-start},indent=2)+'\n');print('N_ZERO_ORIGINAL_REDUCED_MINOR',rr,flush=True)
    return reports

if __name__=='__main__':run()
