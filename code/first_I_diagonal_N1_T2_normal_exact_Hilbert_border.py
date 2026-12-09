"""Exact noncommutative Hilbert border of the original M/T2 normal-nil point.

600s whole,120s/degree,2GiB,all scalar matrices<=2m cells,degree<=7.
NFdegree4 coordinatesdegree<=3/40000bits.A finite shadow chooses pivots;
actual field inverses and ALL source-to-normal products are checked overQQ.
A proved mismatch excludes the target Hilbert series;agreement is not AS proof.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,nmod_mat
from first_I_diagonal_N1_T2_normal_candidate import construct
from first_I_reflected_regular_points import ROOT


def run_one(epsilon,whole_start):
    p=17;g,th,s,im,v,C,R,W,P,point=construct();zero=fmpq_poly([]);one=fmpq_poly([1]);basis={0:[()],1:[(i,)for i in range(4)]};projections={};finite={};reports=[];proofs=[];multiply=lambda a,b:a*b%g
    def mod(q):
        value=0
        for c in reversed(q.coeffs()):value=(value*2+int(c.numerator)%p*pow(int(c.denominator)%p,-1,p))%p
        return value
    RR=[[mod(c)for c in row]for row in R];powers=[th**k%g for k in range(7)]
    def choose(M):
        A,r=M.rref();return[next(j for j in range(A.ncols())if A[i,j])for i in range(r)]
    def project(rows,rows_p,width,d):
        assert len(rows)*width<=2000000;MP=nmod_mat(rows_p,p);piv=choose(MP);r=len(piv);rr=choose(nmod_mat([[MP[i,j]for i in range(MP.nrows())]for j in piv],p));free=[j for j in range(width)if j not in piv];f=len(free);assert len(rr)==r and(4*r)**2<=2000000 and 4*r*f<=2000000;AA=fmpq_mat(4*r,4*r);BB=fmpq_mat(4*r,f)
        for a,i in enumerate(rr):
            for b,j in enumerate(piv):
                q=rows[i][j];column=[q[k]for k in range(4)]
                for z in range(4):
                    for k,c in enumerate(column):AA[4*a+k,4*b+z]=c
                    column=[-column[3],column[0],column[1],column[2]]
            for b,j in enumerate(free):
                for k in range(4):BB[4*a+k,b]=-rows[i][j][k]
        Y=AA.solve(BB,algorithm='dixon');assert AA*Y==BB;where={j:k for k,j in enumerate(free)};pc={j:k for k,j in enumerate(piv)};NF=[[one if k==where[j]else zero for k in range(f)]if j in where else[fmpq_poly([Y[4*pc[j]+k,b]for k in range(4)])for b in range(f)]for j in range(width)]
        # Complete all-original-source multiplication over the four QQ components.
        AC=[fmpq_mat([[q[e]for q in row]for row in rows])for e in range(4)];NC=[fmpq_mat([[q[e]for q in row]for row in NF])for e in range(4)];products=[fmpq_mat(len(rows),f)for _ in range(4)]
        for a,b in itertools.product(range(4),repeat=2):
            AB=AC[a]*NC[b]
            for k in range(4):
                c=powers[a+b][k]
                if c:products[k]+=c*AB
        assert all(A==fmpq_mat(len(rows),f)for A in products),'finite guide does not give correct charzero quotient';RP,rank=MP.rref();assert rank==r;row_of={j:a for a,j in enumerate(piv)};NP=[[int(k==where[j])for k in range(f)]if j in where else[-int(RP[row_of[j],k])%p for k in free]for j in range(width)];assert MP*nmod_mat(NP,p)==nmod_mat(len(rows),f,p);maxbits=max((max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())for row in NF for q in row for c in q.coeffs()),default=0);assert maxbits<=40000;proofs.append({'degree':d,'source_rows':len(rows),'width':width,'rank':r,'free_columns':free,'pivot_source_rows':rr,'pivot_columns':piv,'max_normal_coefficient_bits':maxbits,'NF':[[list(map(str,q.coeffs()))for q in row]for row in NF],'all_original_QQ_component_products_zero':True,'norm_operator_dimension':4*r});return free,NF,NP
    @functools.cache
    def normal(d,word):
        if d==0:return[one]
        if d==1:return[one if i==word[0]else zero for i in range(4)]
        pref=normal(d-1,word[:-1]);j=word[-1];return[sum((multiply(c,projections[d][4*h+j][k])for h,c in enumerate(pref)if c),zero)%g for k in range(len(basis[d]))]
    @functools.cache
    def normal_p(d,word):
        if d==0:return[1]
        if d==1:return[int(i==word[0])for i in range(4)]
        pref=normal_p(d-1,word[:-1]);j=word[-1];return[sum(c*finite[d][4*h+j][k]for h,c in enumerate(pref))%p for k in range(len(basis[d]))]
    for d in range(2,8):
        assert time.monotonic()-whole_start<600;signal.alarm(max(1,min(120,int(600-(time.monotonic()-whole_start)))));begin=time.monotonic();width=4*len(basis[d-1]);rows=[];rows_p=[]
        for prefix in basis[d-2]:
            for rel,relp in zip(R,RR):
                row=[zero]*width;rp=[0]*width
                for (a,b),c,cp in zip(itertools.product(range(4),repeat=2),rel,relp):
                    if not c:continue
                    nf=normal(d-1,prefix+(a,));np=normal_p(d-1,prefix+(a,))
                    for h,z in enumerate(nf):
                        if z:row[4*h+b]=(row[4*h+b]+multiply(c,z))%g
                    for h,z in enumerate(np):rp[4*h+b]=(rp[4*h+b]+cp*z)%p
                rows.append(row);rows_p.append(rp)
        free,NF,NP=project(rows,rows_p,width,d);projections[d]=NF;finite[d]=NP;labels=[w+(j,)for w in basis[d-1]for j in range(4)];basis[d]=[labels[j]for j in free];expected=(d+1)*(d+2)*(d+3)//6;reports.append({'degree':d,'dimension':len(free),'target_dimension':expected,'seconds':time.monotonic()-begin});print('N1_T2_NORMAL_EXACT_HILBERT_BORDER',epsilon,reports[-1],flush=True)
        if len(free)!=expected:break
    signal.alarm(0);return {'epsilon':epsilon,'status':'EXACT_HILBERT_MISMATCH_EXCLUDES_TARGET'if any(q['dimension']!=q['target_dimension']for q in reports)else'EXACT_HILBERT_AGREEMENT_THROUGH7_NOT_AS_PROOF','degree_reports':reports,'positive_all_original_source_projection_proofs':proofs}


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));records=[]
    for epsilon in[1]:
        rec=run_one(epsilon,start);records.append(rec);(ROOT/f'work/first_I_diagonal_N1_T2_normal_exact_Hilbert_epsilon{epsilon}.json').write_text(json.dumps(rec,indent=2)+'\n')
    out={'status':'EXACT_N1_T2_NORMAL_CANDIDATE_NONCOMMUTATIVE_HILBERT_BORDER_PROOFS','records':records,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_N1_T2_normal_exact_Hilbert_border.json').write_text(json.dumps(out,indent=2)+'\n');return out

if __name__=='__main__':run()
