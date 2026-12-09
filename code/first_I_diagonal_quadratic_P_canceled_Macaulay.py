"""Bounded product-canceled Macaulay15 determinant for three plane quadrics.

Canonical polynomialdegree100,100000terms,40000bits;120s determinant,
600s whole/2GiB.H-monomial row/column contents are recorded,never lost.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_quadratic_branch_plane_probe import compute as marker
from first_I_diagonal_quadratic_polynomial_plane import frame


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));old=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');topdata=frame(marker());assert topdata==old['pole_free_original_marker_plane'];D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');G=fmpq_mpoly_ctx.get(('h','t','S','F','U'));h,t,S,F,U=G.gens();N=h*h+h+1;pc=fmpq_mpoly_ctx.get(('x','y','t'));z=G.constant(0);enc=lambda p:[[list(map(int,m)),str(c)]for m,c in sorted(p.to_dict().items())];top=[G.from_dict({tuple(m):fmpq(c)for m,c in q})for q in topdata['top_coordinate_numerators']];C=[[z]*6 for i in range(6)]
    def bound(p,label):
        data=p.to_dict();assert len(data)<=100000,('terms100000',label);assert all(max(m)<=100 for m in data),('parameterdegree100',label);assert all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in data.values()),('coefficient40000bit',label);return p
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):
        if j>=6:continue
        value=z
        for text,v in zip(row,top):
            for(a,b,c),co in fmpq_mpoly(text,pc).to_dict().items():assert a+b<=2;value+=co*h**(2-int(a+b))*N**int(a+b)*t**int(c)*v
        C[i][j]=bound(value,'C');C[j][i]=-value
    @functools.cache
    def pf(ix):
        if not ix:return G.constant(1)
        return bound(sum(((-1 if a%2==0 else 1)*C[ix[0]][ix[a]]*pf(ix[1:a]+ix[a+1:])for a in range(1,len(ix))),z),'Pf6')
    p=pf(tuple(range(6)));unit,factors=p.factor();linear=[q for q,e in factors if max(sum(m[2:])for m in q.to_dict())==1];quadratic=[q for q,e in factors if max(sum(m[2:])for m in q.to_dict())==2];assert len(linear)==len(quadratic)==1;assert p==216000*h**25*(h+1)*linear[0]*quadratic[0];print('EXACT_ORIGINAL_QUADRATIC_BRANCH_MAIN_P_FACTOR',flush=True);q=[]
    for literal in old['source_conics_after_exact_content_divisions']:
        out=z
        for mon,coefficients in literal:
            for(a,b),co in coefficients:out+=fmpq(co)*h**a*t**b*S**mon[0]*F**mon[1]*U**mon[2]
        q.append(out)
    q.append(quadratic[0]);B=fmpq_mpoly_ctx.get(('h','t'));bh,bt=B.gens();zero=B.constant(0);one=B.constant(1);mons=[tuple(w.count(j)for j in range(3))for w in itertools.combinations_with_replacement(range(3),4)];where={m:i for i,m in enumerate(mons)};mat=[]
    for mon in mons:
        i=next(j for j in range(3)if mon[j]>=2);shift=list(mon);shift[i]-=2;row=[zero]*15
        for mm,co in q[i].to_dict().items():
            at=tuple(int(mm[j+2])+shift[j]for j in range(3));row[where[at]]+=B.from_dict({tuple(map(int,mm[:2])):co})
        mat.append(row)
    extraneous=[i for i,m in enumerate(mons)if sum(a>=2 for a in m)>=2];assert len(extraneous)==3;E=[[mat[i][j]for j in extraneous]for i in extraneous]
    def det(a,label):
        begin=time.monotonic();a=[row[:]for row in a];n=len(a);last=one;sign=1;trace=[]
        for k in range(n-1):
            assert time.monotonic()-begin<120,'determinant120seconds';candidates=[(len(a[i][j].to_dict()),sum(a[i][j].degrees()),i,j)for i in range(k,n)for j in range(k,n)if a[i][j]]
            if not candidates:return zero,trace
            _,_,i,j=min(candidates)
            if i!=k:a[i],a[k]=a[k],a[i];sign=-sign
            if j!=k:
                for row in a:row[j],row[k]=row[k],row[j]
                sign=-sign
            pivot=a[k][k]
            for i in range(k+1,n):
                for j in range(k+1,n):
                    pa,pb,pc,pd=pivot,a[i][j],a[i][k],a[k][j]
                    gp=pa.gcd(last);gprod=gp*pb.gcd(last//gp);gq=pc.gcd(last);gother=gq*pd.gcd(last//gq);common=gprod.gcd(gother)
                    left=pa.gcd(common);right=pc.gcd(common);p1,p2=pa//left,pb//(common//left);q1,q2=pc//right,pd//(common//right)
                    assert p1*left==pa and p2*(common//left)==pb and q1*right==pc and q2*(common//right)==pd
                    reduced=last//common;assert reduced*common==last
                    num=bound(p1*p2-q1*q2,label+'cancelednumerator');v=num//reduced;assert v*reduced==num;a[i][j]=bound(v,label+'entry')
            trace.append({'pivot_degree':list(map(int,pivot.degrees())),'max_tail_degrees':[max(int(a[i][j].degrees()[v])for i in range(k+1,n)for j in range(k+1,n))for v in range(2)]});last=pivot;print('MACAULAY_POLYNOMIAL_DET',label,k+1,'degrees',trace[-1]['max_tail_degrees'],'seconds',time.monotonic()-begin,flush=True)
        return sign*a[-1][-1],trace
    edet,etrace=det(E,'extraneous3');assert edet;normalizations=[];power=0
    for _ in range(4):
        change=False
        for axis in['row','column']:
            for j in range(15):
                values=mat[j]if axis=='row'else[row[j]for row in mat];exponent=min(int(m[0])for p in values for m in p.to_dict())
                if not exponent:continue
                unit=bh**exponent
                if axis=='row':mat[j]=[p//unit for p in mat[j]]
                else:
                    for row in mat:row[j]=row[j]//unit
                normalizations.append({'axis':axis,'index':j,'h_power':exponent});power+=exponent;change=True
        if not change:break
    print('MACAULAY_H_CONTENTS',power,'extraneous',str(edet.factor()),flush=True)
    determinant,trace=det(mat,'primitive15');g=edet.gcd(bh**power);den=edet//g;mon=bh**power//g;quot=determinant//den;assert quot*den==determinant;result=bound(quot*mon,'projectiveresultant');print('QUADRATIC_PFACTOR_RESULTANT',str(result.factor()),flush=True);report={'status':'EXACT_QUADRATIC_P_FACTOR_PROJECTIVE_MACAULAY_RESULTANT','source_main_P':enc(p),'linear_factor':enc(linear[0]),'quadratic_factor':enc(quadratic[0]),'Macaulay15_h_contents':normalizations,'Macaulay15_primitive_determinant':enc(determinant),'Macaulay15_trace':trace,'extraneous3_determinant':enc(edet),'projective_resultant':enc(result)};print('DONE',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    try:r=compute();(ROOT/'work/first_I_diagonal_quadratic_P_canceled_resultant.json').write_text(json.dumps(r,indent=2)+'\n')
    except Exception as e:
        (ROOT/'work/first_I_diagonal_quadratic_P_canceled_STOP.json').write_text(json.dumps({'status':'BOUNDED_QUADRATIC_P_MACAULAY_STOP_NO_RESULTANT_CLAIM','error':repr(e)},indent=2)+'\n');raise
