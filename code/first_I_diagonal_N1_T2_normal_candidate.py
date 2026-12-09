"""Exact isolated original M/T2 nil-branch necessary point over QQ(zeta8).

No threeL assumption. AlloriginalQ/Pf,actualGL4 congruence and Hilbert3
are checked;AS is not inferred from these.120s/2GiB/NFdegree4/40000bits.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_n_zero_T2_new_tensor import field_rank


def construct():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));g=fmpq_poly([1,0,0,0,1]);th=fmpq_poly([0,1]);zero=fmpq_poly([]);one=fmpq_poly([1]);s=(th-th**3)%g;im=th**2%g;xi=im*s%g;n=one;assert(s*s-2)%g==zero and(im*im+1)%g==zero and(xi*xi+2)%g==zero;products=0
    def bound(a):
        a=a%g;assert a.degree()<=3 and all(abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for c in a.coeffs());return a
    def mul(a,b):
        nonlocal products
        products+=1;assert products<=1000000;return bound(a*b)
    def inv(a):
        h,b,c=a.xgcd(g);assert h==one;return bound(b)
    def uni(a):
        out=zero
        for c in reversed(a):out=bound(mul(out,s)+fmpq_poly([fmpq(c)]))
        return out
    def parpoly(a):
        d={m[0]:c for m,c in a};return uni([d.get(j,'0')for j in range(max(d,default=-1)+1)])
    def base(c):return mul(bound(parpoly(c['real'])+mul(im,parpoly(c['imag']))),inv(parpoly(c['den'])))
    def scalar(c):return mul(uni(c['num']),inv(uni(c['den'])))
    def quadratic(c,sign=1):return bound(base(c[0])+sign*mul(xi,base(c[1])))
    source=json.load(open(ROOT/'work/first_I_diagonal_N1_normal_nil_J_descended_source.json'));four=json.load(open(ROOT/'work/first_I_diagonal_N1_normal_nil_J_four_phase_source.json'));w=json.load(open(ROOT/'work/first_I_diagonal_N1_normal_nil_J_four_phase_exclusion.json'));point=[None,None,None,one]
    for q in w['positive_six_binomial_quadrics']:
        d={tuple(m):c for m,c in q}
        for j in range(3):
            head=tuple(int(k==j)+int(k==3)for k in range(4))
            if head in d:assert scalar(d[head])==one;point[j]=-scalar(d.get((0,0,0,2),{'num':[],'den':['1']}))
    assert all(c is not None for c in point)
    def poly(q,values):
        out=zero
        for m,c in q:
            z=base(c)
            for a,e in zip(values,m):
                for unused in range(e):z=mul(z,a)
            out+=z
        return bound(out)
    assert all(not poly(q,point)for q in four['Q']+four['SchurPf8']);P4=poly(four['main_P'],point);assert P4
    z9=[bound(sum((mul(base(c),x)for c,x in zip(row,point)),zero))for row in four['positive_linear_kernel_basis']];phi=[bound(sum((mul(base(c),x)for c,x in zip(row,z9)),zero))for row in source['normal_kernel_basis']];top=[bound(sum((mul(quadratic(c),x)for c,x in zip(row,phi)),zero))for row in source['original_phase_to_descended_phase']];topminus=[bound(sum((mul(quadratic(c,-1),x)for c,x in zip(row,phi)),zero))for row in source['original_phase_to_descended_phase']];Cnew=[[poly(q,z9)for q in row]for row in source['actual_descended_C_in_nine_phase_coordinates']];Fnew=[[base(c)for c in row]for row in source['actual_descended_frame']];D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[zero]*12 for j in range(12)]
    def parameter(text):return bound(sum((c*mul(n**int(m[0]+m[1])%g,s**int(m[2])%g)for m,c in fmpq_mpoly(text,pc).to_dict().items()),zero))
    for(a,b),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[a][b]=bound(sum((mul(parameter(c),v)for c,v in zip(row,top)),zero));C[b][a]=-C[a][b]
    @functools.cache
    def pf(ids):
        if not ids:return one
        return bound(sum(((-1)**(j+1)*mul(C[ids[0]][ids[j]],pf(ids[1:j]+ids[j+1:]))for j in range(1,len(ids))),zero))
    Pold=pf(tuple(range(6)));assert Pold and all(not pf(ids)for ids in itertools.combinations(range(12),8));qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
    for text in qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']]:
        val=zero
        for m,c in fmpq_mpoly(text,qc).to_dict().items():
            a=fmpq_poly([c]);a=mul(a,mul(n**int(m[12]+m[13])%g,s**int(m[14])%g))
            for b,e in zip(top,m[:12]):a=mul(a,b**int(e)%g)
            val+=a
        assert not val%g
    X=[[quadratic(c)for c in row]for row in source['actual_generator_change_inverse']];Ui=[[quadratic(c)for c in row]for row in source['actual_symmetric_frame_change_inverse']];pairs=list(itertools.combinations(range(4),2));T=[[zero]*12 for j in range(12)]
    for i in range(6):
        for j in range(6):T[i][j]=Ui[i][j]
    for i,(a,b)in enumerate(pairs):
        for j,(c,d)in enumerate(pairs):T[i+6][j+6]=bound(mul(X[a][c],X[b][d])-mul(X[a][d],X[b][c]))
    TC=[[bound(sum((mul(T[a][k],C[k][b])for k in range(12)if T[a][k]),zero))for b in range(12)]for a in range(12)];CC=[[bound(sum((mul(TC[a][k],T[b][k])for k in range(12)if T[b][k]),zero))for b in range(12)]for a in range(12)];assert CC==Cnew
    FC=[[bound(sum((mul(Fnew[a][j],Cnew[j][k])for j in range(12)if Fnew[a][j]),zero))for k in range(12)]for a in range(16)];R=[[FC[a][j]for a in range(16)]for j in range(6)];W=[[bound(sum((mul(FC[a][j],Fnew[b][j])for j in range(12)if Fnew[b][j]),zero))for b in range(16)]for a in range(16)];co=lambda q:W[4*q[0]+q[1]][4*q[2]+q[3]];assert all(co(q)==mul(im,co(q[-1:]+q[:-1]))for q in itertools.product(range(4),repeat=4));v=[zero,s-2,zero,one];assert all(not bound(sum((mul(mul(v[a],v[b]),co((a,c,b,d)))for a,b in itertools.product(range(4),repeat=2)),zero))for c,d in itertools.product(range(4),repeat=2));left=[[bound(sum((mul(v[a],W[4*a+b][k])for a in range(4)),zero))for k in range(16)]for b in range(4)];right=[[bound(sum((mul(v[a],W[4*b+a][k])for a in range(4)),zero))for k in range(16)]for b in range(4)];nilranks=[field_rank(left,g)[0],field_rank(right,g)[0]];r2=field_rank(R,g)[0];rows=[]
    for rel in R:
        for j in range(4):
            a=[zero]*64;b=a[:]
            for word,c in enumerate(rel):x,y=divmod(word,4);a[16*j+4*x+y]=c;b[16*x+4*y+j]=c
            rows.extend([a,b])
    rank3=field_rank(rows,g)[0];L=[bound(sum((mul(parameter(c),x)for c,x in zip(row,top)),zero))for row in D['linear_rows']];distinct=any(mul(top[a],topminus[b])!=mul(top[b],topminus[a])for a,b in itertools.combinations(range(12),2));enc=lambda c:list(map(str,c.coeffs()));report={'status':'EXACT_ORIGINAL_N1_T2_NORMAL_NIL_NECESSARY_POINT_AS_NOT_YET_CLAIMED','numberfield_minpoly':enc(g),'s':enc(s),'i':enc(im),'xi':enc(xi),'n':'1,s2=2','four_phase_point':list(map(enc,point)),'nine_phase_point':list(map(enc,z9)),'original_top':list(map(enc,top)),'original_reflected_top':list(map(enc,topminus)),'two_nil_choices_distinct_projective_tensors':distinct,'actual_original_P':enc(Pold),'actual_descended_P':enc(P4),'all_original15Q_and495Pf_exact_zero':True,'actual_GL4_and_symmetric_anti_frame_C_congruence_exact':True,'all256_actual_descended_twisted_cyclic_identities':True,'threeL_values':list(map(enc,L)),'quadratic_relation_rank':r2,'actual_A3_dimension':64-rank3,'nil_left_and_right_ranks':nilranks,'actual_relation_frame_new':[[enc(c)for c in row]for row in R],'actual_descended_tensor':[[enc(c)for c in row]for row in W],'field_products':products,'seconds':time.monotonic()-start};assert time.monotonic()-start<120;signal.alarm(0);(ROOT/'work/first_I_diagonal_N1_T2_normal_candidate.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,'A3',report['actual_A3_dimension'],'nilranks',nilranks,'threeLzero',[not a for a in L],flush=True);return g,th,s,im,top,Cnew,R,W,P4,report


if __name__=='__main__':construct()
