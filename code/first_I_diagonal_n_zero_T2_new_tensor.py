"""Actual two extra fixed-weight necessary tensors over QQ(s,i),s^2=2.

120s/2GiB,numberfielddegree4,all normal coordinatesdegree<=3/40000bits.
Checks all original15Q/495Pf,all256 cyclic coefficients,and exact cubic
ranks.Sufficiency is not inferred from cubic equality.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive


def construct(sign):
    g=fmpq_poly([9,0,-2,0,1]);theta=fmpq_poly([0,1]);one=fmpq_poly([1]);zero=fmpq_poly([]);s=(5*theta-theta**3)/6;im=(theta**3+theta)/6;assert(s*s-2)%g==zero and(im*im+1)%g==zero;mul=lambda a,b:(a*b)%g;v=[zero]*12;v[1]=one;v[2]=mul(3*s/2,one-sign*im);v[8]=-one/2-sign*im;v[9]=mul(-s/4,one+3*sign*im);D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));C=[[zero]*12 for _ in range(12)]
    def par(text):return sum((c*(s**int(m[2])%g)for m,c in fmpq_mpoly(text,pc).to_dict().items()if not m[0]and not m[1]),zero)%g
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):C[i][j]=sum((mul(par(c),x)for c,x in zip(row,v)),zero)%g;C[j][i]=-C[i][j]
    @functools.cache
    def pf(ix):
        if not ix:return one
        return sum(((-1 if j%2==0 else 1)*mul(C[ix[0]][ix[j]],pf(ix[1:j]+ix[j+1:]))for j in range(1,len(ix))),zero)%g
    P=pf(tuple(range(6)));assert P==4*(one-sign*im)and P.xgcd(g)[0].degree()==0;assert all(not pf(ix)for ix in itertools.combinations(range(12),8));qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');old=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'))
    for text in qd['known_six_quadrics']+[q['quadric']for q in qd['records']]+[qd['reflected_quadric']]:
        value=zero
        for m,c in fmpq_mpoly(text,old).to_dict().items():
            if m[12]or m[13]:continue
            z=fmpq_poly([c])
            for a,e in zip(v,m[:12]):
                if e:z=mul(z,a**int(e)%g)
            z=mul(z,s**int(m[14])%g);value+=z
        assert not value%g
    F=[[zero]*16 for _ in range(12)];specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(6,s/2),(9,s/2)]]
    for i,row in enumerate(specs):
        for j,c in row:F[i][j]=c
    for i,(a,b)in enumerate(itertools.combinations(range(4),2),6):F[i][4*a+b]=im;F[i][4*b+a]=-im
    FC=[[sum((mul(F[j][a],C[j][k])for j in range(12)),zero)%g for k in range(12)]for a in range(16)];R=[[FC[a][j]for a in range(16)]for j in range(6)];W=[[sum((mul(FC[a][j],F[j][b])for j in range(12)),zero)%g for b in range(16)]for a in range(16)];co=lambda q:W[4*q[0]+q[1]][4*q[2]+q[3]];assert all(co(q)==mul(im,co(q[-1:]+q[:-1]))for q in itertools.product(range(4),repeat=4));return g,theta,s,im,v,C,R,W,P


def field_rank(rows,g):
    basis=[fmpq_poly([0]*j+[1])for j in range(4)];A=fmpq_mat([[(c*b%g)[k]for c in row for k in range(4)]for row in rows for b in basis]);rank=A.rank();assert rank%4==0;return rank//4,rank,[A.nrows(),A.ncols()]


def run():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));out=[]
    for sign in[1,-1]:
        g,th,s,im,v,C,R,W,P=construct(sign);r2=field_rank(R,g);rows=[]
        for rel in R:
            for j in range(4):
                a=[fmpq_poly([])]*64;b=a[:]
                for word,c in enumerate(rel):x,y=divmod(word,4);a[16*j+4*x+y]=c;b[16*x+4*y+j]=c
                rows.extend([a,b])
        rr=field_rank(rows,g);flat13=[[W[4*a+b][4*c+d]for b,c,d in itertools.product(range(4),repeat=3)]for a in range(4)];flat31=[[W[4*a+b][4*c+d]for d in range(4)]for a,b,c in itertools.product(range(4),repeat=3)];ranks=[field_rank(flat13,g)[0],field_rank(W,g)[0],field_rank(flat31,g)[0]];enc=lambda q:list(map(str,q.coeffs()));rec={'sign_epsilon':sign,'field_minpoly':enc(g),'s':enc(s),'i':enc(im),'original_top':list(map(enc,v)),'actual_P':enc(P),'actual_original_relations':[[enc(c)for c in row]for row in R],'actual_original_tensor':[[enc(c)for c in row]for row in W],'all_original15Q_and495Pf_zero':True,'all256_twisted_cyclic_coefficients':True,'quadratic_relation_field_rank':r2[0],'cubic_relation_field_rank':rr[0],'cubic_scalar_QQ_rank':rr[1],'cubic_scalar_matrix_shape':rr[2],'actual_A3_dimension':64-rr[0],'actual_flattening_ranks':ranks,'no_AS_inference_from_cubic_equality':True};out.append(rec);print('EXACT_T2_NEW_FIXED_POINT',sign,'A3dimension',rec['actual_A3_dimension'],'flattenings',ranks,'seconds',time.monotonic()-start,flush=True)
    signal.alarm(0);report={'status':'EXACT_ORIGINAL_T2_EXTRA_FIXED_WEIGHT_NECESSARY_TENSORS_CUBIC_CHECK','points':out,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_n_zero_T2_new_tensor.json').write_text(json.dumps(report,indent=2)+'\n');return report

if __name__=='__main__':run()
