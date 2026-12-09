"""Bounded actual-source arithmetic Koszul filtration for the six-degree sector.

120s/2GiB; only p89 and two simple primitive roots28/81,one Gaussian
embedding and two nil lines. At most11 prescribed colons/root,no search of
projective spaces. Positive replay plus a separate DVR argument is required.
"""
import itertools,json,resource,signal,time
from first_I_diagonal_L0_Punit_tensor import construct
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
from finite_quadratic_field_tower import PrimeField
from first_I_reflected_regular_points import ROOT


def prescribed_filtration(F,basis,NF,mu,up,um,ep,em):
    dims=[1,4,6,4,1];ideals={}
    def canonical(rows):
        if not rows:return()
        A,r,_=F.rref([list(row)for row in rows]);return tuple(tuple(v)for v in A[:r])
    def right(d,i,x):
        ans=[0]*dims[d+1]
        for a,c in enumerate(x):
            for j,w in enumerate(mu[d][i][a]):ans[j]=F.add(ans[j],F.mul(c,w))
        return ans
    def ideal(U):
        if U not in ideals:ideals[U]=[(),U]+[canonical([right(d-1,i,x)for x in U for i in range(dims[d-1])])for d in[2,3,4]]
        return ideals[U]
    def reduce(v,S):
        v=list(v)
        for row in S:
            j=next(k for k,c in enumerate(row)if c);c=v[j];v=[F.sub(a,F.mul(c,b))for a,b in zip(v,row)]
        return v
    def null(rows,n):
        A,r,piv=F.rref(rows);out=[]
        for j in range(n):
            if j in piv:continue
            v=[0]*n;v[j]=1
            for i,k in enumerate(piv):v[k]=F.neg(A[i][j])
            out.append(v)
        return canonical(out)
    def colon(J,x):
        I=ideal(J);images=[reduce(right(1,i,x),I[2])for i in range(4)];U=null(list(map(list,zip(*images))),4);K=ideal(U)
        assert U
        for d in[2,3]:assert dims[d]-F.rref([reduce(right(d,i,x),I[d+1])for i in range(dims[d])])[1]==len(K[d]),('colon not generated in degree1',J,x,d)
        assert len(K[4])==1;return U
    zp=canonical([up]);zm=canonical([um]);NP=canonical([up,ep]);NM=canonical([um,em]);assert len(NP)==len(NM)==2;assert colon((),up)==zp and colon((),um)==zm;MP=colon(zp,ep);MM=colon(zm,em);assert len(MP)==len(MM)==2
    ap=next(v for v in MP if any(reduce(v,zp)));am=next(v for v in MM if any(reduce(v,zm)));assert canonical([up,ap])==MP and canonical([um,am])==MM;assert colon(zp,ap)==NM and colon(zm,am)==NP
    def intersection_line(H,U):
        normal=null(list(H),4);assert len(normal)==1;dot=lambda x:sum(a*b for a,b in zip(normal[0],x))%F.p;c0,c1=F.neg(dot(U[1])),dot(U[0]);x=tuple(F.add(F.mul(c0,a),F.mul(c1,b))for a,b in zip(U[0],U[1]));assert any(x)and not any(reduce(x,H));return x
    H0=canonical([up,ep,um]);assert len(H0)==3;H1=colon(NP,um);assert len(H1)==3 and all(not any(reduce(v,H1))for v in NM);x1=intersection_line(H1,[up,ep]);H2=colon(NM,x1);assert len(H2)==3;x2=intersection_line(H2,[um,em]);H3=colon(NP,x2);assert len(H3)==3;x3=intersection_line(H3,[up,ep]);assert colon(NM,x3)==H0
    full=canonical([[int(i==j)for j in range(4)]for i in range(4)]);assert canonical(list(H0)+[em])==full and colon(H0,em)==full;spaces={1:zp,2:zm,3:NP,4:MP,5:NM,6:MM,7:H0,8:H1,9:H2,10:H3,11:full};steps={1:(0,up,1),2:(0,um,2),3:(1,ep,4),4:(1,ap,5),5:(2,em,6),6:(2,am,3),7:(3,um,8),8:(5,x1,9),9:(3,x2,10),10:(5,x3,7),11:(7,em,11)};items=[]
    for j,U in spaces.items():
        parent,x,target=steps[j];items.append({'ideal':j,'linear_subspace_basis':[list(v)for v in U],'graded_ideal_dimensions':list(map(len,ideal(U))),'parent':parent,'new_generator':list(x),'colon':target})
    filtration={'radical_ideal':11,'ideals':items};colons=check_filtration(F,basis,NF,mu,filtration);return filtration,colons


def run(rep=None):
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=construct(rep);p=89;imag=34;xi=19;F=PrimeField(p);assert imag*imag%p==p-1 and xi*xi%p==5;attempts=[]
    pol=[r['g'],r['P']]+r['top']+[q for k in['Wreal','Wimag','Rreal','Rimag']for row in r[k]for q in row];assert all(int(c.denominator)%p for q in pol for c in q.coeffs())
    for root in[28,81]:
        def ev(q):
            ans=0
            for c in reversed(q.coeffs()):ans=(ans*root+F.scalar(c))%p
            return ans
        assert not ev(r['g'])and ev(r['g'].derivative())and ev(r['P']);W=[[(ev(a)+imag*ev(b))%p for a,b in zip(ra,rb)]for ra,rb in zip(r['Wreal'],r['Wimag'])];R=[[(ev(a)+imag*ev(b))%p for a,b in zip(ra,rb)]for ra,rb in zip(r['Rreal'],r['Rimag'])];top=list(map(ev,r['top']));assert F.rref(R)[1]==6;h=top[8]*pow((3*top[5]-top[6])%p,-1,p)%p;assert(h*h-7*h+1)%p==0
        up=[0,1,(-3+xi)*pow(2,-1,p)%p,0];um=[0,1,(-3-xi)*pow(2,-1,p)%p,0];ep=[1,0,(h-8)%p,(3+xi)*pow(2*h,-1,p)%p];em=[1,0,(h-8)%p,(3-xi)*pow(2*h,-1,p)%p]
        try:
            basis,NF,mu,checks=apolar(F,W);filtration,colons=prescribed_filtration(F,basis,NF,mu,up,um,ep,em)
        except AssertionError as e:attempts.append({'root':root,'error':repr(e)});print('L0_FINITE_FILTRATION_FAILED',attempts[-1],flush=True);continue
        out={'status':'POSITIVE_L0_SEXTIC_ARITHMETIC_ALL_ELEVEN_FULL_GRADED_COLONS','place':{'p':p,'primitive_root':root,'i':imag,'xi':xi,'marked_root_h':h,'primitive_root_simple':True,'all_actual_tensor_coefficients_integral':True},'original_top':top,'actual_original_tensor':W,'actual_original_relations':R,'actual_P':ev(r['P']),'apolar_checks':checks,'filtration':filtration,'all_full_graded_colons':colons,'all_multiplication_associativity_quadraticity_Frobenius_checked':True,'earlier_bounded_attempts':attempts,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_L0_sextic_finite_filtration.json').write_text(json.dumps(out,indent=2)+'\n');print(out['status'],'seconds',out['seconds'],flush=True);signal.alarm(0);return out
    raise AssertionError(('two prescribed finite roots exhausted',attempts))

if __name__=='__main__':run()
