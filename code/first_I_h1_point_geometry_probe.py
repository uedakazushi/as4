"""New h1-branch finite geometry,120s/2GiB;no AS conclusion."""
import itertools,resource,signal,time
import sympy as sp
from flint import nmod_mat
from first_I_tau_line_h1_quadratic_tensor import construct
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction


def run():
    signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));start=time.monotonic()
    B,F,T,ii,s,u,z,C,W,R=construct()
    Q=NativeQuadraticFunctionField(F,T*(T-4));lift=lambda c:NativeQuadraticFraction(Q,F(c),F.zero)
    l=Q.generator;one,zero=Q.one,Q.zero
    R=[[lift(c) for c in row] for row in R]
    up=[zero,one,(-lift(T)+l)/2,zero];um=[zero,one,(-lift(T)-l)/2,zero]
    p=1009;im=469;km=162;lm=244
    def base(c):
        def ev(q):return sum(int(a.numerator)*pow(int(a.denominator),-1,p)*pow(5,int(m[0]),p)for m,a in q.to_dict().items())%p
        return(ev(c.real)+im*ev(c.imag))*pow(ev(c.den),-1,p)%p
    def sampleF(c):return(base(c.a)+km*base(c.b))%p
    def sample(c):return(sampleF(c.a)+lm*sampleF(c.b))%p
    def null(rows,n):
        if not rows:return [[Q(int(i==j))for j in range(n)]for i in range(n)]
        _,rank=nmod_mat([[sample(c)for c in row]for row in rows],p).rref();A=[row[:]for row in rows];pivot=[];k=0
        for j in range(n):
            hit=next((i for i in range(k,len(A))if sample(A[i][j])),None)
            if hit is None:continue
            A[k],A[hit]=A[hit],A[k];iv=one/A[k][j];A[k]=[c*iv for c in A[k]]
            for i in range(len(A)):
                if i!=k and A[i][j]:a=A[i][j];A[i]=[x-a*y for x,y in zip(A[i],A[k])]
            pivot.append(j);k+=1
            if k==rank:break
        assert all(not c for row in A[rank:]for c in row)
        out=[]
        for j in range(n):
            if j in pivot:continue
            row=[zero]*n;row[j]=one
            for i,col in enumerate(pivot):row[col]=-A[i][j]
            assert all(not sum((x*y for x,y in zip(row,raw)),zero)for raw in rows)
            out.append(row)
        return out
    mu=[[sum((R[k][4*a+b]*up[b]for b in range(4)),zero)for a in range(4)]for k in range(6)]
    ann=null(list(map(list,zip(*mu))),6);assert len(ann)==3
    constraints=[[sum((v[k]*sum((R[k][4*i+a]*um[i]for i in range(4)),zero)for k in range(6)),zero)for a in range(4)]for v in ann]
    plane=null(constraints,4);assert len(plane)==3
    assert all(not row[1]and not row[2]for row in constraints)
    rr=next(row for row in constraints if row[3]);rho=-rr[0]/rr[3]
    assert all(not(row[0]+row[3]*rho)for row in constraints)
    print('EXACT_H1_NIL_COLON_PLANE',time.monotonic()-start,flush=True)
    def add(a,b):
        out=dict(a)
        for m,c in b.items():
            value=out.get(m,zero)+c
            if value:out[m]=value
            else:out.pop(m,None)
        return out
    def scale(a,c):return {m:x*c for m,x in a.items()if x*c}
    def mul(a,b):
        out={}
        for ma,ca in a.items():
            for mb,cb in b.items():
                mon=tuple(x+y for x,y in zip(ma,mb));v=out.get(mon,zero)+ca*cb
                if v:out[mon]=v
                else:out.pop(mon,None)
        return out
    point=[{(0,0):one},{(1,0):one},{(0,1):one},{(0,0):rho}]
    M=[[{}for j in range(6)]for i in range(4)]
    for i in range(4):
        for j in range(6):
            for k0 in range(4):
                if R[j][4*i+k0]:M[i][j]=add(M[i][j],scale(point[k0],R[j][4*i+k0]))
    wedge={():{(0,0):one}}
    for i in range(4):
        out={}
        for cc in itertools.combinations(range(6),i+1):
            q={}
            for k0,j in enumerate(cc):
                if wedge.get(cc[:k0]+cc[k0+1:])and M[i][j]:q=add(q,scale(mul(wedge[cc[:k0]+cc[k0+1:]],M[i][j]),Q(-1 if(i+k0)%2 else 1)))
            if q:out[cc]=q
        wedge=out
        print('EXACT_H1_POINT_EXTERIOR',i+1,len(wedge),time.monotonic()-start,flush=True)
    polys=list(wedge.values());mons=sorted({m for q in polys for m in q},key=lambda m:(-sum(m),-m[0],-m[1]))
    EE,rank=nmod_mat([[sample(q.get(m,zero))for m in mons]for q in polys],p).transpose().rref()
    selected=[next(j for j in range(EE.ncols())if EE[k,j])for k in range(rank)]
    rows=[dict(polys[j])for j in selected]
    print('EXACT_H1_POINT_PLANE_RANK',rank,len(mons),time.monotonic()-start,flush=True)
    for k0 in range(rank):
        mon=next(m for m in mons if any(q.get(m)for q in rows[k0:]))
        hit=next(j for j in range(k0,rank)if sample(rows[j].get(mon,zero)))
        rows[k0],rows[hit]=rows[hit],rows[k0];iv=one/rows[k0][mon];rows[k0]={m:c*iv for m,c in rows[k0].items()}
        for j in range(k0+1,rank):
            coefficient=rows[j].get(mon)
            if coefficient:rows[j]=add(rows[j],scale(rows[k0],-coefficient))
        print('EXACT_H1_PLANE_ELIM',k0,mon,time.monotonic()-start,flush=True)
    line=next(q for q in rows if q.get((1,0))and all(sum(m)<=1 for m in q));ell0=-line.get((0,0),zero)/line[(1,0)];ell1=-line.get((0,1),zero)/line[(1,0)]
    quad=next(q for q in rows if q.get((0,2))and all(sum(m)<=2 for m in q)and not q.get((2,0))and not q.get((1,1)))
    lead=quad[(0,2)];bq=(quad.get((0,1),zero)+quad.get((1,0),zero)*ell1)/lead;cq=(quad.get((0,0),zero)+quad.get((1,0),zero)*ell0)/lead
    H=NativeQuadraticFunctionField(Q,bq*bq-4*cq);lh=lambda value:NativeQuadraticFraction(H,Q(value),Q.zero)
    qq=(-lh(bq)+H.generator)/2;psi0=[H.one,lh(ell0)+lh(ell1)*qq,qq,lh(rho)]
    assert all(not sum((lh(c)*psi0[1]**m[0]*psi0[2]**m[1]for m,c in q.items()),H.zero)for q in polys)
    print('EXACT_H1_ALL15_POINT_MINORS_ZERO',time.monotonic()-start,flush=True)
    square=sample(H.square);roots=sp.sqrt_mod(square,p,all_roots=True);assert roots,'declared p1009 embedding for geometry'
    hm=int(roots[0]);sampleH=lambda c:(sample(c.a)+hm*sample(c.b))%p
    RH=[[lh(c)for c in row]for row in R]
    def nextpoint(v,number):
        M=[[sum((RH[k][4*i+j]*v[j]for j in range(4)),H.zero)for k in range(6)]for i in range(4)]
        EE,rank=nmod_mat([[sampleH(c)for c in row]for row in M],p).rref();assert rank==3
        cols=[next(j for j in range(6)if EE[k,j])for k in range(3)];out=[]
        for deleted in range(4):
            rows=[j for j in range(4)if j!=deleted];value=H.zero
            for pm in itertools.permutations(range(3)):
                coefficient=H((-1)**(deleted+sum(pm[i]>pm[j]for i in range(3)for j in range(i+1,3))))
                for i,j in enumerate(pm):coefficient*=M[rows[i]][cols[j]]
                value+=coefficient
            out.append(value)
        assert out[0].norm();out=[c/out[0]for c in out]
        assert all(not sum((out[i]*M[i][j]for i in range(4)),H.zero)for j in range(6))
        print('EXACT_H1_POINT_KERNEL',number,time.monotonic()-start,flush=True);return out
    psi1=nextpoint(psi0,0);psi2=nextpoint(psi1,1)
    assert psi2==[c.conjugate()for c in psi0]
    psi3=[c.conjugate()for c in psi1]
    assert nextpoint(psi2,2)==psi3 and nextpoint(psi3,3)==psi0
    points=[[lh(c)for c in v]for v in[up,um]]+[psi0,psi1,psi2,psi3]
    assert len({tuple(sampleH(c)for c in v)for v in points})==6
    print('EXACT_H1_FOUR_POINT_CYCLE_PASS',time.monotonic()-start,flush=True)
    return B,F,Q,H,T,ii,W,R,points,sampleH


if __name__=='__main__':
    run()
