from pathlib import Path
import json,gzip,sys,itertools,time
sys.path.insert(0,'code')
from first_I_triple_cubic_finite_open_exclusion import build_triple_tau_original_model
from exact_number_field_polynomial import NumberFieldPolynomial
from flint import fmpq,fmpq_poly,fmpq_mat
st=time.monotonic();m=build_triple_tau_original_model('.');mod=fmpq_poly([1,0,0,0,1]);nf=NumberFieldPolynomial(mod);z=fmpq_poly([]);o=fmpq_poly([1]);xi=fmpq_poly([0,1]);ii=xi**2;tt=(xi-xi**3)%mod;assert tt*tt%mod==o*2 and ii*ii%mod==-o
lit=json.load(gzip.open('work/5655_residual_point_witnesses/plus2.json.gz','rt'));LL=[[fmpq(c)for c in row]for row in lit['linear_forms']];weights=m['weights'];rows=[]
def rref(a,n):
    a=[row[:]for row in a];rank=0;piv=[]
    for j in range(n):
        hit=next((i for i in range(rank,len(a))if a[i][j]),None)
        if hit is None:continue
        a[rank],a[hit]=a[hit],a[rank];iv=nf.iv(a[rank][j]);a[rank]=[(c*iv)%mod for c in a[rank]]
        for i in range(len(a)):
            if i!=rank and a[i][j]:
                c=a[i][j];a[i]=[(x-c*y)%mod for x,y in zip(a[i],a[rank])]
        piv.append(j);rank+=1
        if rank==len(a):break
    return a[:rank],piv
for sign in [1,-1]:
    begin=time.monotonic();rho=o+sign*ii;Z=[z]*12;Z[10]=rho;Z[11]=o;Z[7]=rho/2;Z[8]=(rho+o)/6;Z[9]=(rho+2*o)/6
    for i in range(4):Z[i]=-sum((Z[j]*LL[i][j]for j in range(4,12)),z)%mod
    V=[v*tt**b%mod for v,b in zip(Z,weights)]
    def ev(q):
        out=z
        for ex,c in q.to_dict().items():
            term=fmpq_poly([c])*tt**int(ex[12])%mod
            for i,e in enumerate(ex[:12]):
                if e:term=term*V[i]**int(e)%mod
            out=(out+term)%mod
        return out
    CC=[[ev(q)for q in row]for row in m['C']];P=ev(m['P']);assert P
    assert all(not ev(q)for q in m['Q']) and all(not ev(q)for q in m['sources'][1170:])
    frame=[[z]*12 for _ in range(16)]
    for j,entries in enumerate([[(1,o/2),(4,o/2)],[(3,o/2),(12,o/2)],[(7,o/2),(13,o/2),(0,-o)],[(11,o/2),(14,o/2)],[(15,o),(2,-o/2),(8,-o/2)],[(5,o),(10,o),(0,3*o),(2,3*o/2),(8,3*o/2),(6,tt/2),(9,tt/2)]]):
        for at,c in entries:frame[at][j]=c
    for j,(a,b)in enumerate(itertools.combinations(range(4),2)):frame[4*a+b][j+6]=ii;frame[4*b+a][j+6]=-ii
    rels=[[sum((frame[w][j]*CC[j][col]for j in range(12)),z)%mod for w in range(16)]for col in range(6)];rels,pivs=rref(rels,16);assert len(pivs)==6
    report={'sign':sign,'rho_coefficients':list(map(str,rho.coeffs())),'V_coefficients':[list(map(str,v.coeffs()))for v in V],'P_coefficients':list(map(str,P.coeffs())),'relations':[[list(map(str,c.coeffs()))for c in row]for row in rels],'dimensions':{}}
    for degree in [3,4,5]:
        dim=4**degree;nrows=6*(degree-1)*4**(degree-2);A=fmpq_mat(4*nrows,4*dim);k=0
        for rel in rels:
            for shift in range(degree-1):
                for before in itertools.product(range(4),repeat=shift):
                    for after in itertools.product(range(4),repeat=degree-2-shift):
                        vec={}
                        for ab,c in enumerate(rel):
                            if not c:continue
                            word=before+divmod(ab,4)+after;ix=0
                            for a in word:ix=4*ix+a
                            vec[ix]=c
                        for e in range(4):
                            for ix,c in vec.items():
                                q=c*xi**e%mod
                                for j,co in enumerate(q.coeffs()):A[4*k+e,4*ix+j]=co
                        k+=1
        assert k==nrows;rank=A.rank();assert rank%4==0;hh=dim-rank//4;report['dimensions'][str(degree)]=hh;print('EXACT_TAU2_CANDIDATE_HILBERT',sign,degree,hh,'QQrank',rank,'seconds',time.monotonic()-begin,flush=True)
        if hh!=[0,0,0,20,35,56][degree]:break
    report['seconds']=time.monotonic()-begin;rows.append(report)
Path('work/5659_triple_tau2_candidate_growth.json').write_text(json.dumps({'status':'EXACT_TAU2_CANDIDATE_GROWTH_COMPUTATION','field_modulus':list(map(str,mod.coeffs())),'candidates':rows,'seconds':time.monotonic()-st},indent=2)+'\n')
