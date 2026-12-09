"""Uniform Hilbert4=37 for the actual normal-nil T2 coefficient family.

The constant3generator base has Hilbert1,3,6,10,17;exact sigma and delta
checks prove an actual graded Ore extension. No AS/domain assumption.
Native100/40000bits;NFdegree4;allQQmatrices2m;120s stages/600s/2GiB.
"""
import functools,itertools,json,resource,signal,time
from flint import fmpq,fmpq_poly,fmpq_mat,nmod_mat
from first_I_diagonal_general_T2_normal_Ore_family import construct
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));B,E,n,s,R3,sigma,inv,delta,R4,family=construct();signal.alarm(120);g=fmpq_poly([1,0,0,0,1]);th=fmpq_poly([0,1]);s0=th-th**3;i0=th**2;zero=fmpq_poly([]);one=fmpq_poly([1]);p=17;root=2;mul=lambda a,b:a*b%g
    def constant(c):
        assert all(q.total_degree()<=0 for q in[c.real,c.imag,c.den]);r=c.real.to_dict().get((0,),fmpq(0));j=c.imag.to_dict().get((0,),fmpq(0));d=c.den.to_dict().get((0,),fmpq(0));assert d;return(fmpq_poly([r])+j*i0)/d
    def to_nf(c):return(constant(c.a)+mul(s0,constant(c.b)))%g
    RB=[[to_nf(c)for c in row]for row in R3];sig=[[to_nf(c)for c in row]for row in sigma];iv=[[to_nf(c)for c in row]for row in inv];assert all(sig[i][j]==(i0 if i==j else zero)for i in range(3)for j in range(3));assert all(sum((mul(sig[i][k],iv[k][j])for k in range(3)),zero)%g==int(i==j)for i in range(3)for j in range(3));basis={0:[()],1:[(i,)for i in range(3)]};projectors={};finite={};proofs=[];degrees=[];powers=[th**j%g for j in range(7)]
    def mod(c):
        out=0
        for a in reversed(c.coeffs()):out=(out*root+int(a.numerator)%p*pow(int(a.denominator)%p,-1,p))%p
        return out
    def choose(M):
        R,r=M.rref();return[next(j for j in range(M.ncols())if R[i,j])for i in range(r)]
    @functools.cache
    def normal(d,word):
        if d==0:return[one]
        if d==1:return[one if j==word[0]else zero for j in range(3)]
        old=normal(d-1,word[:-1]);j=word[-1];return[sum((mul(a,projectors[d][3*h+j][k])for h,a in enumerate(old)if a),zero)%g for k in range(len(basis[d]))]
    @functools.cache
    def normal_p(d,word):
        if d==0:return[1]
        if d==1:return[int(j==word[0])for j in range(3)]
        old=normal_p(d-1,word[:-1]);j=word[-1];return[sum(a*finite[d][3*h+j][k]for h,a in enumerate(old))%p for k in range(len(basis[d]))]
    for d in range(2,5):
        signal.alarm(120);width=3*len(basis[d-1]);rows=[];rows_p=[]
        for prefix in basis[d-2]:
            for rel in RB:
                row=[zero]*width;rp=[0]*width
                for(a,b),c in zip(itertools.product(range(3),repeat=2),rel):
                    if not c:continue
                    nf=normal(d-1,prefix+(a,));np=normal_p(d-1,prefix+(a,));cp=mod(c)
                    for h,z in enumerate(nf):row[3*h+b]=(row[3*h+b]+mul(c,z))%g
                    for h,z in enumerate(np):rp[3*h+b]=(rp[3*h+b]+cp*z)%p
                rows.append(row);rows_p.append(rp)
        MP=nmod_mat(rows_p,p);piv=choose(MP);rank=len(piv);sr=choose(nmod_mat([[MP[i,j]for i in range(MP.nrows())]for j in piv],p));free=[j for j in range(width)if j not in piv];f=len(free);assert len(sr)==rank and(4*rank)**2<=2000000 and len(rows)*width<=2000000;AA=fmpq_mat(4*rank,4*rank);BB=fmpq_mat(4*rank,f)
        for a,i in enumerate(sr):
            for b,j in enumerate(piv):
                col=[rows[i][j][k]for k in range(4)]
                for z in range(4):
                    for k,c in enumerate(col):AA[4*a+k,4*b+z]=c
                    col=[-col[3],col[0],col[1],col[2]]
            for b,j in enumerate(free):
                for k in range(4):BB[4*a+k,b]=-rows[i][j][k]
        Y=AA.solve(BB,algorithm='dixon');assert AA*Y==BB;at={j:k for k,j in enumerate(free)};pv={j:k for k,j in enumerate(piv)};NF=[[one if k==at[j]else zero for k in range(f)]if j in at else[fmpq_poly([Y[4*pv[j]+k,b]for k in range(4)])for b in range(f)]for j in range(width)];AC=[fmpq_mat([[q[e]for q in row]for row in rows])for e in range(4)];NC=[fmpq_mat([[q[e]for q in row]for row in NF])for e in range(4)];products=[fmpq_mat(len(rows),f)for j in range(4)]
        for a,b in itertools.product(range(4),repeat=2):
            AB=AC[a]*NC[b]
            for k in range(4):
                c=powers[a+b][k]
                if c:products[k]+=c*AB
        assert all(M==fmpq_mat(len(rows),f)for M in products);RF,r=MP.rref();assert r==rank;NP=[[int(k==at[j])for k in range(f)]if j in at else[-int(RF[pv[j],k])%p for k in free]for j in range(width)];assert MP*nmod_mat(NP,p)==nmod_mat(len(rows),f,p);projectors[d]=NF;finite[d]=NP;labels=[w+(j,)for w in basis[d-1]for j in range(3)];basis[d]=[labels[j]for j in free];bits=max((max(abs(int(a.numerator)).bit_length(),int(a.denominator).bit_length())for row in NF for q in row for a in q.coeffs()),default=0);assert bits<=40000;proofs.append({'degree':d,'source_rows':len(rows),'width':width,'rank':rank,'free_columns':free,'selected_source_rows':sr,'selected_pivot_columns':piv,'norm_operator_dimension':4*rank,'NF':[[list(map(str,q.coeffs()))for q in row]for row in NF],'all_original_source_times_projection_zero_in_all4_QQ_components':True,'max_coefficient_bits':bits});degrees.append(f);print('CONSTANT_ORE_BASE_EXACT_HILBERT',d,f,'seconds',time.monotonic()-start,flush=True)
    assert degrees==[6,10,17]
    # sigma and its inverse preserve the three original base relations.
    for matrix in[sig,iv]:
        for rel in RB:
            tensor=[zero]*9
            for a,b in itertools.product(range(3),repeat=2):
                for u,v in itertools.product(range(3),repeat=2):tensor[3*u+v]=(tensor[3*u+v]+mul(rel[3*a+b],mul(matrix[u][a],matrix[v][b])))%g
            assert all(not sum((mul(c,projectors[2][j][k])for j,c in enumerate(tensor)),zero)%g for k in range(6))
    # Embed the constant exact cubic quotient back into QQ(i)(n)[sqrt2].
    Z=(E(B.one)+E(B('I')))*s/2;Zpowers=[Z**j for j in range(4)]
    def back(q):return sum((E(B(str(c)))*Zpowers[j]for j,c in enumerate(q.coeffs())),E.zero)
    N3=[[back(c)for c in normal(3,w)]for w in itertools.product(range(3),repeat=3)];deriv=[]
    for rel in R3:
        tensor=[E.zero]*27
        for a,b in itertools.product(range(3),repeat=2):
            c=rel[3*a+b]
            for u,v,w in itertools.product(range(3),repeat=3):tensor[9*u+3*v+w]+=c*sigma[u][a]*delta[b][3*v+w]
            for u,v in itertools.product(range(3),repeat=2):tensor[9*u+3*v+b]+=c*delta[a][3*u+v]
        assert all(not sum((c*N3[j][k]for j,c in enumerate(tensor)),E.zero)for k in range(10));deriv.append([encode(c)for c in tensor])
    # Check the ACTUAL six relations in the degree-two normal space of the
    # constructed Ore extension. This equality extends to every closed n
    # where the endpoint formulas and actual source rank6 are defined.
    NB2=[[back(c)for c in row]for row in projectors[2]];NOre=[]
    for a,b in itertools.product(range(4),repeat=2):
        row=[E.zero]*10
        if a<3 and b<3:row[:6]=NB2[3*a+b]
        elif a<3:row[6+a]=E.one
        elif b<3:
            row[:6]=[sum((delta[b][j]*NB2[j][k]for j in range(9)),E.zero)for k in range(6)]
            for j in range(3):row[6+j]=sigma[j][b]
        else:row[9]=E.one
        NOre.append(row)
    z,o=E.zero,E.one;H=[[o,z,z,z],[z,z,o,z],[z,o,z,z],[z,s-2,z,o]]
    for rel in R4:
        transformed=[sum((H[a][i]*H[b][j]*rel[4*i+j]for i,j in itertools.product(range(4),repeat=2)if H[a][i]and H[b][j]),z)for a,b in itertools.product(range(4),repeat=2)]
        assert all(not sum((a*NOre[j][k]for j,a in enumerate(transformed)),z)for k in range(10))
    assert time.monotonic()-start<600;signal.alarm(0);enc=lambda q:list(map(str,q.coeffs()));report={'status':'EXACT_GENERAL_N_T2_NORMAL_CANDIDATE_IS_ORE_EXTENSION_OF_CONSTANT_NONAS_BASE_AND_HAS_HILBERT4_37_ON_DECLARED_POLE_OPEN','fresh_actual_Ore_family':family,'constant_base_minpoly':enc(g),'constant_base_relations':[[enc(c)for c in row]for row in RB],'constant_base_Hilbert_dimensions':[1,3]+degrees,'constant_base_positive_border_proofs':proofs,'sigma_and_inverse_preserve_original_base_relations_exact':True,'delta_original_relation_cubic_images':deriv,'delta_sigma_derivation_check_all30_native_components_exact_zero':True,'actual_six_relations_times_Ore_quadratic_projection_all60_components_exact_zero':True,'Ore_quadratic_projection':[[encode(c)for c in row]for row in NOre],'Ore_Hilbert_dimensions_through4':[1,4,10,20,37],'closed_extension_requirement':'Actual source rank6 from Punit and target Ore rank6 from its monic cross3+constant independent base3. The exact all60 source projection identities and both ranks imply equality at every closed n where endpoint formulas and actual sourceP are units.No intermediate row pivot condition is required.All actual endpoint poles and P norm zeros must be audited before allclosed adoption.','native_max_degree':B.max_degrees,'native_products':B.multiplications,'seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_general_T2_Ore_Hilbert_exclusion.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'seconds',time.monotonic()-start,'native',B.max_degrees,'products',B.multiplications,flush=True);return report


if __name__=='__main__':run()
