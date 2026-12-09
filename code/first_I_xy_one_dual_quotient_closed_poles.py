#!/usr/bin/env python3
"""Exact one-parameter poles of the specialized Pzero dual quotient.

600s/2GiB;UFcomplexity16384,cleareddegree24000/coefficient40000bits.
The 24x24 block determinant is Norm6(Pf4)^2;the image determinant is
an actual12x12 polynomial Bareiss elimination after row clearing.
"""
import itertools,json,math,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly,fmpz_poly,fmpz_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_univariate_fraction import UF,UZERO,UONE


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));inp=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_three_linear_generic_exhaustion.json');literal=archive(inp['literal_data']);pc=fmpq_mpoly_ctx.get(('x','y','t'));x,y,t=pc.gens();one,zero=pc.constant(1),pc.constant(0);D=archive(inp['family_input']);counts={'quotient_products':0,'Bareiss_exact_divisions':0}
    def polynomial(q):
        q=q.compose(one,one,t);raw=q.to_dict();den=math.lcm(*(int(c.denominator)for c in raw.values()))if raw else 1;n=fmpz_poly([0]*(max((int(m[2])for m in raw),default=-1)+1))
        for m,c in raw.items():n[int(m[2])]=int(c*den)
        return n,den
    def rational(pair):
        a,b=[polynomial(fmpq_mpoly(s,pc))for s in pair];return UF(a[0]*b[1],b[0]*a[1])
    Fc=list(map(rational,literal['sextic_coefficients']));Ac=list(map(rational,literal['coordinate_coefficients']));Vc=list(map(rational,literal['tangent_coefficients']));assert len(Fc)==6 and len(Ac)==len(Vc)==48
    def bound(p):
        assert p.degree()<=24000 and all(abs(int(c)).bit_length()<=40000 for c in p.coeffs());return p
    def check(v):
        assert v.complexity()<=16384;bound(v.num);bound(v.den);return v
    powers=[[UONE if i==j else UZERO for i in range(6)]for j in range(6)]
    for degree in range(6,11):powers.append([check(-sum((Fc[j]*powers[degree-6+j][i]for j in range(6)),UZERO))for i in range(6)])
    def plus(a,b):return [check(x+y)for x,y in zip(a,b)]
    def scale(a,b):return [check(x*b)for x in a]
    def multiply(a,b):
        counts['quotient_products']+=1;assert counts['quotient_products']<=1000000;out=[UZERO]*6
        for i,c in enumerate(a):
            if not c:continue
            for j,d in enumerate(b):
                if d:out=plus(out,scale(powers[i+j],c*d))
        return out
    const=lambda c:[c]+[UZERO]*5;A=[Ac[6*j:6*j+6]for j in range(8)]+[const(UONE)];V=[Vc[6*j:6*j+6]for j in range(8)]+[const(UZERO)]
    # Fresh original nine-coordinate split and reduced rank4 block.
    par=lambda s:fmpq_mpoly(s,pc).compose(one,one,t);L=[[par(c)for c in row]for row in D['linear_rows']];G=[[zero]*3 for _ in range(12)];G[0][0]=-one/2;G[2][0]=one/2;G[7][0]=one/4;G[2][1]=3*one/2;G[10][2]=one;free=[0,1,3,4,5,6,8,9,11];GL=[[sum((a*L[k][j]for k,a in enumerate(row)),zero)for j in range(12)]for row in G];B=[[(one if i==j else zero)-GL[i][j]for j in free]for i in range(12)];CC={}
    for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
        if i not in[0,1,2,6]or j not in[0,1,2,6]:continue
        co=[sum((par(row[k])*B[k][j]for k in range(12)),zero)for j in range(9)];coeff=[]
        for c in co:
            z,den=polynomial(c);coeff.append(UF(z,fmpz_poly([den])))
        value=[UZERO]*6
        for c,a in zip(coeff,A):value=plus(value,scale(a,c))
        CC[i,j]=value
    pf=plus(plus(multiply(CC[0,1],CC[2,6]),scale(multiply(CC[0,2],CC[1,6]),UF(-1))),multiply(CC[0,6],CC[1,2]));norm_matrix=list(map(list,zip(*[multiply(pf,powers[j])for j in range(6)])))
    def determinant(M,label):
        n=len(M);raw=[];rowdens=[]
        for row in M:
            den=fmpz_poly([1])
            for c in row:den=bound(den//den.gcd(c.den)*c.den)
            raw.append([bound(c.num*(den//c.den))for c in row]);rowdens.append(den)
        a=[r[:]for r in raw];previous=fmpz_poly([1]);sign=1
        for k in range(n-1):
            if not a[k][k]:
                at=next(i for i in range(k+1,n)if a[i][k]);a[k],a[at]=a[at],a[k];sign=-sign
            pivot=a[k][k]
            for i in range(k+1,n):
                for j in range(k+1,n):
                    value=pivot*a[i][j]-a[i][k]*a[k][j];q=bound(value//previous);assert q*previous==value;counts['Bareiss_exact_divisions']+=1;a[i][j]=q
                a[i][k]=fmpz_poly([])
            previous=pivot
        det=bound(sign*a[-1][-1]);assert det;sanity=[]
        for at in[1,3,5]:
            actual=fmpz_mat([[int(c(at))for c in row]for row in raw]).det();assert actual==det(at);sanity.append({'rho':at,'integer_det':str(actual)})
        den=fmpz_poly([1])
        for c in rowdens:den=bound(den*c)
        result=check(UF(det,den));print('EXACT_DUAL_QUOTIENT_DETERMINANT',label,'numerator_degree',result.num.degree(),'denominator_degree',result.den.degree(),'seconds',time.monotonic()-start,flush=True);return result,{'order':n,'row_clearing_denominators':[list(map(int,c.coeffs()))for c in rowdens],'integer_Bareiss_determinant':list(map(int,det.coeffs())),'three_independent_integer_determinants':sanity}
    norm,replayN=determinant(norm_matrix,'Norm6_Pf4');ib=archive('certificates/first_I_simple_xy_one_generic_exhaustion.json.gz')['fresh_full_original_necessary_source_and_restricted_dual_quotient']['Pzero_quotient_image_basis_exponents'];columns=[]
    for exponents in ib:
        aa,bb=const(UONE),const(UZERO)
        for i,n in enumerate(exponents):
            for j in range(n):aa,bb=multiply(aa,A[i]),plus(multiply(aa,V[i]),multiply(bb,A[i]))
        columns.append(aa+bb)
    image,replayI=determinant(list(map(list,zip(*columns))),'Image12');p=1009;ev=lambda c:int(c.num(3))%p*pow(int(c.den(3))%p,-1,p)%p;assert ev(norm)**2%p==398 and ev(image)==457
    poles=[c.den for c in Fc+Ac+Vc]+[norm.num,norm.den,image.num,image.den];tau=fmpz_poly([0,1]);DD=fmpz_poly([1]);mapped=[]
    def primitive(q):
        content=math.gcd(*(abs(int(c))for c in q.coeffs()));out=q//fmpz_poly([content]);return -out if out.leading_coefficient()<0 else out
    for q in poles:
        qq=q*fmpz_poly([(-1 if j%2 else 1)*c for j,c in enumerate(q.coeffs())]);assert all(not qq[j]for j in range(1,len(qq),2));z=fmpz_poly([qq[2*j]for j in range((len(qq)+1)//2)]);assert z;z=z//z.gcd(z.derivative())if z.degree()>0 else fmpz_poly([1]);z=primitive(z);mapped.append(list(map(int,z.coeffs())));DD=primitive(bound((DD*z)//DD.gcd(z)))
    factors=DD.factor();signal.alarm(0);report={'status':'EXACT_SPECIALIZED_DUAL_QUOTIENT_POLES_AND_UNIT_DETERMINANTS','Norm6_original_Pf4':[list(map(int,norm.num.coeffs())),list(map(int,norm.den.coeffs()))],'Norm6_replay':replayN,'image12_determinant':[list(map(int,image.num.coeffs())),list(map(int,image.den.coeffs()))],'image12_replay':replayI,'all_rho_to_tau_pole_norms':mapped,'squarefree_tau_polynomial':list(map(int,DD.coeffs())),'squarefree_tau_factors':[[list(map(int,f.coeffs())),e]for f,e in factors[1]],'counts':counts,'limits':['This controls the specialized dualquotient coordinates/norm/surjection only.','The original necessarysource rank and v11boundary must also be controlled for allclosed exhaustion.']};print(report['status'],'tau_degree',DD.degree(),'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    r=compute();p=ROOT/'work/first_I_xy_one_dual_quotient_closed_poles.json';assert not p.exists();p.write_text(json.dumps(r,indent=2)+'\n')
