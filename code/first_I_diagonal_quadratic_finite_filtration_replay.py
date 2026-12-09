"""Independent actual finite apolar algebra and all11 colons on the new branch."""
import json
from flint import fmpq,nmod_poly
from finite_quadratic_field_tower import PrimeField
from finite_small_polynomial_field import PolynomialField
from first_I_diagonal_quadratic_mixed_tensor import construct
from first_I_primitive_tower_rows import encode
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
from first_I_reflected_regular_points import ROOT


def replay(r):
    cy=r.get('original_cycle_and_pairing_witnesses',r);B,E,h,t,S,U,n,ii,v,C,W,R,P,source=construct();p=1009
    def base(c):
        def poly(q):return sum(int(fmpq(a).numerator)*pow(int(fmpq(a).denominator),-1,p)*pow(2,m[0],p)*pow(3,m[1],p)for m,a in q)%p
        d=poly(c['den']);assert d;return(poly(c['real'])+469*poly(c['imag']))*pow(d,-1,p)%p
    q=nmod_poly([base(encode(c))for c in E.q],p);factors=q.factor()[1];f,e=min(factors,key=lambda z:(z[0].degree(),tuple(map(int,z[0].coeffs()))));d=f.degree()
    if d==1:F=PrimeField(p);u=-int(f[0])*pow(int(f[1]),-1,p)%p
    else:F=PolynomialField(p,list(map(int,f.coeffs())));u=p
    s=0
    for j,c in enumerate(source['coefficient_algebra']['old_S_image']):s=F.add(s,F.mul(base(c),F.power(u,j)))
    basis=[1,u,F.mul(u,u),s]
    def quartic(values):
        out=0
        for c,b in zip(values,basis):out=F.add(out,F.mul(base(c),b))
        return out
    def quad(c):return F.add(quartic(c[0]),F.mul(244,quartic(c[1])))
    vec=lambda xs:[quad(c)for c in xs];up=[0,1,(-3+244)*pow(2,-1,p)%p,0];um=[0,1,(-3-244)*pow(2,-1,p)%p,0];nn=(2+1+pow(2,-1,p))%p;eu=[1,0,(2-nn)%p,(3+244)*pow(4,-1,p)%p];em=[1,0,(2-nn)%p,(3-244)*pow(4,-1,p)%p];a=vec(cy['original_four_plane_kernel_cycle']['a']);amin=[F.sub(quartic(c[0]),F.mul(244,quartic(c[1])))for c in cy['original_four_plane_kernel_cycle']['a']]
    A,D=[[[quad(c)for c in row]for row in cy[k]]for k in['Aplus','Aminus']]
    def dot(x,y):
        z=0
        for a,b in zip(x,y):z=F.add(z,F.mul(a,b))
        return z
    def step(M,c):return[F.neg(dot(M[1],c)),dot(M[0],c)]
    def combine(c,bb):return[dot(c,[bb[0][i],bb[1][i]])for i in range(4)]
    c0=[1,0];c1=step(A,c0);c2=step(D,c1);c3=step(A,c2);c4=step(D,c3);assert c4[0]and not c4[1];xx=[um,combine(c1,[up,eu]),combine(c2,[um,em]),combine(c3,[up,eu])];spaces={1:[up],2:[um],3:[up,eu],4:[up,a],5:[um,em],6:[um,amin],7:[up,eu,xx[0]],8:[um,em,xx[1]],9:[up,eu,xx[2]],10:[um,em,xx[3]],11:[[int(i==j)for j in range(4)]for i in range(4)]};steps={1:(0,up,1),2:(0,um,2),3:(1,eu,4),4:(1,a,5),5:(2,em,6),6:(2,amin,3),7:(3,xx[0],8),8:(5,xx[1],9),9:(3,xx[2],10),10:(5,xx[3],7),11:(7,em,11)};items=[]
    for j in range(1,12):
        rows,rank,cols=F.rref(spaces[j]);assert rank==len(spaces[j]);parent,g,target=steps[j];dims={1:[0,1,3,3,1],2:[0,2,5,4,1],3:[0,3,6,4,1],4:[0,4,6,4,1]}[rank];items.append({'ideal':j,'linear_subspace_basis':rows[:rank],'graded_ideal_dimensions':dims,'parent':parent,'new_generator':g,'colon':target})
    filtration={'ideals':items,'radical_ideal':11};WW=[[quartic([encode(c)for c in a.values])for a in row]for row in W];bb,NF,mu,checks=apolar(F,WW);colons=check_filtration(F,bb,NF,mu,filtration);assert len(colons)==11;return{'proper_point':{'p':p,'h':2,'n':'7/2','t':3,'i':469,'xi':244,'U':u,'S':s,'field_order':F.order,'field_tower':F.tower},'quartic_coefficients':list(map(int,q.coeffs())),'selected_irreducible_factor':list(map(int,f.coeffs())),'actual_original_tensor':WW,'filtration':filtration,'all11_full_colons':colons,'all_apolar_checks':checks,'all_multiplication_associativity_quadraticity_and_Frobenius_checked':True}


if __name__=='__main__':
    r=json.loads((ROOT/'work/first_I_diagonal_quadratic_intrinsic_pairing_witnesses_report.json').read_text());s=replay(r);(ROOT/'work/first_I_diagonal_quadratic_finite_filtration_replay_report.json').write_text(json.dumps(s,indent=2)+'\n');print('PASS independent new-branch all11 finite colons',s['proper_point'],flush=True)
