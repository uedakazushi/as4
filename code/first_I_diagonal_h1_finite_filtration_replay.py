"""Independent full finite apolar algebra and all eleven colon checks."""
from flint import fmpq
from finite_quadratic_field_tower import PrimeField
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
from first_I_diagonal_h1_tower_tensor import construct
from first_I_primitive_tower_rows import encode


def replay(r):
    p=1009;roots=[578,72,244];P=PrimeField(p)
    def ev(c,rr):
        if not rr:
            def poly(q):return sum(int(fmpq(v).numerator)*pow(int(fmpq(v).denominator),-1,p)*pow(2,m[0],p)*pow(3,m[1],p)for m,v in q)%p
            d=poly(c['den']);assert d;return(poly(c['real'])+469*poly(c['imag']))*pow(d,-1,p)%p
        return(ev(c[0],rr[:-1])+rr[-1]*ev(c[1],rr[:-1]))%p
    vec=lambda v:[ev(c,roots)for c in v]
    old=r['fresh_original_tensor_and_direct_plane_pairing_identities'];pr=old['direct_nil_plane_cycle']['records'];up=[0,1,(-3+244)*pow(2,-1,p)%p,0];um=[0,1,(-3-244)*pow(2,-1,p)%p,0];eu,au=vec(pr[0]['eta']),vec(pr[0]['second_plane_primitive']);em,am=vec(pr[1]['eta']),vec(pr[1]['second_plane_primitive']);A,D=[[[ev(c,roots)for c in row]for row in q['pairing']]for q in old['pairing_records']]
    def nextcoords(M,x):return[-sum(M[1][j]*x[j]for j in range(2))%p,sum(M[0][j]*x[j]for j in range(2))%p]
    def combine(x,basis):return[sum(x[j]*basis[j][a]for j in range(2))%p for a in range(4)]
    c0=[1,0];c1=nextcoords(A,c0);c2=nextcoords(D,c1);c3=nextcoords(A,c2);c4=nextcoords(D,c3);assert c4[0]and not c4[1];xx=[um,combine(c1,[up,eu]),combine(c2,[um,em]),combine(c3,[up,eu])]
    spaces={1:[up],2:[um],3:[up,eu],4:[up,au],5:[um,em],6:[um,am],7:[up,eu,xx[0]],8:[um,em,xx[1]],9:[up,eu,xx[2]],10:[um,em,xx[3]],11:[[int(i==j)for j in range(4)]for i in range(4)]};steps={1:(0,up,1),2:(0,um,2),3:(1,eu,4),4:(1,au,5),5:(2,em,6),6:(2,am,3),7:(3,xx[0],8),8:(5,xx[1],9),9:(3,xx[2],10),10:(5,xx[3],7),11:(7,em,11)};items=[]
    for j in range(1,12):
        rows,rank,cols=P.rref(spaces[j]);assert rank==len(spaces[j]);parent,g,target=steps[j];dims={1:[0,1,3,3,1],2:[0,2,5,4,1],3:[0,3,6,4,1],4:[0,4,6,4,1]}[rank];items.append({'ideal':j,'linear_subspace_basis':rows[:rank],'graded_ideal_dimensions':dims,'parent':parent,'new_generator':g,'colon':target})
    filtration={'ideals':items,'radical_ideal':11};B,F,E,n,t,ii,v,C,W,R=construct();WW=[[ev(encode(c),roots[:2])for c in row]for row in W];basis,NF,mu,checks=apolar(P,WW);colons=check_filtration(P,basis,NF,mu,filtration);assert len(colons)==11
    return{'proper_point':{'p':p,'n':2,'t':3,'i':469,'kappa':roots[0],'eta':roots[1],'xi':roots[2]},'fresh_original_tensor':WW,'filtration':filtration,'all_eleven_full_colons':colons,'all_apolar_checks':checks,'all_multiplication_associativity_quadraticity_and_Frobenius_checked':True}
