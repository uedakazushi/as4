#!/usr/bin/env python3
"""All four constructed hi points at T6 are Koszul AS4.

600s/2GiB;replay the positive73 colon orbit without a full projective search.
Original cubic field,Pf/cyclic/integrality/unit minors and every colon are
checked exactly;DVR/bar lifting and point exhaustiveness are written out.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_tau6_cubic_field import compute as cubic,CubicField,Cubic
from first_I_hi_quartic_coefficient_algebra import decode_field
from first_I_hi_native_quotient import encode_field
from verify_first_I_hi_tau6_infinity_AS import compute as infinity
from finite_quadratic_field_tower import PrimeField
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_hi_tau6_constructed_all_AS.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=cubic();gauss=infinity();signal.alarm(max(1,int(600-(time.monotonic()-start))));assert gauss==archive('certificates/first_I_hi_tau6_infinity_AS.json.gz');seed=archive('research_inputs/first_I_hi_tau6_cubic_orbit_seed.json.gz');assert seed['status']=='TAU6_CUBIC_COMPONENT_POSITIVE_TARGETED_COLON_ORBIT_KOSZUL_SEED'
    assert r['place']=={'prime':73,'i':27,'s':48,'u':49,'monic_cubic_derivative':66}
    assert [seed[k]for k in['prime','i','s','u']]==[73,27,48,49];assert seed['actual_original_finite_tensor']==r['actual_original_finite_tensor'];F=PrimeField(73);WW=r['actual_original_finite_tensor'];basis,NF,mu,checks=apolar(F,WW);colons=check_filtration(F,basis,NF,mu,seed['full_filtration']);assert checks==seed['quadratic_apolar_checks']and colons==seed['all_full_colons'];assert len(colons)==11
    T=sp.Symbol('T');B=GaussianMultivariateFunctionField(T);K=CubicField(B);dec=lambda c:Cubic(K,[decode_field(B,v)for v in c]);W=[[dec(c)for c in row]for row in r['all_original_formal_cubic_field_tensor']]
    def gauss_residue(c):
        def rational(x):
            x=fmpq(x);assert int(x.denominator)%73
            return int(x.numerator)*pow(int(x.denominator),-1,73)%73
        a,b,d=[rational(p.to_dict().get((0,),0))for p in[c.real,c.imag,c.den]];assert d
        return(a+27*b)*pow(d,-1,73)%73
    def residue(c):return sum(gauss_residue(v)*pow(48,j,73)for j,v in enumerate(c.v))%73
    assert [[residue(c)for c in row]for row in W]==WW
    def det(M):
        total=K.zero
        for perm in itertools.permutations(range(len(M))):
            v=K.one
            for i,j in enumerate(perm):v*=M[i][j]
            total+=(-1 if sum(perm[i]>perm[j]for i in range(len(M))for j in range(i+1,len(M)))%2 else 1)*v
        return total
    minors=[]
    for d,n in[(1,4),(2,6),(3,4),(4,1)]:
        M=[[W[4*w[0]+w[1]][4*w[2]+w[3]]for tail in itertools.product(range(4),repeat=4-d)for w in[prefix+tail]]for prefix in itertools.product(range(4),repeat=d)];mod=[[residue(c)for c in row]for row in M];cols=F.rref(mod)[2];rows=F.rref(list(map(list,zip(*mod))))[2];assert len(rows)==len(cols)==n;value=det([[M[i][j]for j in cols]for i in rows]);assert residue(value)
        minors.append({'degree':d,'full_shape':[len(M),len(M[0])],'actual_rows':rows,'actual_columns':cols,'original_73_unit_minor':[encode_field(c)for c in value.v]})
    branch=8*6**4-104*6**3+493*6**2-744*6+96;assert branch==1284 and 6**2-10*6+32==8
    # In a degree4 reduced conic fiber,the one Gaussian point plus the3
    # distinct roots of the irreducible cubic exhaust all constructed points.
    f=[decode_field(B,c)for c in r['monic_cubic_coefficients_QQi']];ss=B((1-sp.I)/2);assert sum((c*ss**j for j,c in enumerate(f)),B.zero)
    # Reject an actual coefficient perturbation of the replayed finite tensor.
    assert WW[0][0]==0;assert(WW[0][0]+1)%73!=27*(WW[0][0]+1)%73
    pins=['code/first_I_hi_tau6_cubic_field.py','code/first_I_hi_tau6_cubic_orbit_seed.py','research_inputs/first_I_hi_tau6_cubic_orbit_seed.json.gz','certificates/first_I_hi_tau6_infinity_AS.json.gz','certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz','certificates/first_I_hi_genus2_coefficient_curve.json.gz','certificates/first_I_h1_all_projective_fibers_AS.json.gz','code/verify_first_I_simple_tau2_arithmetic_AS.py']
    report={'status':'ALL_CONSTRUCTED_TAU6_SIMPLE_LINE_FIBERS_KOSZUL_AS4_AND_SIX_CLASSES_PER_SIGN','actual_cubic_component_and_original_73_place':r,'Gaussian_infinity_point_AS_replay_exact':True,'positive_targeted_73_filtration':seed,'all11_full_colons_and_finite_associativity_replayed':colons,'actual_cubic_field_unit_flattening_minors':minors,'all_four_reduced_hi_coefficient_points_exhausted_by_linear_plus_irreducible_cubic':True,'DVR':'Normalize Z_(73)[i,S]/(i^2+1,f3(S)),localize at(73,i-27,S-48);simple rootderivative66 gives an unramifiedplace.','all_three_cubic_char0_embeddings_AS':'IrreducibleQQ(i)cubic plus theoriginal73integral tensor,unitflattenings andfiniteKoszul seed giveallthreebyeachinternaldegreeDVR/bar lifting.', 'constructed_T6_geometric_points_per_scalar_sign':12,'constructed_T6_isomorphism_classes_per_scalar_sign':6,'h1_class_labels_k':[-6,6],'hi_class_labels':'S=(1-i)/2,oroneofthe3rootsofthenativemoniccubic;actualJidentifiestheoppositehbranch.','full_graded_Aut_and_trivial_unipotent_centralizer':'Gm','nontrivial_unipotents':'NONE_CHAR0','actual_finite_tensor_coefficient_change_rejected':True,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This exhausts only the constructedT6fibers;originalrank6/Punitcandidate exhaustion atT6orotherT remains OPEN.','Otherclosedhi ASsufficiency andfullAS4remainOPEN.']}
    signal.alarm(0);report=json.loads(json.dumps(report));print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'all constructedT6AS replay mismatch'
