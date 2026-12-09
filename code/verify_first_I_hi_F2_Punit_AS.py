#!/usr/bin/env python3
"""All three Punit points over each of the two remaining F2 values are AS.

600s/2GiB;replays the frozen original cycle driver,then computes exact
rank3 component unit norms over QQ(i,sqrt(-7)).A proper finite Punit
place independently checks all eleven full graded colons.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_uniform_Koszul_norms import run as original_cycles
from first_I_hi_F2_partial_norms import compute as partial_norms
from first_I_hi_quartic_actual_tensor import construct
from first_I_hi_quartic_coefficient_algebra import decode_field
from finite_quadratic_field_tower import PrimeField
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_hi_F2_Punit_AS.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=json.loads(json.dumps(original_cycles()));assert r==archive('certificates/first_I_hi_uniform_Koszul_open.json.gz')['all_original_cycles_norms_and_poles'];signal.alarm(max(1,int(600-(time.monotonic()-start))));part=partial_norms();signal.alarm(max(1,int(600-(time.monotonic()-start))));assert len(part['all15_actual_partial_unit_norms'])==15
    B,F,T,ii,W,R=construct();signal.alarm(max(1,int(600-(time.monotonic()-start))));closed=archive('certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz')['fresh_original_projective_resultant_and_native_Macaulay_matrices']['closed_discovery'];Ppoly={tuple(m):decode_field(B,c)for m,c in closed['actual_homogeneous_main_P']};Pactual=F.from_polynomial(Ppoly);point=None;attempts=0;unit_coordinates=[[[decode_field(B,c)for c in values]for values in rec['actual_field_unit']]for rec in r['all15_actual_unit_norms']]
    def rat(c):
        c=fmpq(c);assert int(c.denominator)%p;return int(c.numerator)*pow(int(c.denominator),-1,p)%p
    def evB(c):
        def ev(poly):return sum(rat(a)*pow(t,int(m[0]),p)for m,a in poly.to_dict().items())%p
        den=ev(c.den);assert den;return(ev(c.real)+im*ev(c.imag))*pow(den,-1,p)%p
    def evF(c,s,u):return sum(evB(a)*pow(s,m[0],p)*pow(u,m[1],p)for a,m in zip(c.values,F.standard))%p
    for p in[13,17,29,37,41,53,61,73,89,97,101,109,113,137,149,157]:
        im=int(sp.sqrt_mod(-1,p,all_roots=True)[0])
        for g in sp.sqrt_mod(-7,p,all_roots=True):
            t=(5+int(g))%p
            if t in[0,2,4]:continue
            ell=im*(int(g)-3)%p;assert ell*ell%p==t*(t-4)%p
            try:gb=[[(m,evB(c))for m,c in row.items()]for row in F.api.basis]
            except AssertionError:continue
            attempts+=1;assert attempts<=128
            for u in range(p):
                for s in range(p):
                    if any(sum(c*pow(s,m[0],p)*pow(u,m[1],p)for m,c in row)%p for row in gb):continue
                    try:
                        pv=evF(Pactual,s,u)
                        values=[sum((evB(a)+ell*evB(b))*pow(s,m[0],p)*pow(u,m[1],p)for a,b,m in zip(coords[0],coords[1],F.standard))%p for coords in unit_coordinates]
                    except AssertionError:continue
                    if pv and all(values):point={'p':p,'T':t,'i':im,'g':int(g),'s':s,'u':u,'l':ell,'actual_main_P':pv};break
                if point:break
            if point:break
        if point:break
    assert point and(t*t-10*t+32)%p==0
    def encodedB(c):return evB(decode_field(B,c))
    def encodedF(cs):return sum(encodedB(c)*pow(point['s'],m[0],p)*pow(point['u'],m[1],p)for c,m in zip(cs,F.standard))%p
    def encodedQ(c):return(encodedF(c[0])+ell*encodedF(c[1]))%p
    vector=lambda v:list(map(encodedQ,v))
    assert all(encodedQ(rec['actual_field_unit'])for rec in r['all15_actual_unit_norms'])
    cy=r['exact_original_E2_cycles'];pr=cy['plane_cycle']['records'];up=[0,1,(-t+ell)*pow(2,-1,p)%p,0];um=[0,1,(-t-ell)*pow(2,-1,p)%p,0];eu,au=vector(pr[0]['canonical_plane_generator']),vector(pr[0]['second_plane_generator']);em,am=vector(pr[1]['canonical_plane_generator']),vector(pr[1]['second_plane_generator']);xx=[vector(q['new_generator'])for q in cy['hyperplane_records']];WW=[[evF(c,point['s'],point['u'])for c in row]for row in W];PF=PrimeField(p)
    spaces={1:[up],2:[um],3:[up,eu],4:[up,au],5:[um,em],6:[um,am],7:[up,eu,xx[0]],8:[um,em,xx[1]],9:[up,eu,xx[2]],10:[um,em,xx[3]],11:[[int(i==j)for j in range(4)]for i in range(4)]};steps={1:(0,up,1),2:(0,um,2),3:(1,eu,4),4:(1,au,5),5:(2,em,6),6:(2,am,3),7:(3,xx[0],8),8:(5,xx[1],9),9:(3,xx[2],10),10:(5,xx[3],7),11:(7,[0,0,0,1],11)};items=[]
    for j in range(1,12):
        rows,rank,cols=PF.rref(spaces[j]);assert rank==len(spaces[j]);parent,g,target=steps[j];dims={1:[0,1,3,3,1],2:[0,2,5,4,1],3:[0,3,6,4,1],4:[0,4,6,4,1]}[rank];items.append({'ideal':j,'linear_subspace_basis':rows[:rank],'graded_ideal_dimensions':dims,'parent':parent,'new_generator':g,'colon':target})
    filtration={'ideals':items,'radical_ideal':11};basis,NF,mu,checks=apolar(PF,WW);colons=check_filtration(PF,basis,NF,mu,filtration);assert len(colons)==11
    pins=['code/first_I_hi_F2_partial_norms.py','code/first_I_hi_uniform_Koszul_norms.py','code/first_I_hi_quartic_actual_tensor.py','certificates/first_I_hi_uniform_Koszul_open.json.gz','certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz','certificates/first_I_hi_Pzero_NONAS.json.gz','certificates/first_I_hi_S_chart_Koszul_open.json.gz']
    report={'status':'ALL_F2_PUNIT_CONSTRUCTED_HI_POINTS_KOSZUL_AS4_THREE_PER_FIBER','fresh_original_all15_units_and_all_cycle_identities_replayed':True,'exact_Pzero_idempotent_and_Punit_partial_norms':part,'both_F2_embeddings_and_all_three_geometric_Punit_points_covered':'Nonzero norms on the rank3finitealgebra imply units at all its geometric points;g^2=-7 field embeddings givebothTvalues.ActualJgivesh=-i.','independent_proper_F2_Punit_finite_filtration':{'place':point,'place_attempts':attempts,'all15_actual_units_nonzero':True,'original_tensor':WW,'filtration':filtration,'all11_full_colons':colons,'quadratic_apolar_checks':checks},'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['The alreadyprovedPzero point over eachF2value isNONAS,and hasnot been assertedAS.','Fullclosedclassification hereconcerns theconstructedhi family;originalcandidateexhaustion andfullAS4remainOPEN.']};signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'F2 Punit allclosed AS replay mismatch'
