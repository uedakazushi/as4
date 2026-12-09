#!/usr/bin/env python3
"""Two perfect pairings and a projective chart cover enlarge the hi AS open.

600s/2GiB;all old coefficient,norm,interpolation and minor budgets retained.
The all-degree argument uses the proved scalar-Frobenius lemma.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpq_poly
from first_I_reflected_regular_points import ROOT,archive
from first_I_hi_S_chart_rank_atlas import compute as atlas
from first_I_hi_S_chart_fixed_data import load
from first_I_hi_quartic_coefficient_algebra import decode_field,Element
from first_I_hi_native_quotient import encode_field
from exact_gaussian_multivariate_function import NativeQuadraticFraction
from finite_quadratic_field_tower import PrimeField
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from verify_first_I_simple_tau2_arithmetic_AS import check_filtration
from fixed_certificate_archive import write_new_archive

CERT='certificates/first_I_hi_S_chart_Koszul_open.json.gz'


def compute():
    start=time.monotonic();signal.alarm(600);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=atlas();signal.alarm(max(1,int(600-(time.monotonic()-start))))
    poly=lambda c:fmpq_poly([fmpq(x)for x in c]);rad=lambda p:p//p.gcd(p.derivative())if p.degree()>0 else fmpq_poly([1]);D=poly(r['squarefree_QQ_exclusion_polynomial']);rawD=poly(r['raw_new_localization_polynomial']);D0=poly(r['fixed_regularity_and_hyperplane_polynomial']);old=archive('certificates/first_I_hi_pairing_chart_Koszul_open.json.gz')['fresh_two_pairing_and_projective_rank_atlas'];oldD=poly(old['squarefree_QQ_exclusion_polynomial']);assert oldD.degree()==15 and D.degree()==5 and D0==rawD and rawD.degree()==21 and not oldD%D
    weights=[poly(c)for c in r['positive_old_new_open_Bezout_weights']];assert weights[0]*oldD+weights[1]*rawD==D
    for den in r['regular_scalar_denominators_without_quotient_basis']:assert not rawD%rad(poly(den))
    for rec in r['all_eight_original_rank_atlases']:
        G=poly(rec['exact_squarefree_norm_gcd']);ws=[poly(v)for v in rec['all_positive_Bezout_weights']];ns=[poly(v['squarefree_numerator'])for v in rec['witnesses']];assert sum((w*n for w,n in zip(ws,ns)),fmpq_poly([]))==G and not rawD%G
        for witness in rec['witnesses']:assert not rawD%rad(poly(witness['norm']['actual_QQ_norm_denominator']))
    product=fmpq_poly([1]);fs=[]
    for c in r['squarefree_factors']:
        p=poly(c);assert p.gcd(p.derivative()).degree()==0 and all(p.gcd(q).degree()==0 for q in fs);product*=p;fs.append(p)
    assert product/product.leading_coefficient()==D and D.gcd(fmpq_poly([96,-744,493,-104,8])).degree()==0 and D(3)and D(6)
    B,F,Q,R,W,oldplanes,oldqs,source=load(r);zero,one=Q.zero,Q.one;total=lambda v:sum(v,zero);dot=lambda a,b:total(x*y for x,y in zip(a,b));dec=lambda c:NativeQuadraticFraction(Q,Element(F,[decode_field(B,x)for x in c[0]]),Element(F,[decode_field(B,x)for x in c[1]]));vec=lambda v:[dec(c)for c in v]
    up,eu=oldplanes['P+'];um,em=oldplanes['P-'];au=oldplanes['Q+'][1];am=oldplanes['Q-'][1];qp=oldqs['P+'];qm=oldqs['P-'];assert au[0]==am[0]==one and au[1]==am[1]==zero
    parents=[[up,eu],[um,em]];qs=[qp,qm]
    def L(q):return[[total(q[k]*R[k][4*a+b]for k in range(6))for b in range(4)]for a in range(4)]
    Ls=[L(q)for q in qs]
    for side in range(2):
        assert all(not dot(row,g)for row in Ls[side]for g in parents[side]);assert all(not total(g[a]*Ls[side][a][b]for a in range(4))for g in parents[1-side]for b in range(4))
    pair=lambda M,x,y:total(x[a]*M[a][b]*y[b]for a,b in itertools.product(range(4),repeat=2));A=[[pair(Ls[0],x,y)for y in parents[1]]for x in parents[0]];BB=[[pair(Ls[1],x,y)for y in parents[0]]for x in parents[1]];assert A[0][0]==BB[0][0]==one
    encoded=r['new_S_chart_pairings']['pairing_matrices'];assert all(M[i][j]==dec(encoded[k][i][j])for k,M in enumerate([A,BB])for i,j in itertools.product(range(2),repeat=2))
    det2=lambda M:M[0][0]*M[1][1]-M[0][1]*M[1][0];J=[[zero,-one],[one,zero]];mul=lambda X,Y:[[total(X[i][k]*Y[k][j]for k in range(2))for j in range(2)]for i in range(2)];mv=lambda M,v:[dot(row,v)for row in M];phi=mul(mul(mul(J,BB),J),A);assert not phi[0][0]+phi[1][1];squared=mul(phi,phi);assert all(squared[i][j]==-det2(phi)*int(i==j)for i,j in itertools.product(range(2),repeat=2))
    for k,M in enumerate([A,BB]):
        n=r['new_S_chart_pairings']['determinant_norms'][k];assert det2(M)==dec(n['actual_det'])
        scalar=n['scalar_norm'];a,b,d=[poly(scalar[k])for k in['real','imag','den']];num=a*a+b*b;den=d*d;g=num.gcd(den);assert not rawD%rad(num//g)and not rawD%rad(den//g)
    # Direct sum follows from v+-v-=ell*C and e+-e-=-i*ell/T*D.
    assert all(up[i]-um[i]==(Q.generator if i==2 else zero)for i in range(4));assert all(eu[i]-em[i]==(-Q(F.base(sp.I))*Q.generator/Q(F.base(sp.Symbol('T')))if i==3 else zero)for i in range(4))
    c=[one,zero];coordinate_vectors=[];xx=[];hypers=[]
    for j in range(4):
        side=j%2;opposite=parents[1-side];x=[total(c[k]*opposite[k][a]for k in range(2))for a in range(4)];h=[total(Ls[side][a][b]*x[b]for b in range(4))for a in range(4)];assert any(h);assert all(not dot(h,g)for g in opposite);coordinate_vectors.append(c);xx.append(x);hypers.append(h);c=mv(J,mv([A,BB][side],c))
        nextvector=[total(c[k]*parents[side][k][a]for k in range(2))for a in range(4)];assert not dot(h,nextvector)
    assert c[1]==zero and c[0]==-det2(phi);assert all(not dot(hypers[-1],g)for g in parents[0]+[xx[0]])
    # Bounded proper prime search exercises a coefficient value outside
    # the olddegree15 open,using only the new S=1 order coordinates.
    def rat(c):
        c=fmpq(c);assert int(c.denominator)%p;return int(c.numerator)*pow(int(c.denominator),-1,p)%p
    evpoly=lambda cs:sum(rat(c)*pow(t,j,p)for j,c in enumerate(cs))%p
    def evbase(c):
        def ev(v):return sum(rat(a)*pow(t,int(m[0]),p)for m,a in v.to_dict().items())%p
        den=ev(c.den);assert den;return(ev(c.real)+im*ev(c.imag))*pow(den,-1,p)%p
    point=None;attempts=0
    for p in[13,17,29,37,41,53,61,73,89,97,101,109,113,137,149,157]:
        im=int(sp.sqrt_mod(-1,p,all_roots=True)[0])
        for t in range(1,p):
            if t in[2,4]:continue
            try:
                if not evpoly(D.coeffs())or not evpoly(rawD.coeffs())or evpoly(oldD.coeffs()):continue
                roots=sp.sqrt_mod(t*(t-4),p,all_roots=True)
                if not roots:continue
                gb=[[(m,evbase(c))for m,c in g.items()]for g in F.api.basis]
            except AssertionError:continue
            attempts+=1;assert attempts<=128
            for u in range(p):
                for ss in range(p):
                    if all(sum(c*pow(ss,m[0],p)*pow(u,m[1],p)for m,c in g)%p==0 for g in gb):point={'p':p,'T':t,'i':im,'s':ss,'u':u,'l':int(roots[0])};break
                if point:break
            if point:break
        if point:break
    assert point;ell=point['l'];assert evpoly(D.coeffs())and evpoly(rawD.coeffs())and not evpoly(oldD.coeffs())
    def evfield(c):return sum(evbase(a)*pow(point['s'],m[0],p)*pow(point['u'],m[1],p)for a,m in zip(c.values,F.standard))%p
    evquad=lambda c:(evfield(c.a)+ell*evfield(c.b))%p;vf=lambda v:list(map(evquad,v));uf,ef,umf,emf,af,amf=map(vf,[up,eu,um,em,au,am]);xxf=list(map(vf,xx));WW=[[evfield(c)for c in row]for row in W];P=PrimeField(p)
    spaces={1:[uf],2:[umf],3:[uf,ef],4:[uf,af],5:[umf,emf],6:[umf,amf],7:[uf,ef,xxf[0]],8:[umf,emf,xxf[1]],9:[uf,ef,xxf[2]],10:[umf,emf,xxf[3]],11:[[int(i==j)for j in range(4)]for i in range(4)]};steps={1:(0,uf,1),2:(0,umf,2),3:(1,ef,4),4:(1,af,5),5:(2,emf,6),6:(2,amf,3),7:(3,xxf[0],8),8:(5,xxf[1],9),9:(3,xxf[2],10),10:(5,xxf[3],7),11:(7,emf,11)};items=[]
    for j in range(1,12):
        rows,rank,cols=P.rref(spaces[j]);assert rank==len(spaces[j]);parent,g,target=steps[j];dims={1:[0,1,3,3,1],2:[0,2,5,4,1],3:[0,3,6,4,1],4:[0,4,6,4,1]}[rank];items.append({'ideal':j,'linear_subspace_basis':rows[:rank],'graded_ideal_dimensions':dims,'parent':parent,'new_generator':g,'colon':target})
    filtration={'ideals':items,'radical_ideal':11};basis,NF,mu,checks=apolar(P,WW);colons=check_filtration(P,basis,NF,mu,filtration);assert len(colons)==11
    enc=lambda c:[[encode_field(a)for a in v.values]for v in[c.a,c.b]]
    pins=['code/first_I_hi_S_chart_native_order.py','code/first_I_hi_S_chart_original_Pf.py','code/first_I_hi_S_chart_nil_parent_primitive.py','code/first_I_hi_S_chart_canonical_plane_orbit.py','code/first_I_hi_S_chart_two_pairings.py','code/first_I_hi_S_chart_rank_atlas.py','code/first_I_hi_S_chart_fixed_data.py','certificates/first_I_hi_pairing_chart_Koszul_open.json.gz','certificates/first_I_hi_closed_degenerations_and_isomorphisms.json.gz']
    report={'status':'ALL_CLOSED_CONSTRUCTED_HI_KOSZUL_AS4_OUTSIDE_ONLY_TWO_F2_VALUES','fresh_alternate_S_chart_rank_atlas':r,'actual_two_step_projective_matrix':[[enc(c)for c in row]for row in phi],'actual_four_hyperplane_generators':[list(map(enc,v))for v in xx],'both_opposite_left_right_pairing_kernels_and_trace_zero_square_scalar_exact':True,'all_original15Q_15Pf_and_Groebner_positive_memberships_and_all_rank_norm_Bezout_covers_exact':True,'independent_all_degree_finite_replay_outside_old_open':{'proper_place':point,'new5_and_raw21_units_old15_zero':True,'bounded_place_attempts':attempts,'original_tensor':WW,'filtration':filtration,'all11_full_colons':colons,'quadratic_apolar_checks':checks},'allowed_unprocessed_parameter_values':'exactlythetwo roots of T^2-10T+32 are still unprocessed as whole fibers;onePzero point each is already NONAS.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['New S=1 formulas are regular only on their explicitdegree21open;thedegree5ASopen is its union with theproveddegree15open.','The remainingtwo F2values are notassertedallNONAS;Punitpoints remainopen.','NooriginalcandidateexhaustionorfullAS4completeness.']}
    signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(report))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--generate',action='store_true');args=parser.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'alternate S chart degree5 AS open replay mismatch'
