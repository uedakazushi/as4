#!/usr/bin/env python3
"""Intrinsic parent-ratio geometric atlas for all original diagonal targetAS.

Pure alternating linear algebra is proved in the text. Fresh original
F/C coefficients certify the allclosed symmetric derivative and nil-pair
identities. No assertion kappa=i on the whole original source.
Native100/40000bits/100000terms/1000000products;120s/600s/2GiB.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq_mpoly_ctx,fmpq_mpoly
from first_I_diagonal_bounded_gaussian import Field
from first_I_primitive_tower_rows import encode
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_intrinsic_parent_ratio_geometric_atlas.json.gz'


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));K=Field(*sp.symbols('n u'));n,u=[K(x)for x in K.parameters];t=u+1/u;xi=u-1/u;zero,one=K.zero,K.one;ii=K('I');v=[zero,one,-1/u,zero];F=[[zero]*12 for j in range(16)];specs=[[(1,one/2),(4,one/2)],[(3,one/2),(12,one/2)],[(7,one/2),(13,one/2),(0,-one)],[(11,one/2),(14,one/2)],[(15,one),(2,-one/2),(8,-one/2)],[(5,one),(10,one),(0,n),(2,n/2),(8,n/2),(6,t/2),(9,t/2)]]
    for j,row in enumerate(specs):
        for a,c in row:F[a][j]=c
    pairs4=list(itertools.combinations(range(4),2));G=[[zero]*16 for j in range(12)]
    for j,(a,b)in enumerate(pairs4,6):F[4*a+b][j]=ii;F[4*b+a][j]=-ii;G[j][4*a+b]=one/(2*ii);G[j][4*b+a]=-one/(2*ii)
    for j,(a,b)in enumerate([(0,1),(0,3),(1,3),(2,3)]):G[j][4*a+b]=G[j][4*b+a]=one
    G[4][15]=one;G[5][5]=one;assert all(sum((G[i][a]*F[a][j]for a in range(16)),zero)==int(i==j)for i in range(12)for j in range(12));assert all(not sum((v[a]*v[b]*F[4*a+b][j]for a,b in itertools.product(range(4),repeat=2)),zero)for j in range(12));left=[[sum((v[a]*F[4*a+b][j]for a in range(4)),zero)for j in range(12)]for b in range(4)];right=[[sum((v[a]*F[4*b+a][j]for a in range(4)),zero)for j in range(12)]for b in range(4)];S=[[left[j][a]+right[j][a]for j in range(4)]for a in range(6)];z=-1/u;expected=[[one,zero,zero,zero],[zero]*4,[zero,zero,zero,one],[zero,zero,zero,z],[-z,zero,zero,zero],[n*z,2+t*z,2*z+t,zero]];assert S==expected;M=[[S[i][j]for j in[0,3,2]]for i in[0,2,5]];det=zero
    for pp in itertools.permutations(range(3)):
        c=K((-1)**sum(pp[i]>pp[j]for i in range(3)for j in range(i+1,3)))
        for i,j in enumerate(pp):c*=M[i][j]
        det+=c
    assert det==xi;assert all(not sum((row[j]*v[j]for j in range(4)),zero)for row in S)
    for j in range(4):
        assert all(not(left[j][k]+right[j][k])for k in range(6,12));assert all(not(left[j][k]-right[j][k])for k in range(6))
        for k,(a,b)in enumerate(pairs4,6):assert left[j][k]-right[j][k]==2*ii*(v[a]*int(b==j)-v[b]*int(a==j))
    D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');pc=fmpq_mpoly_ctx.get(('x','y','t'));pairs12=list(itertools.combinations(range(12),2))
    def par(text):return sum((K(str(c))*n**int(m[0]+m[1])*t**int(m[2])for m,c in fmpq_mpoly(text,pc).to_dict().items()),zero)
    co=[[par(c)for c in row]for row in D['global_kernel_numerator']];checks=[]
    for j in range(12):
        C=[[zero]*12 for a in range(12)]
        for row,(a,b)in zip(co,pairs12):C[a][b]=row[j];C[b][a]=-row[j]
        def form(a,b):return sum((a[i]*C[i][k]*b[k]for i,k in itertools.product(range(12),repeat=2)if a[i]and b[k]and C[i][k]),zero)
        BL=[[form(a,b)for b in left]for a in left];BR=[[form(a,b)for b in right]for a in right];LR=[[form(a,b)for b in right]for a in left];assert all(BR[a][b]==ii*BL[a][b]and not LR[a][b]and BL[a][b]==-BL[b][a]for a,b in itertools.product(range(4),repeat=2));checks.append({'original_phase':j,'all16_right_pair_equals_i_left_pair':True,'all16_left_right_pairings_zero':True,'all16_left_pair_alternating':True})
    old='certificates/first_I_diagonal_all_closed_original_normal_nil_target_AS_exclusion.json.gz';prior=archive(old)
    for p,sha in prior['pinned_inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==sha,p
    pins=[old,'research/proofs/FIRST_I_DIAGONAL_ALL_CLOSED_NORMAL_NIL_AS_EXCLUSION.tex','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','code/first_I_diagonal_bounded_gaussian.py','code/first_I_primitive_tower_rows.py'];out={'status':'ALL_CLOSED_ORIGINAL_DIAGONAL_TARGET_AS_INTRINSIC_PARENT_RATIO_GEOMETRIC_ATLAS_COMPLETE','base':'n!=-1,3;t(t2-4)!=0;u+1/u=t;bothscalarNakayamasigns;no threeL or constructed assumption.','original_F_has_constant_left_inverse_all144_entries_exact':True,'original_nil_square_zero_all12_entries_exact':True,'symmetric_derivative_matrix':[[encode(c)for c in row]for row in S],'symmetric_derivative_selected3minor':{'rows':[0,2,5],'columns':[0,3,2],'actual_determinant':encode(det),'equals_u_minus_inverse_u':True},'symmetric_derivative_kernel_is_exact_kv_allclosed':True,'all12_original_phase_pairing_identities':checks,'parent_coordinate_blocks_verified_all48_entries':{'symmetric_sum_first6':[[encode(c)for c in row]for row in S],'symmetric_sum_anti_zero':True,'commutator_symmetric_zero':True,'commutator_anti_equals_2i_wedge':True},'written_linear_algebra_proof':'rL,rR in{2,3}.Ifboth2,their kernels equal kerBv,so independent e has ve=ev=0,contradicting symmetric-derivative kernelkv.Ifboth3,Lperp=R andLintersectionR isone line;the radicalplane modulo v mapsontoit frombothsides,so ve,ev are nonzero proportional.Mixedranks make exactlyoneproductzero.Thus S=ve+ev!=0 and unique kappa hasve-ev=kappa*S.','rank_dictionary':{'kappa_minus1':'rL=2,rR=3,ve=0,ev!=0','kappa_plus1':'rL=3,rR=2,ve!=0,ev=0','kappa_not_plusminus1':'rL=rR=3,ve=qev,q=(1+kappa)/(1-kappa)!=0,-1'},'intrinsic_geometric_point_atlas':'Choose e inkerBv with e1=0,unique upscalar;[e0:e2:e3]inP2,andkappainA1 are intrinsic.Three standard projective e charts and thetwo nil-root choices give finite geometric coverage.E2 parentrelation is equivalent toC*g=0,g=Ftranspose((1-kappa)v tensor e-(1+kappa)e tensorv).For fixedn,u,e,kappa these are12linear equationsin12originalphases,besides originalrank6/Punit conditions.','constructed_ratio_reference':'For source omega=i constructed quantumparentsve=i ev givekappa=i;the theorem does NOT assume or prove this value for every originalAS.','geometric_only':'The atlas assertion is on geometric targetASpoints.No scheme-level equivalence across rank-jumping/nonreduced coefficient bases is asserted.','limits':['Determining which parentratios and e charts admit original targetAS remainsOPEN.','Full originalcandidateexhaustion,otherstrata/forms andcompleteAS4remainOPEN.'],'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'native_max_degrees':K.max_degrees,'native_products':K.multiplications};assert time.monotonic()-start<600;signal.alarm(0);print('PASS intrinsic parent-ratio geometric atlas','seconds',time.monotonic()-start,'native',K.max_degrees,'products',K.multiplications,flush=True);return json.loads(json.dumps(out))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');a=p.parse_args();out=compute()
    if a.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'intrinsic parent atlas certificate mismatch'
