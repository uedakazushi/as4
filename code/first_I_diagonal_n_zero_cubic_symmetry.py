"""Exact cubic generator symmetry on the whole n=0 constructed cover.

120s/2GiB,parameter degrees<=100,100000terms/40000bits.
Checks actual global kernel weights,h1->both other polefree planes,and
all pulled conic3minors before using the existing flat4 theorem.
"""
import argparse,hashlib,itertools,json,resource,signal,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_n_zero_constructed_all_individual_Punit_AS.json.gz'


def compute():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));D=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json');one=archive('certificates/first_I_diagonal_h1_flat_four_cover.json.gz');other=archive('certificates/first_I_diagonal_generic_original_exhaustion.json.gz');B=fmpq_mpoly_ctx.get(('t','S','F','W','r'));t,S,F,W,r=B.gens();zero=B.constant(0);unit=B.constant(1);mod=r*r+r+1;pc=fmpq_mpoly_ctx.get(('x','y','t'));fw=[2,1,0,0,2,1,2,2,1,1,0,0];vw=[0,2,2,1,0,1,1,0,2,2,1,0];weights=0
    for(i,j),row in zip(itertools.combinations(range(12),2),D['global_kernel_numerator']):
        for k,text in enumerate(row):
            p=fmpq_mpoly(text,pc).compose(zero,zero,t)
            if p:assert(fw[i]+fw[j]-vw[k])%3==0;weights+=1
    # Check actual frame row weights under diag(1,r^2,r^2,r).
    gw=[0,2,2,1];specs=[[(0,1),(1,0)],[(0,3),(3,0)],[(1,3),(3,1),(0,0)],[(2,3),(3,2)],[(3,3),(0,2),(2,0)],[(1,1),(2,2),(1,2),(2,1)]]+[[ij,ij[::-1]]for ij in itertools.combinations(range(4),2)]
    assert all((gw[a]+gw[b]-fw[j])%3==0 for j,row in enumerate(specs)for a,b in row)
    frame=one['original_polynomial_plane']
    def h1(q):
        out=zero
        for m,c in q:
            if m[0]:continue
            out+=fmpq(c)*t**m[1]*S**m[2]*F**m[3]*W**m[4]
        return out
    top=[h1(q)for q in frame['top_coordinate_numerators']];den=h1(frame['common_denominator']);assert den==2;assert top[4]==den*S and top[5]==den*F
    om=other['pole_free_original_marker_plane'];ST,FT,UT=top[4],r*top[5],r*(t*top[5]-top[6]);vnew=[]
    for lit in om['top_coordinate_numerators']:
        q=sum((fmpq(c)*r**m[0]*t**m[1]*ST**m[2]*FT**m[3]*UT**m[4]for m,c in lit),zero)%mod;vnew.append(q)
    dd=sum((fmpq(c)*r**m[0]*t**m[1]for m,c in om['common_denominator']),zero)%mod;assert all(not(dd*r**vw[k]*top[k]-vnew[k])%mod for k in range(12));assert(dd*r)%mod==60 # h=r,den=60r^8
    # Pull both other conics and verify they belong to the rank2 h1 conic span
    # at every closed t by all3minors,without inverting a parameter minor.
    source=[]
    for lit in one['source_conics']:
        q=zero
        for m,cs in lit:
            cc=sum((fmpq(c)*t**b for(a,b),c in cs if a==0),zero);q+=cc*S**m[0]*F**m[1]*W**m[2]
        source.append(q)
    pulled=[]
    for lit in other['source_conics_after_exact_content_divisions']:
        q=zero
        for m,cs in lit:
            cc=sum((fmpq(c)*r**a*t**b for(a,b),c in cs),zero);q+=cc*ST**m[0]*FT**m[1]*UT**m[2]
        pulled.append(q%mod)
    mons=list(itertools.combinations_with_replacement(range(3),2))
    def row(q):
        ans=[]
        for a,b in mons:
            target=tuple(int(j==a)+int(j==b)for j in range(3));out=zero
            for m,c in q.to_dict().items():
                if tuple(m[1:4])==target:out+=c*t**m[0]*r**m[4]
            ans.append(out%mod)
        return ans
    rr=[row(q)for q in source];pr=[row(q)for q in pulled];count=0
    for last in pr:
        for i,j,k in itertools.combinations(range(6),3):
            a,b,c=rr+[last];det=a[i]*(b[j]*c[k]-b[k]*c[j])-a[j]*(b[i]*c[k]-b[k]*c[i])+a[k]*(b[i]*c[j]-b[j]*c[i]);assert not det%mod;count+=1
    # h1 P product specializes to 8*ell1*ell2*ell3;J-fixed lines force one
    # of the first two factors to vanish in either projective chart.
    ell1=t*F+2*S;ell2=-3*t*F-4*S-W;A=-t*t-2;L=1-t*t;ell3=-A*ell2-3*t*L*F;Pbar=8*ell1*ell2*ell3
    assert not Pbar.compose(t,-t*F/2,F,W,r);assert not Pbar.compose(t,S,zero,-4*S,r);assert not Pbar.compose(t,zero,zero,W,r)
    def bound(q):
        dd=q.to_dict();assert len(dd)<=100000 and all(max(map(int,m))<=100 and abs(int(c.numerator)).bit_length()<=40000 and int(c.denominator).bit_length()<=40000 for m,c in dd.items())
    for q in top+vnew+pulled+source+[Pbar]:bound(q)
    enc=lambda q:[[list(map(int,m)),str(c)]for m,c in sorted(q.to_dict().items())];pins=['research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','certificates/first_I_diagonal_h1_flat_four_cover.json.gz','certificates/first_I_diagonal_generic_original_exhaustion.json.gz','certificates/first_I_diagonal_h1_all_individual_Punit_closed_AS.json.gz','certificates/first_I_diagonal_closed_reflection_and_iso_group.json.gz'];out={'status':'ALL_CONSTRUCTED_nZERO_INDIVIDUAL_PUNIT_POINTS_KOSZUL_AS4_BY_ACTUAL_CUBIC_GENERATOR_SYMMETRY','base':'n=0,t(t^2-4)!=0,characteristiczero','generator':'G(r)=diag(1,r^2,r^2,r),r^2+r+1=0','frame_weights_mod3':fw,'top_weights_mod3':vw,'all_original_nonzero_kernel_weight_components':weights,'all_original_frame_weights_checked':True,'h1_top_numerators':list(map(enc,top)),'h1_to_other_original_plane_all12_identities_mod_r2_r1':True,'other_plane_denominator':enc(dd),'pulled_other_source_conics':list(map(enc,pulled)),'h1_source_conics':list(map(enc,source)),'all_pulled_conic3minors_zero':count,'flat4_allclosed_inclusion_is_isomorphism':'G(K1)=Kr and G^2(K1)=Kr2;actualgenerator map is invertible and both source/target are finiteflat4,with each conic rank2 everywhere.','all_closed_marker_action':'h->r*h;Gcycles1,r,r2,all12closedconstructedcoverpoints/lengths','P_invariance':'sum first6frameweights=6=0mod3,so actualP invariant','all_individual_Punit_AS':'Transfer each constructedPunit point by G or G^2 to h1 theorem118;bothscalarNakayamasigns,KoszulAS4,H=(1-z)^-4.','h1_J_fixed_lines_all_Pzero_positive_substitutions':True,'all_iso_within_fixed_t':'Projective normalizer is S3,generatedbyG,J;its action on constructedPunit points is free,so allAutGm,no nonidentityunipotents.','geometric_Punit_counts_and_classes':'LetT=t^2,T!=0,4.All constructedPunit points:6 and1class/sign if (T-1)(T^2-8T+25)(4T-7)=0;otherwise12 and2classes/sign.The4T-7case has2double geometric points per marker;countsaregeometric,notflatlength.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},'limits':['This completes constructed individualPunit AS and fullwithin-fiberiso/Aut along n0.','No original source exhaustion along n0 is asserted without its independent source cover.','Pzero recognition,original source complements,other forms and globalAS4remainOPEN.']};signal.alarm(0);print(out['status'],'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');a=p.parse_args();out=compute()
    if a.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'n0 cubic symmetry allclosed replay mismatch'
