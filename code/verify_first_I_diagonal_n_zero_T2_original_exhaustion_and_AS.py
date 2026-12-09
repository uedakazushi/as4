"""Complete originalT2 candidate exhaust and target-AS exclusion of extra2.

600s/2GiB,120s stages,all scalar matrices<=2m cells;NF2/NF4,coordinate
bits40000 unchanged.No degree4 projection uses the invalid thirdlinear.
The two extras are excluded ONLY from the specified H=(1-z)^-4 target;
no claim about AS regularity with a different Hilbert series is made.
"""
import argparse,hashlib,json,resource,signal,time
from flint import fmpq
from first_I_diagonal_n_zero_T2_two_linears import run as linears
from first_I_diagonal_n_zero_T2_Punit_border import run as border
from first_I_diagonal_n_zero_T2_exact_Hilbert_border import run as hilbert
from verify_first_I_diagonal_n_zero_T2_extra_necessary_points import compute as extra_points
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_n_zero_T2_original_14_candidates_12_target_AS.json.gz'


def clean(x):
    if isinstance(x,dict):return{k:clean(v)for k,v in x.items()if k!='seconds'}
    if isinstance(x,list):return[clean(v)for v in x]
    return x


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(600);L=clean(linears());assert time.monotonic()-start<600;R=clean(border());assert time.monotonic()-start<600;H=clean(hilbert());X=extra_points();assert X==archive('certificates/first_I_diagonal_n_zero_T2_extra_necessary_points.json.gz');assert[j['target_L_index']for j in L['identities']]==[0,2]and L['L1_not_imposed'];assert R['length_upper_bound']==14 and R['L1_not_imposed']and R['P_cubic_border']['lambda']==1;assert[d['dimension']for d in R['graded_reports']]==[40,85,52,57,63]
    for point in H['records']:
        assert point['status']=='EXACT_HILBERT_MISMATCH_EXCLUDES_TARGET';assert[(q['degree'],q['dimension'])for q in point['degree_reports']]==[(2,10),(3,20),(4,37)];assert point['positive_all_original_source_projection_proofs'][-1]['norm_operator_dimension']==172
    maxbits=0
    def audit(q):
        nonlocal maxbits
        if isinstance(q,str):
            try:c=fmpq(q)
            except(ValueError,TypeError):return
            maxbits=max(maxbits,abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length());assert maxbits<=40000
        elif isinstance(q,list):
            for a in q:audit(a)
        elif isinstance(q,dict):
            for a in q.values():audit(a)
    audit([L,R,H]);paths=['code/first_I_diagonal_n_zero_T2_coefficient_source.py','code/first_I_diagonal_n_zero_T2_two_linears.py','code/first_I_diagonal_n_zero_T2_Punit_border.py','code/first_I_diagonal_n_zero_T2_exact_Hilbert_border.py','code/first_I_diagonal_n_zero_T2_new_tensor.py','certificates/first_I_diagonal_n_zero_T2_extra_necessary_points.json.gz','certificates/first_I_diagonal_n_zero_all_closed_original_AS_except_T2.json.gz','certificates/first_I_diagonal_n_zero_constructed_all_individual_Punit_AS.json.gz','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json','research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json'];out={'status':'COMPLETE_ORIGINAL_nZERO_MAIN_PUNIT_AS_ALL_CLOSED_AXIS_T2_GAP_RESOLVED','base':'n0,t(T-4)!=0,T=t^2,charzero','T2_original_two_positive_PL_identities':L,'T2_exact_commutative_Pmodule_border':R,'T2_two_extra_points_exact_noncommutative_Hilbert':H,'T2_candidate_scheme_result':'OriginalmainPunitnecessaryscheme is14distinctgeometricpoints:the12constructedKoszulAS4points plus2explicitnonconstructednecessarypoints.The2are excludedfromthetarget because exactA4dimension37!=35;no assertion aboutASregularitywithotherHilbertseries.','upper14_argument':'PL0/PL2positiveoriginalidentities implytheirnecessityafterP inversion;the twoLpolynomialsplit is used,andL1isnotimposed.All55degree2Pimages span14actualquadraticmonomialgenerators.All220degree3Pimages lie in gamma times that14span,gamma=u9+u1=v11+v1,on the exactNF2degree6quotient.HenceD(P)liesD(gamma),all cubic normalizedmonomials reduce to14quadratics,and1/linear/quadraticforms are inthesame span.LocalizationbyP addsnodimension.Known14distinctembeddedsourcepoints filltheupperbound,so theschemeisexactly14reducedpoints.','exact_target_exclusion':'Forbothnewpoints,the original6quadraticrelations give exactnoncommutativegradedquotients A2=10,A3=20,A4=37 overQQ(s,i).Allsource-to-normal coefficient products and invertiblefieldnormsubsystems are checked overQQ;the targetrequiresA4=35,so neitherpoint belongs to thetargetclassification.No Koszul/PBW/domain/noetherianassumption is used for this exclusion.','all_closed_original_axis_result':'Combine theorem123(T!=2)withthisT2case:alloriginalmainPunitTARGETAS4algebras on n0,t(T-4)!=0 are exactlytheconstructedindividualPunitpoints,onbothscalarNakayamasigns.H=(1-z)^-4.At fixedT:6geometricASpoints/1gradedclass per sign if(T-1)(T2-8T+25)(4T-7)=0,else12ASpoints/2classes;allAutGm,no nonidentityunipotents,identitycentralizerGm.Tisgradedisoinvariant,andt+/-areisomorphicbyactualG(-1).Fullfinite12matrixcriterion retained.','unipotent_lifts':'AllAutGm,so onlyidentityunipotent lift on these semisimplebases;untwisting introduces noadditionaloriginalalgebras on this base stratum.','max_actual_field_coefficient_bits':maxbits,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in paths},'limits':['Completes only the originalmainPunit n0axis forprojectionformI;thefullAS4classification remainsOPEN.','Pzero recognition,n!=0 coefficient regions,otherprojectionforms andsemisimple/unipotent globalgluing remainOPEN.','The2extra necessaryalgebras are excludedbythetargetHilbertseries;generalASregularitywitha differentHilbertseries is not decided.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS n0T2 original14candidates,12targetAS,and completeallclosed originaln0axis','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');a=p.parse_args();out=compute()
    if a.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'n0T2originalexhaustion/targetASreplay mismatch'
