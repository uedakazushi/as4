#!/usr/bin/env python3
"""All-closed AS-necessary monic N-quadratic via a bounded positive circuit."""
import argparse,hashlib,json,resource,signal,time
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import clean
from verify_first_I_diagonal_A_zero_V_zero_spectral_poles_and_monic_frames import compute as compute197
from first_I_diagonal_A_zero_V_zero_positive_monic_N2_circuit import run,INPUT
BASE='certificates/first_I_diagonal_A_zero_V_zero_spectral_poles_AS_exclusion_and_global_monic_N_frames_all_closed.json.gz'
CERT='certificates/first_I_diagonal_A_zero_V_zero_positive_monic_N2_necessary_all_closed.json.gz'
HELPERS=['first_I_diagonal_A_zero_V_zero_positive_monic_N2_circuit','verify_first_I_diagonal_A_zero_V_zero_spectral_poles_and_monic_frames','first_I_diagonal_h_u_split_quadric_frame','first_I_diagonal_A_zero_proper_K_unit_three_phase_M_support']

def compute():
 st=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));retained=archive(BASE)
 for name,h in retained['pinned_inputs'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==h,name
 fresh=compute197();assert fresh==retained,'fresh entire197 replay mismatch';circuit=run(fresh,archive(INPUT));assert circuit['all_circuit_nodes_exact_and_denominators_pure_k_workingunits'];assert len(circuit['nodes'])==113
 assert time.monotonic()-st<600;signal.alarm(0);pins=[BASE,INPUT]+['code/'+h+'.py'for h in HELPERS]
 out={'status':'ALL_CLOSED_PROPER_V_ZERO_ORIGINAL_AS_POSITIVE_MONIC_N2_NECESSARY_CIRCUIT_COMPLETE',
 'scope':'FirstI diagonal originalmainPunitAS,n!=-1,0,3,regularu,kappa=i*k,k2!=1,A0D1,V0,properC(u-C)unit,ALLremainingc/kclosedvalues after197twoASexcludedκgates. ActualASnecessary monicN2 withpurekworkingunitcoeffdenominators,<=2Nrootsperc/k,<=4normalizedphysicalphase/parametercandidatesincludingbothurootsperNaksign. Noisoclass/ASsufficiency/fullV0ASexclusionorrecognition/globalAS4completionclaim.',
 'fresh_entire_revision197_source_closed_poles_and_positive_monic_frames':fresh,
 'fresh_113_node_positive_AS_necessary_monic_N2_circuit':circuit,
 'logical_bridge':'Fresh197entirereplayequalsfixedgold,includesactualoriginalQ/Pbridgeallfull16pullbacks,physicalunits,all4κpoleASexclusions,monicN3positiveframe. Eachof113fixedcircuitnodesisfreshrecomputedfrom9actualnecessitymonomialseedsand197monicN3seed;76necessary-minus-purekunitdenominatormultipleoperations,23exactdivide-proved-AS-unitoperations,4divide-purek-unitLCoperations. Everyactualnum/denandcoefficient bounded andeachdivisionmultiplybackexact;allnodevaluesmatchliteralinput. ASunitlistderivedfreshfromphysicalunitfactors,1973k-1/D3gates,andactualPunitT512/H377;listmustexactlymatchfixedinput. DividingnecessitybyASunitpreservesASnecessityanddoesnotclaimordinarypolynomialidealequality. Finalnode168degreeN2,threecoefficientsreconstructed/leading1;constantnumeratorc3k49/denpurek17,linearnumeratorc2k41/denpurek10. ThusallremainingclosedV0originalASsatisfyonegloballymonicN2forallc/k. Finiteurootsand193phaseuniquenessgive<=4normalizedphysicalcandidatesperc/kperNaksign,notisoclasses. NegativeNakGaussianconjugate. NoN/cdependentLCinverse,newforeignκinverseorfinitepointargument.',
 'retained_verification_scope':'Entire197freshreplayincludingallpolesandphysicalmaps/source/Pbridges,matchedfixedgold;all113newcircuitnodesandallcoefficientsindependentlyrecomputed. Otheroldwholeverifierexecutionsnotclaimed.',
 'resource_controls':'120smeaningfulstage/600swhole/2GiB/native1mproducts/eachparameterdegree100/40000bits/100kterms. Newprefix449products/maxN,c,k5,6,88/6034bits. Originaldiscoverywholecircuit206validnodes/rank10STOPatattemptedκ101remainsWIP/notproof;newtheoremusesONLY113ancestorsneededforvalidnode168,allfreshboundedandmultiplybackchecked. No capextensionorhiddenhighdegreeweightedbasis.',
 'remaining':'V0allASrecognition/exclusionstillOPEN. NewmonicN2finitealgebra/linearsourceconsequencesready;noassumptionallrootsactuallyAS. EntireA0normalizednecessarydim<=1retained196;Z0/openVZ/CuVunitDelta0/otherparents/forms/globalAS4OPEN.',
 'pinned_inputs':{path:hashlib.sha256((ROOT/path).read_bytes()).hexdigest()for path in pins}}
 print('PASS_ALL_CLOSED_V_ZERO_POSITIVE_MONIC_N2_NECESSARY',time.monotonic()-st,flush=True);return json.loads(json.dumps(clean(out)))

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args();out=compute()
 if args.generate:write_new_archive(ROOT/CERT,out)
 else:assert out==archive(CERT),'allclosedV0positive monicN2 certificate mismatch'
