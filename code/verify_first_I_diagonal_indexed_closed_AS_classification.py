#!/usr/bin/env python3
"""All closed diagonal original c0 AS classification on the combined norm open.

600s/2GiB,120s stages;all coordinate/scalar gates are inherited unchanged.
Fresh original kernel/pairing/norm witnesses,independent all11 finite colons,
closed generator reflection,and a common exact rational seed are checked.
"""
import argparse,hashlib,json,signal,time
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_quadratic_indexed_closed_Koszul_open import compute as remaining
from first_I_diagonal_quadratic_finite_filtration_replay import replay
from first_I_diagonal_shared_closed_seed import compute as shared_seed
from verify_first_I_diagonal_closed_reflection_and_iso_group import compute as reflection
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_diagonal_indexed_closed_AS_classification.json.gz'


def compute():
    start=time.monotonic();paths=['certificates/first_I_diagonal_closed_reflection_and_iso_group.json.gz','certificates/first_I_diagonal_h1_indexed_closed_Koszul_open.json.gz','certificates/first_I_diagonal_indexed_closed_coverage_open.json.gz','code/first_I_diagonal_quadratic_finite_filtration_replay.py','code/finite_small_polynomial_field.py','code/first_I_diagonal_shared_closed_seed.py']
    for p in paths:assert(ROOT/p).is_file(),p
    r=remaining();stage=lambda:signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));stage();r['independent_original_all11_finite_colons']=replay(r);stage();group=reflection();assert group==archive(paths[0]);r['all_closed_original_reflection_and_full_iso_Aut_formula']=group;stage();r['common_exact_closed_seed']=shared_seed();r['status']='ALL_CLOSED_ORIGINAL_DIAGONAL_CZERO_AS_CLASSIFICATION_ON_EXPLICIT_COMBINED_INDEXED_OPEN';r['combined_base_open_definition']='C=U109 intersect K110_h1 intersect pi(Vremaining).Here pi is the finite etale quadratic marked-root cover h+h^-1+1=n,and Vremaining is the displayed7-norm open.The global actual J swaps its two marked roots,so one good lift suffices for all8 remaining points.Equivalent indexed condition:if f(h,t) is the product of the cleared operator determinants,Gaussian conjugates,base units and poles,and f mod[h^2+(1-n)h+1]=alpha+beta*h,then pi(V)=D(alpha)unionD(beta).No huge expansion is claimed.';r['all_closed_on_C']='Every original Punit/rank6 candidate is exactly a constructed geometric point and every such point is KoszulAS4;the full coefficient scheme has length12 and may ramify.All target c0 AS algebras over C are exhausted.';r['all_closed_isomorphisms']='The explicit G(r),J top-line criterion in the reflection record is necessary and sufficient,including every special value in C;opposite scalar Nakayama signs are never isomorphic.';r['all_closed_Aut_and_unipotents']='Exact finite12-matrix stabilizer formula for full graded Aut;all its unipotents are identity,their centralizer is the whole displayed Aut.Nonnilpotent projection group is not substituted for the algebra stabilizer.';r['common_closed_seed_is_complete']='n7/2,t3:12 distinct original Punit points,allKoszulAS4,6 ordinary graded-isomorphism classes per scalar Nakayama sign,all AutGm,no nontrivial unipotents.';r['limits']=['This is a complete closed classification on the explicitly indexed nonempty two-parameter open C,not on its complement.','The index-defined large norms and alpha/beta are not claimed expanded or factored.','The original coverage complement,other projection forms,remaining semisimple strata/global AS4 remain OPEN.'];extra=paths+['code/first_I_diagonal_quadratic_indexed_closed_Koszul_open.py','code/verify_first_I_diagonal_closed_reflection_and_iso_group.py','code/verify_first_I_diagonal_indexed_closed_AS_classification.py','code/first_I_diagonal_original_finite_source.py','code/first_I_diagonal_tower_modular_norm.py'];r['pinned_inputs'].update({p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in extra});signal.alarm(0);print('PASS all-closed diagonal original AS classification on combined indexed open and complete common seed','seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(r))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();r=compute()
    if args.generate:write_new_archive(ROOT/CERT,r)
    else:assert r==archive(CERT),'closed original diagonal AS classification replay mismatch'
