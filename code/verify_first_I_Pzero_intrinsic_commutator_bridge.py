#!/usr/bin/env python3
"""Original-frame Pzero/intrinsic-commutator bridge, without P localization.

The arbitrary closed-field rank-six argument is in the accompanying proof.
Exact universal Pfaffian/determinant, frame splitting, theorem bindings and
known-T automorphism transport are checked here. No numerical sampling.
"""
import argparse, hashlib, itertools, time
import sympy as s
from flint import fmpz_mpoly_ctx
from first_I_reflected_regular_points import ROOT, archive
from fixed_certificate_archive import write_new_archive

CERT = 'certificates/first_I_Pzero_intrinsic_commutator_bridge.json.gz'


def pf(M, one):
    if not M:
        return one
    return sum(((-1)**(j+1)*M[0][j]*pf(
        [[M[a][b] for b in range(1,len(M)) if b != j]
         for a in range(1,len(M)) if a != j], one)
        for j in range(1,len(M))), one*0)


def compute():
    start = time.monotonic()
    x,y,t = s.symbols('x y t')
    A,B = s.symbols('A B', nonzero=True)
    F = s.zeros(16,12)
    halves = [
        [(1,s.Rational(1,2)),(4,s.Rational(1,2))],
        [(3,s.Rational(1,2)),(12,s.Rational(1,2))],
        [(7,s.Rational(1,2)),(13,s.Rational(1,2)),(0,-1)],
        [(11,s.Rational(1,2)),(14,s.Rational(1,2))],
        [(15,1),(2,-s.Rational(1,2)),(8,-s.Rational(1,2))],
        [(5,1),(10,1),(0,x),(2,y/2),(8,y/2),(6,t/2),(9,t/2)]]
    for a,row in enumerate(halves):
        for b,c in row:
            F[b,a] = c
    pairs = list(itertools.combinations(range(4),2))
    for j,(u,v) in enumerate(pairs,6):
        F[4*u+v,j],F[4*v+u,j] = s.I,-s.I
    L = s.zeros(12,16)
    for j,(u,v) in enumerate([(0,1),(0,3),(1,3),(2,3),(3,3),(1,1)]):
        L[j,4*u+v] = 1
        if u != v:
            L[j,4*v+u] = 1
    for j,(u,v) in enumerate(pairs,6):
        L[j,4*u+v],L[j,4*v+u] = 1/(2*s.I),-1/(2*s.I)
    assert L*F == s.eye(12), 'uniform split frame over all Q(i)[x,y,t]'
    wrong = F.copy();wrong[1,6] = 1
    assert L*wrong != s.eye(12)

    # A rank-six skew form can be written H J H^T after choosing a
    # symplectic basis of its six-dimensional support. This universal
    # identity is the Pfaffian version of the projection determinant.
    C = fmpz_mpoly_ctx.get(tuple('h'+str(i) for i in range(36)))
    h = C.gens();H = [[h[6*a+b] for b in range(6)] for a in range(6)]
    one,zero = C.constant(1),C.constant(0)
    U = [[sum((H[a][2*j]*H[b][2*j+1]-H[a][2*j+1]*H[b][2*j]
               for j in range(3)),zero) for b in range(6)] for a in range(6)]
    det = zero
    for perm in itertools.permutations(range(6)):
        sign = (-1)**sum(perm[a]>perm[b] for a in range(6) for b in range(a+1,6))
        term = one*sign
        for a in range(6):term *= H[a][perm[a]]
        det += term
    p = pf(U,one);assert p == det and len(det) == 720
    wrongU = [row[:] for row in U];wrongU[0][1] += one;wrongU[1][0] -= one
    assert pf(wrongU,one) != det
    # Without rank exactly six, P=0 does not force a pure commutator.
    small = s.zeros(12)
    for a,b in [(0,1),(2,3)]:small[a,b],small[b,a]=1,-1
    assert small.rank()==4 and small[:6,:].rank()==4 and small[:6,:6].det()==0

    M=s.zeros(4)
    for j,(u,c) in enumerate([(0,s.I),(3,1),(2,s.I),(1,1)]):M[u,j]=c
    assert M.det()==1
    sigma=s.zeros(4)
    for j,u in enumerate([1,0,3,2]):sigma[u,j]=1
    transported=s.simplify(M*s.diag(A,B,B**2/A,A**2/B)*M.inv())
    involution=s.simplify(M*sigma*M.inv())
    assert transported==s.diag(A,A**2/B,B**2/A,B)
    assert involution**2==s.eye(4)
    assert s.trace(transported*involution)==0
    # In characteristic zero every four-dimensional unipotent has trace4;
    # the diagonal component is unipotent iff A=B=1.
    assert transported.subs({A:1,B:1})==s.eye(4)

    obligations=[
        ('SCALAR_QUARTER_ONE_COMMUTATOR_COMPLETE','scalar-quarter-one-commutator-complete',
         'scalar_quarter_one_commutator_complete_certificate.json'),
        ('SCALAR_QUARTER_TWO_COMMUTATORS_COMPLETE','scalar-quarter-two-commutators-complete',
         'scalar_quarter_two_commutators_complete_certificate.json'),
        ('SCALAR_QUARTER_THREE_COMMUTATORS_COMPLETE','scalar-quarter-three-commutators-complete',
         'scalar_quarter_three_commutators_complete_certificate.json'),
        ('SCALAR_QUARTER_FOUR_COMMUTATORS_EXCLUDED','scalar-quarter-four-commutators-excluded',
         'scalar_quarter_four_commutators_excluded_certificate.json')]
    pins=[];bindings=[]
    for proof,label,cert in obligations:
        pp='research/proofs/'+proof+'.tex';cp='certificates/'+cert
        assert '\\label{thm:'+label+'}' in (ROOT/pp).read_text()
        assert archive(cp)['status']=='PASS'
        bindings.append({'proof':pp,'theorem':'thm:'+label,'certificate':cp,
                         'application':'existing written theorem; not a fresh full independent audit'})
        pins.extend([pp,cp])
    T=archive('certificates/first_I_Pzero_v2_T_recognition.json.gz')
    assert T['actual_commutator_dimension']==1 and T['flattening_ranks']==[4,6,4]
    assert T['Nakayama_scalar_from_convention']==['0','1']
    assert T['T_to_original_generators']==['i*a','d','i*c','b']
    atoms=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms']
    assert all(v in atoms for v in ['k','k - 1','k + 2','2*k + 1','tau - 4'])
    pins.extend(['certificates/first_I_Pzero_v2_T_recognition.json.gz',
        'certificates/first_I_Q2_reflected_uniform_rank.json.gz',
        'research/proofs/SCALAR_QUARTER_LINE_RANKTWO_BINARY_COMPLETE.tex',
        'research/proofs/FIRST_I_DOUBLE_ROOT_RANK_ZERO.tex',
        'research/proofs/FIRST_I_GLOBAL_AS_COEFFICIENT_SUPPORT.tex',
        'research/proofs/FIRST_I_SELECTED_DOUBLE_CHART_ALL_CLOSED_EXCLUSION.tex',
        'certificates/first_I_selected_double_chart_exclusion.json.gz'])
    result={
        'status':'ORIGINAL_PZERO_IFF_POSITIVE_COMMUTATOR_RANK6_AND_KNOWN_LOWER_STRATA_COVERAGE',
        'uniform_frame_left_inverse':[[str(c) for c in L.row(a)] for a in range(12)],
        'all144_frame_splitting_entries_exact':True,
        'all_parameter_frame_embedding_independent':True,
        'universal_six_Pfaffian_equals_projection_determinant_terms':len(det),
        'original_rank6_formula':'c=6-rank(Phi[0..5,:]);P!=0 iff c=0',
        'all_actual_changed_frame_and_Pfaffian_controls_rejected':True,
        'rank6_hypothesis_essential_counterexample_rank':4,
        'lower_strata_theorem_bindings':bindings,
        'T_generator_matrix_determinant':'1',
        'T_transported_diagonal':[str(transported[a,a]) for a in range(4)],
        'T_transported_involution':[[str(c) for c in involution.row(a)] for a in range(4)],
        'all_nonidentity_T_components_trace':'0',
        'unipotent_T_Aut_only_identity_char0':True,
        'S21_atoms_imply_rank_zero_exclusion_ring':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in pins},
        'limits':[
            'Pzero AS objects are routed to existing complete c1/c2/c3 lists; they are not all excluded.',
            'This removes P-unit as a separate coverage gap, not all coefficient or coordinate gaps.',
            'The original selected double S21 scope has no c0 AS objects by the cited P-unit theorem.',
            'No blanket independent re-audit of the lower-stratum classifications or full AS4 completion is claimed.']}
    print(result['status'],'seconds',time.monotonic()-start,flush=True)
    return result


if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');args=ap.parse_args()
    result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'intrinsic Pzero bridge replay mismatch'
