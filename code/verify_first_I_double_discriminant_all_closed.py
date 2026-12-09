#!/usr/bin/env python3
"""All-closed first-I cubic discriminant: exact source and boundary coverage.

Fresh polynomial unit-kernel reconstruction plus all21 localization atoms,
actual global generator reflection and precise old all-closed theorem bindings.
The old large positive-membership certificates are retained, not reexecuted.
"""
import argparse, hashlib, itertools, json, signal, subprocess, sys, time
from pathlib import Path
import sympy as s
from first_I_reflected_regular_points import ROOT, archive
from fixed_certificate_archive import write_new_archive
from scalar_quarter_parametric_unit_kernel import reconstruct_unit_kernel
from scalar_quarter_fixed_projection_kernel import Y

CERT='certificates/first_I_double_discriminant_all_closed.json.gz'
STEM='scalar_quarter_two_point_balanced_nondeg_form_I_'
SOURCE='research_inputs/'+STEM+'generic_three_parameter_AS_family.json'


def compute():
    start=time.monotonic()
    def expired(a,b):raise TimeoutError('300-second all-closed discriminant verifier')
    signal.signal(signal.SIGALRM,expired);signal.alarm(300)
    work=ROOT/'work/first_I_double_discriminant_all_closed';work.mkdir(exist_ok=True)
    x,y,t=s.symbols('x y t',real=True);a,b,c,d=Y
    quadrics=[a*b,a*d,b*d-a*a,c*d,d*d-a*c,
              b*b+c*c+x*a*a+y*a*c+t*b*c]
    full=reconstruct_unit_kernel(quadrics,(x,y,t),())
    assert full['uniform_constraint_rank']==54 and full['kernel'].shape==(66,12)
    raw=archive(SOURCE)
    N=s.Matrix([[s.sympify(v.replace('^','**'),locals={'x':x,'y':y,'t':t})
                 for v in row]for row in raw['global_kernel_numerator']])
    assert (full['kernel']*N[full['free_rows'],:]-N).applyfunc(s.expand)==s.zeros(66,12)
    assert N[raw['compact_free_rows'],:]==s.eye(12)
    bad=N.copy();j=next(j for j in range(66)if j not in full['free_rows']);bad[j,0]+=1
    assert (full['kernel']*bad[full['free_rows'],:]-bad).applyfunc(s.expand)!=s.zeros(66,12)

    r=s.Symbol('r',nonzero=True);k,tau,z=s.symbols('k tau z')
    X=r**2+2/r;Yc=2*r+r**-2
    f=z**3-y*z**2+x*z-1;Delta=x*x*y*y-4*x**3-4*y**3+18*x*y-27
    assert s.discriminant(f,z)==Delta
    assert s.expand(f.subs({x:X,y:Yc})-(z-r)**2*(z-r**-2))==0
    assert s.factor(Delta.subs({x:X,y:Yc}))==0
    # Conversely f(r)=f'(r)=0, r!=0, give exactly X and Yc.
    sol=s.solve([f.subs(z,r),s.diff(f,z).subs(z,r)],(x,y))
    assert s.simplify(sol[x]-X)==0 and s.simplify(sol[y]-Yc)==0
    assert s.simplify(X.subs(r,1/r)-Yc)==0
    assert s.simplify(Yc.subs(r,1/r)-X)==0
    H=(k+5)*tau-6*k+6;Hr=(5*k+1)*tau+6*k-6
    R=k*k-k*tau+2*k+1
    assert s.expand(k*H.subs(k,1/k)-Hr)==0
    assert s.expand(R-((k+1)**2-k*tau))==0

    atoms=archive('certificates/first_I_Q2_reflected_uniform_rank.json.gz')['certificate']['schur_input']['S21_unit_atoms']
    expected=[k,tau,tau-2,tau-4,R,k-1,k+1,H,Hr,
              k-2,2*k-1,k-8,8*k-1,k-3,3*k-1,k-5,5*k-1,
              k+2,2*k+1,k+5,5*k+1]
    def poly(v):return s.Poly(v,k,tau,domain=s.QQ)
    assert len(atoms)==21 and {poly(s.sympify(v.replace('^','**'))).as_expr() for v in atoms}=={poly(v).as_expr()for v in expected}
    normalized={str(poly(v).as_expr()) for v in expected}
    assert str(poly(k-5).as_expr()) not in normalized-{str(poly(k-5).as_expr())}
    witness={k:5,tau:7}
    assert (k-5).subs(witness)==0 and all(v.subs(witness)!=0 for v in expected if v!=k-5)
    # Exact orbit invariants used by the old r=2 and symmetric/triple theorems.
    xx=(k+2)**3/k;yy=(2*k+1)**3/k**2;xy=(k+2)*(2*k+1)/k
    invariants={}
    for q,known in [(s.Integer(8),(125,s.Rational(4913,64),s.Rational(85,4))),
                    (s.Integer(-1),(-1,-1,1)),(s.Integer(1),(27,27,9))]:
        actual=tuple(s.cancel(v.subs(k,q))for v in[xx,yy,xy]);assert actual==known
        invariants[str(q)]=list(map(str,actual))

    specs=[
        ('tau_zero','discriminant_all_closed_AS_exclusion','DISCRIMINANT_ALL_CLOSED_AS_EXCLUSION','sec:quarter-balanced-formI-discriminant-allclosed-AS-exclusion'),
        ('tau_two','double_cubic_tau2_all_closed_AS_exclusion','DOUBLE_CUBIC_TAU2_ALL_CLOSED_AS_EXCLUSION','sec:double-tau2-all-closed-exclusion'),
        ('tau_four','double_cubic_tau4_all_closed_AS_exclusion','DOUBLE_CUBIC_TAU4_ALL_CLOSED_AS_EXCLUSION','sec:double-tau4-all-closed-exclusion'),
        ('k_one','triple_cubic_all_closed_AS_exclusion','TRIPLE_CUBIC_ALL_CLOSED_AS_EXCLUSION','sec:triple-cubic-all-closed'),
        ('k_minus_one','double_cubic_minusone_all_closed_AS_exclusion','DOUBLE_CUBIC_MINUSONE_ALL_CLOSED_AS_EXCLUSION','sec:double-minusone-all-closed'),
        ('R_zero','double_cubic_kplusone_curve_all_closed_exclusion','DOUBLE_CUBIC_KPLUSONE_CURVE_ALL_CLOSED_EXCLUSION','sec:double-kplusone-all-closed-exclusion'),
        ('H_zero','double_cubic_H_all_closed_AS_exclusion','DOUBLE_CUBIC_H_ALL_CLOSED_AS_EXCLUSION','sec:double-H-all-closed-exclusion'),
        ('Href_zero','double_cubic_H_reflection_transport','DOUBLE_CUBIC_H_ALL_CLOSED_AS_EXCLUSION','sec:double-H-all-closed-exclusion'),
        ('k_two','double_cubic_ktwo_all_closed_AS_exclusion','DOUBLE_CUBIC_KTWO_ALL_CLOSED_AS_EXCLUSION','sec:double-ktwo-all-closed-exclusion'),
        ('k_half','double_cubic_ktwo_reflection_transport','DOUBLE_CUBIC_KTWO_REFLECTION_TRANSPORT','sec:double-ktwo-reflection-transport'),
        ('k_eight_and_eighth','double_cubic_r2_all_closed_AS_exclusion','DOUBLE_CUBIC_R2_ALL_CLOSED_AS_EXCLUSION','sec:double-r2-all-closed'),
        ('k_three_and_third','double_cubic_kthree_all_closed_AS_exclusion','DOUBLE_CUBIC_KTHREE_ALL_CLOSED_AS_EXCLUSION','sec:double-kthree-all-closed-exclusion'),
        ('k_five_and_fifth','double_cubic_kfive_all_closed_AS_exclusion','DOUBLE_CUBIC_KFIVE_ALL_CLOSED_AS_EXCLUSION','sec:double-kfive-all-closed-exclusion'),
        ('k_minus_two_and_minus_half','double_cubic_kminus2_all_closed_AS_exclusion','DOUBLE_CUBIC_KMINUS2_ALL_CLOSED_AS_EXCLUSION','sec:double-kminus2-all-closed-exclusion'),
        ('k_minus_five_and_minus_fifth','double_cubic_kminus5_all_closed_AS_exclusion','DOUBLE_CUBIC_KMINUS5_ALL_CLOSED_AS_EXCLUSION','sec:double-kminus5-all-closed-exclusion')]
    pins=[SOURCE,'code/scalar_quarter_parametric_unit_kernel.py',
          'certificates/first_I_Q2_reflected_uniform_rank.json.gz',
          'research/proofs/FIRST_I_PZERO_INTRINSIC_COMMUTATOR_BRIDGE.tex',
          'certificates/first_I_Pzero_intrinsic_commutator_bridge.json.gz',
          'research/proofs/FIRST_I_SELECTED_DOUBLE_CHART_ALL_CLOSED_EXCLUSION.tex',
          'certificates/first_I_selected_double_chart_exclusion.json.gz']
    bindings=[]
    for role,cert,proof,label in specs:
        cp='certificates/'+STEM+cert+'_certificate.json'
        pp='research/proofs/'+STEM.upper()+proof+'.tex';record=archive(cp)
        assert record['status'].startswith('PASS')
        assert '\\label{'+label+'}' in (ROOT/pp).read_text()
        pins.extend([cp,pp]);bindings.append({'role':role,'proof':pp,'locator':label,
            'certificate':cp,'status':record['status'],'scope':record['scope']})

    # Fresh source-level global reflection, including all144/192 components.
    helper='research/experiments/checkpoint_6683/6680_original_reflection_full_transport.py'
    run=work/'reflection';run.mkdir(exist_ok=True);(run/'work').mkdir(exist_ok=True)
    for name in['code','research_inputs']:
        if not(run/name).exists():(run/name).symlink_to(ROOT/name,target_is_directory=True)
    with (run/'replay.out').open('w') as out:
        subprocess.run([sys.executable,str(ROOT/helper)],cwd=run,stdout=out,stderr=subprocess.STDOUT,check=True,timeout=120)
    reflection=json.loads((run/'work/6680_original_reflection_full_transport.json').read_text());reflection.pop('seconds')
    old=archive('certificates/'+STEM+'double_cubic_H_reflection_transport_certificate.json')['fresh_original_reflection_transport']
    old=dict(old);old.pop('seconds',None)
    assert reflection==old
    assert reflection['all144_original_C_congruence_components_equal']
    assert reflection['all192_original_generator_frame_transport_components_equal']
    pins.append(helper)
    result={'status':'ALL_CLOSED_FIRST_I_CUBIC_DISCRIMINANT_NO_ZERO_COMMUTATOR_AS',
        'discriminant':str(Delta),'double_root_normalization':{'x':str(X),'y':str(Yc),'r_nonzero':True},
        'fresh_all_parameter_cyclic_constraint_rank':54,'fresh_kernel_dimension':12,
        'fresh_54_pivots_invert_no_parameter':True,'fresh_global_N_all792_entries_match_full_kernel':True,
        'fresh_free12_constant_identity_minor':raw['compact_free_rows'],
        'actual_changed_global_N_entry_rejected':True,'all21_S21_atoms_exact':atoms,
        'all_boundary_theorem_bindings':bindings,'orbit_invariants_x3_y3_xy':invariants,
        'actual_omitted_atom_witness':{'k':5,'tau':7,'only_zero_atom':'k - 5'},
        'fresh_original_global_reflection':reflection,
        'ordered_coverage':['tau4','tau0','tau2','k1','k-1','R','fixed k pairs','H or Href on remaining S!=0','all21 units: revision73'],
        'rank6_Punit_necessary_for_zero_commutators_by_revision74':True,
        'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in dict.fromkeys(pins)},
        'limits':['The conclusion excludes c0 AS on the entire cubic-discriminant coefficient surface,not every rank6 tensor.',
                  'Pzero AS still belong to the already classified positive-commutator strata.',
                  'Old all-closed exclusion theorems are applied with their exact hypotheses;their large arithmetic is not rerun here.',
                  'Simple-root coefficient boundary families,other projections/spectra and fullAS4 remain open.']}
    signal.alarm(0)
    print(result['status'],'seconds',time.monotonic()-start,flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');args=p.parse_args();result=compute()
    if args.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'all-closed discriminant coverage replay mismatch'
