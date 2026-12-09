"""Exhaustive Q10 rank-vector reduction, with all rank-two candidates excluded.

The GL2 vector and symmetric-form orbit arguments are written separately;
every necessary ideal membership is freshly replayed over Q.
"""
import json
from itertools import combinations, product
from pathlib import Path
import sympy as s
from scalar_quarter_fixed_projection_kernel import reconstruct, Y
from scalar_quarter_fixed_projection_cas import necessary_chart
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField
from exact_multivariate_hilbert import hilbert

ROOT = Path(__file__).resolve().parents[1]
SLUG = 'scalar_quarter_zero_commutators_line_Q10_candidate_reduction'
a, b, c, d = Y
D = reconstruct([a*b, b*b, a*c, a*d, b*c, b*d]); v = D['symbols']; h = s.Symbol('h')
records = []
def chart(name, subs, targets=(), unit=False):
    record = necessary_chart(D, subs, targets, name, SLUG, 'Q10_CANDIDATE_REDUCTION_EXACT_PASS', unit=unit)
    records.append(record)
chart('square_front', {7: 0, 12: 1}, unit=True)
front = {7: 1, 12: 0}
chart('gauged_front', front, [v[13], v[19]])
vectors = {'rank1_Aonly': {1: 1, 2: 0, 10: 0, 11: 0},
           'rank1_Bonly': {1: 0, 2: 0, 10: 1, 11: 0},
           'rank1_both': {1: 1, 2: 0, 10: 1, 11: 0}}
for name, subs in vectors.items(): chart(name, {**front, **subs}, unit=True)
ranktwo = {**front, 1: 1, 2: 0, 10: 0, 11: 1}
chart('rank2', ranktwo, [v[13], v[14], v[18], v[19], v[17]-2,
    v[16]+2*h, v[15]-4*h, 8*h*h+4*h+1, 2*v[6]-(2*h-1)*v[9],
    v[4]+2*h*v[9], v[3]-4*h*v[8]+2*v[5],
    2*v[0]-4*h+(v[3]-v[8])*v[9]])
rankzero = {**front, 1: 0, 2: 0, 10: 0, 11: 0}
zero_targets = [v[13], v[19], 2*v[16]-v[17]+2, 2*v[6]+v[9], 2*v[5]+v[8],
    v[15]**2+v[17]**2-2*v[14]*v[18]+2*v[15]-2*v[17],
    v[9]*v[15]+v[4]*v[17]-v[3]*v[18]-v[8]*v[18],
    v[4]*v[15]-v[9]*v[17]-v[3]*v[18]+v[8]*v[18]+2*v[4]+2*v[9],
    2*v[9]*v[14]-v[3]*v[15]-v[8]*v[15]+v[3]*v[17]-v[8]*v[17]-2*v[3]-2*v[8],
    2*v[4]*v[14]-v[3]*v[15]+v[8]*v[15]-v[3]*v[17]-v[8]*v[17]+2*v[3]+2*v[8]]
chart('rank0', rankzero, zero_targets)
chart('rank0_u_minusone', {**rankzero, 15: v[17]-2}, unit=True)
chart('rank0_u_zero_S_zero', {**rankzero, 14: 0, 15: 0, 17: 0, 18: 0}, unit=True)
chart('rank0_u_zero_S_rankone', {**rankzero, 14: 1, 15: 0, 17: 0, 18: 0},
      [v[13], v[19], v[16]+1, 2*v[6]+v[9], 2*v[5]+v[8],
       v[4]+v[9], v[3]-v[9]+v[8], h*v[9]**2-1])
q5, q8, q9 = s.symbols('q5 q8 q9'); growth = []
for sign in (1, -1):
    hh = (-1+sign*s.I)/4
    values = {0: 2*hh-((4*hh-1)*q8-2*q5)*q9/2, 1: 1,
              3: 4*hh*q8-2*q5, 4: -2*hh*q9, 5: q5,
              6: (hh-s.Rational(1, 2))*q9, 7: 1, 8: q8, 9: q9,
              11: 1, 15: 4*hh, 16: -2*hh, 17: 2}
    subs = {var: values.get(j, 0) for j, var in enumerate(v)}
    assert all(s.expand(p.subs(subs, simultaneous=True)) == 0 for p in D['bordered_constraints'])
    assert s.expand(hh*D['SS_Pfaffian'].subs(subs, simultaneous=True)-1) == 0
    C = s.zeros(12)
    for co, (j, k) in zip(D['kernel']*s.Matrix([values.get(j, 0) for j in range(20)]), combinations(range(12), 2)):
        C[j, k], C[k, j] = co, -co
    R = (D['frame']*C[:, :6]).applyfunc(s.expand)
    K = GaussianMultivariateFunctionField(q5, q8, q9)
    relations = [[(j, k, K.from_sympy(R[4*j+k, col])) for j, k in product(range(4), repeat=2)
                  if R[4*j+k, col] != 0] for col in range(6)]
    dimensions, stages = hilbert(relations, K, 3)
    assert dimensions == [1, 4, 10, 21]
    growth.append({'h': str(hh), 'generic_dimensions': dimensions, 'stages': stages})
report = {'status': 'PASS', 'scope': 'All regular c0 scalar +/-i Q10 candidates '
          'have ab-front nonzero, after gauging v12=0 have vector rank zero, '
          'and obey the stated core equations. Both rank-two components are '
          'uniformly excluded by A3>=21; all three rank-one charts and the '
          'u=-1 and u=0,S=0 exceptions are empty.',
          'exact_QQ_replays': records, 'ranktwo_growth': growth,
          'remaining_invariant': 'u=(v15-v17)/2; symmetric S has det u(u+2)',
          'remaining_u_zero_model': 'v14=1,v16=-1,v3=q9-q8,v4=-q9,v5=-q8/2,v6=-q9/2, '
          'v0=q0,v8=q8,v9=q9,v7=1;others0;PfSS=q9^2!=0',
          'proof_status': 'proof_written', 'audit_status': 'pending', 'novelty_status': 'unsearched',
          'limitations': ['Canonical regularity, full isomorphisms and Aut are verified separately.',
                         'Other line projections and the global AS4 goal remain incomplete.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report, indent=2)+'\n')
print('PASS Q10 exhaustive vector reduction: ten QQ charts, all rank-two growth excluded', flush=True)
