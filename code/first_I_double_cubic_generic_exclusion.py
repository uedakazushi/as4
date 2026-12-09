"""Exact original-Q membership over QQ(k,tau), without a degree-four GB.

The cubic truncated Buchberger criterion identifies the degree-three space.
Four literal identities then certify the added quartics. Ordinary exact
division of the freshly rebuilt Pfaffian residual proves the needed A0.
"""
from pathlib import Path
from functools import lru_cache
import gzip, hashlib, itertools, json, math, subprocess, sys, time
from flint import fmpq_mpoly_ctx, fmpq_mpoly, fmpz_mpoly, nmod_mat
from exact_parameter_fraction import RF, PC, ZERO, ONE


class Division:
    def __init__(self, candidate):
        self.priority = candidate['variable_priority']
        self.G, self.LM = [], []
        for encoded in candidate['generators']:
            p = {tuple(m): fmpz_mpoly(s, PC) for m, s in encoded}
            lm = max(p, key=self.key)
            assert len({sum(m) for m in p}) == 1
            self.G.append({m: RF(v, p[lm]) for m, v in p.items()})
            self.LM.append(lm)
        assert [sum(m) for m in self.LM] == [2]*15 + [3]*22 + [4]*4
        self.monomials = {
            d: sorted({tuple(w.count(i) for i in range(9))
                       for w in itertools.combinations_with_replacement(range(9), d)},
                      key=self.key, reverse=True) for d in (2, 3, 4)}
        self.reducers = {}
        for j, lm in enumerate(self.LM):
            for d, mons in self.monomials.items():
                if d < sum(lm):
                    continue
                for m in mons:
                    if m not in self.reducers and self.divides(lm, m):
                        self.reducers[m] = j, self.sub(m, lm)
        self.reductions = 0

    @lru_cache(None)
    def key(self, m):
        return sum(m), tuple(-m[j] for j in reversed(self.priority))

    @staticmethod
    def divides(a, b):
        return all(x <= y for x, y in zip(a, b))

    @staticmethod
    def add(a, b):
        return tuple(x+y for x, y in zip(a, b))

    @staticmethod
    def sub(a, b):
        return tuple(x-y for x, y in zip(a, b))

    def parse(self, text):
        qc = fmpq_mpoly_ctx.get(tuple('w'+str(i) for i in range(9))+('k', 'tau'))
        p = fmpq_mpoly(text, qc)
        clear = math.lcm(*(int(c.denominator) for c in p.to_dict().values()))
        groups = {}
        for ex, c in p.to_dict().items():
            groups.setdefault(tuple(map(int, ex[:9])), {})[tuple(map(int, ex[9:]))] = int(c*clear)
        return {m: RF(PC.from_dict(dd)) for m, dd in groups.items()}

    def spair(self, i, j):
        lc = tuple(max(a, b) for a, b in zip(self.LM[i], self.LM[j]))
        a, b = self.sub(lc, self.LM[i]), self.sub(lc, self.LM[j])
        f = {self.add(m, a): c for m, c in self.G[i].items()}
        for m, c in self.G[j].items():
            at = self.add(m, b)
            value = f.get(at, ZERO)-c
            if value:
                f[at] = value
            elif at in f:
                del f[at]
        return f

    def reduce(self, f, label):
        while f:
            mons = [m for m in f if m in self.reducers]
            if not mons:
                break
            m = max(mons, key=self.key)
            j, shift = self.reducers[m]
            c = f.pop(m)
            for mon, co in self.G[j].items():
                if mon == self.LM[j]:
                    continue
                at = self.add(mon, shift)
                value = f.get(at, ZERO)-c*co
                if value:
                    f[at] = value
                elif at in f:
                    del f[at]
            self.reductions += 1
            if self.reductions % 50 == 0:
                print('NATIVE_DIVISION', label, self.reductions, len(f), flush=True)
        return f


def point(c, prime=1009):
    den = int(c.den(8, 9)) % prime
    assert den, 'bad evaluation denominator'
    return int(c.num(8, 9)) % prime * pow(den, -1, prime) % prime


def verify_membership(scratch, inp):
    work = scratch/'work'
    candidate = json.load(open(work/'6051_compact_GB_candidate_degree4.json'))
    engine = Division(candidate)
    model = json.load(open(work/'5889_double_surface_conditional_model.json'))
    quadrics = [engine.parse(s) for s in model['quadrics']]
    prime = 1009
    m2, m3 = engine.monomials[2], engine.monomials[3]
    qpoint = [{m: point(c) for m, c in q.items()} for q in quadrics]
    rank2 = nmod_mat([[q.get(m, 0) for m in m2] for q in qpoint], prime).rank()
    cubic_rows = []
    for q in qpoint:
        for v in range(9):
            shift = tuple(int(i == v) for i in range(9))
            row = {engine.add(m, shift): c for m, c in q.items()}
            cubic_rows.append([row.get(m, 0) for m in m3])
    rank3 = nmod_mat(cubic_rows, prime).rank()
    assert rank2 == 15 and rank3 == 117
    standard3 = [m for m in m3 if m not in engine.reducers]
    assert len(standard3) == 48
    # Meaningful negative control in the actual quadratic model.
    standard2 = next(m for m in m2 if m not in engine.reducers)
    damaged = quadrics[0].copy()
    damaged[standard2] = damaged.get(standard2, ZERO)+ONE
    negative = engine.reduce(damaged, 'negative-Q')
    assert set(negative) == {standard2} and negative[standard2] == ONE
    gates = 0
    for q in quadrics:
        assert not engine.reduce(q.copy(), 'original-Q')
        gates += 1
    for i in range(37):
        for j in range(i):
            lc = tuple(max(a, b) for a, b in zip(engine.LM[i], engine.LM[j]))
            if sum(lc) <= 3 and any(min(a, b) for a, b in zip(engine.LM[i], engine.LM[j])):
                assert not engine.reduce(engine.spair(i, j), 'cubic-S')
                gates += 1
    assert gates == 65
    print('PASS_NATIVE_Q3_EQUALITY', gates, rank3, flush=True)
    # Buchberger through degree three gives dimension 165-48=117.
    # The original Q3 has that dimension by its positive minor. Inclusion
    # therefore is equality; all first 37 generators belong to (Q).
    literal = json.load(open(work/'6063_four_quartic_membership_state.json'))
    assert literal['source_sha256'] == hashlib.sha256(
        json.dumps([candidate['variable_priority'], candidate['generators']]).encode()).hexdigest()
    records = literal['completed_relations']
    assert len(records) == 4
    scalar_rows = []
    for index, record in enumerate(records):
        cs = [RF.decode(c) for c in record['quartic_coefficients']]
        terms = [(j, tuple(shift), RF.decode(co))
                 for j, shift, co in record['lower_generator_coefficients']]
        assert len(cs) == 4 and all(0 <= j < 37 for j, _, _ in terms)
        for j, shift, _ in terms:
            assert len(shift) == 9 and min(shift) >= 0 and sum(shift)+sum(engine.LM[j]) == 4
        for m in engine.monomials[4]:
            left = sum((c*engine.G[37+a].get(m, ZERO) for a, c in enumerate(cs) if c), ZERO)
            right = ZERO
            for j, shift, co in terms:
                if engine.divides(shift, m):
                    part = engine.G[j].get(engine.sub(m, shift), ZERO)
                    if part:
                        right = right+co*part
            assert left == right, ('QUARTIC_IDENTITY_FAILURE', index, m)
        scalar_rows.append([point(c) for c in cs])
        assert scalar_rows[-1] == record['point_coefficient_row_mod1009']
        print('PASS_NATIVE_QUARTIC_IDENTITY_ALL495', index, flush=True)
    det = int(nmod_mat(scalar_rows, prime).det())
    assert det == 674
    # C is invertible over QQ(k,tau), so each added quartic belongs to (Q).
    residual = json.load(open(work/'6058_original_Pf_residual.json'))
    assert residual['source_sha256'] == inp['fresh_source_sha256']
    assert residual['common_D_nonzero'] and fmpz_mpoly(residual['common_D_nonzero'], PC)
    assert fmpz_mpoly(residual['removed_global_content'], PC)
    f = {tuple(m): RF(fmpz_mpoly(s, PC)) for m, s in residual['residual']}
    assert len(f) == 494 and all(sum(m) == 4 for m in f)
    assert not engine.reduce(f, 'original-Pf-residual')
    print('PASS_NATIVE_ORIGINAL_PF_RESIDUAL', flush=True)
    return {'original_Q2_rank': rank2, 'original_Q3_rank': rank3,
            'native_degree3_gates': gates, 'standard_cubics': len(standard3),
            'actual_quadratic_corruption_control_rejected': True,
            'quartic_identities_all495_rows': [495]*4,
            'quartic_scalar_determinant_mod1009': det,
            'all41_generators_in_original_Q_ideal': True,
            'original_Pf_residual_native_remainder_zero': True,
            'degree4_GB_confluence_required_or_asserted': False,
            'native_reductions': engine.reductions}


def verify_generic_exclusion(root, inp, scratch):
    root, scratch = Path(root).resolve(), Path(scratch).resolve()
    work = scratch/'work'
    work.mkdir(parents=True)
    for name in ('code', 'research_inputs', 'certificates', 'research'):
        (scratch/name).symlink_to(root/name, target_is_directory=True)
    for item in inp['archive_sources']:
        data = (root/item['archive']).read_bytes()
        payload = gzip.decompress(data) if item['gzip'] else data
        assert hashlib.sha256(payload).hexdigest() == item['uncompressed_sha256']
        (work/item['scratch_name']).write_bytes(payload)
    for name in inp['replay_stages']:
        with (work/(name+'.log')).open('w') as log:
            process = subprocess.Popen([sys.executable, str(work/name)], cwd=scratch,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            for line in process.stdout:
                log.write(line)
                log.flush()
                print(line.rstrip(), flush=True)
            assert process.wait() == 0, ('FRESH_SOURCE_STAGE_FAILED', name)
    assert hashlib.sha256((work/'5894_double_surface_conditional_708_plus9.bin').read_bytes()).hexdigest() == inp['fresh_source_sha256']
    a0 = json.load(open(work/'5900_conditional_parameter_module.json'))['targets'][0]
    assert a0 == inp['A0']
    parent = json.load(open(root/inp['single_flag_parent_input']))
    assert a0 == parent['assumed_A0']
    report = verify_membership(scratch, inp)
    report.update(status='PASS_ORIGINAL_GENERIC_DOUBLE_A0_NECESSITY_FOUR_POINT_SET_NON_AS',
                  scope=inp['scope'], fresh_original_N_C_Q_P_Pf_rebuilt=True,
                  A0_necessary_for_original_Punit_rank6_candidates=True,
                  four_geometric_candidate_points_as_set_by_parent=True,
                  all_four_candidates_non_AS_by_parent=True,
                  both_Nakayama_signs=True, all_closed_coefficient_theorem=False,
                  reduced_candidate_scheme_asserted=False,
                  external_CAS_or_FireFly_used=False, independent_audit='pending',
                  novelty='unsearched', full_AS4_complete=False)
    return report
