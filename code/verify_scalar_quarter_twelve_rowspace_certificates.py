"""Independently verify exact rational rowspace and localization certificates.

No characteristic-zero consequence is inferred from a modular solution alone.
The artifact must give M=A*B over QQ, identity pivot columns for B, and a
nonzero determinant of A modulo a prime. Thus span_Q(M)=span_Q(B).
"""
import gzip,json
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
from flint import fmpq,nmod_mat
import sympy as s
from scalar_quarter_twelve_pfaffian_model import build_model

ROOT=Path(__file__).resolve().parents[1]
@lru_cache(None)
def rational(value):return fmpq(value)

def verify_block(artifact,current,variables,units):
    artifact=artifact.resolve()
    data=json.loads(gzip.decompress(artifact.read_bytes()))
    prime=data['proof_prime'];assert s.isprime(prime)
    mons=[tuple(mon)for mon in data['monomials']]
    assert len(set(mons))==len(mons)and all(len(mon)==15 and min(mon)>=0 and sum(mon)<=5 for mon in mons)
    index={mon:j for j,mon in enumerate(mons)}
    pivots=data['pivot_columns'];assert pivots==sorted(set(pivots))
    rows=[]
    for entries in data['rref_rows']:
        row={j:rational(value)for j,value in entries}
        assert len(row)==len(entries)and all(0<=j<len(mons)and value for j,value in row.items())
        rows.append(row)
    rank=len(rows);assert len(pivots)==rank==len(data['selected_parents'])
    pivset=set(pivots);pivot_index={k:j for j,k in enumerate(pivots)}
    assert all(min(row)==pivots[j]and row[pivots[j]]==1 and all(k not in pivset or k==pivots[j]for k in row)for j,row in enumerate(rows))
    free=[{k:v for k,v in row.items()if k not in pivset}for row in rows]
    multipliers=[current[0].ring.one]+list(variables)+[variables[a]*variables[b]for a,b in combinations_with_replacement(range(15),2)]
    modular=[];zero=fmpq(0)
    for parent,multiplier in data['selected_parents']:
        assert 0<=parent<len(current)and 0<=multiplier<len(multipliers)
        polynomial=current[parent]*multipliers[multiplier]
        assert max(map(sum,polynomial))<=5 and all(mon in index for mon in polynomial)
        original={index[mon]:fmpq(co)for mon,co in polynomial.items()}
        expected={k:v for k,v in original.items()if k not in pivset};actual={}
        for k,co in original.items():
            if k in pivot_index:
                for col,value in free[pivot_index[k]].items():
                    term=actual.get(col,zero)+co*value
                    if term:actual[col]=term
                    else:actual.pop(col,None)
        assert actual==expected, 'Rational rowspace factorization failed'
        aa=[]
        for k in pivots:
            co=original.get(k,zero);assert int(co.denominator)%prime
            aa.append(int(co.numerator)%prime*pow(int(co.denominator),-1,prime)%prime)
        modular.append(aa)
    determinant=int(nmod_mat(modular,prime).det());assert determinant!=0
    # The constant rational change-of-basis matrix is now proved invertible.
    # Every row below is therefore a genuine QQ consequence of parent rows.
    necessary=[];ring=current[0].ring
    for row in rows:
        divisor=tuple(min(mons[k][j]for k in row)if j in units else 0 for j in range(15))
        degree=max(sum(mons[k])for k in row)-sum(divisor)
        if degree<=4:
            necessary.append(ring.from_dict({tuple(a-b for a,b in zip(mons[k],divisor)):ring.domain.convert(co)for k,co in row.items()}))
    rational.cache_clear()
    print('ROWSPACE_BLOCK_PASS',artifact.name,'rank',rank,flush=True)
    return necessary,{'artifact':str(artifact.relative_to(ROOT)),'rank':rank,'prime':prime,'pivot_determinant_mod_prime':determinant,'rational_factorization_rows_checked':rank,'localized_necessary_rows':len(necessary)}

def main():
    ring,variables,current,units,grades=build_model()
    initial=list(current)
    manifest=json.loads((ROOT/'research_inputs/scalar_quarter_twelve_rowspaces/manifest.json').read_text())
    reports=[];summaries=[]
    for stage in manifest['stages']:
        if 'select_inputs' in stage:
            selection=stage['select_inputs']
            assert selection and len(selection)==len(set(selection))
            assert all(isinstance(j,int)and 0<=j<len(current)for j in selection)
            current=[current[j]for j in selection]
        output={}
        if stage.get('retain_inputs',False):
            for p in current:output[tuple(p.terms())]=p
        for name in stage['blocks']:
            necessary,report=verify_block(ROOT/'research_inputs/scalar_quarter_twelve_rowspaces'/name,current,variables,units)
            reports.append(report)
            for p in necessary:output[tuple(p.terms())]=p
        current=list(output.values());assert current
        stage_degrees={}
        for p in current:stage_degrees[max(map(sum,p))]=stage_degrees.get(max(map(sum,p)),0)+1
        summaries.append({'basis_size':len(current),'degrees':stage_degrees,'blocks':stage['blocks']})
    degrees={}
    for p in current:degrees[max(map(sum,p))]=degrees.get(max(map(sum,p)),0)+1
    contradiction=any(max(map(sum,p))==0 for p in current)
    final_saturation=None
    if 'final_saturation' in manifest:
        from scalar_quarter_twelve_exact_saturation import verify_saturation
        final_saturation=verify_saturation(initial,current,variables,units,manifest['final_saturation']['nonzero_variable_indices'])
        contradiction=True
    result={'status':'PASS','method':'Exact QQ factorization M=A*B;B identity pivot columns;A determinant nonzero modulo a prime;only known nonzero monomials are divided.','verified_blocks':reports,'final_saturation':final_saturation,'stage_summaries':summaries,'final_necessary_basis_size':len(current),'final_degrees':degrees,'characteristic_zero_full_support_contradiction':contradiction,'limitations':['Final saturation is an explicit exact Singular4.4.1 replay, not an expanded rational multiplier certificate.','Independent audit and other base geometries remain open.']if contradiction else['No constant contradiction has yet been obtained.','The original twelve-support locus is not excluded by this certificate alone.']}
    (ROOT/'certificates/scalar_quarter_twelve_rowspace_certificate.json').write_text(json.dumps(result,indent=2)+'\n')
    print('PASS: exact QQ rowspace certificates;',len(reports),'blocks;',len(current),'necessary polynomials;contradiction=',contradiction)
    return current

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--export-basis')
    args=parser.parse_args();basis=main()
    if args.export_basis:
        Path(args.export_basis).write_bytes(gzip.compress(json.dumps([[(list(mon),str(co))for mon,co in p.terms()]for p in basis]).encode(),compresslevel=9))
