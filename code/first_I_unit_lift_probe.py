#!/usr/bin/env python3
"""Generate the coefficient-unit membership problem; this is not a proof.

The exact generator normalization is checked here. Finite-field membership,
timeouts and rational reconstruction proposals require their own records. Only
a verified rational identity sum(I_i*W_i)=(tau*(tau-4))^14 proves the desired unit.
"""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

from flint import fmpz_mpoly_ctx, fmpz_mpoly

ROOT = Path(__file__).resolve().parents[1]


def generate(output):
    ctx = fmpz_mpoly_ctx.get(('k', 'tau'))
    k, tau = ctx.gens()
    paths = ['research_inputs/first_I_source_rank_relations.json.gz',
             'certificates/first_I_curve_extension.json',
             'certificates/first_I_finite_linear_exceptions.json']
    rank = json.loads(gzip.decompress((ROOT/paths[0]).read_bytes()))
    curve, finite = [json.loads((ROOT/p).read_text()) for p in paths[1:]]
    D = fmpz_mpoly(finite['D'], ctx)
    units = [k, tau, tau-2, tau-4, k*k-k*tau+2*k+1, k-1, k+1,
             (k+5)*tau-6*k+6, (5*k+1)*tau+6*k-6, k-2, 2*k-1,
             k-8, 8*k-1, k-3, 3*k-1, k-5, 5*k-1, k+2, 2*k+1, k+5, 5*k+1]
    generators = [D]
    records = [{'kind': 'D'}]
    for i in range(0, 300, 13):
        original = fmpz_mpoly(rank['records'][0]['basis_numerators'][i], ctx)
        if not original:
            continue
        p = original
        factor = ctx.constant(1)
        for unit in units:
            while p.gcd(unit).degrees() != (0, 0):
                q = p//unit
                assert q*unit == p
                p = q
                factor *= unit
        assert p*factor == original
        generators.append(p)
        records.append({'kind': 'normalized_N', 'basis_position': i,
                        'source_key': rank['basis_source_keys'][i],
                        'removed_S21_unit': str(factor)})
    # This deliberate duplicate preserves the measured28-generator probe and
    # the coordinates of its modular lift, rather than silently changing it.
    generators.append(D)
    records.append({'kind': 'D'})
    for j, text in enumerate(curve['new_residual_denominators_G']):
        generators.append(fmpz_mpoly(text, ctx))
        records.append({'kind': 'G', 'index': j})
    assert len(generators) == len(records) == 28
    output.mkdir(parents=True, exist_ok=True)
    model = {'status': 'EXACT_INPUT_ONLY_NOT_A_UNIT_MEMBERSHIP_PROOF',
             'inputs': {p: hashlib.sha256((ROOT/p).read_bytes()).hexdigest() for p in paths},
             'generators': list(map(str, generators)), 'roles': records,
             'target': '(tau*(tau-4))^14', 'S21_factors': list(map(str, units))}
    (output/'model.json').write_text(json.dumps(model, ensure_ascii=False, indent=2)+'\n')
    prefix = 'ideal I='+','.join(map(str, generators))+';\n'
    modular = '''LIB "modular.lib";
setcores(4);
proc acceptPrime(int p,alias list args){return(1);}
proc noUnlucky(alias list values){list bad;return(bad);}
proc skipPTest(string command,alias list args,alias def result,int p){return(1);}
proc exactLiftTest(string command,alias list args,def result)
{
  matrix err=matrix(args[1])*matrix(result)-matrix(args[2]);
  int valid=size(ideal(err))==0;
  "rational_identity_valid",valid;
  return(valid);
}
ideal T=(tau*(tau-4))^14;
matrix W=modular("lift",list(I,T),acceptPrime,noUnlucky,skipPTest,exactLiftTest);
matrix err=matrix(I)*W-matrix(T);
"EXACT_LIFT_VERIFIED",size(ideal(err));
'''
    weight_path = (output/'rational_weights.txt').resolve()
    modular += f'link out=":w {weight_path}";\n'
    modular += 'write(out,14);write(out,nrows(W));\n'
    modular += 'for(int r=1;r<=nrows(W);r++){write(out,string(W[r,1]));}\nclose(out);\nquit;\n'
    (output/'modular_lift_QQ.sing').write_text('ring R=0,(k,tau),dp;\n'+prefix+modular)
    (output/'finite_probe.sing').write_text('ring R=1009,(k,tau),dp;\n'+prefix+
        'ideal G=std(I);\ndim(G);vdim(G);\nideal T=(tau*(tau-4))^14;\n'
        'matrix W=lift(I,T);\nmatrix err=matrix(I)*W-matrix(T);\n'
        '"finite_identity_error",size(ideal(err));\nquit;\n')
    # A different formulation: coefficients of k^a become module components
    # over Q[tau]. The bound43 is taken from the finite-field lift's total
    # degree, and is a search bound, not a characteristic-zero existence claim.
    shift_bound = 43
    components = max(p.degrees()[0] for p in generators)+shift_bound+1
    count = len(generators)
    tctx = fmpz_mpoly_ctx.get(('tau',))
    vectors = []
    for p in generators:
        rows = [{} for _ in range(components)]
        for (a, b), coefficient in p.to_dict().items():
            rows[a][(b,)] = coefficient
        vectors.append('['+','.join(str(tctx.from_dict(row)) for row in rows)+']')
    columns = count*(shift_bound+1)
    module = 'module B='+','.join(vectors)+';\n'
    module += f'matrix S[{components}][{components}];\n'
    module += f'for(int j=1;j<{components};j++){{S[j+1,j]=1;}}\n'
    # An initialized matrix declaration inherits the initializer's actual
    # dimensions in Singular. Allocate first, then copy to preserve zero rows.
    module += f'matrix BB[{components}][{count}];\nint aa,bb,dd;\n'
    module += f'for(aa=1;aa<=nrows(B);aa++){{for(bb=1;bb<={count};bb++){{BB[aa,bb]=B[aa,bb];}}}}\n'
    module += f'matrix MM[{components}][{columns}];\n'
    module += (f'for(dd=0;dd<={shift_bound};dd++){{for(aa=1;aa<={components};aa++)'
               f'{{for(bb=1;bb<={count};bb++){{MM[aa,{count}*dd+bb]=BB[aa,bb];}}}}BB=S*BB;}}\n')
    module += f'module M=MM;\nmatrix TT[{components}][1];TT[1,1]=(tau*(tau-4))^14;\nmodule T=TT;\n'
    module += '"matrix_shape",nrows(M),ncols(M);\nmodule G=std(M);\n'
    module += '"standard_basis",size(G),"target_error",size(reduce(T,G));\n'
    (output/'univariate_finite.sing').write_text('ring R=1009,(tau),dp;\n'+module+'quit;\n')
    module += 'matrix W=lift(M,T);\nmatrix err=MM*W-TT;\n"EXACT_UNIVARIATE_LIFT_ERROR",size(ideal(err));\n'
    module += f'link out=":w {(output/"univariate_weights.txt").resolve()}";\n'
    module += f'write(out,{shift_bound});write(out,nrows(W));\n'
    module += 'for(int j=1;j<=nrows(W);j++){write(out,string(W[j,1]));}\nclose(out);\nquit;\n'
    (output/'univariate_QQ.sing').write_text('ring R=0,(tau),dp;\n'+module)
    print(f'GENERATED28 exact normalized coefficient generators in {output}; no characteristic-zero membership proved')
    return model


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=ROOT/'work/first_I_unit_lift')
    generate(parser.parse_args().output)
