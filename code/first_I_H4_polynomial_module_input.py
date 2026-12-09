#!/usr/bin/env python3
"""Recreate the primitive input for the stopped H4 univariate-module probes."""
import hashlib,json
from flint import fmpz_poly
from first_I_reflected_regular_points import ROOT
from first_I_H4_curve_polynomial_matrix import prepare

def run():
    base=ROOT/'work/first_I_H4_polynomial_module';base.mkdir(parents=True,exist_ok=True);assert not(base/'primitive_input.json').exists(),'do not overwrite completed discovery input'
    if not(base/'input.json').exists():prepare(True)
    r=json.loads((base/'input.json').read_text());cols=[[]for j in range(316)]
    for i,j,terms in r['entries']:
        p=fmpz_poly([])
        for a,c in terms:p[a]=c
        cols[j].append((i,p))
    entries=[];contents=[]
    for j,ps in enumerate(cols):
        g=fmpz_poly([])
        for i,p in ps:g=g.gcd(p)
        assert g;contents.append(list(map(int,g.coeffs())))
        for i,p in ps:q,rem=divmod(p,g);assert not rem and q*g==p;entries.append([i,j,[[a,int(c)]for a,c in enumerate(q.coeffs())if c]])
    rr=dict(r);rr.update(entries=entries,integer_column_contents=contents,source_nonprimitive_sha256=hashlib.sha256((base/'input.json').read_bytes()).hexdigest(),status='EXACT_PRIMITIVE_H4_POLYNOMIAL_MODULE_INPUT_NOT_MEMBERSHIP',max_k_degree=max(a for i,j,dd in entries for a,c in dd),max_coefficient_bits=max(abs(c).bit_length()for i,j,dd in entries for a,c in dd));assert rr['max_coefficient_bits']<=512 and rr['max_k_degree']<=64
    (base/'primitive_input.json').write_text(json.dumps(rr)+'\n');lines=[f'210 315 {len(entries)}',' '.join(map(str,r['selected_rows']))]
    for i,j,dd in entries:lines.append(f'{i} {j} {len(dd)} '+' '.join(f'{a} {c}'for a,c in dd))
    (base/'primitive_input.txt').write_text('\n'.join(lines)+'\n')

if __name__=='__main__':run()
