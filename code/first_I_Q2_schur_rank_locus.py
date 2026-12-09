#!/usr/bin/env python3
"""Exact rank-locus input after the completed13 S21-unit pivots.

The target is the ideal of ALL two-column minors,not another unit-pivot
search. No rank conclusion is adopted without a new ideal certificate.
"""
import hashlib,itertools,json,signal,time
from first_I_uniform_cubic_rank import ROOT,PC,Units,source,matrix,generate,eliminate
from exact_parameter_fraction import ZERO

def run():
    start=time.monotonic();scratch=ROOT/'work/first_I_Q2_schur_rank_locus';scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'input.json').exists(),'do not repeat completed rank-locus preparation'
    def expired(a,b):raise TimeoutError('600-second Schur rank-locus preparation')
    signal.signal(signal.SIGALRM,expired);signal.alarm(600);qs=source(scratch/'raw');units=Units(generate(scratch/'units')['S21_factors']);rows,ncols=matrix(qs,2);assert ncols==15;history=eliminate(rows,ncols,13,units,budget=120,scratch=scratch/'prefix',call_counter=[0]);remaining=sorted(set(j for row in rows for j in row));assert len(remaining)==2;polynomial_rows=[];row_scales=[]
    for i,row in enumerate(rows):
        if not row:continue
        a,b=[row.get(j,ZERO)for j in remaining];assert units.test(a.den)is not None and units.test(b.den)is not None;D=a.den*b.den//a.den.gcd(b.den);rr=[a.num*(D//a.den),b.num*(D//b.den)];g=rr[0].gcd(rr[1]);part,residual=units.strip(g);rr=[p//part for p in rr];polynomial_rows.append((i,rr));row_scales.append({'original_extended_row':i,'unit_common_denominator':str(D),'removed_row_unit':str(part)})
    minors=[];seen=set()
    for(a,rowa),(b,rowb)in itertools.combinations(polynomial_rows,2):
        assert time.monotonic()-start<590;raw=rowa[0]*rowb[1]-rowa[1]*rowb[0]
        if not raw:continue
        assert len(raw)<=65536,'finite rank-locus minor-term cap';part,p=units.strip(raw);content=p.content();p//=content
        if p.leading_coefficient()<0:p=-p;content=-content
        assert p*content*part==raw;key=str(p)
        if key not in seen:seen.add(key);minors.append({'rows':[a,b],'polynomial':key,'removed_S21_unit':str(part),'integer_content':str(content),'term_count':len(p)})
    assert minors;minors.sort(key=lambda r:r['term_count']);signal.alarm(0);report={'status':'EXACT_Q2_RANK_FAILURE_TWO_MINOR_IDEAL_INPUT_NOT_UNIFORM_RANK_PROOF','unit_prefix_history':history,'remaining_columns':remaining,'remaining_polynomial_rows':[{'row':i,'coefficients':list(map(str,row))}for i,row in polynomial_rows],'row_scalings':row_scales,'primitive_two_minors':minors,'S21_unit_atoms':list(map(str,units.atoms)),'source_quadrics_sha256':hashlib.sha256(json.dumps([{str(m):c.encode()for m,c in q.items()}for q in qs]).encode()).hexdigest(),'seconds':time.monotonic()-start};(scratch/'input.json').write_text(json.dumps(report,indent=2)+'\n');print(report['status'],'remaining_rows',len(polynomial_rows),'unique_minors',len(minors),'small_terms',[r['term_count']for r in minors[:8]],'seconds',time.monotonic()-start,flush=True);return report

if __name__=='__main__':run()
