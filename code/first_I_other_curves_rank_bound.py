#!/usr/bin/env python3
"""Bounded exact degree-four augmented-rank upper calculation over QQ(k,tau).

Uses auxiliary G41 only to enlarge a homogeneous ideal containing all raw
columns. A standard-monomial count is an upper rank bound on raw columns;
no assumption that arbitrary Frobenius quadrics are AS regular is used.
"""
import argparse
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import runpy
import struct
import subprocess
import time

from flint import fmpq_mpoly_ctx, fmpq_mpoly, nmod_mat
from diagnose_first_I_A0_root import ROOT, prepare
from first_I_double_cubic_generic_exclusion import Division


def monomial(m):
    return '*'.join('w'+str(i)+('^'+str(a) if a>1 else '') for i,a in enumerate(m) if a) or '1'


def raw_pfaffians(scratch):
    payload=(scratch/'work/5894_double_surface_conditional_708_plus9.bin').read_bytes()
    assert struct.unpack_from('<IIII',payload,0)==(0x4153344B,0,708,9)
    position=16;pf=[]
    for index in range(717):
        key,cells=struct.unpack_from('<II',payload,position);position+=8
        parts=[]
        for _ in range(cells):
            word,nt=struct.unpack_from('<QI',payload,position);position+=12
            m=tuple((word>>(4*j))&15 for j in range(9));co=[]
            for _ in range(nt):
                ex,length=struct.unpack_from('<II',payload,position);position+=8
                if 675<=index<708:
                    c=payload[position:position+length].decode();a,b=ex&255,ex>>8
                    co.append('('+c+')*k^'+str(a)+'*tau^'+str(b))
                position+=length
            if co:parts.append('('+ '+'.join(co)+')*('+monomial(m)+')')
        if 675<=index<708:pf.append('+'.join(parts))
    assert position==len(payload) and len(pf)==33
    return pf


def extra_pfaffians(scratch):
    original=Path.cwd()
    try:
        os.chdir(scratch)
        model=runpy.run_path('work/5889_build_double_surface_global_split_model.py')
        model['descend'].__globals__['z']=model['cx'].constant(0)
        result=[]
        for ix in [(0,1,2,3,4,8,10,11),(0,1,2,3,5,6,7,8)]:
            f=model['descend'](model['pf'](ix))
            f=f.compose(*(model['images']+list(model['wc'].gens()[9:])))
            clear=math.lcm(*(int(c.denominator) for c in f.coeffs()))
            result.append(str(clear*f))
        return result
    finally:os.chdir(original)


def run(scratch,singular):
    start=time.monotonic();spec=prepare(scratch)
    model=json.loads((scratch/'work/5889_double_surface_conditional_model.json').read_text())
    path=ROOT/'research/experiments/checkpoint_6055/6051_compact_GB_candidate_degree4.json.gz'
    candidate=json.loads(gzip.decompress(path.read_bytes()))
    auxiliary=['+'.join('('+c+')*('+monomial(m)+')' for m,c in f) for f in candidate['generators']]
    old_pf=raw_pfaffians(scratch);new_pf=extra_pfaffians(scratch)
    a0='+'.join('('+c+')*w'+str(i) for i,c in enumerate(spec['A0']['linear_coefficients']) if c!='0')
    target='('+model['P']+')*('+a0+')'
    generators=model['quadrics']+auxiliary+old_pf+new_pf+[target]
    text='ring R=(0,k,tau),('+','.join('w'+str(i) for i in candidate['variable_priority'])+'),dp;\n'
    text+='ideal J='+','.join('('+g+')' for g in generators)+';\n'
    text+='degBound=4;ideal GB=std(J);degBound=0;ideal B4=kbase(GB,4);\n'
    text+='"STANDARD_QUARTICS",size(B4);if(size(B4)!=29){"UNEXPECTED_RANK_BOUND";quit;}\n'
    text+='int i;for(i=1;i<=size(J);i++){if(reduce(J[i],GB)!=0){"FAILED_INPUT_CONTAINMENT";quit;}}\n'
    text+='if(reduce(B4[1],GB)!=B4[1]){"FAILED_NEGATIVE_CONTROL";quit;}\n'
    text+='"EXACT_INPUT_CONTAINMENT_AND_NEGATIVE_CONTROL";"PASS_GENERIC_AUGMENTED_RANK_AT_MOST466";quit;\n'
    script=scratch/'generic_rank_bound.sing';script.write_text(text)
    print('GENERIC_RANK_INPUT',len(generators),'bytes',len(text),'seconds',time.monotonic()-start,flush=True)
    result=subprocess.run([singular,'-q',str(script)],capture_output=True,text=True,timeout=300)
    (scratch/'generic_rank_bound.out').write_text(result.stdout+result.stderr)
    assert result.returncode==0 and 'PASS_GENERIC_AUGMENTED_RANK_AT_MOST466' in result.stdout,result.stdout[-3000:]
    # Independently obtain explicit full-rank minors on each curve at the
    # recorded finite point. Polynomial divisibility and Gauss's lemma then
    # show the minor is nonzero on the characteristic-zero curve.
    wc=fmpq_mpoly_ctx.get(tuple('w'+str(i) for i in range(9))+('k','tau'))
    q=[fmpq_mpoly(s,wc) for s in model['quadrics']]
    w=wc.gens()[:9]
    polys=[f*w[i]*w[j] for f in q for i in range(9) for j in range(i,9)]+[fmpq_mpoly(s,wc) for s in old_pf+new_pf]
    import itertools
    mons=[tuple(ix.count(j) for j in range(9)) for ix in itertools.combinations_with_replacement(range(9),4)]
    mi={m:i for i,m in enumerate(mons)}
    from first_I_cyclotomic_closed_point_lift import pivots
    from first_I_unit_lift_probe import generate
    units=generate(scratch/'S21_input')['S21_factors']
    pc=fmpq_mpoly_ctx.get(('k','tau'))
    curves=json.loads((ROOT/'certificates/first_I_A0_source_diagnostic.json').read_text())['Pf_witness_denominator_after_S21']['factor_polynomials'][1:3]
    lower=[]
    for which,(k,tau) in enumerate([(27,981),(64,473)]):
        prime=1009
        def scalar(c):return int(c.numerator)*pow(int(c.denominator),-1,prime)%prime
        def parameter(s):return sum(scalar(c)*pow(k,e[0],prime)*pow(tau,e[1],prime) for e,c in fmpq_mpoly(s,pc).to_dict().items())%prime
        assert parameter(curves[which])==0 and all(parameter(s) for s in units)
        matrix=nmod_mat(495,len(polys),prime)
        for j,f in enumerate(polys):
            for e,c in f.to_dict().items():
                i=mi[e[:9]];matrix[i,j]=(int(matrix[i,j])+scalar(c)*pow(k,e[9],prime)*pow(tau,e[10],prime))%prime
        cc=pivots(matrix);assert len(cc)==466
        narrowed=nmod_mat([[matrix[i,j] for j in cc] for i in range(495)],prime)
        rr=pivots(narrowed.transpose());assert len(rr)==466
        det=int(nmod_mat([[matrix[i,j] for j in cc] for i in rr],prime).det());assert det
        lower.append({'curve_bidegree':[15,7] if which==0 else [38,15],'point':[k,tau],
                      'prime':prime,'columns':cc,'rows':rr,'determinant_mod_prime':det})
    report={'status':'EXACT_GLOBAL_AUGMENTED_RANK_BOUND466_AND_CURVE_MINORS',
            'coefficient_field':'QQ(k,tau)','homogeneous_degree_bound':4,'standard_quartics':29,
            'augmented_columns_include_original_target':True,'extra_Pf_indices':[33,35],
            'curve_minors':lower,'candidate_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
            'script_sha256':hashlib.sha256(script.read_bytes()).hexdigest(),'seconds':time.monotonic()-start,
            'scope':'A0 necessity at geometric generic points of both remaining Pf-side denominator curves; not all closed points or AS exclusion.'}
    (scratch/'rank_bound_report.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS_GENERIC_TWO_CURVE_A0_RANK_EXTENSION',report['seconds'],flush=True)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--scratch',type=Path,default=ROOT/'work/first_I_other_curves_rank_bound')
    ap.add_argument('--singular',default=os.environ.get('AS4_SINGULAR','Singular'))
    args=ap.parse_args();run(args.scratch.resolve(),args.singular)
