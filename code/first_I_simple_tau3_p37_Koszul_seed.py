#!/usr/bin/env python3
"""One mathematically selected simple integral prime:p37,theta=14,degree8.

No changed matrix/time gates:120s/2GiB. The field has52060 projective
lines,streamed under a100000-line declared finite bound. No prime loop.
"""
import json,resource,signal,time
from flint import fmpq
from first_I_reflected_regular_points import ROOT
from first_I_simple_tau3_arithmetic_Koszul_seeds import PrimeField
from first_I_simple_tau2_F9_Koszul_filtration import apolar
from finite_left_Koszul_filtration_search import search


class SelectedPrime37(PrimeField):
    def __init__(self):self.p=37;self.order=37


def run():
    begin=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));work=ROOT/'work/first_I_simple_tau3_p37_Koszul';work.mkdir(exist_ok=True);assert not(work/'report.json').exists();field=json.loads((ROOT/'work/first_I_simple_tau3_actual_fields/report.json').read_text())['records'][0];F=SelectedPrime37();root=14
    assert sum(37**j for j in range(4))<=100000
    def ev(coeff):
        out=0
        for c in reversed(coeff):
            q=fmpq(c);assert int(q.denominator)%37;out=(out*root+F.scalar(q))%37
        return out
    g=field['field_polynomial'];assert ev(g)==0 and sum(j*F.scalar(fmpq(c))*pow(root,j-1,37)for j,c in enumerate(g)if j)%37
    top=[ev(q)for q in field['original_top_values']];imag=ev(field['i_polynomial']);assert(imag*imag+1)%37==0;W=[[ev(q)for q in row]for row in field['actual_tensor']];basis,NF,mu,checks=apolar(F,W);filtration=search(F,basis,mu,work)
    result={'status':'P37_SIMPLE_ROOT_ARITHMETIC_KOSZUL_SEED_DISCOVERY','field_record':0,'field_degree':8,'prime':37,'simple_theta_residue':root,'i_residue':imag,'top_residues':top,'tensor':W,'quadratic_apolar_checks':checks,'degree_basis_words':{str(d):[list(w)for w in words]for d,words in basis.items()},'right_generator_multiplication':{str(d):[[list(v)for v in row]for row in rows]for d,rows in mu.items()},'filtration':filtration,'seconds':time.monotonic()-begin,'limits':['Only a positive finite filtration plus full source/DVR verification proves characteristiczero AS.']};signal.alarm(0);(work/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],filtration['status'],'seconds',result['seconds'],flush=True);return result


if __name__=='__main__':run()
