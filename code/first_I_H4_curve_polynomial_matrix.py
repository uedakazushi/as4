#!/usr/bin/env python3
"""A bounded QQ[k] block presentation of the H4 positive-membership problem.

This does not invoke or enlarge the degree64 number-field backend.
All pseudo-remainders are checked in the original bivariate ring.
The modular polynomial solve is discovery only.
"""
import hashlib,itertools,json,math,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive,Point
from first_I_cyclotomic_closed_point_lift import pivots

def prepare(all_sources=False):
    start=time.monotonic();scratch=ROOT/('work/first_I_H4_polynomial_module'if all_sources else'work/first_I_H4_curve_polynomial_matrix');scratch.mkdir(parents=True,exist_ok=True);assert not(scratch/'input.json').exists(),'do not repeat completed matrix preparation'
    profile=archive('research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz')['normalized_source_profile'];pc=fmpq_mpoly_ctx.get(('k','tau'));k,t=pc.gens();H=fmpq_mpoly(profile['H4'],pc);L=pc.from_dict({(a,0):c for(a,b),c in H.to_dict().items()if b==3})
    m2=[tuple(ix.count(j)for j in range(5))for ix in itertools.combinations_with_replacement(range(5),2)];m4=[tuple(ix.count(j)for j in range(5))for ix in itertools.combinations_with_replacement(range(5),4)];mi={m:i for i,m in enumerate(m4)}
    def pseudo(f,D):
        R=f
        for degree in range(D,2,-1):
            c=pc.from_dict({(a,0):v for(a,b),v in R.to_dict().items()if b==degree});R=L*R-c*t**(degree-3)*H
        diff=L**max(0,D-2)*f-R;q,rem=divmod(diff,H);assert not rem and q*H==diff and int(R.degrees()[1])<=2
        return R
    tables=[];scalings=[]
    for r in profile['quadrics']+[profile['target']]:
        D=max(int(fmpq_mpoly(s,pc).degrees()[1])for m,s in r['coefficients']);tables.append({tuple(m):pseudo(fmpq_mpoly(s,pc),D)for m,s in r['coefficients']});scalings.append({'label':r['label'],'L_exponent':max(0,D-2)})
    source_columns=[]
    for table in tables[:7]:
        for shift in m2:source_columns.append({mi[tuple(a+b for a,b in zip(m,shift))]:c for m,c in table.items()})
    selected=archive('certificates/first_I_H4_F15_kernel_membership.json.gz')['certificate']['selected_sources'];assert len(selected)==59
    p=Point(548,410);S=nmod_mat([[p.scalar(str(source_columns[j].get(i,pc.constant(0))))for j in selected]for i in range(70)],p.p);rr=pivots(S.transpose());assert len(rr)==59
    if all_sources:selected=list(range(105))
    ncols=3*len(selected)
    columns=[];constant_scalings=[]
    for j in selected:
        for b in range(3):
            cells={}
            for i,c in source_columns[j].items():
                R=pseudo(c*t**b,4)
                for(a,h),v in R.to_dict().items():cells.setdefault(3*i+int(h),{})[int(a)]=v
            clear=math.lcm(*(int(c.denominator)for d in cells.values()for c in d.values()));constant_scalings.append(clear);columns.append({i:{a:int(c*clear)for a,c in d.items()}for i,d in cells.items()})
    target={}
    for m,c in tables[-1].items():
        for(a,h),v in(L**2*c).to_dict().items():target.setdefault(3*mi[m]+int(h),{})[int(a)]=v
    clearT=math.lcm(*(int(c.denominator)for d in target.values()for c in d.values()));target={i:{a:int(c*clearT)for a,c in d.items()}for i,d in target.items()}
    entries=[(i,j,sorted(d.items()))for j,col in enumerate(columns)for i,d in col.items()]+[(i,ncols,sorted(d.items()))for i,d in target.items()];bits=max(abs(c).bit_length()for i,j,d in entries for a,c in d);degree=max(a for i,j,d in entries for a,c in d);assert bits<=512 and degree<=64 and len(entries)<=40000
    selected_rows=[3*i+b for i in rr for b in range(3)];prime=1000000007;witness=None
    for kval in[3,5,7,11,13]:
        def at(d):return sum(c*pow(a0:=kval,a,prime)for a,c in d)%prime
        M=nmod_mat(177,ncols,prime);rowindex={r:i for i,r in enumerate(selected_rows)}
        for i,j,d in entries:
            if j<ncols and i in rowindex:M[rowindex[i],j]=at(d)
        if M.rank()==177:witness=kval;break
    assert witness is not None,'selected generic block not nonsingular at finite witnesses'
    data={'status':'EXACT_H4_QQ_K_BLOCK_PRESENTATION_NOT_MEMBERSHIP','full_rows':210,'columns':ncols,'selected_rows':selected_rows,'selected_sources':selected,'column_constant_scalings':constant_scalings,'target_constant_scaling':clearT,'source_pseudo_scalings':scalings,'common_multiplication_L_exponent':2,'tau_leading_polynomial':str(L),'max_coefficient_bits':bits,'max_k_degree':degree,'entries':entries,'nonzero177_minor_witness':{'prime':prime,'k':witness},'source_profile_sha256':hashlib.sha256((ROOT/'research_inputs/first_I_H4_kernel_preconditioning_discovery.json.gz').read_bytes()).hexdigest()}
    raw=(json.dumps(data)+'\n').encode();(scratch/'input.json').write_bytes(raw)
    lines=[f'210 {ncols} {len(entries)}',' '.join(map(str,selected_rows))]
    for i,j,d in entries:lines.append(f'{i} {j} {len(d)} '+' '.join(f'{a} {c}'for a,c in d))
    (scratch/'input.txt').write_text('\n'.join(lines)+'\n');summary={k:v for k,v in data.items()if k not in['entries','column_constant_scalings','selected_rows']};summary['input_sha256']=hashlib.sha256(raw).hexdigest();summary['seconds']=time.monotonic()-start;(scratch/'profile.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary),flush=True);return data

if __name__=='__main__':prepare()
