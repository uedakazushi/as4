#!/usr/bin/env python3
"""Correct the unadopted CRT orientation,retaining the exact old input.

The backend expects one row per component basis,one column per output
coefficient. Recheck actual466-column solutions on ALL495 original rows.
"""
import hashlib,json,shutil,time
from flint import nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive


def repair():
    started=time.monotonic();old=archive('research_inputs/first_I_critical_Q2_L8_dixon_input.json.gz');scratch=ROOT/'work/first_I_critical_Q2_L8_dixon';src=scratch/'native';dest=scratch/'native_v2';assert not dest.exists()
    dest.mkdir();p,_,n,*rest=map(int,(src/'header.txt').read_text().split());roots=[(-int(line.split()[1]))%p for line in(src/'factors.txt').read_text().splitlines()];assert len(roots)==2
    crt=[]
    for root,other in[(roots[0],roots[1]),(roots[1],roots[0])]:iv=pow((root-other)%p,-1,p);crt.append([(-other*iv)%p,iv])
    for j in range(2):
        for h in range(2):assert(crt[j][0]+crt[j][1]*roots[h])%p==int(j==h)
    fields=[];rows=old['selected_rows'];sources=old['selected_integer_sources'];target=old['integer_target']
    for k in roots:
        M=nmod_mat(495,n,p)
        for j,source in enumerate(sources):
            for row,(a,b)in source.items():M[int(row),j]=(a+b*k)%p
        A=nmod_mat([[M[i,j]for j in range(n)]for i in rows],p);rhs=nmod_mat([[(target.get(str(i),[0,0])[0]+k*target.get(str(i),[0,0])[1])%p]for i in rows],p)
        W=A.inv()*rhs;assert all(int((M*W)[i,0])==(target.get(str(i),[0,0])[0]+k*target.get(str(i),[0,0])[1])%p for i in range(495));fields.append([int(W[j,0])for j in range(n)])
    def all_rows(matrix):
        weights=[[(fields[0][j]*matrix[0][a]+fields[1][j]*matrix[1][a])%p for a in range(2)]for j in range(n)];out=[[0,0]for i in range(495)];iv=pow(3,-1,p)
        for source,(x,y)in zip(sources,weights):
            for row,(a,b)in source.items():
                at=int(row);z=b*y;out[at][0]=(out[at][0]+a*x+z*iv)%p;out[at][1]=(out[at][1]+a*y+b*x-4*z*iv)%p
        return all(out[i]==[c%p for c in target.get(str(i),[0,0])]for i in range(495))
    assert all_rows(crt),'actual full495 modular source equations after CRT'
    wrong=[r[:]for r in crt];wrong[0][0]=(wrong[0][0]+1)%p;assert not all_rows(wrong),'actual CRT corruption must be rejected'
    old_crt=[list(map(int,line.split()))for line in(src/'crt.txt').read_text().splitlines()];assert old_crt==[list(row)for row in zip(*crt)]and old_crt!=crt
    for name,d in old['input_file_sha256'].items():
        assert hashlib.sha256((src/name).read_bytes()).hexdigest()==d
        if name!='crt.txt':shutil.copyfile(src/name,dest/name)
    (dest/'crt.txt').write_text('\n'.join(' '.join(map(str,row))for row in crt)+'\n')
    out=dict(old,status='EXACT_INTEGER_CRITICAL_DIXON_INPUT_V2_ONLY_NOT_MEMBERSHIP',previous_unadopted_input='research_inputs/first_I_critical_Q2_L8_dixon_input.json.gz',
      repair='CRT rows are component basis elements;columns are kappa coefficients. The prior unadopted file was transposed and failed the native residual invariant before any successful proof.',
      actual_CRT_basis_idempotents_verified=True,actual_all495_modular_rows_after_CRT=True,actual_CRT_corruption_rejected=True,
      input_file_sha256={q.name:hashlib.sha256(q.read_bytes()).hexdigest()for q in dest.iterdir()},repair_code_sha256=hashlib.sha256((ROOT/'code/first_I_critical_Q2_L8_dixon_repair.py').read_bytes()).hexdigest())
    (scratch/'input_v2.json').write_text(json.dumps(out,indent=2)+'\n');write_new_archive(ROOT/'research_inputs/first_I_critical_Q2_L8_dixon_input_v2.json.gz',out)
    print('PASS_ACTUAL466_COLUMN_ALL495_ROW_CRT_REPAIR_AND_CORRUPTION_REJECTION','seconds',time.monotonic()-started,flush=True);return out


if __name__=='__main__':repair()
