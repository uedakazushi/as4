"""Exact QQ weighted union-find reduction of singleton/binomial equations."""
from flint import fmpq

def reduce_constraints(rows,n):
 parent=list(range(n));weight=[fmpq(1) for _ in range(n)];rank=[0]*n;zero=[False]*n
 def find(j):
  if parent[j]!=j:
   r,w=find(parent[j]);weight[j]*=w;parent[j]=r
  return parent[j],weight[j]
 def rewrite(row):
  out={}
  for j,a in row.items():
   r,w=find(j)
   if not zero[r]:out[r]=out.get(r,fmpq(0))+a*w
  return {j:a for j,a in out.items() if a}
 iterations=0;unions=forced=0
 while True:
  changed=False;iterations+=1
  for row in rows:
   r=rewrite(row)
   if len(r)==1:
    j,a=next(iter(r.items()));assert a
    if not zero[j]:zero[j]=True;forced+=1;changed=True
   elif len(r)==2:
    (i,a),(j,b)=r.items();assert i!=j and a and b
    if rank[i]>rank[j]:parent[j]=i;weight[j]=-a/b
    else:
     parent[i]=j;weight[i]=-b/a
     if rank[i]==rank[j]:rank[j]+=1
    unions+=1;changed=True
  if not changed:break
 roots=[];lift={};zero_count=0
 for j in range(n):
  r,w=find(j)
  if zero[r]:zero_count+=1
  else:
   if r not in lift:roots.append(r);lift[r]=[]
   lift[r].append((j,w))
 roots.sort();unique={}
 for row in rows:
  r=rewrite(row)
  if not r:continue
  items=sorted(r.items());a=items[0][1];key=tuple((j,str(c/a)) for j,c in items);unique[key]={j:c/a for j,c in items}
 return roots,lift,list(unique.values()),{'passes':iterations,'binomial_unions':unions,'zero_components':forced,'forced_zero_original_variables':zero_count,'remaining_root_variables':len(roots),'remaining_equations':len(unique)}

if __name__=='__main__':
 import json
 cases=[([{0:fmpq(2),1:fmpq(-3)},{1:fmpq(4),2:fmpq(-5)},{0:fmpq(1),1:fmpq(1),3:fmpq(1)}],4,1),([{0:fmpq(2),1:fmpq(-3)},{0:fmpq(2),1:fmpq(-4)}],3,1)]
 for rows,n,expected in cases:
  roots,lift,left,stats=reduce_constraints(rows,n);assert len(roots)==expected and not left
  for root in roots:
   v=[fmpq(0)]*n
   for j,w in lift[root]:v[j]=w
   assert all(not sum((a*v[j] for j,a in row.items()),fmpq(0)) for row in rows)
 print('PASS_EXACT_SINGLETON_BINOMIAL_PROPAGATION_AND_INCONSISTENT_ZERO_CYCLE')
