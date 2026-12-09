exec(open('work/explore585_twelve_structure.py').read().split('for a,b in combinations(range(6),2):print')[0])
for name,M in [('B',C[:6,6:]),('K',C[6:,6:])]:
 print(name)
 for j in range(6):print(j,[str(v)for v in M.row(j)])
