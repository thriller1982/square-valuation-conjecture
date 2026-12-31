"""Independent involution fixed-set formula and Burnside arithmetic.
The C++ generator exhaustively constructs the union and checks orbit closure.
Here derive the fixed counts without enumerating a single transport.
"""
from itertools import product
from math import comb, factorial
from pathlib import Path
import re
D=[1,0]
I=[1,1]
for m in range(2,13):
    D.append((m-1)*(D[-1]+D[-2]))
    I.append(I[-1]+(m-1)*I[-2])
def group(cycles,step,trans):
    opts=[]
    off=0
    for l,s in zip(cycles,step):
        opts.append([tuple(off+((-1 if ref else 1)*(i+r))%l for i in range(l))
                     for r in range(0,l,s) for ref in range(2)])
        off+=l
    return {(sum(parts,()),t) for parts in product(*opts) for t in range(2 if trans else 1)}
def compose(x,y):
    a,t=x;b,u=y
    return tuple(a[i] for i in b),t^u
for typ,cyc,step,tr in [(10,(12,),(3,),True),(9,(6,6),(3,3),True),(8,(4,8),(1,1),False)]:
    G=group(cyc,step,tr);idn=(tuple(range(12)),0)
    assert all(compose(x,y) in G for x in G for y in G)
    fixed=[]
    for g,t in G:
        if (g,t)==idn or compose((g,t),(g,t))!=idn: continue
        f=sum(i==j for i,j in enumerate(g));k=(12-f)//2
        if not t:
            z=D[f]*sum(comb(k,j)*D[k-j]*2**(k-j) for j in range(k+1))
        else:
            z=sum((-1)**(i+j)*comb(k,i)*comb(f,j)*I[12-2*i-j]
                  for i in range(k+1) for j in range(f+1))
        fixed.append(z)
    log=Path(f'uniform-root{typ}-map.log').read_text()
    actual=[int(m) for m in re.findall(r'involution=\d+ fixed=(\d+) union=',log)]
    assert sorted(fixed)==sorted(actual)
    m=re.search(r'UNIFORM_MAP type=\d+ group=(\d+) union=(\d+) reps=(\d+) admitted=(\d+) canonical=(\d+)',log)
    order,union,reps,admitted,cn=map(int,m.groups());assert order==len(G)
    assert (D[12]-union)%order==0
    assert union<=sum(fixed) and union>=max(fixed)
    # all small orbits sizes are proper divisors of group size
    assert reps<=union<=reps*(order//2)
    print(f'type={typ} group={order} involutions={len(fixed)} sum-fixed={sum(fixed)} full-orbits={(D[12]-union)//order} union={union} small-orbits={reps} formula PASS')
