"""Audit logged results, with a direct exact-cover enumeration for N<=8."""
from itertools import combinations
from math import factorial, prod
import re,sys
from pathlib import Path

def covers(n):
    edges=list(combinations(range(n),2))
    choices=[[] for _ in edges]
    def match(v,p):
        if not v:
            bits=sum(1<<edges.index(e) for e in p)
            sign=(-1)**sum(x<a<y<b or a<x<b<y for (x,y),(a,b) in combinations(p,2))
            for e in p: choices[edges.index(e)].append((bits,sign))
            return
        for k in range(1,len(v)):
            match(v[1:k]+v[k+1:],p+[(v[0],v[k])])
    match(list(range(n)),[])
    def visit(uncovered,sgn):
        if not uncovered:
            yield sgn
            return
        for bits,s in choices[(uncovered & -uncovered).bit_length()-1]:
            if uncovered & bits == bits:
                yield from visit(uncovered ^ bits,sgn*s)
    signs=list(visit((1<<len(edges))-1,1))
    return len(signs),sum(signs)
def valuation(x):
    assert x
    return (x&-x).bit_length()-1

if __name__=='__main__':
    small={n:covers(n) for n in range(2,10,2)}
    print("Direct enumeration (total, signed)",small)
    if len(sys.argv)==1:sys.exit()
    log=Path(sys.argv[1]).read_text(encoding='utf-8-sig')
    rows=re.findall(r'N=(\d+) signed=(-?\d+) unsigned=(\d+)',log)
    assert [int(a) for a,b,c in rows]==list(range(2,15,2))
    totals=[1,1,6,6240,1225566720,252282619805368320,98758655816833727741338583040]
    previous=[1,-1,6,4320,-27578880,-328527514828800,-95945720530099765248000]
    print('N signed total positive negative ordered_signed v2_signed v2_ordered')
    for (a,b,c),t,s in zip(rows,totals,previous):
        n,x,y=map(int,(a,b,c))
        assert (x,y)==(s,t)
        if n in small:assert small[n]==(y,x)
        assert abs(x)<=y and (y-x)%2==0
        ordered=x*factorial(n-1)
        assert valuation(ordered)==(n//2-1)**2
        if n in (6,10,14):
            p=n//2
            assert (x+p)%(p*p)==0
        if n==14:assert x%prod(range(1,n-1,2))==0 and x%13==1
        print(n,x,y,(y+x)//2,(y-x)//2,ordered,valuation(x),valuation(ordered))
    print('All checks passed.')

