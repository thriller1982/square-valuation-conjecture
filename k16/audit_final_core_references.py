"""Independent integer arithmetic audit for the user's requested moduli.
No expected-value data are passed to the C++ evaluator."""
import math,re,json
from pathlib import Path
v2=lambda x:(x&-x).bit_length()-1
def minrow(r,k):
    dp=[0]+[10**9]*r
    for _ in range(k):
        dp=[min(dp[t]+(j-t)-(j-t).bit_count() for t in range(j+1)) for j in range(r+1)]
    return dp[r]
def partitions(n,m=2):
    if n==0:yield ()
    for i in range(m,n+1,2):
        for q in partitions(n-i,i):yield (i,)+q
mu=[minrow(15,j) for j in range(1,16,2)]
assert mu==[11,8,5,4,3,2,1,0] and sum(mu)==34
p=list(partitions(14));assert len(p)==15
print('mu15 sequence',mu,'B15(16)=',sum(mu),'v2(15!)=',v2(math.factorial(15)))
print('all even partitions after first pair elimination:',p)
for N,S,e,name in [(12,-328527514828800,19,'audit-k12-finalcore-e19.log'),(14,-95945720530099765248000,14,'audit-k14-finalcore-e14.log')]:
    log=Path(name).read_text()
    m=re.search(r'^FULL_COMBINED N=(\d+) B=(\d+) normalized_residue=(\d+) modulus=2\^(\d+)$',log,re.M)
    if not m:
        print('INCOMPLETE',N,'no full result');continue
    n,B,r,b=map(int,m.groups());assert (n,b)==(N,e)
    assert B==sum(minrow(N-1,j) for j in range(1,N,2))
    F=math.factorial(N-1);v=v2(F);shift=B-v
    assert F*S%(1<<B)==0 and e+shift>=30
    expected=(F*S//(1<<B))%(1<<e)
    assert r==expected
    recovered=(r<<shift)*pow(F>>v,-1,1<<30)%(1<<30)
    assert recovered==S%(1<<30)
    print(json.dumps(dict(N=N,normalization_B=B,normalized_bits=e,computed_E=r,expected_E=expected,recovered_S_mod2pow20=recovered%(1<<20),expected_S_mod2pow20=S%(1<<20),recovered_S_mod2pow30=recovered,expected_S_mod2pow30=S%(1<<30),PASS=True)))
