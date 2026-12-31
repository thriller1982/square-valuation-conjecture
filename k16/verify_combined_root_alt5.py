"""Independent arithmetic, coverage, relabelling signs and normalization audit
for combined two-pair root. Input immutable log and complete atomic memo/maps.
The weighted transport maps originate in the exact C++ generator; this verifies
all aggregation, signs, denominators, branch coverage, residue arithmetic.
"""
import argparse,collections,itertools,math,pathlib,re,struct,json

def v2(x):return (x&-x).bit_length()-1

def matrix(k):
 n=k[0];a=[[0]*n for _ in range(n)];p=0
 for i in range(n):
  for j in range(i+1,n):a[i][j]=a[j][i]=(k[1+p//2]>>(4*(p%2)))&15;p+=1
 return a

def rootmatrix(p):
 n=sum(p);a=[[int(i!=j) for j in range(n)] for i in range(n)];off=0
 for l in p:
  for i in range(off,off+l):j=off+(i-off+1)%l;a[i][j]+=1;a[j][i]+=1
  off+=l
 return a

def iso_sign(a,b,r):
 n=len(a);assert n==len(b)
 # Joint color refinement ensures consistent labels between both graphs.
 ca=[0]*n;cb=[0]*n
 while True:
  sig=lambda g,c,i:(c[i],tuple(sorted((c[j],g[i][j]) for j in range(n) if j!=i)))
  sa=[sig(a,ca,i) for i in range(n)];sb=[sig(b,cb,i) for i in range(n)];tab={x:i for i,x in enumerate(sorted(set(sa+sb)))}
  na=[tab[x] for x in sa];nb=[tab[x] for x in sb]
  if collections.Counter(na)!=collections.Counter(nb):raise ValueError('no iso')
  if len(set(na))==len(set(ca)):ca,cb=na,nb;break
  ca,cb=na,nb
 # map ordered target i to original a vertex
 p=[-1]*n
 def rec(used):
  if len(used)==n:return True
  opts=[]
  for i in range(n):
   if p[i]>=0:continue
   C=[j for j in range(n) if j not in used and ca[j]==cb[i] and all(p[t]<0 or b[i][t]==a[j][p[t]] for t in range(n))]
   if not C:return False
   opts.append((len(C),i,C))
  _,i,C=min(opts)
  for j in C:
   p[i]=j
   if rec(used|{j}):return True
   p[i]=-1
  return False
 assert rec(set());assert all(b[i][j]==a[p[i]][p[j]] for i in range(n) for j in range(n))
 return -1 if sum((r+b[i][j]) for i in range(n) for j in range(i+1,n) if p[i]>p[j])%2 else 1

def normalization(a,r,method):
 n=len(a);m=n-2;z=a[0][1];old=[row[2:] for row in a[2:]];mu=lambda k:sum(max((r+k-1)//(1<<h)-k+1,0) for h in range(1,8));fv=lambda x:x-x.bit_count();odd=lambda x:math.factorial(x)>>fv(x)
 if method==3:return 0,1,1
 if method==5:
  assert n==14 and r==15 and z==3
  assert [a[0][i+2] for i in range(12)]==[1]*12
  assert [a[1][i+2] for i in range(12)]==[1]*12
  for pattern in [(2,12),(2,6,6),(2,4,8)]:
   if a==rootmatrix(pattern):break
  else:raise AssertionError('invalid method5 root')
  return 0,1,1
 if method==4:
  assert n==14 and r==15 and z==2
  assert [a[0][i+2] for i in range(12)]==[2]+[1]*11
  assert [a[1][i+2] for i in range(12)]==[1,2]+[1]*10
  expected=[[int(i!=j) for j in range(12)] for i in range(12)];expected[0][1]=expected[1][0]=2
  for i in range(2,12):j=2+(i-2+1)%10;expected[i][j]=expected[j][i]=2
  assert old==expected
  return 1,1,1
 seen=set();cnt=collections.Counter();oldsign=0
 if method==1:
  A=next(i for i in range(m) if a[0][i+2]==2);B=next(i for i in range(m) if a[1][i+2]==2);seen.add(A);prev=-1;cur=A
  while cur!=B:
   nx=next(j for j in range(m) if j not in (cur,prev) and old[cur][j]==2);assert nx not in seen;oldsign+=cur>nx;seen.add(nx);prev,cur=cur,nx
  basefac=math.factorial(m-2)
 elif method==2:
  assert all(a[0][i+2]==a[1][i+2]==1 for i in range(m));extra={old[i][j]-1 for i in range(m) for j in range(m) if i!=j and old[i][j]>1};matchpat=bool(extra) and len(extra)==1 and next(iter(extra))%2==0 and all(sum(x>1 for x in row)==1 for row in old)
  basefac=math.factorial(m)
  if matchpat:cnt[2]=m//2;seen=set(range(m))
 else:raise ValueError(method)
 for v in range(m):
  if v in seen:continue
  dub=next((j for j in range(m) if j!=v and old[v][j]==3),None)
  if dub is not None:assert dub not in seen;seen.update((v,dub));cnt[2]+=1;oldsign+=1;continue
  prev=-1;cur=v;l=0
  while True:
   nx=next(j for j in range(m) if j not in (cur,prev) and old[cur][j]==2);seen.add(cur);oldsign+=cur>nx;prev,cur=cur,nx;l+=1
   if cur==v:break
   assert l<=m
  assert l>=4 and l%2==0;cnt[l]+=1
 den=math.prod((2 if l==2 else 2*l)**q*math.factorial(q) for l,q in cnt.items());assert basefac%den==0
 orbit=basefac//den
 if method==2 and not matchpat:orbit<<=sum(q for l,q in cnt.items() if l>=4)
 ex=fv(z)-mu(n-1)-v2(orbit);coef=odd(z)*pow(orbit>>v2(orbit),-1,1<<30)%(1<<30)
 return ex,coef,(-1 if oldsign%2 else 1)

def trans(p):
 f=open(p,'rb');magic=f.read(12);assert magic in {b'K16PFTRAN01\0',b'K16PFTRAN02\0'};m,b,c=struct.unpack('=BBQ',f.read(10));part=struct.unpack('=I',f.read(4))[0] if magic==b'K16PFTRAN02\0' else 0;l=1+(m*(m-1)+3)//4;out={}
 for _ in range(c):k=f.read(l);w=struct.unpack('=I',f.read(4))[0];assert k[0]==m and 0<w<1<<b and k not in out;out[k]=w
 assert not f.read(1);return m,b,part,out

def memo_read(p):
 f=open(p,'rb');assert f.read(12)==b'K16PFPAIR01\0';r,c=struct.unpack('=iQ',f.read(12));out={}
 for _ in range(c):l=f.read(1)[0];k=f.read(l);b,v=struct.unpack('=BI',f.read(5));assert k not in out;out[k]=(b,v)
 assert not f.read(1);return r,out

def floorbits(a):
 n=len(a);rows=[sum(x-x.bit_count() for x in row) for row in a];B={6:24,8:28,10:31,12:33,14:34};mu={6:5,8:4,10:3,12:2,14:1};extra={4:0,6:2,8:2,10:3,12:4,14:5}
 return max(extra[n],max(rows)-mu[n]+extra[n-2],sum(rows)//2-B[n])

def floorzero(a,ell):return ell<=floorbits(a)

def partitions(left,mn=2):
 if not left:yield ();return
 for x in range(mn,left+1,2):
  for q in partitions(left-x,x):yield (x,)+q

def main():
 pa=argparse.ArgumentParser();pa.add_argument('log');pa.add_argument('memo');pa.add_argument('transdir');pa.add_argument('--bits',type=int,default=16);pa.add_argument('--maps-only',action='store_true');args=pa.parse_args();ell=args.bits;r,memo=memo_read(args.memo);assert r==15;d=pathlib.Path(args.transdir);log=pathlib.Path(args.log).read_text();chunks=log.split('combined_type ')[1:];branches=[];maps=[];constant=0
 for chunk in chunks:
  mat=re.match(r'([0-9 ]+) weight=(\d+) child_bits=(\d+)',chunk);assert mat;pp=tuple(map(int,mat[1].split()));cnt=int(mat[2]);ce=int(mat[3]);den=math.prod(pp)*math.prod(math.factorial(q) for q in collections.Counter(pp).values());assert cnt==math.factorial(14)//den and ce==ell-v2(cnt);branches.append(pp);root=rootmatrix(pp);sg=-1 if len(pp)%2 else 1
  if 'zero=floor' in chunk:assert floorzero(root,ce);continue
  if 'zero=sign' in chunk:raise ValueError('independent sign-zero proof required')
  mm=re.search(r' memo=(\d+) memo_sign=(-?\d+) memo_key=([0-9a-f]+)',chunk)
  if mm:
   val,cs,k=int(mm[1]),int(mm[2]),bytes.fromhex(mm[3]);assert cs==iso_sign(root,matrix(k),r);mb,mv=memo[k];assert mb>=ce and val==(cs*mv)%(1<<ce);constant=(constant+sg*cnt*val)%(1<<ell);continue
  md=re.search(r' map=(\d+) baseex=(-?\d+) need=(\d+) coef=(\d+) sign=(-?\d+) L=(\d+) union=(\d+) file=([^\s]+)',chunk);assert md
  ex,need,coef,sign=int(md[2]),int(md[3]),int(md[4]),int(md[5]);filename=md[8];method=int(re.search(r'-m(\d+)-',filename)[1]);a=matrix(bytes.fromhex(filename.rsplit('-',1)[1]));ee,cc,os=normalization(a,r,method);assert (ex,coef)==(ee,cc) and sign==sg*iso_sign(root,a,r)*os and need==ce-ex
  m,b,part,w=trans(d/filename);assert m==12 and b==need and part==0;maps.append((cnt,coef,sign,ex,w))
 assert set(branches)=={p for p in partitions(14) if v2(math.factorial(14)//(math.prod(p)*math.prod(math.factorial(q) for q in collections.Counter(p).values())))<ell};assert len(branches)==len(set(branches))
 L=max([0]+[-ex for _,_,_,ex,_ in maps]);mod=1<<(ell+L);total=collections.Counter()
 for cnt,coef,sg,ex,w in maps:
  scale=sg*cnt*coef*(1<<(L+ex))
  for k,a in w.items():total[k]=(total[k]+scale*a)%mod
 total={k:w for k,w in total.items() if w};m,b,part,expected=trans(d/f'combined-r15-N16-e{ell}');assert m==12 and b==ell+L and part==constant<<L and expected==total
 ans=part;unknown=[];pruned=0;known=0;certbits=ell+L;certsum=part
 for k,w in total.items():
  need=ell+L-v2(w);fb=floorbits(matrix(k));mb,mv=memo.get(k,(0,0))
  assert mv%(1<<min(fb,mb))==0
  # Independently certify all lower known bits even with high precision
  # children unresolved: each missing term is a multiple of known floor,
  # or is known to its memo's stored precision. Take min weighted precision.
  kb=max(fb,mb);cv=mv if mb>=fb else 0
  certbits=min(certbits,v2(w)+kb);certsum=(certsum+w*cv)%mod
  if fb>=need:pruned+=1;continue
  if mb<need:unknown.append((need,k.hex()));continue
  ans=(ans+w*mv)%mod;known+=1
 out=dict(bits=ell,L=L,branches=len(branches),input_terms=sum(len(w) for _,_,_,_,w in maps),combined_terms=len(total),known=known,pruned=pruned,unknown=len(unknown))
 if certbits>=L:
  certsum%=1<<certbits;assert certsum%(1<<L)==0;out['certified_normalized_bits']=certbits-L;out['certified_normalized_residue']=certsum>>L
 if not unknown:
  assert ans%(1<<L)==0;out['residue']=ans>>L
  if not args.maps_only:
   v=int(re.search(r'FULL_COMBINED N=16 B=34 normalized_residue=(\d+) modulus=2\^'+str(ell),log)[1]);assert v==out['residue']
 elif not args.maps_only:raise ValueError(f'Missing {len(unknown)} numerical terms')
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
