using System;
using System.Threading;
using System.Threading.Tasks;
using System.Numerics;
using System.Diagnostics;
using System.Runtime.Intrinsics;
using System.Runtime.Intrinsics.X86;
using System.Runtime.CompilerServices;
using V=System.Runtime.Intrinsics.Vector256<ushort>;
using B=System.Numerics.BitOperations;

public class Audit {
 readonly int n,all,mask;
 readonly int[] heads;
 static V Fill(int x)=>Vector256.Create((ushort)x);
 static V ids=Vector256.Create((ushort)1,2,4,8,16,32,64,128,256,512,1024,2048,4096,8192,16384,32768);
 static Vector256<byte> lut=Vector256.Create(Vector128.Create((byte)0,1,1,2,1,2,2,3,1,2,2,3,2,3,3,4));
 [MethodImpl(MethodImplOptions.AggressiveInlining)]
 static V Pop(V a){
   var b=(Avx2.Shuffle(lut,(a&Fill(3855)).AsByte())+Avx2.Shuffle(lut,((a>>4)&Fill(3855)).AsByte())).AsUInt16();
   return (b+(b>>8))&Fill(31);
 }
 // Two walks of colour refinement starting with edge/nonedge codegree histograms.
 V Labels(V g){
   V l=V.Zero;
   for(int i=0;i<n;i++){
     var u=Pop(g&Fill(g.GetElement(i)));
     var z=u+(Vector256.Equals(g&Fill(1<<i),V.Zero)&Fill(8));
     l+=Avx512BW.VL.PermuteVar16x16(Vector256.Create((ushort)371,12575,221,5910,50833,1917,61411,391,9155,939,13415,51629,619,9973,5391,5463),z);
   }
   var t=(l^(l>>7))*Fill(38737);
   V h=l;
   for(int i=0;i<n;i++)h+=Vector256.Equals(g&Fill(1<<i),V.Zero)&Fill(t.GetElement(i));
   return h;
 }
 // map source vertices in increasing order. old holds target bits.
 // inv counts inversions restricted to source edges, plus d times all inversions.
 int Iso(V a,V b,V x,V y,int i=0,int old=0,V seen=default,int inv=0,int d=0){
   while(i<n){
     V candidates=Vector256.Equals(y,Fill(x.GetElement(i))) & Vector256.Equals(b&Fill(old),seen.GetElement(i)==0?V.Zero:Fill(seen.GetElement(i)));
     int options=(int)Vector256.ExtractMostSignificantBits(candidates)&all&~old;
     if(options==0)return 0;
     for(;;){
       int bit=options&-options,j=B.TrailingZeroCount(bit);
       int parity=inv ^ (old & -bit & (b.GetElement(j)^-(d&1)));
       V extended=seen | (Vector256.Equals(a&Fill(1<<i),Fill(1<<i))&Fill(bit));
       options-=bit;
       if(options==0){i++;inv=parity;old|=bit;seen=extended;break;}
       int v=Iso(a,b,x,y,i+1,old|bit,extended,parity,d);
       if(v!=0)return v;
     }
   }
   return (B.PopCount((uint)inv)&1)==0?1:-1;
 }
 struct Pair {
   public Int128 s,u;
   public Pair(Int128 s,Int128 u){this.s=s;this.u=u;}
   public Pair Times(int sign)=>new(sign>0?s:-s,u);
   public static Pair operator+(Pair a,Pair b)=>checked(new Pair(a.s+b.s,a.u+b.u));
 }
 struct Item {public V graph;public uint tag; public int link;public Pair count;}
 const int block=18;
 Item[][] table=new Item[300][];
 int last=0;
 Stopwatch clock=Stopwatch.StartNew();
 Audit(int n){
   this.n=n;all=(1<<n)-1;heads=new int[1<<(n==14?26:17)];mask=heads.Length-1;
 }
 ref Item At(int k)=>ref table[k>>block][k&((1<<block)-1)];
 Pair Solve(V g,int d){
   if(d<=1){
     int cross=0;
     for(int i=0;i<n;i++){
       int j=B.TrailingZeroCount((uint)g.GetElement(i));
       if(i<j)for(int k=i+1;k<j;k++) if(g.GetElement(k)>(1<<j))cross++;
     }
     return new Pair(1-2*(cross&1),1);
   }
   V labels=Labels(g);
   var v=labels.AsInt16();
   uint tag=unchecked((uint)Vector256.Sum(Avx2.MultiplyAddAdjacent(v,v))*2654435761u+(uint)Vector256.Sum(labels)*1664525u+(uint)d);
   tag^=tag>>16;
   ref int bucket=ref heads[(int)tag&mask];
   for(int k=Volatile.Read(ref bucket);k!=0;){
      ref Item e=ref At(k);
      if(e.tag==tag){
        int sign=Iso(g,e.graph,labels,Labels(e.graph),d:d);
        if(sign!=0)return e.count.Times(sign);
      }
      k=e.link;
   }
   int j0=31-B.LeadingZeroCount((uint)g.GetElement(n-1));
   V reduced=Remove(g,n-1,j0);
   int left=all-(1<<(n-1))-(1<<j0);
   Pair ans;
   if(n==14&&d==11){
      var jobs=new System.Collections.Generic.List<(V,int)>();
      Collect(reduced,left,1,jobs);
      Pair sum=default;
      Parallel.For(0,jobs.Count,new ParallelOptions{MaxDegreeOfParallelism=12},i=>{
         var (h,sg)=jobs[i]; var res=Solve(h,d-1).Times(sg);
         lock(jobs)sum+=res;
      });
      ans=sum;
   } else ans=Match(reduced,left,d);
   if(((n-2-j0)&1)!=0)ans=ans.Times(-1);
   int id=Interlocked.Increment(ref last);
   int page=id>>block;
   if(table[page]==null)lock(table)table[page]??=new Item[1<<block];
   ref Item dest=ref At(id);dest.tag=tag;dest.graph=g;dest.count=ans;
   int prev;
   do {dest.link=prev=Volatile.Read(ref bucket);}while(Interlocked.CompareExchange(ref bucket,id,prev)!=prev);
   if(id%1000000==0)Console.WriteLine($"{clock.Elapsed.TotalSeconds:F2}s records {id} d={d}");
   return ans;
 }
 static V Remove(V g,int i,int j)=>g^(Vector256.Equals(ids,Fill(1<<i))&Fill(1<<j))^(Vector256.Equals(ids,Fill(1<<j))&Fill(1<<i));
 Pair Match(V g,int left,int d){
   if(left==0)return Solve(g,d-1);
   int i=31-B.LeadingZeroCount((uint)left);left-=1<<i;
   int choices=g.GetElement(i)&left; Pair sum=default;
   while(choices!=0){
      int b=choices&-choices,j=B.TrailingZeroCount(b);choices-=b;
      int sg=1-2*(B.PopCount((uint)(left>>(j+1)))&1);
      sum+=Match(Remove(g,i,j),left-b,d).Times(sg);
   }
   return sum;
 }
 void Collect(V g,int left,int s,System.Collections.Generic.List<(V,int)> jobs){
   if(left==0){jobs.Add((g,s));return;}
   int i=31-B.LeadingZeroCount((uint)left);left-=1<<i;
   for(int x=g.GetElement(i)&left;x!=0;x&=x-1){
     int j=B.TrailingZeroCount(x);
     Collect(Remove(g,i,j),left-(1<<j),s*(1-2*(B.PopCount((uint)(left>>(j+1)))&1)),jobs);
   }
 }
 public static void Run(int n){
   var c=new Audit(n);
   V g=(Fill(c.all)^ids)&Fill(c.all);
   var p=c.Solve(g,n-1);
   Console.WriteLine($"N={n} signed={p.s} unsigned={p.u} records={c.last} seconds={c.clock.Elapsed.TotalSeconds:F3}");
 }
}

