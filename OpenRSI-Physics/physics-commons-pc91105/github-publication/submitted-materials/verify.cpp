// Verify the nonlinear comparison by exact dyadic subdivision.
#include "coarse.hpp"
#include <cfenv>
#if defined(__FAST_MATH__)
#error fast math is incompatible with the error bounds
#endif
#ifdef _OPENMP
#include <omp.h>
#endif
constexpr double bad=-1.e6;
struct Job{
 A p,z,s,U,B,C;
 bool big,raw,va,vb;
 Root ra,rb;
 bool setup(){
   Data<A>da(p,z,s,-1.,big),db(p,z,s,0.,big);
   va=root(da,s,big,ra);
   U=va?da.value(ra.t,s,big):A(bad);
   vb=!raw&&root(db,s,big,rb);
   if(raw&&!va)return false;
   if(!raw&&!vb)return false;
   B=vb?db.value(rb.t,s,big):A(bad);
   C=raw?A(0.):jet<2>(p,z,s,{0.,0.},{rb,rb},big)[0][1];
   return C.ok() && C.e<1.;
 }
 int pass(A x){
   Data<A> dx(p,z,s,x,big);
   Root rx;
   bool vx=root(dx,s,big,rx);
   A X=vx?dx.value(rx.t,s,big):A(bad);
   auto diff=[&](A f){
     A g=C*x*(1.+x);
     return (C.hi()<0||(X-f-g).lo()>0)&&(C.lo()>0||(X-f-g*(1.-2.*x)).lo()>0);
   };
   if(vx&&((va&&diff(U))||(vb&&diff(B))||(va&&vb&&diff(B+x*x*(U-B)))))return 1;
   if((!big&&(!vx||s.a<.25))||abs(x.a)>.8){
      A save=X;X=coarse(p,s,x,big,dx);
      if((va&&diff(U))||(vb&&diff(B)))return 2;
      X=save;
   }
   if(!vx)return -1;
   if(va&&x.a<-.25){
    A D=jet<2>(p,z,s,{-1.,x},{ra,rx},big)[0][1];
    if(vb&&C.lo()>0&&(D-(1.-x)*(B-U)-C*x).lo()>0)return 5;
    if((C.hi()<0||(D-C*x).lo()>0)&&(C.lo()>0||(D-C*x*(1.-2.*x)).lo()>0))return 3;
   }
   if(vb&&abs(x.a)<.6){
    A D=jet<3>(p,z,s,{0.,0.,x},{rb,rb,rx},big)[0][2];
    if(va&&C.lo()>0&&(D-(U-B)-C).lo()>0)return 6;
    if((C.hi()<0||(D-C).lo()>0)&&(C.lo()>0||(D+C*(1.+2.*x)).lo()>0))return 4;
   }
   return -2;
 }
};
using Box=array<double,8>;
struct Audit{
 unsigned long long n=0,counts[7]={};
 int depth=0;
 bool ok=true;
 bool big;
 void run(Box b,int d=0){
   if(!ok)return;
   depth=max(depth,d);
   if(d>45||n>=5000000){ok=false;return;}
   double p=b[0],z=b[1],s=b[2],x=b[3],ep=b[4],ez=b[5],es=b[6],ex=b[7];
   if(big&&p-ep>=.5625&&p+ep<=.6875&&z+ez<=.125&&s+es<=.03125){counts[0]++;return;}
   const double threshold=big?.6875:.5625;
   if(p-ep<threshold && p+ep>threshold){ok=false;return;}
   bool raw=p-ep>=threshold;
   int j=0; double scale=ep;
   auto choose=[&](int k,double w){if(w>scale){scale=w;j=k;}};
   choose(1,ez*(big?.32:.23));
   choose(2,es*(big?.6:.8));
   choose(3,ex*(.34+(.32*abs(x)+.1)/(1.15-abs(x))));
   if(scale<.09){
    n++;
    Job job;job.p=A(p,ep,0);job.z=A(z,ez,1);job.s=A(s,es,2);job.big=big;job.raw=raw;
    bool ok=job.setup();
    int r=ok?job.pass(A(x,ex,3)):-3;
    if(r>0){counts[r]++;return;}
    if(!ok&&j==3)j=ep>=es*.8?0:2;
   }
   b[j+4]*=.5;b[j]-=b[j+4];run(b,d+1);b[j]+=2*b[j+4];run(b,d+1);
 }
};
int main(){
 constexpr int M=16;
 Audit jobs[2*M];
 #pragma omp parallel for schedule(dynamic)
 for(int i=0;i<2*M;i++){
   Audit& a=jobs[i];a.big=i/M;
   if(fegetround()!=FE_TONEAREST){a.ok=false;continue;}
   a.run({((i%M)+.5)/M,.5,.5,0.,.5/M,.5,.5,1.});
 }
 bool ok=true;
 unsigned long long counts[7]={},tests=0;
 for(int i=0;i<2*M;i++){
   Audit& a=jobs[i];
   ok &= a.ok;tests+=a.n;
   printf("region %2d  tests %7llu  max depth %2d  %s\n",i,a.n,a.depth,a.ok?"closed":"UNRESOLVED");
   for(int j=0;j<7;j++)counts[j]+=a.counts[j];
 }
 printf("tests %llu\nleaves by rule",tests);
 for(auto c:counts)printf(" %llu",c);
 puts(ok?"\nPASS (weak cylinder requires check.py)":"\nFAILED");
 return ok?0:1;
}
