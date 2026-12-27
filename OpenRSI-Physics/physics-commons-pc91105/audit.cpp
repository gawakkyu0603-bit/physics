// Optional numerical diagnostics. These finite tests are not proof steps.
#include "core.hpp"
#include <cstdlib>
double angular(double p,double z,double s,double x,bool big){
 constexpr int N=8192;
 double q=acos(x), pi=acos(-1.),h=0;
 for(int i=0;i<N;i++){
   double k=2*pi*(i+.5)/N;
   auto band=[&](double k){return p*cos(k)+(1-p)*cos(2*k);};
   double u=band(k),v=band(k+q),D=.5*sq(u-v),V=1-.5*z*(u+v);
   h+=big?-D/(V+s*D):s*V/(s*s*V+D);
 }
 return h/N;
}
int main(){
 int n=0;
 double worst=0.;
 for(bool big:{false,true})
 for(double p:{.03125,.3125,.5,.578125,.6875,.828125,1.})
 for(double z:{.015625,.625,.96875})
 for(double s:{.0625,.375,1.})
 for(double x:{-.984375,-.5625,.125,.875,.984375}){
   Data<A> a(p,z,s,-1.,big),b(p,z,s,0.,big),c(p,z,s,x,big);
   Root ra,rb,rc;
   if(!root(a,s,big,ra)||!root(b,s,big,rb)||!root(c,s,big,rc))return 1;
   auto first=jet<2>(p,z,s,{-1.,x},{ra,rc},big);
   auto second=jet<3>(p,z,s,{0.,0.,x},{rb,rb,rc},big);
   A u=a.value(ra.t,s,big),v=b.value(rb.t,s,big),w=c.value(rc.t,s,big);
   A r=w-u-(1+x)*first[0][1];
   A t=w-v-x*second[0][1]-x*x*second[0][2];
   if(!r.ok()||!t.ok()||r.lo()>0||r.hi()<0||t.lo()>0||t.hi()<0||max(r.w(),t.w())>1.e-6)return 2;
   worst=max(worst,abs(w.a-angular(p,z,s,x,big)));
   n++;
 }
 printf("%d response and divided-difference checks, maximum quadrature discrepancy %.3g\n",n,worst);
 if(worst>1.e-9)return 3;
 int words=0;
 for(int n=1;n<=12;n++){
   for(int b=0;b<(1<<n);b++){
     auto spin=[&](int i){return 2*((b>>(i%n))&1)-1;};
     int one=0,two=0;
     for(int i=0;i<n;i++){
       one+=(spin(i)+spin(i+1))*(spin(i)+spin(i+n-1));
       two+=(spin(i)+spin(i+1))*(spin(i)+spin(i+3));
     }
     if(one<0||two<0)return 4;
     words++;
   }
 }
 printf("%d binary words checked\n",words);
}

