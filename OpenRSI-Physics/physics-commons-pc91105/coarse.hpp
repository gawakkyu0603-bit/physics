// Auxiliary lower bounds at the angular endpoints and near a double root.
#pragma once
#include "core.hpp"
double coarse(A p,A s,A x,bool big,Data<A>& d){
 double bound=-INFINITY;
 auto keep=[&](A y){bound=max(bound,y.lo());};
 A dx=A(1.)-x.lo(),ex=A(1.)+x.hi(), l=s.lo(),L=s.hi(),P=p.hi(),m=p.lo();
 if(x.hi()<=-.875 && P.a<.125){
    A K=2.*max((4.*P).hi(),(20.*ex).hi());
    keep(big?-.5*K:1./sqrt(L*L+K));
 }
 if(x.lo()>=.5){
   A K=2.*dx*(P*P+8.*square(1.-m));
   keep(big?-K:l/(L*L+K));
   if(!big&&P.a<.25)keep(.31/sqrt(square(L)+8.*dx));
   if(!big&&m.a>0)keep(.5/sqrt(square(L)+dx*square(P+4.*(1.-m))/m));
 }
 if(!big&&d.f.lo()>0&&d.C.lo()>0&&d.j.hi()<1.e4){
   double plo=max(0.,d.P.lo()),phi=d.P.hi(),qlo=max(0.,d.Q.lo()),qhi=d.Q.hi();
   auto t=[&](bool high){
     double a=high?phi:plo,b=high?qhi:qlo,
      f=high?d.f.hi():d.f.lo(),j=high?d.j.hi():max(0.,d.j.lo()),
      c=high?d.C.hi():d.C.lo(),R=high?d.R.hi():max(0.,d.R.lo()),k=high?L.a:max(0.,l.a);
     double u=max(a,b),v=1.e12;
     for(int i=0;i<85;i++){
       double y=.5*(u+v),r=a/y;
       if((1.-r)*sqrt(y-b)>k*(f+r*j+sqrt(c+r*R)))v=y;else u=y;
     }
     // Validate the proposed bracket by enclosing the endpoint residual.
     double y=high?v*(1+1.e-8):u*(1-1.e-8);
     if(!(y>max(a,b)))return high?1.e12:max(a,b);
     A r=A(a)/A(y);
     A residual=(1.-r)*sqrt(A(y)-b)-k*(A(f)+r*j+sqrt(A(c)+r*R));
     if(high)return residual.lo()>0.?y:1.e12;
     return residual.hi()<0.?y:max(a,b);
   };
   double tl=t(false),th=t(true);
   if(tl>1.e-7&&th<1.e6){
     A rlo=A(plo)/th,rhi=min(1.,(A(phi)/tl).hi()),vhi=1.-A(qlo)/th;
     A W=sqrt(d.C.lo()+rlo*max(0.,d.R.lo()));
     A F=d.f.lo()+rlo*max(0.,d.j.lo())+W;
     A M=1.-rlo;
     A D=M/F+rhi*vhi*square(1.+M*d.j.hi()/F)/W;
     keep(1./(sqrt(A(th))*D));
   }
 }
 return bound;
}
