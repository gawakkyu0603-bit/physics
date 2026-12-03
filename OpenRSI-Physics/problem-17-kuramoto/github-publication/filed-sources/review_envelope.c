/* Independent 100-bit Arb certificate. Work with the cumulative angular budget
   and individual cosine balls, rather than analytic Dirichlet-kernel formulas. */
#include <flint/arb.h>
#include <flint/fmpq.h>
#include <assert.h>
#include <math.h>
#include <stdio.h>

int main(void){
    const long precision=100;arb_t bank,cosine,benefit,v,u;fmpq_t arg;arf_t upper;
    arb_init(bank);arb_init(cosine);arb_init(benefit);arb_init(v);arb_init(u);fmpq_init(arg);arf_init(upper);
    long cases=0,ties=0,extras=0,nonparity_bad=0;int degree=0,denominator=1;
    for(int m=5;m<=4000;m++){
        arb_zero(bank);double dsum=0;int b;
        for(b=1;b<=m/2;b++){
            fmpq_set_si(arg,2*b,m);arb_cos_pi_fmpq(cosine,arg,precision);
            arb_neg(v,cosine);arb_add_ui(v,v,1,precision);arb_mul(benefit,cosine,v,precision);
            double c=cos(2*acos(-1.)*b/m);dsum+=c*(1-c);
            if(dsum<=0 && 4*b>m)break;
            arb_add(bank,bank,benefit,precision);
        }
        assert(b<=m/2 && arb_is_negative(benefit));
        /* Fractional contribution at the cutoff. At an exactly zero balance either
           adjacent cutoff is a valid dual test; only negativity of its cost matters. */
        arb_div(v,bank,benefit,precision);arb_mul_2exp_si(v,v,1);arb_neg(v,v);arb_add_ui(u,v,2*b-1,precision);
        for(int k=1;k<=4000/m;k++){
            int n=m*k;arb_mul_ui(v,u,k,precision);arb_get_ubound_arf(upper,v,precision);
            int before=(int)arf_get_si(upper,ARF_RND_CEIL)-2;
            int d=before;if(m==19)d-=((d-(k-1))&1);
            if((long)before*3823>(long)2614*(n-1)){
                assert(m==19);nonparity_bad++;printf("before parity m=%d k=%d d=%d\n",m,k,before);
            }
            assert((long)d*3823<=(long)2614*(n-1));
            if((long)d*denominator>(long)degree*(n-1)){degree=d;denominator=n-1;}
            if((long)d*3823==(long)2614*(n-1)){assert(m==16 && k==239);ties++;}
            if(d<before)extras++;
            cases++;
        }
    }
    printf("pairs %ld, maximum %d/%d, ties %ld, m19 parity sharpenings %ld, failures before parity %ld\n",cases,degree,denominator,ties,extras,nonparity_bad);
    assert(cases==25472 && degree==2614 && denominator==3823 && ties==1);
    return 0;
}
