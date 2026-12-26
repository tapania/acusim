#pragma once
#include <cmath>
#include <numbers>
#include <vector>

namespace acusim::quadrature {
// Gauss-Legendre on [0,1].
struct Rule {
    std::vector<double> x,w;
    explicit Rule(int n):x(n),w(n) {
        for(int i=0;i<(n+1)/2;++i) {
            double z=std::cos(std::numbers::pi*(i+.75)/(n+.5)),dp=0;
            for(int step=0;step<16;++step) {
                double a=1,b=z;
                for(int l=2;l<=n;++l) {
                    double p=((2*l-1)*z*b-(l-1)*a)/l;
                    a=b; b=p;
                }
                dp=n*(z*b-a)/(z*z-1);
                z-=b/dp;
                if(std::abs(b/dp)<2e-16) break;
            }
            x[i]=(1-z)/2; x[n-1-i]=(1+z)/2;
            w[i]=w[n-1-i]=1/((1-z*z)*dp*dp);
        }
    }
};

}
