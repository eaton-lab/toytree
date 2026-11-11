/* Experimental spectral likelihood point; unresolved cancellation is delegated
   back to ToyTree's existing positive-state calculation. No fast-math or FMA. */
#include <math.h>
#include <stdint.h>

int evaluate(double length, int k, int m, double nsites,
             const double *restrict coeff, const double *restrict scales,
             const double *restrict rates, const double *restrict weights,
             const double *restrict eigen, const int64_t *restrict counts,
             const uint8_t *restrict unknown, double *restrict result) {
    double decay[k][4], r[k][4], lw[k];
    double logs[k], first[k], second[k];
    double total=0.0, grad=0.0, hess=0.0;
    for(int c=0;c<k;c++) {
        lw[c]=log(weights[c]);
        for(int i=0;i<4;i++) {
            r[c][i]=rates[c]*eigen[i];
            decay[c][i]=exp(length*r[c][i]);
        }
    }
    for(int s=0;s<m;s++) {
        if(unknown[s]) continue;
        double maximum=-INFINITY;
        for(int c=0;c<k;c++) {
            const double *x=coeff+((int64_t)c*m+s)*4;
            double p=0.0,a=0.0,b=0.0,absolute=0.0;
            for(int i=0;i<4;i++) {
                double v=x[i]*decay[c][i];
                p+=v;
                a+=v*r[c][i];
                b+=v*r[c][i]*r[c][i];
                absolute+=fabs(v);
            }
            if(p<=1e-8*absolute || !isfinite(p)) return 1;
            logs[c]=scales[(int64_t)c*m+s]+log(p)+lw[c];
            first[c]=a/p;
            second[c]=b/p;
            if(logs[c]>maximum) maximum=logs[c];
        }
        if(!isfinite(maximum)) return 1;
        if(k==1) {
            total+=counts[s]*logs[0];
            grad+=counts[s]*first[0];
            hess+=counts[s]*(second[0]-first[0]*first[0]);
        } else {
            double denom=0.0,g=0.0,h=0.0;
            for(int c=0;c<k;c++) {
                double w=exp(logs[c]-maximum);
                denom+=w;
                g+=w*first[c];
                h+=w*second[c];
            }
            g/=denom;
            total+=counts[s]*(maximum+log(denom));
            grad+=counts[s]*g;
            hess+=counts[s]*(h/denom-g*g);
        }
    }
    result[0]=-total/nsites;
    result[1]=-grad/nsites;
    result[2]=-hess/nsites;
    return 0;
}
