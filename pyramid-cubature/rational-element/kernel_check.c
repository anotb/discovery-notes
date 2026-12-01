#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

void apply6(double *, const double *);
void apply8(double *, const double *);
typedef void (*kernel)(double *, const double *);
static volatile double checksum;
static double geometry[32][15];

static double trial(kernel apply) {
    double start = (double)clock() / CLOCKS_PER_SEC;
    double accum = 0.0;
    for (int i = 0; i < 131072; ++i) {
        double out[25] = {0.0};
        apply(out, geometry[i % 32]);
        accum += out[(i * 7) % 25];
    }
    checksum += accum;
    return (double)clock() / CLOCKS_PER_SEC - start;
}

int main(void) {
    const int vertices[5][3] = {{0,0,0},{1,0,0},{0,1,0},{1,1,0},{0,0,1}};
    double max_error = 0.0;
    for (int k = 0; k < 32; ++k) {
        for (int n = 0; n < 5; ++n) {
            for (int d = 0; d < 3; ++d) {
                double x = (d+1) * 0.2;
                for (int j = 0; j < 3; ++j) {
                    double jac = (d == j ? 1.0 : 0.0) + 0.18*sin(1.0 + 7*k + 3*d + j);
                    x += jac*vertices[n][j];
                }
                geometry[k][3*n+d] = x;
            }
        }
        double six[25] = {0.0}, eight[25] = {0.0};
        apply6(six, geometry[k]); apply8(eight, geometry[k]);
        for (int n = 0; n < 25; ++n) {
            if (!isfinite(six[n]) || !isfinite(eight[n])) return 1;
            max_error = fmax(max_error, fabs(six[n]-eight[n]));
        }
    }
    if (max_error > 1e-12) return 1;
    printf("max_entry_difference,%.17g\n",max_error);
    (void)trial(apply6); (void)trial(apply8);
    puts("paired_block,six_cpu_seconds,eight_cpu_seconds");
    for (int b = 0; b < 21; ++b) {
        double six, eight;
        if (b % 2 == 0) {six=trial(apply6);eight=trial(apply8);}
        else {eight=trial(apply8);six=trial(apply6);}
        printf("%d,%.9f,%.9f\n",b,six,eight);
    }
    return 0;
}
