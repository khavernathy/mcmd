#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <vector>

// Minimum-image displacement between two points, given their raw
// displacement d = a - b. Writes {dx, dy, dz, r} into out.
//
// Arithmetic is done in the same order as the original loops so results are
// bit-for-bit unchanged. lrint() rounds half-to-even like rint() but compiles
// to a single cvtsd2si instruction even without SSE4.1, which made rint()
// the most expensive line in the pair loops.
static inline void minimum_image(const System& system, const double d[3], double out[4]) {
    const double(*rb)[3] = system.pbc.reciprocal_basis;
    const double(*b)[3] = system.pbc.basis;
    double img[3], di[3];

    // fractional image counts from the reciprocal basis
    for (int p = 0; p < 3; p++)
        img[p] = (double)lrint(rb[0][p] * d[0] + rb[1][p] * d[1] + rb[2][p] * d[2]);

    // displacement corrected by whole box vectors
    for (int p = 0; p < 3; p++) di[p] = d[p] - (b[0][p] * img[0] + b[1][p] * img[1] + b[2][p] * img[2]);

    const double ri = sqrt(di[0] * di[0] + di[1] * di[1] + di[2] * di[2]);
    if (ri != ri) {  // NaN guard (only reachable with non-finite coordinates)
        for (int p = 0; p < 3; p++) out[p] = d[p];
        out[3] = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    } else {
        for (int p = 0; p < 3; p++) out[p] = di[p];
        out[3] = ri;
    }
}

// Displacement a - c and distance between two positions, minimum image when
// the system is periodic. Writes {dx, dy, dz, r} into out.
static inline void pair_distance(const System& system, const double* a, const double* c, double out[4]) {
    const double d[3] = {a[0] - c[0], a[1] - c[1], a[2] - c[2]};
    if (system.constants.all_pbc) {
        minimum_image(system, d, out);
    } else {
        for (int p = 0; p < 3; p++) out[p] = d[p];
        out[3] = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    }
}

// Displacement and distance between atom j of molecule i and atom l of
// molecule k (minimum image if PBC is on). Returns {dx, dy, dz, r}.
// NOTE: the result lives in a static buffer that the next call overwrites.
inline double* getDistanceXYZ(System& system, int i, int j, int k, int l) {
    static double output[4];
    pair_distance(system, system.molecules[i].atoms[j].pos, system.molecules[k].atoms[l].pos, output);
    return output;
}

// Same as getDistanceXYZ but for two arbitrary points; pbcflag selects
// minimum-image. Uses its own static buffer.
double* getR(System& system, double* com1, double* com2, int pbcflag) {
    static double output[4];
    const double d[3] = {com1[0] - com2[0], com1[1] - com2[1], com1[2] - com2[2]};

    if (pbcflag) {
        minimum_image(system, d, output);
    } else {
        for (int p = 0; p < 3; p++) output[p] = d[p];
        output[3] = sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    }
    return output;
}
