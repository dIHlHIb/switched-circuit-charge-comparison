// Proves one row of the table: every state in the start set, under every
// disturbance with at most B fC of absolute charge per node in every sliding
// 10 ps, keeps both node deviations below VDD/2 for all time. See PROOF.md.
//
//   check supply_mV offset_mV B_fC step_V grid_lo_V grid_hi_V directions links
//         dump_prefix|- rate_per_ps...
//
// Exit 0: B proved and 1.01 B rejected. 3: B proved, 1.01 B also accepted.
// Any other status: not proved.
#include "proof.hpp"
#include "start.hpp"
static void dump(const std::string& prefix, Grid& z, Chart& g, const Set& p, double b) {
    FILE* f = fopen((prefix + ".grid").c_str(), "wb");
    require(f != nullptr, "cannot write dump");
    double h[8] = {(double)z.n, z.V.hi, z.W.hi, z.origin[0], z.origin[1], z.minD, b, 0};
    fwrite(h, 8, 8, f);
    for (int i : {0, 1}) fwrite(&g.initial[i], 8, 2, f);
    for (auto& x : z.x) fwrite(&x, 8, 2, f);
    for (auto& t : z.table) {
        fwrite(t.z, 8, 4, f);
        fwrite(t.f, 8, 4, f);
    }
    require(fclose(f) == 0, "cannot write dump");
    f = fopen((prefix + ".faces").c_str(), "w");
    require(f != nullptr, "cannot write dump");
    for (auto& q : p) fprintf(f, "%.17g %.17g %.17g %.17g %.17g\n", q.a, q.b, q.l, q.k, q.cap);
    require(fclose(f) == 0, "cannot write dump");
}
static int run(int argc, char** argv) {
    int supply = atoi(argv[1]), offset = atoi(argv[2]);
    double b = atof(argv[3]), step = atof(argv[4]), lo = atof(argv[5]), hi = atof(argv[6]);
    int directions = atoi(argv[7]), links = atoi(argv[8]);
    std::string prefix = argv[9];
    vector<double> rates;
    for (int i = 10; i < argc; i++) rates.push_back(atof(argv[i]));
    require(supply > 0 && offset >= 0 && b > 0 && step > 0 && lo < 0 && hi > 0 && directions > 0, "arguments");
    for (double l : rates) require(l > 0, "rate");
    printf("row: VDD %d mV, offsets +-%d mV, B %.9g fC per node per 10 ps\n", supply, offset, b);
    Grid z(supply, offset);
    B ini[2];
    if (!init(z, ini)) {
        puts("NOT PROVED: no start set");
        return 1;
    }
    if (z.W.hi > 0) z.cacheStep = step;
    for (int i : {0, 1}) require(ini[i].mag() < hi && ini[i].mag() < -lo, "start set leaves grid");
    z.build(lo, hi, step, ini, z.W.hi > 0);
    Chart g(z);
    Set p = family(directions, rates, links);
    if (!propose(g, p, b) || !audit(g, p, b)) {
        puts("NOT PROVED: no barrier for this B");
        return 1;
    }
    printf("PROVED %.9g fC (%d mV, +-%d mV)\n", b, supply, offset);
    if (prefix != "-") dump(prefix, z, g, p, b);
    double more = b * 1.01;
    bool same = audit(g, p, more, false);
    bool other = propose(g, p, more) && audit(g, p, more, false);
    printf("B raised by 1%% (%.9g fC): same faces %s, new search %s\n", more,
           same ? "ACCEPTED" : "rejected", other ? "ACCEPTED" : "rejected");
    stats("done");
    return same || other ? 3 : 0;
}
int main(int argc, char** argv) {
    if (argc < 11) {
        fprintf(stderr, "usage: check supply_mV offset_mV B_fC step lo hi directions links dump|- rates...\n");
        return 2;
    }
    try {
        return run(argc, argv);
    } catch (std::exception& e) {
        printf("NOT PROVED: %s\n", e.what());
        return 1;
    }
}
