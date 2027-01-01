// The two dispersion stages of this port (dispersion.blood, LGPL >= 3), rewritten in C++ step by step with the same
// method and structure, to compare the languages. Only for designs with one coefficient per group of samples.
//
// Usage: dispersion COUNTS.tsv BLOOD_OUTPUT REPEATS; run.sh makes BLOOD_OUTPUT. Prints milliseconds for each stage and
// compares every gene with Blood's answers.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using std::size_t;
using Vec = std::vector<double>;
#define INLINE inline __attribute__((always_inline))
#define R __restrict

// ---- vector.blood
constexpr double HALF_LN_TWO_PI = 0.9189385332046727;
INLINE double as_double(uint64_t b) { double d; std::memcpy(&d, &b, 8); return d; }
INLINE uint64_t as_bits(double d) { uint64_t b; std::memcpy(&b, &d, 8); return b; }
INLINE double ln(double x) {
    uint64_t bits = as_bits(x) + 0x00095F619980C433;
    double k = as_double((bits >> 52) | 0x4330000000000000) - 4503599627371519.0;
    double m = as_double((bits & 0x000FFFFFFFFFFFFF) + 0x3FE6A09E667F3BCD);
    double f = m - 1.0, s = f / (2.0 + f), z = s * s;
    double r = z * (0.6666666666666735130 + z * (0.3999999999940941908 + z * (0.2857142874366239149
        + z * (0.2222219843214978396 + z * (0.1818357216161805012 + z * (0.1531383769920937332 + z * 0.1479819860511658591))))));
    double h = 0.5 * f * f;
    return k * 0.693147180369123816490 - ((h - (s * (h + r) + k * 0.000000000190821492927058770002)) - f);
}
INLINE double log1p_(double x) { double w = 1.0 + x; return ln(w) + (x - (w - 1.0)) / w; }
INLINE double lgamma_(double x) {
    double product = x * (x + 1.0) * (x + 2.0) * (x + 3.0) * (x + 4.0) * (x + 5.0) * (x + 6.0) * (x + 7.0);
    double z = x + 8.0, r = 1.0 / z, r2 = r * r;
    double tail = r * (1.0 / 12.0 - r2 * (1.0 / 360.0 - r2 * (1.0 / 1260.0 - r2 * (1.0 / 1680.0
        - r2 * (1.0 / 1188.0 - r2 * (691.0 / 360360.0 - r2 / 156.0))))));
    return HALF_LN_TWO_PI + (z - 0.5) * ln(z) - z + tail - ln(product);
}
INLINE double digamma_(double x) {
    double product = x, slope = 1.0;
#define STEP(k) slope = slope * (x + k) + product; product = product * (x + k);
    STEP(1.0) STEP(2.0) STEP(3.0) STEP(4.0) STEP(5.0) STEP(6.0) STEP(7.0)
#undef STEP
    double z = x + 8.0, r = 1.0 / z, r2 = r * r;
    double tail = r2 * (1.0 / 12.0 - r2 * (1.0 / 120.0 - r2 * (1.0 / 252.0 - r2 * (1.0 / 240.0
        - r2 * (1.0 / 132.0 - r2 * (691.0 / 32760.0 - r2 / 12.0))))));
    return ln(z) - 0.5 * r - tail - slope / product;
}
typedef double Four __attribute__((vector_size(32), aligned(8)));
static double sum(const double *v, size_t n) {
    Four four = {0, 0, 0, 0};
    size_t whole = n / 4;
    for (size_t i = 0; i < whole; i++) four += *reinterpret_cast<const Four *>(v + 4 * i);
    double total = four[0] + four[1] + four[2] + four[3];
    for (size_t i = 4 * whole; i < n; i++) total += v[i];
    return total;
}
// special.blood: the careful version, for the grid search.
static double careful_lgamma(double x) {
    if (std::isnan(x) || x < 0.0) return NAN;
    if (x == 0.0 || std::isinf(x)) return INFINITY;
    if (x == 1.0 || x == 2.0) return 0.0;
    double z = x, product = 1.0;
    while (z < 10.0) { product *= z; z += 1.0; }
    double r = 1.0 / z, r2 = r * r;
    double tail = r * (1.0 / 12.0 - r2 * (1.0 / 360.0 - r2 * (1.0 / 1260.0 - r2 * (1.0 / 1680.0
        - r2 * (1.0 / 1188.0 - r2 * (691.0 / 360360.0 - r2 / 156.0))))));
    double series = HALF_LN_TWO_PI + (z - 0.5) * std::log(z) - z + tail;
    return series - std::log(product);
}

// ---- design.blood
struct Design { size_t n, p, cells; double log_det; Vec q, cell_q; std::vector<uint64_t> cell_of; };
static Vec cell_sums(const Design &d, const Vec &v) {
    Vec out(d.cells, 0.0);
    for (size_t i = 0; i < d.n; i++) out[d.cell_of[i]] += v[i];
    return out;
}
static Vec project(const Design &d, const Vec &v) {
    Vec sums = cell_sums(d, v), out(d.p, 0.0);
    for (size_t c = 0; c < d.cells; c++) for (size_t j = 0; j < d.p; j++) out[j] += d.cell_q[c * d.p + j] * sums[c];
    return out;
}
static Vec weighted(const Design &d, const Vec &w) {
    size_t p = d.p;
    Vec sums = cell_sums(d, w), out(p * p, 0.0);
    for (size_t c = 0; c < d.cells; c++) for (size_t j = 0; j < p; j++) {
        double wq = sums[c] * d.cell_q[c * p + j];
        for (size_t k = 0; k <= j; k++) out[j * p + k] += wq * d.cell_q[c * p + k];
    }
    for (size_t j = 0; j < p; j++) for (size_t k = 0; k < j; k++) out[k * p + j] = out[j * p + k];
    return out;
}
static Vec cholesky(const Vec &a, size_t p) {
    Vec l(p * p, 0.0);
    for (size_t j = 0; j < p; j++) for (size_t i = j; i < p; i++) {
        double s = a[i * p + j];
        for (size_t k = 0; k < j; k++) s -= l[i * p + k] * l[j * p + k];
        l[i * p + j] = i == j ? std::sqrt(s) : s / l[j * p + j];
    }
    return l;
}
static Vec cholesky_solve(const Vec &l, const Vec &b) {
    size_t p = b.size();
    Vec z = b;
    for (size_t i = 0; i < p; i++) {
        for (size_t k = 0; k < i; k++) z[i] -= l[i * p + k] * z[k];
        z[i] /= l[i * p + i];
    }
    for (size_t i = p; i-- > 0;) {
        for (size_t k = i + 1; k < p; k++) z[i] -= l[k * p + i] * z[k];
        z[i] /= l[i * p + i];
    }
    return z;
}
static Vec cholesky_inverse(const Vec &l, size_t p) {
    Vec out(p * p, 0.0);
    for (size_t j = 0; j < p; j++) {
        Vec unit(p, 0.0);
        unit[j] = 1.0;
        Vec z = cholesky_solve(l, unit);
        for (size_t i = 0; i < p; i++) out[i * p + j] = z[i];
    }
    return out;
}

// ---- tally.blood
struct Tally { Vec value, times; std::vector<uint64_t> index; };
static Tally tally_of(const Vec &y) {
    constexpr double LARGE = 4096.0;
    double top = 0.0;
    for (double v : y) if (v > top && v < LARGE) top = v;
    std::vector<uint64_t> seen(static_cast<size_t>(top) + 1, 0);
    Tally t;
    t.value.reserve(y.size()); t.times.reserve(y.size()); t.index.reserve(y.size());
    for (double v : y) {
        size_t at = t.value.size();
        if (v < LARGE) {
            size_t k = static_cast<size_t>(v);
            if (seen[k] > 0) at = seen[k] - 1; else seen[k] = at + 1;
        }
        if (at == t.value.size()) { t.value.push_back(v); t.times.push_back(1.0); } else t.times[at] += 1.0;
        t.index.push_back(at);
    }
    return t;
}

// ---- dispersion.blood
constexpr double MIN_DISP = 1e-8, LARGE_SIZE = 20.0;
constexpr uint64_t MAX_ITER = 100, GRID_POINTS = 20;
struct Prior { double mean, variance; };
struct Search { double log_alpha; uint64_t iterations; double first, last; };
struct Work {
    Tally tally;
    Vec part, terms, level, gap, weight, factor;
    explicit Work(const Vec &y) : tally(tally_of(y)), part(tally.value.size()), terms(y.size()), level(tally.value.size()),
        gap(y.size()), weight(y.size()) {}
};
static double max_disp(size_t n) { return std::max(10.0, static_cast<double>(n)); }
INLINE double stirling_rest(double z) {
    double r = 1.0 / (z * z);
    return (1.0 / 12.0 - r * (1.0 / 360.0 - r * (1.0 / 1260.0 - r / 1680.0))) / z;
}
INLINE double stirling_rest_slope(double z) {
    double r = 1.0 / (z * z);
    return -0.5 / z - r * (1.0 / 12.0 - r * (1.0 / 120.0 - r * (1.0 / 252.0 - r / 240.0)));
}
static double level_part(size_t n, const double *R y, const double *R times, double size, double *R level, double *R part) {
    for (size_t i = 0; i < n; i++) level[i] = log1p_(y[i] / size);
    if (size < LARGE_SIZE) {
        double lgamma_size = lgamma_(size), ln_size = ln(size);
        for (size_t i = 0; i < n; i++) part[i] = times[i] * (lgamma_(y[i] + size) - lgamma_size - y[i] * ln_size - (y[i] + size) * level[i]);
    } else {
        double rest = stirling_rest(size);
        for (size_t i = 0; i < n; i++) part[i] = times[i] * (stirling_rest(size + y[i]) - rest - 0.5 * level[i] - y[i]);
    }
    return sum(part, n);
}
static double gap_part(size_t n, const double *R y, const double *R mu, double size, double *R gap, double *R terms) {
    for (size_t i = 0; i < n; i++) {
        double g = log1p_(mu[i] / size) - gap[i];
        gap[i] = g;
        terms[i] = (y[i] + size) * g;
    }
    return sum(terms, n);
}
static double level_slope(size_t n, const double *R y, const double *R times, double size, const double *R level, double *R part) {
    if (size < LARGE_SIZE) {
        double digamma_size = digamma_(size);
        for (size_t i = 0; i < n; i++) part[i] = times[i] * (digamma_size - digamma_(y[i] + size) + level[i]);
    } else {
        double rest = stirling_rest_slope(size);
        for (size_t i = 0; i < n; i++) part[i] = times[i] * (rest - stirling_rest_slope(size + y[i]));
    }
    return sum(part, n);
}
static double gap_slope(size_t n, const double *R y, const double *R mu, double size, const double *R gap, double *R terms) {
    for (size_t i = 0; i < n; i++) terms[i] = gap[i] + (y[i] - mu[i]) / (mu[i] + size);
    return sum(terms, n);
}
static void fill_weights(size_t n, const double *R mu, double alpha, double *R weight) {
    for (size_t i = 0; i < n; i++) weight[i] = 1.0 / (1.0 / mu[i] + alpha);
}
static double adjusted(double likelihood, double log_alpha, double alpha, const double *mu, const Design &d, const Prior *prior, Work &w) {
    fill_weights(d.n, mu, alpha, w.weight.data());
    Vec l = cholesky(weighted(d, w.weight), d.p);
    double log_det = d.log_det;
    for (size_t j = 0; j < d.p; j++) log_det += 2.0 * std::log(l[j * d.p + j]);
    double result = likelihood - 0.5 * log_det;
    if (prior) {
        double off = log_alpha - prior->mean;
        result -= 0.5 * off * off / prior->variance;
    }
    w.factor = std::move(l);
    return result;
}
static double log_posterior(double log_alpha, const Vec &y, const double *mu, const Design &d, const Prior *prior, Work &w) {
    double alpha = std::exp(log_alpha), size = 1.0 / alpha;
    double likelihood = level_part(w.part.size(), w.tally.value.data(), w.tally.times.data(), size, w.level.data(), w.part.data());
    for (size_t i = 0; i < d.n; i++) w.gap[i] = w.level[w.tally.index[i]];
    likelihood -= gap_part(d.n, y.data(), mu, size, w.gap.data(), w.terms.data());
    return adjusted(likelihood, log_alpha, alpha, mu, d, prior, w);
}
static double plain_log_posterior(double log_alpha, const Vec &y, const double *mu, const Design &d, const Prior *prior, Work &w) {
    double alpha = std::exp(log_alpha), size = 1.0 / alpha, lgamma_size = careful_lgamma(size), likelihood = 0.0;
    for (size_t i = 0; i < d.n; i++)
        likelihood += careful_lgamma(y[i] + size) - lgamma_size - y[i] * std::log(mu[i] + size) - size * std::log(1.0 + mu[i] / size);
    return adjusted(likelihood, log_alpha, alpha, mu, d, prior, w);
}
static double log_posterior_slope(double log_alpha, const Vec &y, const double *mu, const Design &d, const Prior *prior, Work &w) {
    double alpha = std::exp(log_alpha), size = 1.0 / alpha;
    double s = level_slope(w.part.size(), w.tally.value.data(), w.tally.times.data(), size, w.level.data(), w.part.data())
        + gap_slope(d.n, y.data(), mu, size, w.gap.data(), w.terms.data());
    Vec inverse = cholesky_inverse(w.factor, d.p);
    for (size_t i = 0; i < d.n; i++) w.terms[i] = -w.weight[i] * w.weight[i];
    Vec change = weighted(d, w.terms);
    double ratio = 0.0;
    for (size_t k = 0; k < inverse.size(); k++) ratio += inverse[k] * change[k];
    double result = (s / (alpha * alpha) - 0.5 * ratio) * alpha;
    if (prior) result -= (log_alpha - prior->mean) / prior->variance;
    return result;
}
static Search search(double start, const Vec &y, const double *mu, const Design &d, const Prior *prior) {
    Work w(y);
    double floor = std::log(MIN_DISP / 10.0), a = start;
    double lp = log_posterior(a, y, mu, d, prior, w), slope = log_posterior_slope(a, y, mu, d, prior, w);
    double first = lp, step = 1.0;
    uint64_t iterations = 0, accepted = 0;
    while (iterations < MAX_ITER) {
        iterations++;
        double proposed = a + step * slope;
        if (proposed < -30.0) step = (-30.0 - a) / slope;
        if (proposed > 10.0) step = (10.0 - a) / slope;
        double next = a + step * slope, lp_next = log_posterior(next, y, mu, d, prior, w);
        if (-lp_next <= -lp - step * 0.0001 * (slope * slope)) {
            accepted++;
            a = next;
            double change = lp_next - lp;
            if (change < 0.000001) { lp = lp_next; break; }
            if (a < floor) break;
            lp = lp_next;
            slope = log_posterior_slope(a, y, mu, d, prior, w);
            step = std::min(step * 1.1, 1.0);
            if (accepted % 5 == 0) step /= 2.0;
        } else step /= 2.0;
    }
    return {a, iterations, first, lp};
}
static double best_on_grid(double lo, double hi, const Vec &y, const double *mu, const Design &d, const Prior *prior) {
    double step = (hi - lo) / (GRID_POINTS - 1), best = lo, best_lp = -INFINITY;
    Work w(y);
    for (uint64_t t = 0; t < GRID_POINTS; t++) {
        double a = lo + t * step, lp = plain_log_posterior(a, y, mu, d, prior, w);
        if (lp > best_lp) { best = a; best_lp = lp; }
    }
    return best;
}
static double grid_search(const Vec &y, const double *mu, const Design &d, const Prior *prior) {
    double lo = std::log(MIN_DISP), hi = std::log(max_disp(d.n)), delta = (hi - lo) / (GRID_POINTS - 1);
    double coarse = best_on_grid(lo, hi, y, mu, d, prior);
    return std::exp(best_on_grid(coarse - delta, coarse + delta, y, mu, d, prior));
}

struct Stage { Vec dispersion; std::vector<uint64_t> iterations; std::vector<Vec> mu; };
constexpr size_t BLOCK = 64;

static Stage gene_wise(const std::vector<uint64_t> &counts, size_t genes, const Vec &factors, const Design &d) {
    size_t n = d.n;
    double top = max_disp(n), inverse_factor = 0.0;
    for (double f : factors) inverse_factor += 1.0 / f;
    inverse_factor /= n;
    Stage out;
    Vec y(n), normal(n), mu(n);
    for (size_t g = 0; g < genes; g++) {
        if (g % BLOCK == 0) { out.mu.emplace_back(); out.mu.back().reserve(BLOCK * n); }
        Vec &all_mu = out.mu.back();
        double total = 0.0;
        for (size_t i = 0; i < n; i++) {
            y[i] = static_cast<double>(counts[g * n + i]);
            normal[i] = y[i] / factors[i];
            total += normal[i];
        }
        double mean = total / n;
        if (total == 0.0) {
            out.dispersion.push_back(NAN);
            out.iterations.push_back(0);
            for (size_t i = 0; i < n; i++) all_mu.push_back(NAN);
            continue;
        }
        Vec fitted(n, 0.0), gamma = project(d, normal);
        for (size_t i = 0; i < n; i++) for (size_t j = 0; j < d.p; j++) fitted[i] += d.q[i * d.p + j] * gamma[j];
        double variance = 0.0, rough = 0.0;
        for (size_t i = 0; i < n; i++) {
            variance += (normal[i] - mean) * (normal[i] - mean);
            double m = std::max(1.0, fitted[i]);
            rough += ((normal[i] - m) * (normal[i] - m) - m) / (m * m);
        }
        variance /= n - 1;
        rough = std::max(rough / (n - d.p), 0.0);
        double moments = (variance - inverse_factor * mean) / (mean * mean);
        double start = std::min(std::max(MIN_DISP, std::min(rough, moments)), top);
        for (size_t i = 0; i < n; i++) mu[i] = std::max(0.5, fitted[i] * factors[i]);
        Search s = search(std::log(start), y, mu.data(), d, nullptr);
        double estimate = std::min(std::exp(s.log_alpha), top);
        if (s.last < s.first + std::fabs(s.first) / 1000000.0) estimate = start;
        bool settled = s.iterations < MAX_ITER && s.iterations != 1;
        if (!settled && estimate > MIN_DISP * 10.0) estimate = grid_search(y, mu.data(), d, nullptr);
        out.dispersion.push_back(std::min(std::max(estimate, MIN_DISP), top));
        out.iterations.push_back(s.iterations);
        for (size_t i = 0; i < n; i++) all_mu.push_back(mu[i]);
    }
    return out;
}
static Stage shrink(const std::vector<uint64_t> &counts, size_t genes, const Design &d, const Stage &own, const Vec &fitted, double variance) {
    size_t n = d.n;
    double top = max_disp(n);
    Stage out;
    Vec y(n);
    for (size_t g = 0; g < genes; g++) {
        if (std::isnan(own.dispersion[g])) { out.dispersion.push_back(NAN); out.iterations.push_back(0); continue; }
        for (size_t i = 0; i < n; i++) y[i] = static_cast<double>(counts[g * n + i]);
        const double *mu = own.mu[g / BLOCK].data() + (g % BLOCK) * n;
        Prior prior{std::log(fitted[g]), variance};
        double start = own.dispersion[g] > 0.1 * fitted[g] ? own.dispersion[g] : fitted[g];
        Search s = search(std::log(start), y, mu, d, &prior);
        double map = s.iterations < MAX_ITER ? std::exp(s.log_alpha) : grid_search(y, mu, d, &prior);
        out.dispersion.push_back(std::min(std::max(map, MIN_DISP), top));
        out.iterations.push_back(s.iterations);
    }
    return out;
}

static double number(std::istream &in) { std::string s; in >> s; return std::strtod(s.c_str(), nullptr); }
static void compare(const char *stage, const Stage &mine, const Vec &want, const std::vector<uint64_t> &steps) {
    double worst = 0.0;
    size_t off = 0, paths = 0;
    for (size_t g = 0; g < want.size(); g++) {
        if (std::isnan(want[g]) != std::isnan(mine.dispersion[g])) { std::fprintf(stderr, "%s: gene %zu missing in one\n", stage, g); std::exit(1); }
        if (std::isnan(want[g])) continue;
        double diff = std::fabs(mine.dispersion[g] / want[g] - 1.0);
        worst = std::max(worst, diff);
        off += diff > 1e-6;
        paths += steps[g] != mine.iterations[g];
    }
    std::printf("%s: largest relative difference %.1e; %zu of %zu genes off by more than 1e-6; %zu took another number of steps\n",
        stage, worst, off, want.size(), paths);
}

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    std::ifstream in(argv[2]);
    Design d;
    size_t genes;
    in >> d.n >> d.p >> d.cells >> genes;
    d.log_det = number(in);
    double prior_variance = number(in);
    number(in);
    if (!in) { std::fprintf(stderr, "cannot read %s\n", argv[2]); return 1; }
    if (d.cells != d.p) { std::fprintf(stderr, "this design needs a model fit first, which is not written in C++\n"); return 2; }
    Vec factors, fitted, own, map;
    for (size_t i = 0; i < d.n; i++) factors.push_back(number(in));
    for (size_t i = 0; i < d.n * d.p; i++) d.q.push_back(number(in));
    for (size_t i = 0; i < d.cells * d.p; i++) d.cell_q.push_back(number(in));
    for (size_t i = 0; i < d.n; i++) { uint64_t c; in >> c; d.cell_of.push_back(c); }
    std::vector<uint64_t> own_steps, map_steps;
    for (size_t g = 0; g < genes; g++) {
        uint64_t k;
        fitted.push_back(number(in)); own.push_back(number(in)); in >> k; own_steps.push_back(k);
        map.push_back(number(in)); in >> k; map_steps.push_back(k);
    }
    std::vector<uint64_t> counts;
    std::ifstream table(argv[1]);
    std::string line, cell;
    std::getline(table, line);
    while (std::getline(table, line)) {
        std::istringstream cells(line);
        std::getline(cells, cell, '\t');
        while (std::getline(cells, cell, '\t')) counts.push_back(std::strtoull(cell.c_str(), nullptr, 10));
    }
    if (!in || counts.size() != genes * d.n) { std::fprintf(stderr, "the files do not fit together\n"); return 1; }
    Stage a = gene_wise(counts, genes, factors, d), b = shrink(counts, genes, d, a, fitted, prior_variance);
    for (int r = std::atoi(argv[3]); r > 0; r--) {
        auto t0 = std::chrono::steady_clock::now();
        a = gene_wise(counts, genes, factors, d);
        auto t1 = std::chrono::steady_clock::now();
        b = shrink(counts, genes, d, a, fitted, prior_variance);
        auto t2 = std::chrono::steady_clock::now();
        std::fprintf(stderr, "c++\t%.3f\t%.3f\n", std::chrono::duration<double, std::milli>(t1 - t0).count(), std::chrono::duration<double, std::milli>(t2 - t1).count());
    }
    compare("gene by gene", a, own, own_steps);
    compare("with the trend", b, map, map_steps);
}
