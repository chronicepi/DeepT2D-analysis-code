#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>

// [[Rcpp::export]]
double interval_concordance(Rcpp::NumericVector left,
                            Rcpp::NumericVector right,
                            Rcpp::NumericVector score) {
    const int n = left.size();
    std::vector<int> by_left(n), events;
    std::iota(by_left.begin(), by_left.end(), 0);
    for (int i = 0; i < n; ++i) {
        if (std::isfinite(right[i])) events.push_back(i);
    }
    if (events.size() < 3) return NA_REAL;
    std::sort(by_left.begin(), by_left.end(), [&](int i, int j) { return left[i] > left[j]; });
    std::sort(events.begin(), events.end(), [&](int i, int j) { return right[i] > right[j]; });
    std::vector<double> values(score.begin(), score.end());
    std::sort(values.begin(), values.end());
    values.erase(std::unique(values.begin(), values.end()), values.end());
    std::vector<int> rank(n);
    for (int i = 0; i < n; ++i) {
        rank[i] = std::lower_bound(values.begin(), values.end(), score[i]) - values.begin() + 1;
    }
    const int m = values.size();
    std::vector<int> tree(m + 1, 0);
    auto prefix = [&](int i) {
        int total = 0;
        for (; i > 0; i -= i & -i) total += tree[i];
        return total;
    };
    int added = 0;
    double concordant = 0, pairs = 0;
    for (int e : events) {
        while (added < n && left[by_left[added]] >= right[e]) {
            for (int i = rank[by_left[added]]; i <= m; i += i & -i) ++tree[i];
            ++added;
        }
        const int below = prefix(rank[e] - 1);
        const int equal = prefix(rank[e]) - below;
        concordant += below + 0.5 * equal;
        pairs += added;
    }
    return pairs > 0 ? concordant / pairs : NA_REAL;
}
