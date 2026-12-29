// Copyright © 2020 Thomas Nagler
//
// This file is part of the wdm library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory
// or https://github.com/tnagler/wdm/blob/master/LICENSE.

#pragma once

#include "nan_handling.hpp"
#include "random.hpp"
#include "utils.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace wdm {

namespace impl {

//! draws a key for every observation, the order in which `rank(x, weights,
//! "random", seeds)` breaks ties.
//!
//! Within a group of tied values, the observations receive the group's ranks
//! in increasing order of their keys. The keys are a uniformly random
//! permutation, so every group is ordered uniformly at random, independently
//! of the others; and an observation's key depends only on `n` and `seeds`, so
//! a group's order depends only on which observations are in it. Values that
//! gain or lose a tie leave every other group's order as it was.
//! @param n number of observations.
//! @param seeds seeds of the random number generator, as for `rank()`.
//! @return a permutation of `0, ..., n - 1`: observation `i`'s key.
inline std::vector<size_t>
tie_keys(size_t n, std::vector<int> seeds = std::vector<int>())
{
  std::vector<size_t> keys(n);
  std::iota(keys.begin(), keys.end(), 0);
  if (n > 1) {
    random::RandomGenerator generator(seeds);
    random::shuffle(keys, generator);
  }
  return keys;
}

//! many distinct values within one `scale`, which act on the soft rank of an
//! observation through the moments of their offsets from the middle.
struct Crowd
{
  // The offsets d of x_j are at most 1/2 scale. The Taylor series of p_ij in d
  // leaves out at most 2^-25 / 25! max |p^(25)| < 3e-17 after 25 terms, as
  // |He_k(x)| exp(-x^2 / 4) <= 1.09 sqrt(k!) (Cramer) bounds the derivatives of
  // kappa and Phi, and with Leibniz' rule those of kappa * Phi.
  static const size_t terms = 25;

  size_t first, last; // the groups of equal values, up to `last`
  double middle;
  std::vector<size_t> members; // in the order ties are broken in
  std::vector<double> moments; // of the members before each one, then of all

  //! the weight that precedes a value `t` scales above the middle, if a tie
  //! puts `share` of the weight in row `tied` of the moments before it.
  double weight_before(double t, double share, size_t tied) const
  {
    const double* before = &moments[tied * terms];
    const double* all = &moments[moments.size() - terms];
    const double density = 0.39894228040143267794; // 1 / sqrt(2 * pi)
    // the coefficients of kappa, kappa^2, Phi and kappa * Phi, by recurrences
    // that follow from kappa'(x) = -x kappa(x) and Phi' = density * kappa
    double kappa = std::exp(-0.5 * t * t), square = kappa * kappa;
    double phi = 0.5 * std::erfc(-t * 0.70710678118654752440);
    double both = kappa * phi;
    double kappa1 = 0.0, square1 = 0.0, both1 = 0.0; // the preceding ones
    double sum = share * kappa * before[0] + (phi - both) * all[0];
    for (size_t k = 1; k < terms; ++k) {
      const double inv = 1.0 / static_cast<double>(k);
      const double both2 = both1, square2 = square1, kappa2 = kappa1;
      both1 = both;
      square1 = square;
      kappa1 = kappa;
      both = inv * (t * both1 - both2 - density * square1);
      square = 2.0 * inv * (t * square1 - square2);
      kappa = inv * (t * kappa1 - kappa2);
      phi = -density * inv * kappa1;
      sum += share * kappa * before[k] + (phi - both) * all[k];
    }
    return sum;
  }
};

//! adds to ranks by value the parts of `rank()`'s soft ranking that differ
//! from them: the terms between distinct values within `9 * scale` of each
//! other. Exact ties keep the ranks their ties method gave them.
//! @param ranks the ranks by value, softened in place.
//! @param values the values ranked.
//! @param weights the weights, normalized as `rank()` normalizes them.
//! @param perm the order of the values, ties in the order they are broken in.
//! @param keys the observations' keys under `"random"`, else empty.
//! @param nans flags of the missing values, or empty if there are none.
//! @param ties_method as for `rank()`.
//! @param scale the distance below which distinct values are ranked partly as
//!   tied.
inline void
soften_ranks(std::vector<double>& ranks,
             const std::vector<double>& values,
             const std::vector<double>& weights,
             const std::vector<size_t>& perm,
             const std::vector<size_t>& keys,
             const std::vector<double>& nans,
             const std::string& ties_method,
             double scale)
{
  std::vector<size_t> order;
  order.reserve(perm.size());
  for (size_t i : perm) {
    if (nans.empty() || !nans[i]) {
      order.push_back(i);
    }
  }
  // groups of equal values in ascending order, and their cumulated weights
  std::vector<size_t> group;
  std::vector<double> cum(order.size() + 1, 0.0);
  for (size_t k = 0; k < order.size(); ++k) {
    if ((k == 0) || (values[order[k]] != values[order[k - 1]])) {
      group.push_back(k);
    }
    cum[k + 1] = cum[k] + weights[order[k]];
  }
  group.push_back(order.size());
  const size_t n_groups = group.size() - 1;
  auto value = [&](size_t a) { return values[order[group[a]]]; };

  // beyond `reach` scales, both terms of p_ij are exactly 0 or 1 in double
  // precision, which is the ranking by value
  const double reach = 9.0;
  const double inv_sqrt2 = 0.70710678118654752440;
  // the tie order within a group: keys under "random", input order otherwise
  auto before = [&](size_t j, size_t i) {
    return keys.empty() ? (j < i) : (keys[j] < keys[i]);
  };
  const bool by_order = (ties_method == "first") || (ties_method == "random");
  const double share = by_order ? 1.0 : (ties_method == "average") ? 0.5 : 0.0;

  // a series takes about as long as the sum over `crowded` groups
  const size_t crowded = 8;
  std::vector<Crowd> crowds;
  for (size_t a = 0; a + crowded <= n_groups; ++a) {
    if ((value(a + crowded - 1) - value(a)) / scale > 1.0) {
      continue;
    }
    Crowd c;
    c.first = a;
    c.middle = value(a) + 0.5 * scale;
    for (c.last = a + crowded; c.last < n_groups; ++c.last) {
      if ((value(c.last) - value(a)) / scale > 1.0) {
        break;
      }
    }
    c.members.assign(order.begin() + static_cast<std::ptrdiff_t>(group[a]),
                     order.begin() +
                       static_cast<std::ptrdiff_t>(group[c.last]));
    if (by_order) {
      std::sort(c.members.begin(), c.members.end(), before);
    }
    std::vector<double> sum(Crowd::terms, 0.0);
    for (size_t i : c.members) {
      if (by_order) {
        c.moments.insert(c.moments.end(), sum.begin(), sum.end());
      }
      double power = weights[i];
      for (double& s : sum) {
        s += power;
        power *= (values[i] - c.middle) / scale;
      }
    }
    c.moments.insert(c.moments.end(), sum.begin(), sum.end());
    a = c.last - 1;
    crowds.push_back(std::move(c));
  }

  size_t lo = 0, hi = 0, next = 0; // `next` is the first crowd within reach
  for (size_t a = 0; a < n_groups; ++a) {
    const double va = value(a);
    while ((va - value(lo)) / scale > reach) {
      ++lo;
    }
    while ((hi < n_groups) && (value(hi) - va) / scale <= reach) {
      ++hi;
    }
    if (hi == lo + 1) {
      continue; // no other value within reach
    }
    while ((next < crowds.size()) && (crowds[next].last <= lo)) {
      ++next;
    }
    for (size_t k = group[a]; k < group[a + 1]; ++k) {
      const size_t i = order[k];
      double shift = 0.0;
      size_t crowd = next;
      for (size_t b = lo; b < hi; ++b) {
        if ((crowd < crowds.size()) && (b >= crowds[crowd].first)) {
          const Crowd& c = crowds[crowd++];
          b = c.last - 1;
          size_t row = 0;
          if (by_order) {
            row = static_cast<size_t>(
              std::lower_bound(c.members.begin(), c.members.end(), i, before) -
              c.members.begin());
          }
          // the ranking by value counts the lower groups whole, and has the
          // ties with the observation
          const size_t below = std::min(std::max(a, c.first), c.last);
          shift += c.weight_before((va - c.middle) / scale, share, row) -
                   (cum[group[below]] - cum[group[c.first]]);
          if ((a >= c.first) && (a < c.last)) {
            shift -= share * (cum[by_order ? k : group[a + 1]] - cum[group[a]]);
          }
          continue;
        }
        if (b == a) {
          continue;
        }
        const double gs = (va - value(b)) / scale;
        const double kappa = std::exp(-0.5 * gs * gs);
        const double phi = 0.5 * std::erfc(-gs * inv_sqrt2);
        const double whole = cum[group[b + 1]] - cum[group[b]];
        // the weight of group `b` a tie with `i` would rank before it
        double tied = 0.0;
        if (ties_method == "average") {
          tied = 0.5 * whole;
        } else if (ties_method != "min") {
          auto first = order.begin() + static_cast<std::ptrdiff_t>(group[b]);
          auto last = order.begin() + static_cast<std::ptrdiff_t>(group[b + 1]);
          auto pos = std::lower_bound(first, last, i, before);
          tied = cum[static_cast<size_t>(pos - order.begin())] - cum[group[b]];
        }
        // the ranking by value counts a lower group whole, a higher one not
        shift += kappa * tied + (1.0 - kappa) * phi * whole -
                 ((gs > 0.0) ? whole : 0.0);
      }
      ranks[i] += shift;
    }
  }
}

//! computes ranks.
//!
//! With a positive `scale` \f$ s \f$, the ranks move continuously with the
//! data: two distinct values closer than a few multiples of \f$ s \f$ are
//! ranked partly as tied and partly by value. Observation \f$ i \f$ counts
//! as ranked after \f$ j \f$ with weight
//! \f[
//!   p_{ij} = \kappa_{ij} \, t_{ij} + (1 - \kappa_{ij}) \,
//!            \Phi(g_{ij} / s), \qquad
//!   \kappa_{ij} = e^{-g_{ij}^2 / (2 s^2)}, \quad g_{ij} = x_i - x_j,
//! \f]
//! where \f$ t_{ij} \f$ is what a tie between them would give: \f$ 0 \f$
//! under `"min"`, \f$ 1/2 \f$ under `"average"`, and under `"first"` and
//! `"random"` whether \f$ j \f$ comes first in the order they break ties
//! in. Data moving by \f$ \delta \f$ then move a rank by
//! \f$ O(\delta / s) \f$ rather than by a whole step when two values
//! reorder. Exact ties are ranked as with a zero `scale`, and values further
//! apart than about \f$ 9 s \f$ by value alone, so data without such
//! near-ties get the same ranks either way. The scale is in the units of the
//! data.
//! @param x input vector.
//! @param weights (optional), weights for each observation.
//! @param ties_method `"min"` (default) assigns all tied values the minimum
//!   score; `"average"` assigns the average score, `"first"` ranks them in
//!   order of occurance, `"random"` in a uniformly random order, drawn as the
//!   order of the observations' keys (see `tie_keys()`).
//! @param seeds Seeds of the random number generator; if empty (default),
//!   the random number generator is seeded randomly.
//! @param scale the distance \f$ s \f$ below which distinct values are
//!   ranked partly as tied; zero (default) ranks by value alone.
//! @return a vector containing the ranks of each element in `x`.
inline std::vector<double>
rank(std::vector<double> x,
     std::vector<double> weights = std::vector<double>(),
     std::string ties_method = "min",
     std::vector<int> seeds = std::vector<int>(),
     double scale = 0.0)
{
  if ((ties_method != "min") && (ties_method != "average") &&
      (ties_method != "first") && (ties_method != "random"))
    throw std::runtime_error(
      "ties method must be one of 'min', 'average', 'first', 'random'.");
  utils::validate_scale(scale);

  // set default weights if necessary
  size_t n = x.size();
  if (weights.size() == 0)
    weights = std::vector<double>(n, 1.0);

  if (weights.size() != n) {
    throw std::runtime_error("weights and data must have same size.");
  }

  // NaN-handling
  std::vector<double> nans;
  if (utils::any_nan(x)) {
    nans.resize(n, 0);
    for (size_t i = 0; i < n; i++) {
      if (std::isnan(x[i])) {
        x[i] = std::numeric_limits<double>::max();
        nans[i] = 1;
        weights[i] = 0;
      }
    }
  }

  double w_mean =
    utils::sum(weights) / static_cast<double>(n - utils::sum(nans));
  for (auto& w : weights) {
    w = w / w_mean;
  }

  // permutation that brings 'x' in ascending order; under "random", ties are
  // ordered by the observations' keys, which makes the order total, so that
  // no sort algorithm can arrange it differently. Without ties, only the soft
  // ranking needs the keys.
  std::vector<size_t> perm = utils::get_order(x);
  std::vector<size_t> keys;
  if ((ties_method == "random") &&
      ((scale > 0.0) || utils::has_ties(x, perm))) {
    keys = tie_keys(n, seeds);
    utils::order_ties_by_key(perm, x, keys);
  }

  // the values are overwritten by their ranks below
  std::vector<double> values;
  if (scale > 0.0) {
    values = x;
  }

  double w_acc = 0.0, w_batch;
  for (size_t i = 0, reps; i < n; i += reps) {
    // find replications
    reps = 0;
    w_batch = 0.0;
    while ((i + reps < n) && (x[perm[i]] == x[perm[i + reps]]))
      w_batch += weights[perm[i + reps++]];

    // assign min rank
    for (size_t k = 0; k < reps; ++k)
      x[perm[i + k]] = w_acc + weights[perm[i]];

    if (reps > 1) {
      if ((ties_method == "first") || (ties_method == "random")) {
        // break ties by assigning the cumulative weights, in order of
        // appearance ("first") or of the keys ("random"), which is the order
        // of `perm` either way
        double ww = 0.0;
        for (size_t k = 0; k < reps; ++k) {
          ww += weights[perm[i + k]];
          x[perm[i + k]] = w_acc + ww;
        }
      } else if (ties_method == "average") {
        // assign average rank to tied values
        for (size_t k = 0; k < reps; ++k)
          x[perm[i + k]] += (w_batch - weights[perm[i]]) / 2;
      }
    }

    // accumulate weights for current batch
    w_acc += w_batch;
  }

  if (scale > 0.0) {
    soften_ranks(x, values, weights, perm, keys, nans, ties_method, scale);
  }

  if (nans.size() == n) {
    for (size_t i = 0; i < x.size(); i++) {
      if (nans[i]) {
        x[i] = NAN;
      }
    }
  }

  return x;
}

//! computes ranks (such that smallest element has rank 0), assigning average
//! ranks for ties.
//! @param x input vector.
//! @param ties_method `"min"` (default) assigns all tied values the minimum
//!   score; `"average"` assigns the average score; `"max"` assigns the
//!   maximum score, so that a rank is the total weight of the observations
//!   that are less than or equal to the corresponding value.
//! @param weights (optional), weights for each observation.
//! @return a vector containing the ranks of each element in `x`.
inline std::vector<double>
rank0(std::vector<double> x,
      std::vector<double> weights = std::vector<double>(),
      std::string ties_method = "min")
{
  if ((ties_method != "min") && (ties_method != "average") &&
      (ties_method != "max"))
    throw std::runtime_error(
      "ties_method must be either 'min', 'average', or 'max'.");

  // set default weights if necessary
  size_t n = x.size();
  if (weights.size() == 0)
    weights = std::vector<double>(n, 1.0);

  // permutation that brings 'x' in ascending order
  std::vector<size_t> perm = utils::get_order(x);

  double w_acc = 0.0, w_batch;
  for (size_t i = 0, reps; i < n; i += reps) {
    // find replications
    reps = 0;
    w_batch = 0.0;
    while ((i + reps < n) && (x[perm[i]] == x[perm[i + reps]]))
      w_batch += weights[perm[i + reps++]];

    // assign min rank
    for (size_t k = 0; k < reps; ++k)
      x[perm[i + k]] = w_acc;

    // accumulate weights for current batch
    w_acc += w_batch;

    // assign average rank to tied values
    if ((ties_method == "average") && (reps > 1)) {
      std::vector<double> ww(reps);
      for (size_t k = 0; k < reps; ++k)
        ww[k] = weights[perm[i + k]];
      double offset = utils::perm_sum(ww, 2) / w_batch;
      for (size_t k = 0; k < reps; ++k)
        x[perm[i + k]] += offset;
    } else if (ties_method == "max") {
      // w_acc now holds the weight of everything up to and including the batch
      for (size_t k = 0; k < reps; ++k)
        x[perm[i + k]] = w_acc;
    }
  }

  return x;
}

//! computes the bivariate rank of a pair of vectors: for each observation,
//! the (weighted) number of observations whose `x` and `y` are both strictly
//! smaller.
//! @param x first input vector.
//! @param y second input vecotr.
//! @param weights (optional), weights for each observation.
inline std::vector<double>
bivariate_rank(const std::vector<double>& x,
               const std::vector<double>& y,
               std::vector<double> weights = std::vector<double>())
{
  utils::check_sizes(x, y, weights);
  size_t n = x.size();
  if (weights.size() == 0)
    weights = std::vector<double>(n, 1.0);

  // Visit the observations by increasing x, and those with equal x by
  // decreasing y: an observation visited earlier then has a strictly smaller
  // x whenever it has a strictly smaller y.
  std::vector<size_t> order(n);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](size_t i, size_t j) {
    return (x[i] < x[j]) || ((x[i] == x[j]) && (y[i] > y[j]));
  });

  // The distinct values of y in increasing order, and the weight seen so far
  // at each.
  std::vector<double> levels = y;
  std::sort(levels.begin(), levels.end());
  levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
  utils::FenwickTree seen(levels.size());

  std::vector<double> counts(n);
  for (size_t i : order) {
    // Which distinct y-value does this observation have?
    size_t level = static_cast<size_t>(
      std::lower_bound(levels.begin(), levels.end(), y[i]) - levels.begin());
    // How much weight has already been seen at smaller y-values?
    counts[i] = seen.prefix_sum(level);
    // Record this observation at its y-value.
    seen.add(level, weights[i]);
  }

  return counts;
}

//! computes the (weighted) median of a vector.
//! @param x the input vector.
inline double
median(const std::vector<double>& x,
       std::vector<double> weights = std::vector<double>())
{
  utils::check_sizes(x, x, weights);
  size_t n = x.size();

  // sort x and weights in x order
  auto perm = utils::get_order(x);
  auto xx = x;
  auto w = weights;
  for (size_t i = 0; i < n; i++) {
    xx[i] = x[perm[i]];
    if (w.size() > 0)
      w[i] = weights[perm[i]];
  }

  // compute weighted ranks and the "average rank" (corresponds to the
  // median)
  auto ranks = rank0(xx, w, "average");
  if (weights.size() == 0)
    weights = std::vector<double>(n, 1.0);
  double rank_avrg = utils::perm_sum(weights, 2) / utils::sum(weights);

  // weighted median splits data below and above rank_avrg
  size_t i = 0;
  while (ranks[i] < rank_avrg)
    i++;
  if (ranks[i] == rank_avrg)
    return xx[i];
  else
    return 0.5 * (xx[i - 1] + xx[i]);
}
}
}
