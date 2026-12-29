// Copyright © 2020 Thomas Nagler
//
// This file is part of the wdm library and licensed under the terms of
// the MIT license. For a copy, see the LICENSE file in the root directory
// or https://github.com/tnagler/wdm/blob/master/LICENSE.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace wdm {

namespace utils {

inline double
normalCDF(double x)
{
  return std::erfc(-x / std::sqrt(2)) / 2;
}

inline double
linear_interp(const double& x,
              const std::vector<double>& grid,
              const std::vector<double>& values)
{
  // find upper end point of interval
  size_t i = 1;
  while (x > grid[i])
    i++;

  // linear interpolation
  double w = (x - grid[i - 1]) / (grid[i] - grid[i - 1]);
  return (1 - w) * values[i - 1] + w * values[i];
}

inline void
check_sizes(const std::vector<double>& x,
            const std::vector<double>& y,
            const std::vector<double>& weights)
{
  if (y.size() != x.size())
    throw std::runtime_error("x and y must have the same size.");
  if ((weights.size() > 0) && (weights.size() != y.size()))
    throw std::runtime_error("x, y, and weights must have the same size.");
}

//! computes the nth power for all elements in a vector.
//! @param x the inpute vector.
//! @param n the exponent.
//! @return the vector x, but with all elements taken to the power n.
inline std::vector<double>
pow(const std::vector<double>& x, size_t n)
{
  std::vector<double> res(x.size(), 1.0);
  if (n > 0) {
    for (size_t i = 0; i < x.size(); i++) {
      for (size_t j = 0; j < n; j++) {
        res[i] *= x[i];
      }
    }
  }

  return res;
}

//! sums all elements in a vector.
//! @param x the input vector.
inline double
sum(const std::vector<double>& x)
{
  double res = 0.0;
  for (size_t i = 0; i < x.size(); i++)
    res += x[i];
  return res;
}

//! computes the sum of the products of all k-permutations of elements in a
//! vector using Newton's identities.
//! @param x the inpute vector.
//! @param k the order of the permutation.
inline double
perm_sum(const std::vector<double>& x, size_t k)
{
  if (k == 0)
    return 1.0;
  double s = 0;
  for (size_t i = 1; i <= k; i++)
    s += std::pow(-1.0, i - 1) * perm_sum(x, k - i) * sum(pow(x, i));
  return s / k;
}

//! computes the effective sample size from a sequence of weights.
//! @param n the actual sample size.
//! @param weights the weight sequence.
inline double
effective_sample_size(size_t n, const std::vector<double>& weights)
{
  double n_eff;
  if (weights.size() == 0) {
    n_eff = static_cast<double>(n);
  } else {
    n_eff = std::pow(sum(weights), 2);
    n_eff /= sum(pow(weights, 2));
  }

  return n_eff;
}

//! inverts a permutation.
//! @param perm a permutation.
//! @return a vector containing the inverse permutation.
inline std::vector<size_t>
invert_permutation(const std::vector<size_t>& perm)
{
  std::vector<size_t> inv_perm(perm.size());
  for (size_t i = 0; i < perm.size(); i++)
    inv_perm[perm[i]] = i;
  return inv_perm;
}

//! maps a double to an integer, such that the integers are ordered as the
//! values are and zeros of either sign give the same integer.
//! @param x the value.
inline uint64_t
sort_key(double x)
{
  static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == 8,
                "doubles must be IEEE 754 binary64 numbers.");
  uint64_t bits;
  std::memcpy(&bits, &x, sizeof(bits));
  const uint64_t sign = static_cast<uint64_t>(1) << 63;
  // the bits hold the sign and the magnitude, which orders positive values;
  // negative ones are mirrored to below them
  return (bits & sign) ? (0 - bits) : (bits | sign);
}

//! computes the permutation that brings a vector into order. Equal values
//! keep their order of appearance, so the permutation is the same on every
//! platform.
//! @param x inpute vector.
//! @param ascending whether order ascendingly or descendingly.
inline std::vector<size_t>
get_order(const std::vector<double>& x, bool ascending = true)
{
  const size_t n = x.size();
  std::vector<size_t> perm(n);
  if (n < 128) { // too short to pay for the counts of the radix sort
    std::iota(perm.begin(), perm.end(), 0);
    std::stable_sort(perm.begin(), perm.end(), [&](size_t i, size_t j) {
      return ascending ? (x[i] < x[j]) : (x[i] > x[j]);
    });
    return perm;
  }

  // Radix sort: a stable pass over each byte of the keys, the lowest first.
  // It compares nothing, so there are no branches to mispredict.
  struct Element
  {
    uint64_t key;
    size_t index;
  };
  std::vector<Element> memory(2 * n);
  Element *elements = memory.data(), *sorted = elements + n;
  // how many keys have each value of each byte
  std::array<std::array<size_t, 256>, 8> counts{};
  for (size_t i = 0; i < n; ++i) {
    const uint64_t key = ascending ? sort_key(x[i]) : ~sort_key(x[i]);
    elements[i].key = key;
    elements[i].index = i;
    for (size_t byte = 0; byte < 8; ++byte)
      ++counts[byte][(key >> (8 * byte)) & 255];
  }
  for (size_t byte = 0; byte < 8; ++byte) {
    std::array<size_t, 256>& next = counts[byte];
    if (next[(elements[0].key >> (8 * byte)) & 255] == n)
      continue; // the same in all keys
    // turn the counts into where the next element with each value goes
    size_t start = 0;
    for (size_t& slot : next) {
      const size_t count = slot;
      slot = start;
      start += count;
    }
    for (size_t i = 0; i < n; ++i)
      sorted[next[(elements[i].key >> (8 * byte)) & 255]++] = elements[i];
    std::swap(elements, sorted);
  }
  for (size_t i = 0; i < n; ++i)
    perm[i] = elements[i].index;

  return perm;
}

//! arranges the elements of a vector in the order of a permutation.
//! @param x the vector.
//! @param perm the permutation; element `i` of the result is `x[perm[i]]`.
inline std::vector<double>
permute(const std::vector<double>& x, const std::vector<size_t>& perm)
{
  std::vector<double> res(perm.size());
  for (size_t i = 0; i < perm.size(); ++i)
    res[i] = x[perm[i]];
  return res;
}

//! checks whether a vector has ties.
//! @param x the vector.
//! @param perm a permutation that sorts `x`.
inline bool
has_ties(const std::vector<double>& x, const std::vector<size_t>& perm)
{
  for (size_t i = 1; i < perm.size(); ++i) {
    if (x[perm[i]] == x[perm[i - 1]])
      return true;
  }
  return false;
}

//! orders the ties of an ascending permutation as another permutation does.
//! @param perm a permutation that sorts `x` ascendingly; its runs of ties are
//!   reordered in place.
//! @param x the sorted vector.
//! @param tie_order the elements of `x` in the order their ties should have, a
//!   permutation of `0, ..., n - 1`.
//! Ordering by (value, position in `tie_order`) is then total, so this is the
//! one permutation every sort algorithm would give. It takes linear time: the
//! elements are visited in `tie_order` and each is appended to its run of ties.
inline void
order_ties(std::vector<size_t>& perm,
           const std::vector<double>& x,
           const std::vector<size_t>& tie_order)
{
  const size_t n = perm.size();
  // each element's run of ties, and the next free slot of every run
  std::vector<size_t> run(n), next;
  for (size_t j = 0; j < n; ++j) {
    if ((j == 0) || (x[perm[j]] != x[perm[j - 1]]))
      next.push_back(j);
    run[perm[j]] = next.size() - 1;
  }
  for (const size_t i : tie_order)
    perm[next[run[i]]++] = i;
}

//! orders the ties of an ascending permutation by keys.
//! @param perm, x as for `order_ties()`.
//! @param keys the keys of the elements of `x`, a permutation of
//!   `0, ..., n - 1`.
inline void
order_ties_by_key(std::vector<size_t>& perm,
                  const std::vector<double>& x,
                  const std::vector<size_t>& keys)
{
  order_ties(perm, x, invert_permutation(keys));
}

//! checks that a scale is a distance.
//! @param scale the scale.
inline void
validate_scale(double scale)
{
  if (!(scale >= 0.0) || std::isinf(scale))
    throw std::runtime_error("scale must be finite and nonnegative.");
}

//! merges nearly equal values, so that they are tied: in ascending order, each
//! run of values at most `scale` apart from the next gets its smallest value.
//! @param x the vector.
//! @param weights optionally, a vector of weights for the elements in `x`;
//!   elements of weight zero are skipped, so that they cannot join two runs.
//! @param scale the distance.
inline void
merge_near_ties(std::vector<double>& x,
                const std::vector<double>& weights,
                double scale)
{
  size_t last = x.size(); // the element before, in ascending order
  double last_value = 0.0;
  for (const size_t i : get_order(x)) {
    if ((weights.size() > 0) && (weights[i] == 0.0))
      continue;
    const double value = x[i];
    if ((last < x.size()) && (value - last_value <= scale))
      x[i] = x[last];
    last = i;
    last_value = value;
  }
}

//! sorts x, y, and weights in x order; break ties in according to y. Elements
//! tied in both keep their order of appearance.
//! @param x, y, weights input vectors.
inline void
sort_all(std::vector<double>& x,
         std::vector<double>& y,
         std::vector<double>& weights)
{
  std::vector<size_t> order = get_order(x);
  if (has_ties(x, order))
    order_ties(order, x, get_order(y));

  x = permute(x, order);
  y = permute(y, order);
  if (weights.size() > 0)
    weights = permute(weights, order);
}

//! count tied elements according to v_t and v_u in
//! https://en.wikipedia.org/wiki/Kendall_rank_correlation_coefficient#Significance_tests
//! @param x a sorted input vector.
//! @param weights optionally, a vector of weights for the elements in `x`.
//! @return the number of (weighted) tied element in `x`
inline double
count_ties_v(const std::vector<double>& x, const std::vector<double>& weights)
{
  bool weighted = (weights.size() > 0);
  double count = 0.0, w1 = 0.0, w2 = 0.0;
  size_t reps = 1;
  for (size_t i = 1; i < x.size(); i++) {
    if ((x[i] == x[i - 1])) {
      if (weighted) {
        if (reps == 1) {
          w1 = weights[i - 1];
          w2 = w1 * w1;
        }
        w1 += weights[i];
        w2 += std::pow(weights[i], 2);
      }
      reps++;
    } else if (reps > 1) {
      if (weighted) {
        count += (w1 * w1 - w2) * (2 * w1 + 5);
      } else {
        count += reps * (reps - 1) * (2 * reps + 5);
      }
      reps = 1;
    }
  }

  if (reps > 1) {
    if (weighted) {
      count += (w1 * w1 - w2) * (2 * w1 + 5);
    } else {
      count += reps * (reps - 1) * (2 * reps + 5);
    }
  }

  return count;
}

//! count tied pairs.
//! @param x a sorted input vector.
//! @param weights optionally, a vector of weights for the elements in `x`.
//! @return the number of (weighted) tied pairs in `x`
inline double
count_tied_pairs(const std::vector<double>& x,
                 const std::vector<double>& weights)
{
  bool weighted = (weights.size() > 0);
  double count = 0.0, w1 = 0.0, w2 = 0.0;
  size_t reps = 1;
  for (size_t i = 1; i < x.size(); i++) {
    if ((x[i] == x[i - 1])) {
      if (weighted) {
        if (reps == 1) {
          w1 = weights[i - 1];
          w2 = w1 * w1;
        }
        w1 += weights[i];
        w2 += std::pow(weights[i], 2);
      }
      reps++;
    } else if (reps > 1) {
      if (weighted) {
        count += (w1 * w1 - w2) / 2.0;
      } else {
        count += reps * (reps - 1) / 2.0;
      }
      reps = 1;
    }
  }

  if (reps > 1) {
    if (weighted) {
      count += (w1 * w1 - w2) / 2.0;
    } else {
      count += reps * (reps - 1) / 2.0;
    }
  }

  return count;
}

//! count tied triplets.
//! @param x a sorted input vector.
//! @param weights optionally, a vector of weights for the elements in `x`.
//! @param break_by second vector that was used to break ties (optional).
//! @return the number of (weighted) tied triplets in `x`
inline double
count_tied_triplets(const std::vector<double>& x,
                    const std::vector<double>& weights)
{
  bool weighted = (weights.size() > 0);
  double count = 0.0, w1 = 0.0, w2 = 0.0, w3 = 0.0;
  size_t reps = 2;
  for (size_t i = 2; i < x.size(); i++) {
    if ((x[i] == x[i - 1]) && (x[i] == x[i - 2])) {
      if (weighted) {
        if (reps == 2) {
          w1 = weights[i - 2] + weights[i - 1];
          w2 = std::pow(weights[i - 2], 2) + std::pow(weights[i - 1], 2);
          w3 = std::pow(weights[i - 2], 3) + std::pow(weights[i - 1], 3);
        }
        w1 += weights[i];
        w2 += std::pow(weights[i], 2);
        w3 += std::pow(weights[i], 3);
      }
      reps++;
    } else if (reps > 2) {
      if (weighted) {
        count += (std::pow(w1, 3) - 3 * w2 * w1 + 2 * w3) / 6.0;
      } else {
        count += reps * (reps - 1) * (reps - 2) / 6.0;
      }
      reps = 2;
    }
  }

  if (reps > 2) {
    if (weighted) {
      count += (std::pow(w1, 3) - 3 * w2 * w1 + 2 * w3) / 6.0;
    } else {
      count += reps * (reps - 1) * (reps - 2) / 6.0;
    }
  }

  return count;
}

//! counts joint ties in two vectors.
//! @param x, y a input vectors that are sorted wrt `x` as first and `y` as
//!   secondary key.
//! @param weights optionally, a vector of weights for the elements in `x`.
//! @return the number of (weighted) joint ties in `x` and `y`.
inline double
count_joint_ties(const std::vector<double>& x,
                 const std::vector<double>& y,
                 const std::vector<double>& weights)
{
  bool weighted = (weights.size() > 0);
  double count = 0.0, w1 = 0.0, w2 = 0.0;
  size_t reps = 1;
  for (size_t i = 1; i < x.size(); i++) {
    if ((x[i] == x[i - 1]) && (y[i] == y[i - 1])) {
      if (weighted) {
        if (reps == 1) {
          w1 = weights[i - 1];
          w2 = weights[i - 1] * weights[i - 1];
        }
        w1 += weights[i];
        w2 += weights[i] * weights[i];
      }
      reps++;
    } else if (reps > 1) {
      if (weighted) {
        count += (w1 * w1 - w2) / 2.0;
      } else {
        count += reps * (reps - 1) / 2.0;
      }
      reps = 1;
    }
  }

  if (reps > 1) {
    if (weighted) {
      count += (w1 * w1 - w2) / 2.0;
    } else {
      count += reps * (reps - 1) / 2.0;
    }
  }

  return count;
}

//! merge sort of `n` elements, counting inversions.
//! @param vec the elements to be sorted.
//! @param buffer memory for `n` elements.
//! @param n the number of elements.
//! @return the number of inversions.
inline uint64_t
merge_sort(double* vec, double* buffer, size_t n)
{
  if (n < 2)
    return 0;
  const size_t half = n / 2;
  uint64_t count = merge_sort(vec, buffer, half);
  count += merge_sort(vec + half, buffer, n - half);

  // Merge from both ends at once; [i, i_end) and [j, j_end) are what is left
  // of the two halves. An element of the second half that is merged before
  // others of the first is inverted with all of them. Which half comes next is
  // unpredictable, so it enters as a number and not through a branch. A half
  // that has run out needs no check: the element read in its place was merged
  // at the other end, so it compares as it should.
  std::copy(vec, vec + n, buffer);
  size_t i = 0, i_end = half, j = half, j_end = n;
  for (size_t k = 0; k < half; ++k) {
    const size_t second = buffer[j] < buffer[i];
    vec[k] = buffer[i + second * (j - i)];
    count += second * (i_end - i);
    j += second;
    i += 1 - second;

    const size_t first = buffer[j_end - 1] < buffer[i_end - 1];
    vec[n - 1 - k] = buffer[j_end - 1 - first * (j_end - i_end)];
    count += first * (j_end - j);
    i_end -= first;
    j_end -= 1 - first;
  }
  if (n % 2 == 1)
    vec[half] = (i < i_end) ? buffer[i] : buffer[j];

  return count;
}

//! merge sort of `n` elements and their weights, counting weighted inversions.
//! @param vec, weights the elements to be sorted and their weights.
//! @param buffer, weights_buffer memory for `n / 2` elements each.
//! @param n the number of elements.
//! @param count counter to which the products of the weights of all inverted
//!   pairs are added.
inline void
merge_sort(double* vec,
           double* weights,
           double* buffer,
           double* weights_buffer,
           size_t n,
           double& count)
{
  if (n < 2)
    return;
  const size_t half = n / 2;
  merge_sort(vec, weights, buffer, weights_buffer, half, count);
  merge_sort(
    vec + half, weights + half, buffer, weights_buffer, n - half, count);

  std::copy(vec, vec + half, buffer);
  std::copy(weights, weights + half, weights_buffer);
  double w_sum = 0.0, w_acc = 0.0;
  for (size_t i = 0; i < half; ++i)
    w_sum += weights_buffer[i];
  size_t i = 0, j = half, k = 0;
  for (; i < half && j < n; ++k) {
    if (buffer[i] <= vec[j]) {
      vec[k] = buffer[i];
      weights[k] = weights_buffer[i];
      w_acc += weights_buffer[i];
      ++i;
    } else {
      count += weights[j] * (w_sum - w_acc);
      vec[k] = vec[j];
      weights[k] = weights[j];
      ++j;
    }
  }
  std::copy(buffer + i, buffer + half, vec + k);
  std::copy(weights_buffer + i, weights_buffer + half, weights + k);
}

//! sorting elements in a vector while counting inversions.
//! @param vec the vector to be sorted.
//! @param weights vector of weights corresponding to `vec`; can be empty for
//!   unweighted counts.
//! @param count counter to which the (weighted) number of inversions are added.
inline void
merge_sort(std::vector<double>& vec,
           std::vector<double>& weights,
           double& count)
{
  const size_t n = vec.size();
  std::vector<double> buffer(n);
  if (weights.size() == 0) {
    count += static_cast<double>(merge_sort(vec.data(), buffer.data(), n));
  } else {
    std::vector<double> weights_buffer(n);
    merge_sort(vec.data(),
               weights.data(),
               buffer.data(),
               weights_buffer.data(),
               n,
               count);
  }
}

//! A Fenwick tree over `n` values, all zero initially. It supports adding to
//! one value and summing a prefix of the values, each in O(log n).
class FenwickTree
{
public:
  //! @param n number of values.
  explicit FenwickTree(size_t n)
    : tree_(n, 0.0)
  {
  }

  //! adds `value` to the value at `index`, where `index < n`.
  void add(size_t index, double value)
  {
    for (; index < tree_.size(); index |= index + 1)
      tree_[index] += value;
  }

  //! sums the values at `0, ..., end - 1`, where `end <= n`.
  double prefix_sum(size_t end) const
  {
    double sum = 0.0;
    for (; end > 0; end &= end - 1)
      sum += tree_[end - 1];
    return sum;
  }

private:
  std::vector<double> tree_;
};

} /// end utils

} // end wdm
