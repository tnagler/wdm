#include <cmath>
#include <iostream>
#include <wdm/eigen.hpp>

int
main()
{
  Eigen::MatrixXd observations(40, 2);
  size_t row = 0;
  for (int value = -20; value <= 20; ++value) {
    if (value == 0)
      continue;
    observations(row, 0) = value;
    observations(row, 1) = value * value;
    ++row;
  }

  std::vector<int> seeds{ 17, 29, 43 };
  Eigen::MatrixXd chatterjee =
    wdm::wdm(observations, "cxi", Eigen::VectorXd(), true, seeds);
  double forward =
    wdm::wdm(observations.col(0), observations.col(1), "cxi", {}, true, seeds);
  double reverse =
    wdm::wdm(observations.col(1), observations.col(0), "cxi", {}, true, seeds);
  if (std::fabs(chatterjee(0, 1) - forward) > 1e-12 ||
      std::fabs(chatterjee(1, 0) - reverse) > 1e-12 ||
      chatterjee(0, 1) <= chatterjee(1, 0) + 0.5) {
    std::cout << "FAILED: Chatterjee matrix preserves both directions"
              << std::endl;
    return 1;
  }

  Eigen::MatrixXd pearson = wdm::wdm(observations, "pearson");
  if (pearson(0, 1) != pearson(1, 0)) {
    std::cout << "FAILED: non-Chatterjee matrix remains symmetric" << std::endl;
    return 1;
  }

  // the first column has few levels, up to rounding errors
  Eigen::MatrixXd exact(40, 2), noisy(40, 2);
  for (int i = 0; i < 40; ++i) {
    exact.row(i) << (i * 7) % 4, (i * i) % 23;
    noisy.row(i) << exact(i, 0) + 1e-14 * ((i * 11) % 13), exact(i, 1);
  }
  const double tau = wdm::wdm(exact, "kendall")(0, 1);
  const double vector_tau =
    wdm::wdm(noisy.col(0), noisy.col(1), "kendall", {}, true, {}, 1e-8);
  const Eigen::MatrixXd matrix_tau =
    wdm::wdm(noisy, "kendall", {}, true, {}, 1e-8);
  if (std::fabs(vector_tau - tau) > 1e-12 ||
      std::fabs(matrix_tau(0, 1) - tau) > 1e-12 ||
      std::fabs(matrix_tau(1, 0) - tau) > 1e-12 ||
      std::fabs(wdm::wdm(noisy, "kendall")(0, 1) - tau) < 1e-3) {
    std::cout << "FAILED: the Eigen overloads pass the scale on" << std::endl;
    return 1;
  }

  std::cout << "all Eigen checks passed" << std::endl;
  return 0;
}
