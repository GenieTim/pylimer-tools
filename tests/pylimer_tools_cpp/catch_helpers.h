#pragma once

#include <Eigen/Dense>
#include <algorithm>
#include <catch2/catch_tostring.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_templated.hpp>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace Catch {
template<>
struct StringMaker<Eigen::Vector3d>
{
  static std::string convert(const Eigen::Vector3d& vec)
  {
    std::ostringstream oss;
    const Eigen::IOFormat fmt(Eigen::StreamPrecision,
                              Eigen::DontAlignCols,
                              ", ",
                              "; ",
                              "",
                              "",
                              "[",
                              "]");
    oss << vec.format(fmt);
    return oss.str();
  }
};

template<>
struct StringMaker<Eigen::VectorXd>
{
  static std::string convert(const Eigen::VectorXd& vec)
  {
    std::ostringstream oss;
    const Eigen::IOFormat fmt(Eigen::StreamPrecision,
                              Eigen::DontAlignCols,
                              ", ",
                              "; ",
                              "",
                              "",
                              "[",
                              "]");
    oss << vec.format(fmt);
    return oss.str();
  }
};

template<>
struct StringMaker<Eigen::Matrix3d>
{
  static std::string convert(const Eigen::Matrix3d& mat)
  {
    std::ostringstream oss;
    const Eigen::IOFormat fmt(Eigen::StreamPrecision,
                              Eigen::DontAlignCols,
                              ", ",
                              "; ",
                              "",
                              "",
                              "[",
                              "]");
    oss << mat.format(fmt);
    return oss.str();
  }
};
} // namespace Catch

struct WithinTolMatcher final : Catch::Matchers::MatcherGenericBase
{
  WithinTolMatcher(const double expected,
                   const double relTol = 1e-5,
                   const double absTol = 1e-12)
    : m_expected(expected)
    , m_relTol(relTol)
    , m_absTol(absTol)
  {
  }

  bool match(const double actual) const
  {
    const double diff = std::abs(actual - m_expected);
    return diff <= m_absTol ||
           diff <= m_relTol * std::max(std::abs(actual), std::abs(m_expected));
  }

  std::string describe() const override
  {
    std::ostringstream oss;
    oss << "is within rel=" << m_relTol << " or abs=" << m_absTol << " of "
        << m_expected;
    return oss.str();
  }

private:
  double m_expected;
  double m_relTol;
  double m_absTol;
};

inline WithinTolMatcher
withinTol(const double expected,
          const double relTol = 1e-5,
          const double absTol = 1e-12)
{
  return WithinTolMatcher(expected, relTol, absTol);
}

/**
 * @brief RAII guard that removes the given files on construction and
 * destruction, so tests start from and leave behind a clean state.
 */
struct TempFileGuard
{
  std::vector<std::string> paths;

  explicit TempFileGuard(std::vector<std::string> filePaths)
    : paths(std::move(filePaths))
  {
    for (const std::string& p : this->paths) {
      std::remove(p.c_str());
    }
  }

  ~TempFileGuard()
  {
    for (const std::string& p : this->paths) {
      std::remove(p.c_str());
    }
  }

  TempFileGuard(const TempFileGuard&) = delete;
  TempFileGuard& operator=(const TempFileGuard&) = delete;
  TempFileGuard(TempFileGuard&&) = delete;
  TempFileGuard& operator=(TempFileGuard&&) = delete;
};
