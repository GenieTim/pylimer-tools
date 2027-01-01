#ifndef TOPOLOGY_CALC_H
#define TOPOLOGY_CALC_H

#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <vector>

namespace pylimer_tools {
namespace topo {

  inline Eigen::Vector3d sampleIntersectionPoint(const Eigen::Vector3d& origin1,
                                                 const double radius1,
                                                 const Eigen::Vector3d& origin2,
                                                 const double radius2,
                                                 const double theta = 0.0)
  {
    if (radius1 < 0.0 || radius2 < 0.0) {
      throw std::runtime_error(
        "No intersection findable between the two spheres.");
    }
    // after https://gamedev.stackexchange.com/a/75775
    const double d = (origin2 - origin1).norm();
    if (d < 1e-10) {
      if (std::abs(radius1 - radius2) > 1e-10) {
        throw std::runtime_error(
          "No intersection findable between the two spheres.");
      }
      return origin1;
    }
    if (d > radius1 + radius2 + 1e-12 ||
        d + std::min(radius1, radius2) < std::max(radius1, radius2) - 1e-12) {
      throw std::runtime_error(
        "No intersection findable between the two spheres.");
    }
    const double h =
      0.5 + (radius1 * radius1 - radius2 * radius2) / (2.0 * d * d);
    const Eigen::Vector3d intersectionCenter =
      origin1 + h * (origin2 - origin1);
    const double radSq = std::max(0.0, radius1 * radius1 - h * h * d * d);
    const double intersectionRadius = std::sqrt(radSq);
    const Eigen::Vector3d intersectionNormal = (origin2 - origin1) / d;

    // find non-parallel axis to the intersection normal
    Eigen::Index minRow;
    intersectionNormal.cwiseAbs().minCoeff(&minRow);

    Eigen::Vector3d nonParallelAxis = Eigen::Vector3d::Zero();
    nonParallelAxis[minRow] = 1.0;

    const Eigen::Vector3d intersectionTangent =
      nonParallelAxis.cross(intersectionNormal).normalized();
    const Eigen::Vector3d intersectionBinormal =
      intersectionTangent.cross(intersectionNormal);

    return intersectionCenter +
           intersectionRadius * (intersectionTangent * std::cos(theta) +
                                 intersectionBinormal * std::sin(theta));
  }

  inline bool segmentIntersectsTriangle(
    const Eigen::Vector3d& rayOrigin,
    const Eigen::Vector3d& rayTarget,
    const Eigen::Vector3d& vertex0,
    const Eigen::Vector3d& vertex1,
    const Eigen::Vector3d& vertex2,
    Eigen::Vector3d& outIntersectionPoint,
    const std::function<Eigen::Vector3d(Eigen::Vector3d)>& pbc,
    const double EPSILON = 1e-6)
  {
    // Möller-Trumbore intersection algorithm, see
    // https://en.wikipedia.org/wiki/M%C3%B6ller%E2%80%93Trumbore_intersection_algorithm
    const Eigen::Vector3d edge1 = pbc(vertex1 - vertex0);
    const Eigen::Vector3d edge2 = pbc(vertex2 - vertex0);

    const Eigen::Vector3d direction = pbc(rayTarget - rayOrigin);
    const double dirLength = direction.norm();
    if (dirLength < EPSILON) {
      return false;
    }
    const Eigen::Vector3d dir_norm = direction / dirLength;

    const Eigen::Vector3d h = dir_norm.cross(edge2);
    const double a = edge1.dot(h);

    if (a > -EPSILON && a < EPSILON) {
      return false; // This ray is parallel to this triangle.
    }

    const Eigen::Vector3d s = pbc(rayOrigin - vertex0);
    const double f = 1.0 / a;
    const double u = f * s.dot(h);

    if (u < 0.0 || u > 1.0) {
      return false;
    }

    const Eigen::Vector3d q = s.cross(edge1);
    const double v = f * dir_norm.dot(q);

    if (v < 0.0 || u + v > 1.0) {
      return false;
    }

    // At this stage we can compute t to find out where the intersection point
    // is on the line.
    const double t = f * edge2.dot(q);

    if (t > EPSILON &&
        t < dirLength) { // here, adaption for segment, as of
                         // https://stackoverflow.com/a/59475111/3909202
      outIntersectionPoint = rayOrigin + dir_norm * t;
      return true;
    }
    // This means that there is a line intersection but not a ray
    // intersection.
    return false;
  };

  inline bool segmentIntersectsTriangle(const Eigen::Vector3d& rayOrigin,
                                        const Eigen::Vector3d& rayTarget,
                                        const Eigen::Vector3d& vertex0,
                                        const Eigen::Vector3d& vertex1,
                                        const Eigen::Vector3d& vertex2,
                                        Eigen::Vector3d& outIntersectionPoint,
                                        const double EPSILON = 1e-6)
  {
    return segmentIntersectsTriangle(
      rayOrigin,
      rayTarget,
      vertex0,
      vertex1,
      vertex2,
      outIntersectionPoint,
      [](const Eigen::Vector3d& vec) { return vec; },
      EPSILON);
  }

  /**
   * @brief Signed Euclidean segment-triangle intersection test (unwrapped R^3).
   *
   * Sets @p outSign to +1 if (vertex1 - vertex0).cross(vertex2 - vertex0)
   * aligns positively with (rayTarget - rayOrigin), or -1 otherwise.
   * Sets @p outGrazedBoundary when the segment passes near a triangle boundary
   * or lies coplanar with the triangle so callers can perturb interior fan
   * apexes to resolve boundary degeneracies cleanly.
   */
  inline bool segmentIntersectsTriangleSigned(
    const Eigen::Vector3d& rayOrigin,
    const Eigen::Vector3d& rayTarget,
    const Eigen::Vector3d& vertex0,
    const Eigen::Vector3d& vertex1,
    const Eigen::Vector3d& vertex2,
    Eigen::Vector3d& outIntersectionPoint,
    int& outSign,
    bool& outGrazedBoundary,
    const double EPSILON = 1e-8)
  {
    outGrazedBoundary = false;
    outSign = 0;

    const Eigen::Vector3d edge1 = vertex1 - vertex0;
    const Eigen::Vector3d edge2 = vertex2 - vertex0;
    const Eigen::Vector3d direction = rayTarget - rayOrigin;
    const double dirLength = direction.norm();
    if (dirLength < EPSILON) {
      return false;
    }
    const Eigen::Vector3d dirNorm = direction / dirLength;

    const double scaleArea = edge1.norm() * edge2.norm();
    if (scaleArea < EPSILON * EPSILON) {
      return false;
    }

    const Eigen::Vector3d h = dirNorm.cross(edge2);
    const double a = edge1.dot(h);

    if (std::abs(a) <= EPSILON * scaleArea) {
      const Eigen::Vector3d normal = edge1.cross(edge2);
      const double nNorm = normal.norm();
      if (nNorm > EPSILON * scaleArea) {
        const double planeDist =
          std::abs((rayOrigin - vertex0).dot(normal)) / nNorm;
        const double tol = 1e-6 * (edge1.norm() + edge2.norm() + dirLength);
        if (planeDist < tol) {
          const Eigen::Vector3d triMin =
            vertex0.cwiseMin(vertex1).cwiseMin(vertex2);
          const Eigen::Vector3d triMax =
            vertex0.cwiseMax(vertex1).cwiseMax(vertex2);
          const Eigen::Vector3d segMin = rayOrigin.cwiseMin(rayTarget);
          const Eigen::Vector3d segMax = rayOrigin.cwiseMax(rayTarget);
          if ((segMax.array() >= triMin.array() - tol).all() &&
              (triMax.array() >= segMin.array() - tol).all()) {
            outGrazedBoundary = true;
          }
        }
      }
      return false;
    }

    const Eigen::Vector3d s = rayOrigin - vertex0;
    const double f = 1.0 / a;
    const double u = f * s.dot(h);
    const Eigen::Vector3d q = s.cross(edge1);
    const double v = f * dirNorm.dot(q);
    const double t = f * edge2.dot(q);

    const double bTol = 1e-6;
    const double tTol = 1e-6 * dirLength;
    const bool nearBary =
      (u > -bTol && u < 1.0 + bTol && v > -bTol && u + v < 1.0 + bTol);
    const bool nearSeg = (t > -tTol && t < dirLength + tTol);
    if (nearBary && nearSeg) {
      if (u < bTol || v < bTol || (1.0 - u - v) < bTol || t < tTol ||
          (dirLength - t) < tTol) {
        outGrazedBoundary = true;
      }
    }

    if (u < 0.0 || u > 1.0 || v < 0.0 || u + v > 1.0) {
      return false;
    }

    if (t > EPSILON && t < dirLength - EPSILON) {
      outIntersectionPoint = rayOrigin + dirNorm * t;
      // Right-handed normal n = edge1 x edge2 satisfies n . dirNorm = -a
      outSign = (a < 0.0) ? 1 : -1;
      return true;
    }
    return false;
  }

  /**
   * @brief Deterministic interior-apex perturbation offsets used when a segment
   * grazes a fan triangle's interior edge or apex.
   */
  inline const std::array<Eigen::Vector3d, 5>& getFanApexPerturbationDirs()
  {
    static const std::array<Eigen::Vector3d, 5> dirs = {
      Eigen::Vector3d(0.0, 0.0, 0.0),
      Eigen::Vector3d(0.61803398875, 0.38196601125, 0.70710678118),
      Eigen::Vector3d(-0.41421356237, 0.73205080757, -0.53934466292),
      Eigen::Vector3d(0.29289321881, -0.86602540378, 0.40824829046),
      Eigen::Vector3d(-0.79128784748, -0.30277563773, 0.53131730966)
    };
    return dirs;
  }

  /**
   * @brief Compute the exact signed Gauss linking number Lk(loop1, loop2) for
   * two closed piecewise-linear polygons in unwrapped R^3.
   */
  inline int computeClosedLoopLinkingNumber(
    const std::vector<Eigen::Vector3d>& loop1,
    const std::vector<Eigen::Vector3d>& loop2,
    const double EPSILON = 1e-8)
  {
    if (loop1.size() < 3 || loop2.size() < 3) {
      return 0;
    }

    const size_t n1 = loop1.size();
    const size_t n2 = loop2.size();

    Eigen::Vector3d min1 = loop1[0];
    Eigen::Vector3d max1 = loop1[0];
    Eigen::Vector3d centroid1 = Eigen::Vector3d::Zero();
    for (size_t i = 0; i < n1; ++i) {
      min1 = min1.cwiseMin(loop1[i]);
      max1 = max1.cwiseMax(loop1[i]);
      centroid1 += loop1[i];
    }
    centroid1 /= static_cast<double>(n1);

    Eigen::Vector3d min2 = loop2[0];
    Eigen::Vector3d max2 = loop2[0];
    for (size_t j = 0; j < n2; ++j) {
      min2 = min2.cwiseMin(loop2[j]);
      max2 = max2.cwiseMax(loop2[j]);
    }

    const double loopRadius = 0.5 * (max1 - min1).norm();
    const double shiftMag = std::max(1e-5 * loopRadius, 1e-5);
    const double pad = 2.0 * shiftMag + 1e-6;
    if ((max1.array() + pad < min2.array()).any() ||
        (max2.array() + pad < min1.array()).any()) {
      return 0;
    }

    const std::array<Eigen::Vector3d, 5>& apexDirs =
      getFanApexPerturbationDirs();
    int bestLk = 0;
    size_t bestGrazeCount = std::numeric_limits<size_t>::max();

    for (size_t attempt = 0; attempt < apexDirs.size(); ++attempt) {
      const Eigen::Vector3d apex = centroid1 + shiftMag * apexDirs[attempt];
      const Eigen::Vector3d fanMin = min1.cwiseMin(apex);
      const Eigen::Vector3d fanMax = max1.cwiseMax(apex);
      if ((fanMax.array() + 1e-6 < min2.array()).any() ||
          (max2.array() + 1e-6 < fanMin.array()).any()) {
        return 0;
      }

      int lk = 0;
      size_t grazeCount = 0;

      for (size_t i = 0; i < n1; ++i) {
        const Eigen::Vector3d& p0 = loop1[i];
        const Eigen::Vector3d& p1 = loop1[(i + 1) % n1];
        const Eigen::Vector3d triMin = apex.cwiseMin(p0).cwiseMin(p1);
        const Eigen::Vector3d triMax = apex.cwiseMax(p0).cwiseMax(p1);

        for (size_t j = 0; j < n2; ++j) {
          const Eigen::Vector3d& q0 = loop2[j];
          const Eigen::Vector3d& q1 = loop2[(j + 1) % n2];
          if ((q0 - p0).squaredNorm() < 1e-24 ||
              (q0 - p1).squaredNorm() < 1e-24 ||
              (q1 - p0).squaredNorm() < 1e-24 ||
              (q1 - p1).squaredNorm() < 1e-24) {
            continue;
          }
          const Eigen::Vector3d segMin = q0.cwiseMin(q1);
          const Eigen::Vector3d segMax = q0.cwiseMax(q1);
          if ((triMax.array() + 1e-6 < segMin.array()).any() ||
              (segMax.array() + 1e-6 < triMin.array()).any()) {
            continue;
          }

          Eigen::Vector3d hitPt;
          int sign = 0;
          bool grazed = false;
          if (segmentIntersectsTriangleSigned(
                q0, q1, apex, p0, p1, hitPt, sign, grazed, EPSILON)) {
            lk += sign;
          }
          if (grazed) {
            grazeCount += 1;
          }
        }
      }

      if (grazeCount == 0) {
        return lk;
      }
      if (grazeCount < bestGrazeCount) {
        bestGrazeCount = grazeCount;
        bestLk = lk;
      }
    }

    return bestLk;
  }

}
}

#endif
