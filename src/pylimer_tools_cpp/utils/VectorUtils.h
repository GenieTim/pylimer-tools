#pragma once

#include "ExtraEigenTypes.h"
#include "utilityMacros.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <concepts>
#include <iostream>
#include <iterator>
#include <map>
#include <ranges>
#include <type_traits>
#include <vector>

namespace pylimer_tools::utils {
/**
 * @brief Creates a vector with n times the specified value.
 *
 * @tparam IN the type of the elements in the vector
 * @param n the number of elements to initialize
 * @param value the value to initialize with
 * @return the vector of `n` times the `value`
 */
template<typename IN>
static inline std::vector<IN>
initializeWithValue(const size_t n, const IN value)
{
  return std::vector<IN>(n, value);
}

/**
 * @brief Gets the last element of a vector. Throws an exception if the vector
 * is empty.
 *
 * @tparam T the vector's type
 * @param v the vector to get the last element from
 * @return the last element of the vector
 */
template<typename T>
static inline T
last(const std::vector<T>& v)
{
  if (v.empty()) {
    throw std::runtime_error("Cannot get last element from an empty vector.");
  }
  return v[v.size() - 1];
}

/**
 * @brief Removes all occurrences of a specific value from a vector.
 *
 * This function uses std::erase to efficiently remove all
 * elements that match the specified value from the vector. The vector is
 * modified in place.
 *
 * @tparam T The type of elements in the vector.
 * @param vec The vector from which to remove elements.
 * @param value The value to be removed from the vector.
 */
template<typename T>
static inline void
removeIfContained(std::vector<T>& vec, const T& value)
{
  std::erase(vec, value);
}

/**
 *  @brief Checks if a vector contains a specific value.
 *
 * This function searches for the specified value in the vector and returns
 * whether it is present or not.
 *
 * @tparam T The type of elements in the vector.
 * @param vec The vector to search in.
 * @param value The value to search for.
 * @return true If the value is found in the vector.
 * @return false If the value is not found in the vector.
 */
template<typename T>
static inline bool
contains(const std::vector<T>& vec, const T& value)
{
  if (std::find(vec.begin(), vec.end(), value) == vec.end()) {
    return false;
  }
  return true;
}

/**
 * @brief Adds a value to a vector if it is not already present.
 *
 * This function checks if the specified value exists in the vector. If the
 * value is not found, it adds the value to the end of the vector and returns
 * true. If the value is already present, the function does nothing and
 * returns false.
 *
 * @tparam T The type of elements in the vector.
 * @param vec The vector to which the value may be added.
 * @param value The value to add to the vector if not already present.
 * @return true If the value was added to the vector.
 * @return false If the value was already present in the vector.
 */
template<typename T>
static inline bool
addIfNotContained(std::vector<T>& vec, const T& value)
{
  if (!pylimer_tools::utils::contains(vec, value)) {
    vec.push_back(value);
    return true;
  }
  return false;
}

/**
 * @brief Finds the maximum element in a vector.
 *
 * This function returns the maximum element in the given vector. If the
 * vector is empty, it returns the provided default value. If the vector
 * contains only one element, it returns that element.
 *
 * @tparam T The type of elements in the vector.
 * @param vec The vector to search for the maximum element.
 * @param defaultMax The default value to return if the vector is empty.
 * @return T The maximum element in the vector, or the default value if the
 * vector is empty.
 */
template<typename T>
static inline T
max_element(const std::vector<T>& vec, const T defaultMax)
{
  if (vec.empty()) {
    return defaultMax;
  }
  if (vec.size() == 1) {
    return vec[0];
  }
  return *std::max_element(vec.begin(), vec.end());
}

/**
 * @brief Finds the index of a given value in a vector.
 *
 * This function searches for the first occurrence of a specified value in the
 * vector and returns its index. If the value is not found, it throws an
 * exception.
 *
 * @tparam T The type of elements in the vector.
 * @param vec The vector to search in.
 * @param val The value to search for.
 * @return size_t The index of the first occurrence of the value in the
 * vector.
 * @throws std::invalid_argument If the value is not found in the vector.
 */
template<typename T>
static inline size_t
index_of(const std::vector<T>& vec, const T& val)
{
  const typename std::vector<T>::const_iterator it =
    std::find(vec.begin(), vec.end(), val);
  if (it == vec.end()) {
    throw std::invalid_argument("Value must be present, not found in vector");
  }
  return static_cast<size_t>(std::distance(vec.begin(), it));
}

/**
 * @brief Calculates the Euclidean norm of each segment of a vector.
 *
 * This function divides the input vector into segments of a specified size
 * and calculates the Euclidean norm (L2 norm) of each segment. The results
 * are returned as a vector of norms.
 *
 * @param vecs The input vector to be segmented and processed.
 * @param segmentSize The size of each segment. Default is 3, which is common
 *                    for 3D vectors.
 * @return std::vector<double> A vector containing the norm of each segment.
 * @throws std::invalid_argument If segmentSize is not positive or if the
 * input vector's size is not a multiple of segmentSize.
 */
static inline std::vector<double>
segmentwise_norm(const Eigen::Ref<const Eigen::VectorXd>& vecs,
                 const size_t segmentSize = 3)
{
  INVALIDARG_EXP_IFN(segmentSize > 0, "Segmentwise requires a usable size");
  const size_t vecSize = static_cast<size_t>(vecs.size());
  INVALIDARG_EXP_IFN(vecSize % segmentSize == 0,
                     "The size of the supplied vector, " +
                       std::to_string(vecSize) +
                       " is not a multiple of the segment size, " +
                       std::to_string(segmentSize) + ".");
  if (vecSize == 0) {
    return {};
  }
  const Eigen::Index segIdx = static_cast<Eigen::Index>(segmentSize);
  const Eigen::Index nSegments =
    static_cast<Eigen::Index>(vecSize / segmentSize);
  std::vector<double> results(static_cast<size_t>(nSegments));
  Eigen::VectorXd::Map(results.data(), nSegments) =
    vecs.reshaped(segIdx, nSegments).colwise().norm();
  return results;
}

/**
 * @brief Calculates the maximum Euclidean norm among all segments of a
 * vector.
 *
 * This function divides the input vector into segments of a specified size
 * and calculates the Euclidean norm (L2 norm) of each segment. It then
 * returns the maximum norm value found across all segments.
 *
 * @param vecs The input vector to be segmented and processed.
 * @param segmentSize The size of each segment. Default is 3, which is common
 *                    for 3D vectors.
 * @return double The maximum norm value among all segments.
 * @throws std::invalid_argument If segmentSize is not positive or if the
 * input vector's size is not a multiple of segmentSize.
 */
static inline double
segmentwise_norm_max(const Eigen::Ref<const Eigen::VectorXd>& vecs,
                     const size_t segmentSize = 3)
{
  INVALIDARG_EXP_IFN(segmentSize > 0, "Segmentwise requires a usable size");
  const size_t vecSize = static_cast<size_t>(vecs.size());
  INVALIDARG_EXP_IFN(vecSize % segmentSize == 0,
                     "The size of the supplied vector, " +
                       std::to_string(vecSize) +
                       " is not a multiple of the segment size, " +
                       std::to_string(segmentSize) + ".");
  if (vecSize == 0) {
    return 0.;
  }
  const Eigen::Index segIdx = static_cast<Eigen::Index>(segmentSize);
  const Eigen::Index nSegments =
    static_cast<Eigen::Index>(vecSize / segmentSize);
  return vecs.reshaped(segIdx, nSegments).colwise().norm().maxCoeff();
}

/**
 * @brief Calculates the mean Euclidean norm of all segments of a vector.
 *
 * This function divides the input vector into segments of a specified size
 * and calculates the Euclidean norm (L2 norm) of each segment. It then
 * returns the mean (average) of all segment norms.
 *
 * @param vecs The input vector to be segmented and processed.
 * @param segmentSize The size of each segment. Default is 3, which is common
 *                    for 3D vectors.
 * @return double The mean norm value across all segments.
 * @throws std::invalid_argument If segmentSize is not positive or if the
 * input vector's size is not a multiple of segmentSize.
 */
static inline double
segmentwise_norm_mean(const Eigen::Ref<const Eigen::VectorXd>& vecs,
                      const size_t segmentSize = 3)
{
  INVALIDARG_EXP_IFN(segmentSize > 0, "Segmentwise requires a usable size");
  const size_t vecSize = static_cast<size_t>(vecs.size());
  INVALIDARG_EXP_IFN(vecSize % segmentSize == 0,
                     "The size of the supplied vector, " +
                       std::to_string(vecSize) +
                       " is not a multiple of the segment size, " +
                       std::to_string(segmentSize) + ".");
  if (vecSize == 0) {
    return 0.;
  }
  const Eigen::Index segIdx = static_cast<Eigen::Index>(segmentSize);
  const Eigen::Index nSegments =
    static_cast<Eigen::Index>(vecSize / segmentSize);
  return vecs.reshaped(segIdx, nSegments).colwise().norm().mean();
}

/**
 * @brief Checks if all components of a vector are finite numbers.
 *
 * This function iterates through each element of the input vector and checks
 * if it is a finite number (not infinity or NaN) using std::isfinite.
 * It returns false as soon as a non-finite element is encountered.
 *
 * @tparam IN The type of the vector or vector-like container.
 * @param vec The vector or vector-like container to check.
 * @return true If all elements in the vector are finite numbers.
 * @return false If at least one element in the vector is not a finite number.
 */

// For Eigen types
template<typename IN>
  requires requires(const IN& v) {
    { v.allFinite() } -> std::convertible_to<bool>;
  }
static inline bool
all_components_finite(const IN& vec)
{
  return vec.allFinite();
}

// For std::vector types
template<typename IN>
  requires requires { typename IN::value_type; } &&
           std::same_as<IN, std::vector<typename IN::value_type>>
static inline bool
all_components_finite(const IN& vec)
{
  return std::ranges::all_of(
    vec, [](const typename IN::value_type& val) { return std::isfinite(val); });
}

/**
 * @brief Remove a row from an Eigen vector
 *
 * @param vec
 * @param rowToRemove
 */
template<typename Derived>
static inline void
removeRow(Eigen::PlainObjectBase<Derived>& vec,
          unsigned int rowToRemove,
          bool noResize = false)
{
  INVALIDARG_EXP_IFN(vec.size() > rowToRemove,
                     "Cannot remove row " + std::to_string(rowToRemove) +
                       " from vector with size " + std::to_string(vec.size()) +
                       "!");
  const Eigen::Index numRows = vec.size() - 1;
  vec.segment(rowToRemove, numRows - rowToRemove) =
    vec.segment(rowToRemove + 1, numRows - rowToRemove);
  if (!noResize) {
    vec.conservativeResize(numRows);
  }
}

/**
 * @brief Remove sequential rows from an Eigen vector
 *
 * @param vec
 * @param rowToRemove
 */
template<typename Derived>
static inline void
removeRows(Eigen::PlainObjectBase<Derived>& vec,
           unsigned int rowToStartRemove,
           unsigned int nrOfRowsToRemove,
           bool noResize = false)
{
  const Eigen::Index firstRemoved = static_cast<Eigen::Index>(rowToStartRemove);
  const Eigen::Index nrRemoved = static_cast<Eigen::Index>(nrOfRowsToRemove);
  INVALIDINDEX_EXP_IFN(
    vec.size() >= firstRemoved + nrRemoved,
    "Cannot remove rows " + std::to_string(nrOfRowsToRemove) + " from " +
      std::to_string(rowToStartRemove) + " from vector with size " +
      std::to_string(vec.size()) + "!");
  const Eigen::Index numRows = vec.size() - nrRemoved;
  vec.segment(firstRemoved, numRows - firstRemoved) =
    vec.segment(firstRemoved + nrRemoved, numRows - firstRemoved);
  if (!noResize) {
    vec.conservativeResize(numRows);
  }
}

/**
 * @brief Remove multiple sequential rows from an Eigen vector based on
 * indices
 *
 * @param vec the Eigen vector to remove the rows from
 * @param indicesToRemove the indices of the rows to remove
 * @param isSorted whether the indices are already sorted in descending order
 * @param isUnique whether the indices are unique or not
 */
template<typename Derived>
static inline void
removeRows(Eigen::PlainObjectBase<Derived>& vec,
           std::vector<size_t>& indicesToRemove,
           bool isSorted = false,
           bool isUnique = false)
{
  if (indicesToRemove.empty())
    return;

  /* Sort indices in descending order */
  if (!isSorted) {
    std::ranges::sort(indicesToRemove, std::greater<size_t>());
  }

  /* Remove duplicates */
  if (!isUnique) {
    indicesToRemove.erase(std::ranges::unique(indicesToRemove).begin(),
                          indicesToRemove.end());
  }
  /* Check if the largest index is valid */
  if (indicesToRemove[0] >= static_cast<size_t>(vec.size())) {
    throw std::out_of_range("Index out of range");
  }

  size_t j = 0;
  for (size_t i = 0; i < static_cast<size_t>(vec.size()); ++i) {
    if (j < indicesToRemove.size() &&
        i == indicesToRemove[indicesToRemove.size() - j - 1]) {
      ++j;
    } else {
      vec[static_cast<Eigen::Index>(i - j)] = vec[static_cast<Eigen::Index>(i)];
    }
  }

  vec.conservativeResize(static_cast<Eigen::Index>(
    static_cast<size_t>(vec.size()) - indicesToRemove.size()));
}

/**
 * @brief Remove multiple sequential rows from an Eigen vector based on
 * indices
 *
 * @param vec the Eigen vector to remove the rows from
 * @param indicesToRemove the indices of the rows to remove
 * @param isSorted whether the indices are already sorted in descending order
 * @param isUnique whether the indices are unique or not
 */
template<typename T>
static inline void
removeRows(std::vector<T>& vec,
           std::vector<size_t>& indicesToRemove,
           const bool isSorted = false,
           const bool isUnique = false)
{
  if (indicesToRemove.empty())
    return;

  /* Sort indices in descending order */
  if (!isSorted) {
    std::ranges::sort(indicesToRemove, std::greater<size_t>());
  }

  /* Remove duplicates */
  if (!isUnique) {
    indicesToRemove.erase(std::ranges::unique(indicesToRemove).begin(),
                          indicesToRemove.end());
  }
  /* Check if the largest index is valid */
  if (indicesToRemove[0] >= vec.size()) {
    throw std::out_of_range("Index " + std::to_string(indicesToRemove[0]) +
                            " is out of range for a vector of size " +
                            std::to_string(vec.size()) + ".");
  }

  size_t j = 0;
  for (size_t i = 0; i < vec.size(); ++i) {
    if (j < indicesToRemove.size() &&
        i == indicesToRemove[indicesToRemove.size() - j - 1]) {
      ++j;
    } else {
      vec[i - j] = vec[i];
    }
  }

  vec.resize(vec.size() - indicesToRemove.size());
}

static inline std::vector<long int>
getMappingForRenumbering(const std::vector<size_t>& removedValues,
                         const size_t nRemovableValues)
{
  // make sure things are sorted
  for (long int i = static_cast<long int>(removedValues.size()) - 2; i >= 0;
       --i) {
    INVALIDARG_EXP_IFN(
      removedValues[static_cast<size_t>(i + 1)] <
        removedValues[static_cast<size_t>(i)],
      "Values to remove must be sorted descending and unique, got values " +
        std::to_string(removedValues[static_cast<size_t>(i)]) + "@" +
        std::to_string(i) + " and " +
        std::to_string(removedValues[static_cast<size_t>(i + 1)]) + "@" +
        std::to_string(i + 1) + ".");
  }

  // for performance reasons, first assemble a new mapping
  std::vector<long int> newMapping(nRemovableValues, -1);
  long int idxInDeletedStrands =
    static_cast<long int>(removedValues.size()) - 1;
  long int nDeletedSoFar = 0;
  for (size_t i = 0; i < nRemovableValues; ++i) {
    if (idxInDeletedStrands >= 0 &&
        i == removedValues[static_cast<size_t>(idxInDeletedStrands)]) {
      idxInDeletedStrands -= 1;
      nDeletedSoFar += 1;
    } else {
      newMapping[i] = static_cast<long int>(i) - nDeletedSoFar;
    }
  }

  return newMapping;
}

/**
 * @brief Look up the new number of `value` in a mapping from
 * getMappingForRenumbering().
 *
 * @throws std::out_of_range if the value is not covered by the mapping, or if
 * it is one of the removed values
 */
template<typename T>
static inline T
renumberedValue(const T value, const std::vector<long int>& newMapping)
{
  INVALIDINDEX_EXP_IFN(value >= static_cast<T>(0) &&
                         static_cast<size_t>(value) < newMapping.size(),
                       "Cannot renumber " + std::to_string(value) +
                         " with a mapping of size " +
                         std::to_string(newMapping.size()) + ".");
  const long int newValue = newMapping[static_cast<size_t>(value)];
  INVALIDINDEX_EXP_IFN(newValue >= 0,
                       "Cannot renumber " + std::to_string(value) +
                         ", as it has been removed.");
  return static_cast<T>(newValue);
}

/**
 * In a vector of vectors of indices to another structure,
 * renumber the indices to compensate for indices that have been removed in
 * the other structure.
 *
 * @param v the vector of vectors to renumber
 * @param newMapping the mapping from getMappingForRenumbering()
 * @throws std::out_of_range see renumberedValue()
 */
static inline void
renumberWithMapping(std::vector<std::vector<size_t>>& v,
                    const std::vector<long int>& newMapping)
{
  // then, apply this mapping to all strands
  for (size_t linkI = 0; linkI < v.size(); ++linkI) {
    for (size_t& strandIdx : v[linkI]) {
      strandIdx = renumberedValue(strandIdx, newMapping);
    }
  }
}

// For Eigen-like types
template<typename VecType>
  requires requires(VecType& v, const typename VecType::Index idx) {
    typename VecType::Scalar;
    v.size();
    v[idx] = static_cast<typename VecType::Scalar>(0);
  }
static inline void
renumberWithMapping(VecType& v, const std::vector<long int>& newMapping)
{
  for (size_t i = 0; i < static_cast<size_t>(v.size()); ++i) {
    const typename VecType::Index idx = static_cast<typename VecType::Index>(i);
    v[idx] = renumberedValue<typename VecType::Scalar>(v[idx], newMapping);
  }
}

// For std::vector types
template<typename T>
static inline void
renumberWithMapping(std::vector<T>& v, const std::vector<long int>& newMapping)
{
  for (T& value : v) {
    value = renumberedValue(value, newMapping);
  }
}

/**
 * @brief Appends elements from another vector to the end of the current
 * vector.
 *
 * @tparam T The type of elements in the vectors.
 * @param v The vector to which to append elements.
 * @param other The vector from which to append elements.
 * @param startOffset The starting index in the other vector to append.
 * @param endOffset The offset to the end of the other vector to append.
 * @note The order of elements in the current vector remains unchanged.
 */
template<typename T>
static inline void
append(std::vector<T>& v,
       const std::vector<T>& other,
       const int startOffset = 0,
       const int endOffset = 0)
{
  INVALIDARG_EXP_IFN(startOffset >= 0 && endOffset >= 0,
                     "Invalid offset, needs to be non-negative.");
  INVALIDARG_EXP_IFN(
    static_cast<size_t>(startOffset) + static_cast<size_t>(endOffset) <=
      other.size(),
    "Invalid offset, expected total to at most skip adding "
    "the whole vector, got " +
      std::to_string(startOffset) + " + " + std::to_string(endOffset) +
      " vs. a total size of " + std::to_string(other.size()) + ".");
  v.insert(v.end(), other.begin() + startOffset, other.end() - endOffset);
}

/**
 * @brief Appends elements from the end another vector to the end of the
 * current vector.
 *
 * @tparam T The type of elements in the vectors.
 * @param v The vector to which to append elements.
 * @param other The vector from which to append elements.
 * @param startOffset The starting index (from the end) in the other vector to
 * append.
 * @param endOffset The offset to the end (from the start) of the other vector
 * to append.
 * @note The order of elements in the current vector remains unchanged.
 */
template<typename T>
static inline void
append_inverse(std::vector<T>& v,
               const std::vector<T>& other,
               const int startOffset = 0,
               const int endOffset = 0)
{
  INVALIDARG_EXP_IFN(startOffset >= 0 && endOffset >= 0,
                     "Invalid offset, needs to be non-negative.");
  INVALIDARG_EXP_IFN(
    static_cast<size_t>(startOffset) + static_cast<size_t>(endOffset) <=
      other.size(),
    "Invalid offset, expected total to at most skip adding "
    "the whole vector, got " +
      std::to_string(startOffset) + " + " + std::to_string(endOffset) +
      " vs. a total size of " + std::to_string(other.size()) + ".");
  v.insert(v.end(), other.rbegin() + startOffset, other.rend() - endOffset);
}

/**
 * @brief Prepends elements from another vector to the beginning of the
 * current vector.
 *
 * @tparam T The type of elements in the vectors.
 * @param v The vector to which to prepend elements.
 * @param startOffset The starting index in the vector to prepend from.
 * @param endOffset The offset to the end of the other vector to prepend from.
 * @param other The vector from which to prepend elements.
 */
template<typename T>
static inline void
prepend(std::vector<T>& v,
        const std::vector<T>& other,
        const int startOffset = 0,
        const int endOffset = 0)
{
  INVALIDARG_EXP_IFN(startOffset >= 0 && endOffset >= 0,
                     "Invalid offset, needs to be non-negative.");
  INVALIDARG_EXP_IFN(
    static_cast<size_t>(startOffset) + static_cast<size_t>(endOffset) <=
      other.size(),
    "Invalid offset, expected total to at most skip adding "
    "the whole vector, got " +
      std::to_string(startOffset) + " + " + std::to_string(endOffset) +
      " vs. a total size of " + std::to_string(other.size()) + ".");
  v.insert(v.begin(), other.begin() + startOffset, other.end() - endOffset);
}

/**
 * @brief Prepends elements from the end of another vector to the beginning of
 * the current vector.
 *
 * @tparam T The type of elements in the vectors.
 * @param v The vector to which to prepend elements.
 * @param startOffset The starting index (from the end) in the other vector to
 * append.
 * @param endOffset The offset to the end (from the start) of the other vector
 * to append.
 * @param other The vector from which to prepend elements.
 */
template<typename T>
static inline void
prepend_inverse(std::vector<T>& v,
                const std::vector<T>& other,
                const int startOffset = 0,
                const int endOffset = 0)
{
  INVALIDARG_EXP_IFN(startOffset >= 0 && endOffset >= 0,
                     "Invalid offset, needs to be non-negative.");
  INVALIDARG_EXP_IFN(
    static_cast<size_t>(startOffset) + static_cast<size_t>(endOffset) <=
      other.size(),
    "Invalid offset, expected total to at most skip adding "
    "the whole vector, got " +
      std::to_string(startOffset) + " + " + std::to_string(endOffset) +
      " vs. a total size of " + std::to_string(other.size()) + ".");
  v.insert(v.begin(), other.rbegin() + startOffset, other.rend() - endOffset);
}

template<typename T>
static inline void
sort_remove_duplicates(std::vector<T>& v)
{
  std::ranges::sort(v);
  v.erase(std::ranges::unique(v).begin(), v.end());
}

/**
 * @brief Finds the index of the first occurrence of a value in a vector,
 * starting from a specified position.
 *
 * If the value is found at the start position, the function searches
 * backwards to find the first index. Otherwise, it searches forward from the
 * start position.
 *
 * @tparam T The type of elements in the vector.
 * @param v The vector to search in.
 * @param value The value to search for.
 * @param start The starting index for the search (default is 0).
 * @return size_t The index of the first occurrence of the value, or the size
 * of the vector if not found or if start is beyond the end.
 */
template<typename T>
static inline size_t
first_occuring_index(const std::vector<T>& v, const T value, size_t start = 0)
{
  if (start >= v.size()) {
    return v.size();
  }
  if (v[start] == value) {
    for (long int i = static_cast<long int>(start); i >= 0; i--) {
      if (v[static_cast<size_t>(i)] != value) {
        return static_cast<size_t>(i + 1);
      }
    }
    return 0;
  } else {
    for (size_t i = start; i < v.size(); i++) {
      if (v[i] == value) {
        return i;
      }
    }
  }
  return v.size();
}

template<typename IN>
static inline std::vector<IN>
interleave(const std::vector<IN>& in1, const std::vector<IN>& in2)
{
  size_t size = in1.size();
  INVALIDARG_EXP_IFN(size == in2.size(),
                     "Can only interleave vectors of the same size, got " +
                       std::to_string(size) + " and " +
                       std::to_string(in2.size()) + ".");
  std::vector<IN> out;
  out.reserve(2 * size);
  // interleave until at least one container is done
  for (size_t i = 0; i < size; ++i) {
    out.push_back(in1[i]);
    out.push_back(in2[i]);
  }

  return out; // both done
}

template<typename IN>
static inline bool
vector_has_duplicates(const std::vector<IN>& vec)
{
  std::vector<IN> vecSorted;
  vecSorted.reserve(vec.size());
  std::copy(vec.begin(), vec.end(), std::back_inserter(vecSorted));
  std::sort(vecSorted.begin(), vecSorted.end());
  return std::adjacent_find(vecSorted.begin(), vecSorted.end()) !=
         vecSorted.end();
}

template<typename IN>
static inline bool
vector_approx_equal(const IN& v1,
                    const IN& v2,
                    const double absEps = 1e-12,
                    const bool echo = false)
{
  if (v1.size() != v2.size()) {
    return false;
  }
  for (decltype(v1.size()) i = 0; i < v1.size(); ++i) {
    if (!APPROX_EQUAL(v1[i], v2[i], absEps)) {
      if (echo) {
        std::cout << "Detected unequality: v1[" << i << "] = " << v1[i]
                  << ", v2[" << i << "] = " << v2[i] << std::endl;
      }
      return false;
    }
  }
  return true;
}

template<typename IN>
static inline bool
vector_approx_rel_equal(const IN& v1,
                        const IN& v2,
                        const double eps = 1e-12,
                        const bool echo = false)
{
  if (v1.size() != v2.size()) {
    return false;
  }
  for (decltype(v1.size()) i = 0; i < v1.size(); ++i) {
    if (!APPROX_REL_EQUAL(v1[i], v2[i], eps)) {
      if (echo) {
        std::cout << "Detected unequality: v1[" << i << "] = " << v1[i]
                  << ", v2[" << i << "] = " << v2[i] << std::endl;
      }
      return false;
    }
  }
  return true;
}

/**
 * @brief Add an element to a (assumed) sorted vector where it belongs
 *
 * @tparam IN the vector's template parameter
 * @param vec the vector to add the element to
 * @param value the element to add
 */
template<typename IN>
static inline void
addToSorted(std::vector<IN>& vec, IN value)
{
  auto it = std::upper_bound(vec.begin(), vec.end(), value);
  vec.insert(it, value);
}
}
