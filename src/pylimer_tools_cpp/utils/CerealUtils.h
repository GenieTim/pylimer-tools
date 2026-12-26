#pragma once
#ifdef CEREALIZABLE

#include <algorithm>
#include <fstream>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "./utilityMacros.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <cereal/archives/binary.hpp>
#include <cereal/archives/json.hpp>
#include <cereal/archives/xml.hpp>
// #include <cereal/types/map.hpp>
// #include <cereal/types/set.hpp>
#include <cereal/types/array.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/polymorphic.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>

namespace cereal {
////////////////////////////////////////////////////////////////
// MARK: randomness serialization
template<class Archive>
void
save(Archive& archive,
     const std::uniform_real_distribution<double>& distribution)
{
  archive(distribution.a(), distribution.b());
}

template<class Archive>
void
load(Archive& archive, std::uniform_real_distribution<double>& distribution)
{
  double a, b;
  archive(a, b);
  if (!(a <= b)) {
    throw Exception("Invalid serialized uniform distribution: bounds " +
                    std::to_string(a) + " and " + std::to_string(b) + ".");
  }
  distribution = std::uniform_real_distribution<double>(a, b);
}

template<class Archive>
void
save(Archive& archive, const std::mt19937& mt)
{
  std::ostringstream oss;
  oss << mt;
  archive(oss.str());
}

template<class Archive>
void
load(Archive& archive, std::mt19937& mt)
{
  std::string str;
  archive(str);
  std::istringstream iss(str);
  iss >> mt;
  if (iss.fail()) {
    throw Exception("Invalid serialized state of a random number generator.");
  }
}

////////////////////////////////////////////////////////////////
// MARK: Eigen objects serialization of

/**
 * @brief Check deserialized dimensions before they are used to allocate, or
 * passed to Eigen, which only asserts their validity.
 *
 * @tparam Derived the dense type to load
 */
template<class Derived>
inline void
validateDenseDimensions(const Eigen::Index rows, const Eigen::Index cols)
{
  using ArrT = Eigen::PlainObjectBase<Derived>;
  const auto isCompatible = [](const Eigen::Index size,
                               const Eigen::Index fixedSize,
                               const Eigen::Index maxSize) -> bool {
    return size >= 0 && (fixedSize == Eigen::Dynamic || size == fixedSize) &&
           (maxSize == Eigen::Dynamic || size <= maxSize);
  };
  constexpr Eigen::Index maxNrOfElements =
    std::numeric_limits<Eigen::Index>::max() /
    static_cast<Eigen::Index>(sizeof(typename Derived::Scalar));
  if (!isCompatible(
        rows, ArrT::RowsAtCompileTime, ArrT::MaxRowsAtCompileTime) ||
      !isCompatible(
        cols, ArrT::ColsAtCompileTime, ArrT::MaxColsAtCompileTime) ||
      (cols > 0 && rows > maxNrOfElements / cols)) {
    throw Exception("Invalid serialized matrix dimensions: " +
                    std::to_string(rows) + " x " + std::to_string(cols) + ".");
  }
}

template<class Archive, class Derived>
inline void
CEREAL_SAVE_FUNCTION_NAME(Archive& ar, Eigen::PlainObjectBase<Derived> const& m)
{
  if constexpr (traits::is_output_serializable<
                  BinaryData<typename Derived::Scalar>,
                  Archive>::value) {
    using ArrT = Eigen::PlainObjectBase<Derived>;
    if (ArrT::RowsAtCompileTime == Eigen::Dynamic) {
      ar(m.rows());
    }
    if (ArrT::ColsAtCompileTime == Eigen::Dynamic) {
      ar(m.cols());
    }
    ar(binary_data(m.data(),
                   static_cast<std::size_t>(m.size()) *
                     sizeof(typename Derived::Scalar)));
  } else {
    ar(m.rows());
    ar(m.cols());

    for (Eigen::Index i = 0; i < m.rows(); ++i) {
      for (Eigen::Index j = 0; j < m.cols(); ++j) {
        ar(m(i, j));
      }
    }
  }
}

template<class Archive, class Derived>
inline void
CEREAL_LOAD_FUNCTION_NAME(Archive& ar, Eigen::PlainObjectBase<Derived>& m)
{
  if constexpr (traits::is_input_serializable<
                  BinaryData<typename Derived::Scalar>,
                  Archive>::value) {
    using ArrT = Eigen::PlainObjectBase<Derived>;
    Eigen::Index rows = ArrT::RowsAtCompileTime;
    Eigen::Index cols = ArrT::ColsAtCompileTime;
    if (rows == Eigen::Dynamic) {
      ar(rows);
    }
    if (cols == Eigen::Dynamic) {
      ar(cols);
    }
    validateDenseDimensions<Derived>(rows, cols);
    m.resize(rows, cols);
    ar(binary_data(m.data(),
                   static_cast<std::size_t>(static_cast<std::size_t>(rows) *
                                            static_cast<std::size_t>(cols) *
                                            sizeof(typename Derived::Scalar))));
  } else {
    Eigen::Index rows = 0;
    ar(rows);
    Eigen::Index cols = 0;
    ar(cols);
    validateDenseDimensions<Derived>(rows, cols);
    m.resize(rows, cols);
    for (Eigen::Index i = 0; i < rows; ++i) {
      for (Eigen::Index j = 0; j < cols; ++j) {
        ar(m(i, j));
      }
    }
  }
}

template<class Archive, typename Scalar, int Options, typename StorageIndex>
inline void
CEREAL_SAVE_FUNCTION_NAME(
  Archive& ar,
  const Eigen::SparseMatrix<Scalar, Options, StorageIndex>& mat)
{
  Eigen::Index rows = mat.rows();
  Eigen::Index cols = mat.cols();
  Eigen::Index nonZeros = mat.nonZeros();
  ar(rows, cols, nonZeros);
  for (Eigen::Index k = 0; k < mat.outerSize(); ++k) {
    for (typename Eigen::SparseMatrix<Scalar, Options, StorageIndex>::
           InnerIterator it(mat, k);
         it;
         ++it) {
      Eigen::Index r = it.row();
      Eigen::Index c = it.col();
      Scalar v = it.value();
      ar(r, c, v);
    }
  }
}

template<class Archive, typename Scalar, int Options, typename StorageIndex>
inline void
CEREAL_LOAD_FUNCTION_NAME(
  Archive& ar,
  Eigen::SparseMatrix<Scalar, Options, StorageIndex>& mat)
{
  Eigen::Index rows = 0;
  Eigen::Index cols = 0;
  Eigen::Index nonZeros = 0;
  ar(rows, cols, nonZeros);
  constexpr StorageIndex maxIndex = std::numeric_limits<StorageIndex>::max();
  if (rows < 0 || cols < 0 || nonZeros < 0 || rows > maxIndex ||
      cols > maxIndex || nonZeros > maxIndex ||
      (nonZeros > 0 &&
       (rows == 0 || cols == 0 || (nonZeros - 1) / cols >= rows))) {
    throw Exception("Invalid serialized sparse matrix dimensions: " +
                    std::to_string(rows) + " x " + std::to_string(cols) +
                    " with " + std::to_string(nonZeros) + " non-zeros.");
  }
  std::vector<Eigen::Triplet<Scalar, StorageIndex>> triplets;
  // a corrupt count must not lead to a huge allocation: beyond this, the memory
  // only grows with the entries that are really there
  constexpr Eigen::Index maxInitialReserve = Eigen::Index{ 1 } << 20;
  triplets.reserve(static_cast<size_t>(std::min(nonZeros, maxInitialReserve)));
  for (Eigen::Index i = 0; i < nonZeros; ++i) {
    Eigen::Index r = 0, c = 0;
    Scalar v = 0;
    ar(r, c, v);
    if (r < 0 || r >= rows || c < 0 || c >= cols) {
      throw Exception("Invalid serialized sparse matrix entry at (" +
                      std::to_string(r) + ", " + std::to_string(c) + ") of a " +
                      std::to_string(rows) + " x " + std::to_string(cols) +
                      " matrix.");
    }
    triplets.emplace_back(
      static_cast<StorageIndex>(r), static_cast<StorageIndex>(c), v);
  }
  mat.resize(rows, cols);
  mat.setFromTriplets(triplets.begin(), triplets.end());
}

} // namespace cereal

//////////////////////////////////////////////////////////////////////////////////
// MARK: actual utils to serialize fast
namespace pylimer_tools::utils {

template<typename T>
std::string
serializeToString(const T& obj)
{
  std::ostringstream os;
  {
    cereal::BinaryOutputArchive oarchive(os);
    oarchive(obj);
  }
  return std::move(os).str();
}

template<typename T>
void
deserializeFromString(T& obj, const std::string& in)
{
  std::istringstream is(in);
  cereal::BinaryInputArchive iarchive(is);
  iarchive(obj);
}

enum class ArchiveFormat
{
  BINARY,
  JSON,
  XML
};

/**
 * @brief Deduce the archive format from the ending of the file name.
 */
inline ArchiveFormat
getArchiveFormat(const std::string& file)
{
  if (file.ends_with("json")) {
    return ArchiveFormat::JSON;
  }
  if (file.ends_with("xml")) {
    return ArchiveFormat::XML;
  }
  return ArchiveFormat::BINARY;
}

/**
 * @brief The mode to open a file with, in addition to in/out. Without
 * `binary`, Windows translates line endings, which corrupts binary archives.
 */
inline std::ios::openmode
getArchiveOpenMode(const ArchiveFormat format)
{
  return format == ArchiveFormat::BINARY ? std::ios::binary
                                         : std::ios::openmode{};
}

/**
 * @throws std::runtime_error if the file cannot be opened or written
 */
template<typename T>
void
serializeToFile(const T& obj, const std::string& file)
{
  const ArchiveFormat format = getArchiveFormat(file);
  std::ofstream os(file, std::ios::out | getArchiveOpenMode(format));
  RUNTIME_EXP_IFN(os.is_open(),
                  "Failed to open file '" + file + "' for writing.");
  // the archives write their end when they are destructed
  switch (format) {
    case ArchiveFormat::JSON: {
      cereal::JSONOutputArchive oarchive(os);
      oarchive(obj);
      break;
    }
    case ArchiveFormat::XML: {
      cereal::XMLOutputArchive oarchive(os);
      oarchive(obj);
      break;
    }
    case ArchiveFormat::BINARY:
    default: {
      cereal::BinaryOutputArchive oarchive(os);
      oarchive(obj);
      break;
    }
  }
  os.close();
  RUNTIME_EXP_IFN(!os.fail(), "Failed to write file '" + file + "'.");
}

/**
 * @throws std::runtime_error if the file cannot be opened or its content is
 * invalid
 */
template<typename T>
void
deserializeFromFile(T& obj, const std::string& file)
{
  const ArchiveFormat format = getArchiveFormat(file);
  std::ifstream is(file, std::ios::in | getArchiveOpenMode(format));
  RUNTIME_EXP_IFN(is.is_open(),
                  "Failed to open file '" + file + "' for reading.");
  switch (format) {
    case ArchiveFormat::JSON: {
      cereal::JSONInputArchive iarchive(is);
      iarchive(obj);
      break;
    }
    case ArchiveFormat::XML: {
      cereal::XMLInputArchive iarchive(is);
      iarchive(obj);
      break;
    }
    case ArchiveFormat::BINARY:
    default: {
      cereal::BinaryInputArchive iarchive(is);
      iarchive(obj);
      break;
    }
  }
  RUNTIME_EXP_IFN(!is.bad(), "Failed to read file '" + file + "'.");
}
}

#endif
