#pragma once
#ifdef CEREALIZABLE

#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <type_traits>

#include "./VectorUtils.h"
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
}

////////////////////////////////////////////////////////////////
// MARK: Eigen objects serialization of

// if we can store binary data
template<class Archive, class Derived>
inline typename std::enable_if<
  traits::is_output_serializable<BinaryData<typename Derived::Scalar>,
                                 Archive>::value,
  void>::type
CEREAL_SAVE_FUNCTION_NAME(Archive& ar, Eigen::PlainObjectBase<Derived> const& m)
{
  typedef Eigen::PlainObjectBase<Derived> ArrT;
  if (ArrT::RowsAtCompileTime == Eigen::Dynamic) {
    ar(m.rows());
  }
  if (ArrT::ColsAtCompileTime == Eigen::Dynamic) {
    ar(m.cols());
  }
  ar(binary_data(m.data(),
                 static_cast<std::size_t>(m.size()) *
                   sizeof(typename Derived::Scalar)));
}

template<class Archive, class Derived>
inline typename std::enable_if<
  traits::is_input_serializable<BinaryData<typename Derived::Scalar>,
                                Archive>::value,
  void>::type
CEREAL_LOAD_FUNCTION_NAME(Archive& ar, Eigen::PlainObjectBase<Derived>& m)
{
  typedef Eigen::PlainObjectBase<Derived> ArrT;
  Eigen::Index rows = ArrT::RowsAtCompileTime, cols = ArrT::ColsAtCompileTime;
  if (rows == Eigen::Dynamic) {
    ar(rows);
  }
  if (cols == Eigen::Dynamic) {
    ar(cols);
  }
  m.resize(rows, cols);
  ar(binary_data(m.data(),
                 static_cast<std::size_t>(static_cast<std::size_t>(rows) *
                                          static_cast<std::size_t>(cols) *
                                          sizeof(typename Derived::Scalar))));
}

// if we cannot store binary data
template<class Archive, class Derived>
inline typename std::enable_if<
  !traits::is_output_serializable<BinaryData<typename Derived::Scalar>,
                                  Archive>::value,
  void>::type
CEREAL_SAVE_FUNCTION_NAME(Archive& ar, Eigen::PlainObjectBase<Derived> const& m)
{
  ar(m.rows());
  ar(m.cols());

  for (Eigen::Index i = 0; i < m.rows(); ++i) {
    for (Eigen::Index j = 0; j < m.cols(); ++j) {
      ar(m(i, j));
    }
  }
}

template<class Archive, class Derived>
inline typename std::enable_if<
  !traits::is_input_serializable<BinaryData<typename Derived::Scalar>,
                                 Archive>::value,
  void>::type
CEREAL_LOAD_FUNCTION_NAME(Archive& ar, Eigen::PlainObjectBase<Derived>& m)
{
  Eigen::Index rows;
  ar(rows);
  Eigen::Index cols;
  ar(cols);
  m.resize(static_cast<Eigen::Index>(rows), static_cast<Eigen::Index>(cols));
  for (Eigen::Index i = 0; i < static_cast<Eigen::Index>(rows); ++i) {
    for (Eigen::Index j = 0; j < static_cast<Eigen::Index>(cols); ++j) {
      ar(m(i, j));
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
  mat.resize(rows, cols);
  std::vector<Eigen::Triplet<Scalar, StorageIndex>> triplets;
  triplets.reserve(static_cast<size_t>(nonZeros));
  for (Eigen::Index i = 0; i < nonZeros; ++i) {
    Eigen::Index r = 0, c = 0;
    Scalar v = 0;
    ar(r, c, v);
    triplets.emplace_back(
      static_cast<StorageIndex>(r), static_cast<StorageIndex>(c), v);
  }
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
  std::stringstream os;
  {
    cereal::BinaryOutputArchive oarchive(os);
    oarchive(obj);
  }
  return os.str();
}

template<typename T>
void
deserializeFromString(T& obj, const std::string& in)
{
  std::stringstream is(in);
  cereal::BinaryInputArchive iarchive(is);
  iarchive(obj);
}

template<typename T>
void
serializeToFile(const T& obj, const std::string file)
{
  std::ofstream os(file);
  if (file.ends_with("json")) {
    cereal::JSONOutputArchive oarchive(os);
    oarchive(obj);
  } else if (file.ends_with("xml")) {
    cereal::XMLOutputArchive oarchive(os);
    oarchive(obj);
  } else {
    cereal::BinaryOutputArchive oarchive(os);
    oarchive(obj);
  }
}

template<typename T>
void
deserializeFromFile(T& obj, const std::string file)
{
  std::ifstream is(file);
  if (file.ends_with("json")) {
    cereal::JSONInputArchive iarchive(is);
    iarchive(obj);
  } else if (file.ends_with("xml")) {
    cereal::XMLInputArchive iarchive(is);
    iarchive(obj);
  } else {
    cereal::BinaryInputArchive iarchive(is);
    iarchive(obj);
  }
}
}

#endif
