#pragma once

#include "../utils/utilityMacros.h"
#include "Box.h"
#include "EntityTypes.h"

#include <Eigen/Core>
#include <cmath>
#include <cstdint>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>

namespace pylimer_tools::entities {

class Atom
{
public:
  Atom(const AtomId idNow,
       const int typeNow,
       const double xNow,
       const double yNow,
       const double zNow,
       const int nxNow = 0,
       const int nyNow = 0,
       const int nzNow = 0)
    : id(idNow)
    , type(static_cast<int32_t>(typeNow))
    , nx(static_cast<int32_t>(nxNow))
    , ny(static_cast<int32_t>(nyNow))
    , nz(static_cast<int32_t>(nzNow))
    , x(xNow)
    , y(yNow)
    , z(zNow)
    , extraData_(nullptr)
  {
  }

  Atom(const AtomId idNow,
       const int typeNow,
       const double xNow,
       const double yNow,
       const double zNow,
       const int nxNow,
       const int nyNow,
       const int nzNow,
       std::unordered_map<std::string, double> extraProps)
    : id(idNow)
    , type(static_cast<int32_t>(typeNow))
    , nx(static_cast<int32_t>(nxNow))
    , ny(static_cast<int32_t>(nyNow))
    , nz(static_cast<int32_t>(nzNow))
    , x(xNow)
    , y(yNow)
    , z(zNow)
    , extraData_(nullptr)
  {
    for (const std::pair<const std::string, double>& entry : extraProps) {
      if (!isStandardPropertyKey(entry.first)) {
        if (this->extraData_ == nullptr) {
          this->extraData_ =
            std::make_unique<std::unordered_map<std::string, double>>();
        }
        this->extraData_->emplace(entry.first, entry.second);
      }
    }
  }

  explicit Atom(const std::unordered_map<std::string, double>& properties)
    : Atom(
        static_cast<AtomId>(std::llround(findPropertyOrZero(properties, "id"))),
        static_cast<int>(std::rint(findPropertyOrZero(properties, "type"))),
        findPropertyOrZero(properties, "x"),
        findPropertyOrZero(properties, "y"),
        findPropertyOrZero(properties, "z"),
        static_cast<int>(std::rint(findPropertyOrZero(properties, "nx"))),
        static_cast<int>(std::rint(findPropertyOrZero(properties, "ny"))),
        static_cast<int>(std::rint(findPropertyOrZero(properties, "nz"))))
  {
    for (const std::pair<const std::string, double>& entry : properties) {
      if (!isStandardPropertyKey(entry.first)) {
        if (this->extraData_ == nullptr) {
          this->extraData_ =
            std::make_unique<std::unordered_map<std::string, double>>();
        }
        this->extraData_->emplace(entry.first, entry.second);
      }
    }
  }

  Atom(const Atom& other)
    : id(other.id)
    , type(other.type)
    , nx(other.nx)
    , ny(other.ny)
    , nz(other.nz)
    , x(other.x)
    , y(other.y)
    , z(other.z)
    , extraData_(other.extraData_ != nullptr
                   ? std::make_unique<std::unordered_map<std::string, double>>(
                       *other.extraData_)
                   : nullptr)
  {
  }

  Atom& operator=(const Atom& other)
  {
    if (this == &other) {
      return *this;
    }
    this->id = other.id;
    this->type = other.type;
    this->nx = other.nx;
    this->ny = other.ny;
    this->nz = other.nz;
    this->x = other.x;
    this->y = other.y;
    this->z = other.z;
    if (other.extraData_ != nullptr) {
      if (this->extraData_ != nullptr) {
        *this->extraData_ = *other.extraData_;
      } else {
        this->extraData_ =
          std::make_unique<std::unordered_map<std::string, double>>(
            *other.extraData_);
      }
    } else {
      this->extraData_.reset();
    }
    return *this;
  }

  Atom(Atom&& other) noexcept = default;
  Atom& operator=(Atom&& other) noexcept = default;
  ~Atom() = default;

  bool operator==(const Atom& ref) const
  {
    // compare properties we know that they exist
    const bool stdPropertiesEqual =
      (this->id == ref.id && this->type == ref.type &&
       APPROX_EQUAL(this->x, ref.x, 1e-12) &&
       APPROX_EQUAL(this->y, ref.y, 1e-12) &&
       APPROX_EQUAL(this->z, ref.z, 1e-12) && this->nx == ref.nx &&
       this->ny == ref.ny && this->nz == ref.nz);
    if (!stdPropertiesEqual) {
      return false;
    }
    const std::unordered_map<std::string, double>& lhsExtra =
      this->getExtraData();
    const std::unordered_map<std::string, double>& rhsExtra =
      ref.getExtraData();
    if (lhsExtra.size() != rhsExtra.size()) {
      return false;
    }
    // if we have a match so far, compare the extra data
    for (const std::pair<const std::string, double>& entry : rhsExtra) {
      const std::unordered_map<std::string, double>::const_iterator it =
        lhsExtra.find(entry.first);
      if (it == lhsExtra.end()) {
        return false;
      }
      if (!APPROX_EQUAL(it->second, entry.second, 1e-12)) {
        return false;
      }
    }
    return true;
  }

  [[nodiscard]] Eigen::Vector3d vectorTo(const Atom& b, const Box& box) const
  {
    Eigen::Vector3d dist = b.getCoordinates() - this->getCoordinates();
    box.handlePBC(dist);
    return dist;
  }

  [[nodiscard]] Eigen::Vector3d vectorToUnwrapped(const Atom& b,
                                                  const Box& box) const
  {
    return b.getUnwrappedCoordinates(box) - this->getUnwrappedCoordinates(box);
  }

  [[nodiscard]] Eigen::Vector3d meanPositionWith(const Atom& b,
                                                 const Box& box) const
  {
    Eigen::Vector3d result =
      this->getCoordinates() + 0.5 * this->vectorTo(b, box);
    box.handlePBC(result); // move into box
    return result;
  }

  [[nodiscard]] Eigen::Vector3d meanPositionWithUnwrapped(const Atom& b,
                                                          const Box& box) const
  {
    Eigen::Vector3d result =
      this->getCoordinates() + 0.5 * this->vectorToUnwrapped(b, box);
    box.handlePBC(result); // move into box
    return result;
  }

  [[nodiscard]] double distanceTo(const Atom& b, const Box& box) const
  {
    return this->vectorTo(b, box).norm();
  }

  [[nodiscard]] double distanceToUnwrapped(const Atom& b, const Box& box) const
  {
    return this->vectorToUnwrapped(b, box).norm();
  }

  [[nodiscard]] AtomId getId() const { return this->id; }
  [[nodiscard]] int getType() const { return static_cast<int>(this->type); }
  [[nodiscard]] double getX() const { return this->x; }
  [[nodiscard]] double getY() const { return this->y; }
  [[nodiscard]] double getZ() const { return this->z; }
  [[nodiscard]] double getUnwrappedX(const Box& box) const
  {
    const Eigen::Matrix3d& cellMatrix = box.getCellMatrix();
    return this->x + (static_cast<double>(this->nx) * cellMatrix(0, 0)) +
           (static_cast<double>(this->ny) * cellMatrix(0, 1)) +
           (static_cast<double>(this->nz) * cellMatrix(0, 2));
  }
  [[nodiscard]] double getUnwrappedY(const Box& box) const
  {
    const Eigen::Matrix3d& cellMatrix = box.getCellMatrix();
    return this->y + (static_cast<double>(this->nx) * cellMatrix(1, 0)) +
           (static_cast<double>(this->ny) * cellMatrix(1, 1)) +
           (static_cast<double>(this->nz) * cellMatrix(1, 2));
  }
  [[nodiscard]] double getUnwrappedZ(const Box& box) const
  {
    const Eigen::Matrix3d& cellMatrix = box.getCellMatrix();
    return this->z + (static_cast<double>(this->nx) * cellMatrix(2, 0)) +
           (static_cast<double>(this->ny) * cellMatrix(2, 1)) +
           (static_cast<double>(this->nz) * cellMatrix(2, 2));
  }
  [[nodiscard]] int getNX() const { return static_cast<int>(this->nx); }
  [[nodiscard]] int getNY() const { return static_cast<int>(this->ny); }
  [[nodiscard]] int getNZ() const { return static_cast<int>(this->nz); }

  template<typename VectorType>
  void getCoordinates(VectorType& vec) const
  {
    INVALIDARG_EXP_IFN(vec.size() == 3,
                       "Expect coordinates to be in order x, y, z, i.e., a "
                       "vector or array of size 3.");
    vec[0] = this->getX();
    vec[1] = this->getY();
    vec[2] = this->getZ();
  }
  [[nodiscard]] Eigen::Vector3d getCoordinates() const
  {
    return Eigen::Vector3d(this->x, this->y, this->z);
  }
  template<typename VectorType>
  void getUnwrappedCoordinates(VectorType& vec, const Box& box) const
  {
    INVALIDARG_EXP_IFN(vec.size() == 3,
                       "Expect coordinates to be in order x, y, z, i.e., a "
                       "vector or array of size 3.");
    vec[0] = this->getUnwrappedX(box);
    vec[1] = this->getUnwrappedY(box);
    vec[2] = this->getUnwrappedZ(box);
  }
  [[nodiscard]] Eigen::Vector3d getUnwrappedCoordinates(const Box& box) const
  {
    Eigen::Vector3d coords = Eigen::Vector3d::Zero();
    this->getUnwrappedCoordinates<Eigen::Vector3d>(coords, box);
    return coords;
  }

  [[nodiscard]] const std::unordered_map<std::string, double>& getExtraData()
    const
  {
    if (this->extraData_ == nullptr) {
      static const std::unordered_map<std::string, double> emptyMap;
      return emptyMap;
    }
    return *this->extraData_;
  }

  [[nodiscard]] double getProperty(const std::string& property) const
  {
    if (this->extraData_ != nullptr) {
      const std::unordered_map<std::string, double>::const_iterator it =
        this->extraData_->find(property);
      if (it != this->extraData_->end()) {
        return it->second;
      }
    }
    if (property == "id") {
      return static_cast<double>(this->id);
    }
    if (property == "type") {
      return static_cast<double>(this->type);
    }
    if (property == "x") {
      return this->x;
    }
    if (property == "y") {
      return this->y;
    }
    if (property == "z") {
      return this->z;
    }
    if (property == "nx") {
      return static_cast<double>(this->nx);
    }
    if (property == "ny") {
      return static_cast<double>(this->ny);
    }
    if (property == "nz") {
      return static_cast<double>(this->nz);
    }
    throw std::out_of_range("Property '" + property + "' not found on Atom.");
  }

private:
  [[nodiscard]] static double findPropertyOrZero(
    const std::unordered_map<std::string, double>& props,
    const std::string& key)
  {
    const std::unordered_map<std::string, double>::const_iterator it =
      props.find(key);
    return (it != props.end()) ? it->second : 0.0;
  }

  [[nodiscard]] static bool isStandardPropertyKey(const std::string& key)
  {
    return key == "id" || key == "type" || key == "x" || key == "y" ||
           key == "z" || key == "nx" || key == "ny" || key == "nz";
  }

  AtomId id = 0;
  int32_t type = 0;
  int32_t nx = 0;
  int32_t ny = 0;
  int32_t nz = 0;
  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
  std::unique_ptr<std::unordered_map<std::string, double>> extraData_ = nullptr;
};

} // namespace pylimer_tools::entities
