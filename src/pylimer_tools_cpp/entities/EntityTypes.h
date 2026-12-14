#pragma once

#include <cstdint>
#include <functional>
#include <limits>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace pylimer_tools::entities {

using AtomId = int64_t;
using VertexIdx = uint32_t;
using EdgeIdx = uint32_t;

constexpr VertexIdx kInvalidVertexIdx = std::numeric_limits<VertexIdx>::max();
constexpr EdgeIdx kInvalidEdgeIdx = std::numeric_limits<EdgeIdx>::max();

struct TransparentStringHash
{
  using is_transparent = void;
  size_t operator()(const std::string_view sv) const noexcept
  {
    return std::hash<std::string_view>{}(sv);
  }
};

template<typename V>
using StringUnorderedMap =
  std::unordered_map<std::string, V, TransparentStringHash, std::equal_to<>>;

enum class MoleculeType : int
{
  UNDEFINED = 0,
  NETWORK_STRAND = 1,
  PRIMARY_LOOP = 2,
  DANGLING_CHAIN = 3,
  FREE_CHAIN = 4
};

struct BondList
{
  std::vector<AtomId> from{};
  std::vector<AtomId> to{};
  std::vector<int32_t> type{};

  [[nodiscard]] size_t size() const noexcept { return this->from.size(); }
  [[nodiscard]] bool empty() const noexcept { return this->from.empty(); }
  void clear() noexcept
  {
    this->from.clear();
    this->to.clear();
    this->type.clear();
  }
  bool operator==(const BondList& other) const = default;
};

struct EdgeList
{
  std::vector<VertexIdx> from{};
  std::vector<VertexIdx> to{};
  std::vector<int32_t> type{};

  [[nodiscard]] size_t size() const noexcept { return this->from.size(); }
  [[nodiscard]] bool empty() const noexcept { return this->from.empty(); }
  void clear() noexcept
  {
    this->from.clear();
    this->to.clear();
    this->type.clear();
  }
  bool operator==(const EdgeList& other) const = default;
};

struct AngleList
{
  std::vector<AtomId> from{};
  std::vector<AtomId> via{};
  std::vector<AtomId> to{};
  std::vector<int32_t> type{};

  [[nodiscard]] size_t size() const noexcept { return this->from.size(); }
  [[nodiscard]] bool empty() const noexcept { return this->from.empty(); }
  void clear() noexcept
  {
    this->from.clear();
    this->via.clear();
    this->to.clear();
    this->type.clear();
  }
  bool operator==(const AngleList& other) const = default;
};

struct DihedralList
{
  std::vector<AtomId> from{};
  std::vector<AtomId> via1{};
  std::vector<AtomId> via2{};
  std::vector<AtomId> to{};
  std::vector<int64_t> type{};

  [[nodiscard]] size_t size() const noexcept { return this->from.size(); }
  [[nodiscard]] bool empty() const noexcept { return this->from.empty(); }
  void clear() noexcept
  {
    this->from.clear();
    this->via1.clear();
    this->via2.clear();
    this->to.clear();
    this->type.clear();
  }
  bool operator==(const DihedralList& other) const = default;
};

} // namespace pylimer_tools::entities
