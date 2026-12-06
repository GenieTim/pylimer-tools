#include "Universe.h"
#include "../sim/MEHPUtilityStructures.h"
#include "../topo/EntanglementDetector.h"
#include "../topo/TopologyCalc.h"
#include "../utils/BoolUtils.h"
#include "../utils/Counter.h"
#include "../utils/GraphUtils.h"
#include "../utils/StringUtils.h"
#include "../utils/VectorUtils.h"
#include "Box.h"
#include "EigenNeighbourList.h"

#include <Eigen/Dense>

extern "C"
{
#include <igraph/igraph.h>
}
#include <algorithm>
#include <cassert>
#include <iterator> // for back_inserter
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#ifdef OPENMP_FOUND
#include <omp.h>
#endif

namespace pylimer_tools::entities {

igraph_error_t
count_found_cycle(const igraph_vector_int_t* vertices,
                  const igraph_vector_int_t* edges,
                  void* arg)
{
  pylimer_tools::utils::Counter<int>* loopLengths =
    static_cast<pylimer_tools::utils::Counter<int>*>(arg);
  loopLengths->increment(static_cast<int>(igraph_vector_int_size(vertices)));
  return IGRAPH_SUCCESS;
};

Universe::Universe(const Box& box)
{
  this->box = box;
}

Universe::Universe(const double Lx, const double Ly, const double Lz)
  : Universe(Box(Lx, Ly, Lz))
{
}

// rule of five:
// 1. destructor
Universe::~Universe() = default;

// 2. copy constructor
Universe::Universe(const Universe& src)
  : AtomGraphParent(src)
{
  this->timestep = src.timestep;
  this->NAtoms = src.NAtoms;
  this->NBonds = src.NBonds;
  // angles
  this->angleFrom = src.angleFrom;
  this->angleVia = src.angleVia;
  this->angleTo = src.angleTo;
  this->angleType = src.angleType;

  // dihedral angles
  this->dihedralAngleFrom = src.dihedralAngleFrom;
  this->dihedralAngleVia1 = src.dihedralAngleVia1;
  this->dihedralAngleVia2 = src.dihedralAngleVia2;
  this->dihedralAngleTo = src.dihedralAngleTo;
  this->dihedralAngleType = src.dihedralAngleType;

  // using copy assignement operators ourselfes
  this->box = src.box;
  this->atomIdToVertexIdx = src.atomIdToVertexIdx;
  this->massPerType = src.massPerType;
};

// 3. move constructor
Universe::Universe(Universe&& other) noexcept
  : AtomGraphParent(std::move(other))
  , timestep(other.timestep)
  , NAtoms(other.NAtoms)
  , NBonds(other.NBonds)
  , box(other.box)
  , atomIdToVertexIdx(std::move(other.atomIdToVertexIdx))
  , angleFrom(std::move(other.angleFrom))
  , angleTo(std::move(other.angleTo))
  , angleVia(std::move(other.angleVia))
  , angleType(std::move(other.angleType))
  , dihedralAngleFrom(std::move(other.dihedralAngleFrom))
  , dihedralAngleVia1(std::move(other.dihedralAngleVia1))
  , dihedralAngleVia2(std::move(other.dihedralAngleVia2))
  , dihedralAngleTo(std::move(other.dihedralAngleTo))
  , dihedralAngleType(std::move(other.dihedralAngleType))
  , massPerType(std::move(other.massPerType))
{
  other.clearCaches();
  other.NAtoms = 0;
  other.NBonds = 0;
}

// 4. copy/move assignment operator (copy-and-swap)
Universe&
Universe::operator=(Universe src)
{
  this->clearCaches();
  std::swap(this->timestep, src.timestep);
  std::swap(this->NAtoms, src.NAtoms);
  std::swap(this->NBonds, src.NBonds);

  // angles
  std::swap(this->angleFrom, src.angleFrom);
  std::swap(this->angleVia, src.angleVia);
  std::swap(this->angleTo, src.angleTo);
  std::swap(this->angleType, src.angleType);

  // dihedrals
  std::swap(this->dihedralAngleFrom, src.dihedralAngleFrom);
  std::swap(this->dihedralAngleVia1, src.dihedralAngleVia1);
  std::swap(this->dihedralAngleVia2, src.dihedralAngleVia2);
  std::swap(this->dihedralAngleTo, src.dihedralAngleTo);
  std::swap(this->dihedralAngleType, src.dihedralAngleType);

  //
  std::swap(this->box, src.box);
  std::swap(this->atomsHaveCustomAttributes, src.atomsHaveCustomAttributes);
  std::swap(this->atomIdToVertexIdx, src.atomIdToVertexIdx);
  std::swap(this->massPerType, src.massPerType);
  this->swapGraph(src);

  return *this;
};

namespace {
  std::vector<std::tuple<long int, long int, long int>> getSortedBondTuples(
    const Universe& universe)
  {
    const std::map<std::string, std::vector<long int>> bonds =
      universe.getBonds();
    const std::vector<long int>& bondFrom = bonds.at("bond_from");
    const std::vector<long int>& bondTo = bonds.at("bond_to");
    const std::vector<long int>& bondType = bonds.at("bond_type");
    std::vector<std::tuple<long int, long int, long int>> sortedBonds;
    sortedBonds.reserve(bondFrom.size());
    for (size_t i = 0; i < bondFrom.size(); ++i) {
      sortedBonds.emplace_back(std::min(bondFrom[i], bondTo[i]),
                               std::max(bondFrom[i], bondTo[i]),
                               bondType[i]);
    }
    std::sort(sortedBonds.begin(), sortedBonds.end());
    return sortedBonds;
  }

  struct ComponentDecomposition
  {
    size_t nComponents = 0;
    std::vector<long int> compOfVertex;
    std::vector<igraph_integer_t> localIdxOfVertex;
    std::vector<size_t> compSizes;
  };

  ComponentDecomposition computeConnectedComponents(
    const igraph_t& graph,
    const std::vector<uint8_t>* vertexIsOmitted,
    igraph_vector_int_t* outAllEdges = nullptr)
  {
    ComponentDecomposition result;
    const size_t nVertices = static_cast<size_t>(igraph_vcount(&graph));
    if (nVertices == 0) {
      return result;
    }

    const size_t nEdges = static_cast<size_t>(igraph_ecount(&graph));
    igraph_vector_int_t localEdges;
    igraph_vector_int_t* edgesPtr =
      (outAllEdges != nullptr) ? outAllEdges : &localEdges;
    if (outAllEdges == nullptr) {
      igraph_vector_int_init(&localEdges,
                             static_cast<igraph_int_t>(2 * nEdges));
    } else {
      igraph_vector_int_resize(outAllEdges,
                               static_cast<igraph_int_t>(2 * nEdges));
    }

    if (nEdges > 0) {
      const igraph_error_t err = igraph_edges(
        &graph, igraph_ess_all(IGRAPH_EDGEORDER_ID), edgesPtr, false);
      if (err != IGRAPH_SUCCESS) {
        if (outAllEdges == nullptr) {
          igraph_vector_int_destroy(&localEdges);
        }
        throw std::runtime_error("Failed to extract graph edges.");
      }
    }

    std::vector<size_t> parent(nVertices);
    std::vector<size_t> dsuSize(nVertices, 1);
    for (size_t v = 0; v < nVertices; ++v) {
      parent[v] = v;
    }

    const auto findRoot = [&parent](size_t x) -> size_t {
      while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
      }
      return x;
    };

    const auto isOmitted = [vertexIsOmitted](const size_t v) -> bool {
      return vertexIsOmitted != nullptr && (*vertexIsOmitted)[v] != 0;
    };

    for (size_t e = 0; e < nEdges; ++e) {
      const size_t u = static_cast<size_t>(
        igraph_vector_int_get(edgesPtr, static_cast<igraph_int_t>(2 * e)));
      const size_t v = static_cast<size_t>(
        igraph_vector_int_get(edgesPtr, static_cast<igraph_int_t>(2 * e + 1)));
      if (u == v || isOmitted(u) || isOmitted(v)) {
        continue;
      }
      size_t ru = findRoot(u);
      size_t rv = findRoot(v);
      if (ru != rv) {
        if (dsuSize[ru] < dsuSize[rv]) {
          std::swap(ru, rv);
        }
        parent[rv] = ru;
        dsuSize[ru] += dsuSize[rv];
      }
    }

    if (outAllEdges == nullptr) {
      igraph_vector_int_destroy(&localEdges);
    }

    result.compOfVertex.assign(nVertices, -1);
    result.localIdxOfVertex.assign(nVertices, -1);
    std::vector<long int> compIdOfRoot(nVertices, -1);
    result.compSizes.reserve(nVertices);

    for (size_t v = 0; v < nVertices; ++v) {
      if (isOmitted(v)) {
        continue;
      }
      const size_t r = findRoot(v);
      long int c = compIdOfRoot[r];
      if (c < 0) {
        c = static_cast<long int>(result.nComponents++);
        compIdOfRoot[r] = c;
        result.compSizes.push_back(0);
      }
      const size_t cIdx = static_cast<size_t>(c);
      result.compOfVertex[v] = c;
      result.localIdxOfVertex[v] =
        static_cast<igraph_integer_t>(result.compSizes[cIdx]++);
    }

    return result;
  }

  template<typename ConsumerFn>
  ComponentDecomposition materializeGraphComponents(
    const igraph_t& graph,
    const std::vector<uint8_t>* vertexIsOmitted,
    ConsumerFn&& onComponent)
  {
    const size_t nVertices = static_cast<size_t>(igraph_vcount(&graph));
    if (nVertices == 0) {
      return ComponentDecomposition{};
    }

    igraph_vector_int_t allEdges;
    igraph_vector_int_init(&allEdges, 0);
    ComponentDecomposition decomp;
    try {
      decomp = computeConnectedComponents(graph, vertexIsOmitted, &allEdges);
    } catch (...) {
      igraph_vector_int_destroy(&allEdges);
      throw;
    }

    if (decomp.nComponents == 0) {
      igraph_vector_int_destroy(&allEdges);
      return decomp;
    }

    const size_t nComponents = decomp.nComponents;
    const size_t nEdges = static_cast<size_t>(igraph_ecount(&graph));

    // Build per-component vertex lists in deterministic ascending vertex order
    std::vector<size_t> compVertexOffsets(nComponents + 1, 0);
    for (size_t c = 0; c < nComponents; ++c) {
      compVertexOffsets[c + 1] = compVertexOffsets[c] + decomp.compSizes[c];
    }
    const size_t totalKeptVertices = compVertexOffsets[nComponents];
    std::vector<igraph_integer_t> flatOrigVertices(totalKeptVertices);
    std::vector<size_t> vertexCursor(compVertexOffsets.begin(),
                                     compVertexOffsets.end() - 1);
    for (size_t v = 0; v < nVertices; ++v) {
      const long int c = decomp.compOfVertex[v];
      if (c >= 0) {
        flatOrigVertices[vertexCursor[static_cast<size_t>(c)]++] =
          static_cast<igraph_integer_t>(v);
      }
    }

    // Group edges belonging to each component while preserving parent edge
    // order
    std::vector<size_t> compEdgeCounts(nComponents, 0);
    size_t totalKeptEdges = 0;
    for (size_t e = 0; e < nEdges; ++e) {
      const size_t u = static_cast<size_t>(
        igraph_vector_int_get(&allEdges, static_cast<igraph_int_t>(2 * e)));
      const size_t v = static_cast<size_t>(
        igraph_vector_int_get(&allEdges, static_cast<igraph_int_t>(2 * e + 1)));
      const long int cu = decomp.compOfVertex[u];
      if (cu >= 0 && cu == decomp.compOfVertex[v]) {
        compEdgeCounts[static_cast<size_t>(cu)] += 1;
        totalKeptEdges += 1;
      }
    }

    std::vector<size_t> compEdgeOffsets(nComponents + 1, 0);
    for (size_t c = 0; c < nComponents; ++c) {
      compEdgeOffsets[c + 1] = compEdgeOffsets[c] + compEdgeCounts[c];
    }
    std::vector<igraph_integer_t> flatLocalEdges(2 * totalKeptEdges);
    std::vector<size_t> flatOrigEdgeIdx(totalKeptEdges);
    std::vector<size_t> edgeCursor(compEdgeOffsets.begin(),
                                   compEdgeOffsets.end() - 1);
    for (size_t e = 0; e < nEdges; ++e) {
      const size_t u = static_cast<size_t>(
        igraph_vector_int_get(&allEdges, static_cast<igraph_int_t>(2 * e)));
      const size_t v = static_cast<size_t>(
        igraph_vector_int_get(&allEdges, static_cast<igraph_int_t>(2 * e + 1)));
      const long int cu = decomp.compOfVertex[u];
      if (cu >= 0 && cu == decomp.compOfVertex[v]) {
        const size_t dstIdx = edgeCursor[static_cast<size_t>(cu)]++;
        flatOrigEdgeIdx[dstIdx] = e;
        flatLocalEdges[2 * dstIdx] = decomp.localIdxOfVertex[u];
        flatLocalEdges[2 * dstIdx + 1] = decomp.localIdxOfVertex[v];
      }
    }
    igraph_vector_int_destroy(&allEdges);

    // Bulk-read all vertex and edge attributes once
    igraph_strvector_t vnames;
    igraph_strvector_t enames;
    igraph_vector_int_t vtypes;
    igraph_vector_int_t etypes;
    igraph_strvector_init(&vnames, 8);
    igraph_strvector_init(&enames, 4);
    igraph_vector_int_init(&vtypes, 8);
    igraph_vector_int_init(&etypes, 4);

    if (igraph_cattribute_list(
          &graph, nullptr, nullptr, &vnames, &vtypes, &enames, &etypes) !=
        IGRAPH_SUCCESS) {
      igraph_strvector_destroy(&vnames);
      igraph_strvector_destroy(&enames);
      igraph_vector_int_destroy(&vtypes);
      igraph_vector_int_destroy(&etypes);
      throw std::runtime_error("Failed to list graph attributes.");
    }

    const size_t nVertexAttrs =
      static_cast<size_t>(igraph_strvector_size(&vnames));
    const size_t nEdgeAttrs =
      static_cast<size_t>(igraph_strvector_size(&enames));
    const bool hasCustomAttributes = nVertexAttrs > 8;

    struct NumericAttrCol
    {
      std::string name;
      std::vector<igraph_real_t> values;
    };
    struct BoolAttrCol
    {
      std::string name;
      std::vector<igraph_bool_t> values;
    };
    struct StringAttrCol
    {
      std::string name;
      std::vector<std::string> values;
    };

    std::vector<NumericAttrCol> vNumCols;
    std::vector<BoolAttrCol> vBoolCols;
    std::vector<StringAttrCol> vStrCols;
    std::ptrdiff_t idColIdx = -1;

    igraph_vector_t tmpNumVec;
    igraph_vector_init(&tmpNumVec, 0);
    igraph_vector_bool_t tmpBoolVec;
    igraph_vector_bool_init(&tmpBoolVec, 0);
    igraph_strvector_t tmpStrVec;
    igraph_strvector_init(&tmpStrVec, 0);

    for (size_t a = 0; a < nVertexAttrs; ++a) {
      const char* attrName =
        igraph_strvector_get(&vnames, static_cast<igraph_int_t>(a));
      const igraph_attribute_type_t attrType =
        static_cast<igraph_attribute_type_t>(
          igraph_vector_int_get(&vtypes, static_cast<igraph_int_t>(a)));
      if (attrType == IGRAPH_ATTRIBUTE_NUMERIC) {
        if (igraph_cattribute_VANV(
              &graph, attrName, igraph_vss_all(), &tmpNumVec) ==
            IGRAPH_SUCCESS) {
          NumericAttrCol col;
          col.name = attrName;
          col.values.resize(nVertices);
          for (size_t v = 0; v < nVertices; ++v) {
            col.values[v] = VECTOR(tmpNumVec)[static_cast<igraph_int_t>(v)];
          }
          if (col.name == "id") {
            idColIdx = static_cast<std::ptrdiff_t>(vNumCols.size());
          }
          vNumCols.push_back(std::move(col));
        }
      } else if (attrType == IGRAPH_ATTRIBUTE_BOOLEAN) {
        if (igraph_cattribute_VABV(
              &graph, attrName, igraph_vss_all(), &tmpBoolVec) ==
            IGRAPH_SUCCESS) {
          BoolAttrCol col;
          col.name = attrName;
          col.values.resize(nVertices);
          for (size_t v = 0; v < nVertices; ++v) {
            col.values[v] = VECTOR(tmpBoolVec)[static_cast<igraph_int_t>(v)];
          }
          vBoolCols.push_back(std::move(col));
        }
      } else if (attrType == IGRAPH_ATTRIBUTE_STRING) {
        if (igraph_cattribute_VASV(
              &graph, attrName, igraph_vss_all(), &tmpStrVec) ==
            IGRAPH_SUCCESS) {
          StringAttrCol col;
          col.name = attrName;
          col.values.reserve(nVertices);
          for (size_t v = 0; v < nVertices; ++v) {
            col.values.emplace_back(
              igraph_strvector_get(&tmpStrVec, static_cast<igraph_int_t>(v)));
          }
          vStrCols.push_back(std::move(col));
        }
      }
    }

    std::vector<NumericAttrCol> eNumCols;
    std::vector<BoolAttrCol> eBoolCols;
    std::vector<StringAttrCol> eStrCols;
    for (size_t a = 0; a < nEdgeAttrs; ++a) {
      const char* attrName =
        igraph_strvector_get(&enames, static_cast<igraph_int_t>(a));
      const igraph_attribute_type_t attrType =
        static_cast<igraph_attribute_type_t>(
          igraph_vector_int_get(&etypes, static_cast<igraph_int_t>(a)));
      if (attrType == IGRAPH_ATTRIBUTE_NUMERIC) {
        if (igraph_cattribute_EANV(&graph,
                                   attrName,
                                   igraph_ess_all(IGRAPH_EDGEORDER_ID),
                                   &tmpNumVec) == IGRAPH_SUCCESS) {
          NumericAttrCol col;
          col.name = attrName;
          col.values.resize(nEdges);
          for (size_t e = 0; e < nEdges; ++e) {
            col.values[e] = VECTOR(tmpNumVec)[static_cast<igraph_int_t>(e)];
          }
          eNumCols.push_back(std::move(col));
        }
      } else if (attrType == IGRAPH_ATTRIBUTE_BOOLEAN) {
        if (igraph_cattribute_EABV(&graph,
                                   attrName,
                                   igraph_ess_all(IGRAPH_EDGEORDER_ID),
                                   &tmpBoolVec) == IGRAPH_SUCCESS) {
          BoolAttrCol col;
          col.name = attrName;
          col.values.resize(nEdges);
          for (size_t e = 0; e < nEdges; ++e) {
            col.values[e] = VECTOR(tmpBoolVec)[static_cast<igraph_int_t>(e)];
          }
          eBoolCols.push_back(std::move(col));
        }
      } else if (attrType == IGRAPH_ATTRIBUTE_STRING) {
        if (igraph_cattribute_EASV(&graph,
                                   attrName,
                                   igraph_ess_all(IGRAPH_EDGEORDER_ID),
                                   &tmpStrVec) == IGRAPH_SUCCESS) {
          StringAttrCol col;
          col.name = attrName;
          col.values.reserve(nEdges);
          for (size_t e = 0; e < nEdges; ++e) {
            col.values.emplace_back(
              igraph_strvector_get(&tmpStrVec, static_cast<igraph_int_t>(e)));
          }
          eStrCols.push_back(std::move(col));
        }
      }
    }

    igraph_strvector_destroy(&vnames);
    igraph_strvector_destroy(&enames);
    igraph_vector_int_destroy(&vtypes);
    igraph_vector_int_destroy(&etypes);

    if (idColIdx < 0) {
      igraph_vector_destroy(&tmpNumVec);
      igraph_vector_bool_destroy(&tmpBoolVec);
      igraph_strvector_destroy(&tmpStrVec);
      throw std::runtime_error("Graph does not have attribute id.");
    }
    const std::vector<igraph_real_t>& idValues =
      vNumCols[static_cast<size_t>(idColIdx)].values;

    for (size_t c = 0; c < nComponents; ++c) {
      const size_t vStart = compVertexOffsets[c];
      const size_t vCount = compVertexOffsets[c + 1] - vStart;
      const size_t eStart = compEdgeOffsets[c];
      const size_t eCount = compEdgeOffsets[c + 1] - eStart;

      const igraph_vector_int_t localEdgesView =
        (eCount > 0)
          ? igraph_vector_int_view(&flatLocalEdges[2 * eStart],
                                   static_cast<igraph_int_t>(2 * eCount))
          : igraph_vector_int_view(nullptr, 0);

      igraph_t compGraph;
      REQUIRE_IGRAPH_SUCCESS(igraph_create(&compGraph,
                                           &localEdgesView,
                                           static_cast<igraph_int_t>(vCount),
                                           IGRAPH_UNDIRECTED));

      igraph_vector_resize(&tmpNumVec, static_cast<igraph_int_t>(vCount));
      for (const NumericAttrCol& col : vNumCols) {
        for (size_t k = 0; k < vCount; ++k) {
          VECTOR(tmpNumVec)
          [static_cast<igraph_int_t>(k)] =
            col.values[static_cast<size_t>(flatOrigVertices[vStart + k])];
        }
        igraph_cattribute_VAN_setv(&compGraph, col.name.c_str(), &tmpNumVec);
      }

      if (!vBoolCols.empty()) {
        igraph_vector_bool_resize(&tmpBoolVec,
                                  static_cast<igraph_int_t>(vCount));
        for (const BoolAttrCol& col : vBoolCols) {
          for (size_t k = 0; k < vCount; ++k) {
            VECTOR(tmpBoolVec)
            [static_cast<igraph_int_t>(k)] =
              col.values[static_cast<size_t>(flatOrigVertices[vStart + k])];
          }
          igraph_cattribute_VAB_setv(&compGraph, col.name.c_str(), &tmpBoolVec);
        }
      }

      if (!vStrCols.empty()) {
        igraph_strvector_resize(&tmpStrVec, static_cast<igraph_int_t>(vCount));
        for (const StringAttrCol& col : vStrCols) {
          for (size_t k = 0; k < vCount; ++k) {
            igraph_strvector_set(
              &tmpStrVec,
              static_cast<igraph_int_t>(k),
              col.values[static_cast<size_t>(flatOrigVertices[vStart + k])]
                .c_str());
          }
          igraph_cattribute_VAS_setv(&compGraph, col.name.c_str(), &tmpStrVec);
        }
      }

      if (!eNumCols.empty()) {
        igraph_vector_resize(&tmpNumVec, static_cast<igraph_int_t>(eCount));
        for (const NumericAttrCol& col : eNumCols) {
          for (size_t k = 0; k < eCount; ++k) {
            VECTOR(tmpNumVec)
            [static_cast<igraph_int_t>(k)] =
              col.values[flatOrigEdgeIdx[eStart + k]];
          }
          igraph_cattribute_EAN_setv(&compGraph, col.name.c_str(), &tmpNumVec);
        }
      }

      if (!eBoolCols.empty()) {
        igraph_vector_bool_resize(&tmpBoolVec,
                                  static_cast<igraph_int_t>(eCount));
        for (const BoolAttrCol& col : eBoolCols) {
          for (size_t k = 0; k < eCount; ++k) {
            VECTOR(tmpBoolVec)
            [static_cast<igraph_int_t>(k)] =
              col.values[flatOrigEdgeIdx[eStart + k]];
          }
          igraph_cattribute_EAB_setv(&compGraph, col.name.c_str(), &tmpBoolVec);
        }
      }

      if (!eStrCols.empty()) {
        igraph_strvector_resize(&tmpStrVec, static_cast<igraph_int_t>(eCount));
        for (const StringAttrCol& col : eStrCols) {
          for (size_t k = 0; k < eCount; ++k) {
            igraph_strvector_set(
              &tmpStrVec,
              static_cast<igraph_int_t>(k),
              col.values[flatOrigEdgeIdx[eStart + k]].c_str());
          }
          igraph_cattribute_EAS_setv(&compGraph, col.name.c_str(), &tmpStrVec);
        }
      }

      onComponent(c,
                  compGraph,
                  flatOrigVertices.data() + vStart,
                  vCount,
                  idValues,
                  hasCustomAttributes);
      igraph_destroy(&compGraph);
    }

    igraph_vector_destroy(&tmpNumVec);
    igraph_vector_bool_destroy(&tmpBoolVec);
    igraph_strvector_destroy(&tmpStrVec);
    return decomp;
  }
}

// equality operator
bool
Universe::operator==(const Universe& other) const
{
  // Compare basic properties
  if (this->timestep != other.timestep || this->NAtoms != other.NAtoms ||
      this->NBonds != other.NBonds || this->box != other.box ||
      this->atomIdToVertexIdx != other.atomIdToVertexIdx ||
      this->atomsHaveCustomAttributes != other.atomsHaveCustomAttributes ||
      this->massPerType != other.massPerType) {
    return false;
  }

  // Compare angles
  if (this->angleFrom != other.angleFrom || this->angleVia != other.angleVia ||
      this->angleTo != other.angleTo || this->angleType != other.angleType) {
    return false;
  }

  // Compare dihedral angles
  if (this->dihedralAngleFrom != other.dihedralAngleFrom ||
      this->dihedralAngleVia1 != other.dihedralAngleVia1 ||
      this->dihedralAngleVia2 != other.dihedralAngleVia2 ||
      this->dihedralAngleTo != other.dihedralAngleTo ||
      this->dihedralAngleType != other.dihedralAngleType) {
    return false;
  }

  // Compare graph structure
  // For a complete equality check, we need to compare all vertex and edge
  // attributes

  // start with comparing the connectivity
  igraph_t difference;
  igraph_difference(&difference, &this->getGraph(), &other.getGraph());
  const igraph_integer_t diff_count = igraph_ecount(&difference);
  igraph_destroy(&difference);
  if (diff_count != 0) {
    return false;
  }

  // Compare vertex attributes
  std::vector<Atom> atoms = this->getAtoms();
  std::vector<Atom> otherAtoms = other.getAtoms();
  for (size_t i = 0; i < atoms.size(); i++) {
    if (atoms[i] != otherAtoms[i]) {
      return false;
    }
  }

  // Compare bonds including their type attributes and multiplicity
  if (this->NBonds > 0 &&
      getSortedBondTuples(*this) != getSortedBondTuples(other)) {
    return false;
  }

  return true;
}

bool
Universe::operator!=(const Universe& other) const
{
  return !(*this == other);
}

void
Universe::initializeFromGraph(const igraph_t* ingraph)
{
  igraph_t* mutator = this->getMutableGraph();
  igraph_destroy(mutator);
  igraph_copy(mutator, ingraph);
  this->NAtoms = static_cast<size_t>(igraph_vcount(mutator));
  this->NBonds = static_cast<size_t>(igraph_ecount(mutator));
  // load the ids
  igraph_vector_t allIds;
  igraph_vector_init(&allIds, static_cast<igraph_int_t>(this->NAtoms));
  if (igraph_cattribute_VANV(mutator, "id", igraph_vss_all(), &allIds)) {
    igraph_vector_destroy(&allIds);
    throw std::runtime_error(
      "Universes's graph's attribute id is not accessible.");
  };
  const igraph_integer_t nIds = igraph_vector_size(&allIds);
  if (nIds == 0 && this->NAtoms > 0) {
    igraph_vector_destroy(&allIds);
    throw std::runtime_error(
      "Universes's graph's attribute id was not queried.");
  }
  this->atomIdToVertexIdx.reserve(static_cast<size_t>(nIds));
  for (igraph_integer_t i = 0; i < nIds; ++i) {
    this->atomIdToVertexIdx[static_cast<long int>(
      igraph_vector_get(&allIds, i))] = i;
  }
  igraph_vector_destroy(&allIds);
  // detect whether the graph has more than the standard attributes
  this->atomsHaveCustomAttributes = this->checkIfAtomsHaveCustomAttributes();
}

void
Universe::addAtoms(const std::vector<long int>& newIds,
                   const std::vector<int>& newTypes,
                   const std::vector<double>& newX,
                   const std::vector<double>& newY,
                   const std::vector<double>& newZ,
                   const std::vector<int>& newNx,
                   const std::vector<int>& newNy,
                   const std::vector<int>& newNz)
{
  std::unordered_map<std::string, std::vector<double>> additionalData;
  this->addAtoms(
    newIds, newTypes, newX, newY, newZ, newNx, newNy, newNz, additionalData);
}

void
Universe::addAtoms(
  const std::vector<long int>& newIds,
  const std::vector<int>& newTypes,
  const std::vector<double>& newX,
  const std::vector<double>& newY,
  const std::vector<double>& newZ,
  const std::vector<int>& newNx,
  const std::vector<int>& newNy,
  const std::vector<int>& newNz,
  const std::unordered_map<std::string, std::vector<double>>& additionalData)
{
  size_t NNewAtoms = newNy.size();
  INVALIDARG_EXP_IFN(all_equal<size_t>(8,
                                       newTypes.size(),
                                       newIds.size(),
                                       newX.size(),
                                       newNx.size(),
                                       newY.size(),
                                       newNy.size(),
                                       newZ.size(),
                                       newNz.size()),
                     "All atom inputs must have the same size.");

  if (!additionalData.empty()) {
    for (const auto& [key, value] : additionalData) {
      INVALIDARG_EXP_IFN(NNewAtoms == value.size(),
                         "Key " + key +
                           " in additional atom data has not the same length "
                           "as the other atom properties.");
    }
  }
  // actually add the vertices
  GraphMutator mutator = this->getMutableGraph();
  REQUIRE_IGRAPH_SUCCESS(
    igraph_add_vertices(mutator, static_cast<igraph_int_t>(NNewAtoms), 0));
  this->atomIdToVertexIdx.reserve(this->NAtoms + NNewAtoms);
  // do map for easy access afterwards
  // simultaneously, check that the input ids are unique
  for (size_t i = 0; i < NNewAtoms; ++i) {
    bool wasAdded =
      (this->atomIdToVertexIdx.emplace(newIds[i], this->NAtoms + i)).second;
    if (!wasAdded) {
      // remove the added atoms again
      for (size_t j = 0; j < i; ++j) {
        this->atomIdToVertexIdx.erase(newIds[j]);
      }
      throw std::invalid_argument("Atom ids must be unique; at least " +
                                  std::to_string(newIds[i]) +
                                  " is found twice.");
    }
  }
  // append attributes
  // it is empirically more efficient to do it this split up way,
  // though there might be even more efficient intermediate splits
  if (this->NAtoms == 0) {
    // NOTE: using the same vector over an over might be bad for performance?
    const igraph_int_t nNewAtomsIg = static_cast<igraph_int_t>(NNewAtoms);
    igraph_vector_t valueVec;
    igraph_vector_init(&valueVec, nNewAtomsIg);
    pylimer_tools::utils::StdVectorToIgraphVectorT(newIds, &valueVec);
    igraph_cattribute_VAN_setv(mutator, "id", &valueVec);
    const igraph_vector_t xView = igraph_vector_view(newX.data(), nNewAtomsIg);
    igraph_cattribute_VAN_setv(mutator, "x", &xView);
    const igraph_vector_t yView = igraph_vector_view(newY.data(), nNewAtomsIg);
    igraph_cattribute_VAN_setv(mutator, "y", &yView);
    const igraph_vector_t zView = igraph_vector_view(newZ.data(), nNewAtomsIg);
    igraph_cattribute_VAN_setv(mutator, "z", &zView);
    pylimer_tools::utils::StdVectorToIgraphVectorT(newTypes, &valueVec);
    igraph_cattribute_VAN_setv(mutator, "type", &valueVec);
    pylimer_tools::utils::StdVectorToIgraphVectorT(newNx, &valueVec);
    igraph_cattribute_VAN_setv(mutator, "nx", &valueVec);
    pylimer_tools::utils::StdVectorToIgraphVectorT(newNy, &valueVec);
    igraph_cattribute_VAN_setv(mutator, "ny", &valueVec);
    pylimer_tools::utils::StdVectorToIgraphVectorT(newNz, &valueVec);
    igraph_cattribute_VAN_setv(mutator, "nz", &valueVec);
    if (!additionalData.empty()) {
      this->atomsHaveCustomAttributes = true;
      for (const auto& [key, value] : additionalData) {
        const igraph_vector_t valView = igraph_vector_view(
          value.data(), static_cast<igraph_int_t>(value.size()));
        igraph_cattribute_VAN_setv(mutator, key.c_str(), &valView);
      }
    }
    igraph_vector_destroy(&valueVec);
  } else {
    for (size_t i = 0; i < NNewAtoms; ++i) {
      const igraph_int_t vertexIdx =
        static_cast<igraph_int_t>(this->NAtoms + i);
      igraph_cattribute_VAN_set(
        mutator, "id", vertexIdx, static_cast<double>(newIds[i]));
      igraph_cattribute_VAN_set(mutator, "x", vertexIdx, newX[i]);
      igraph_cattribute_VAN_set(mutator, "y", vertexIdx, newY[i]);
      igraph_cattribute_VAN_set(mutator, "z", vertexIdx, newZ[i]);
      igraph_cattribute_VAN_set(mutator, "type", vertexIdx, newTypes[i]);
      igraph_cattribute_VAN_set(mutator, "nx", vertexIdx, newNx[i]);
      igraph_cattribute_VAN_set(mutator, "ny", vertexIdx, newNy[i]);
      igraph_cattribute_VAN_set(mutator, "nz", vertexIdx, newNz[i]);
      if (!additionalData.empty()) {
        this->atomsHaveCustomAttributes = true;
        for (const auto& [key, value] : additionalData) {
          igraph_cattribute_VAN_set(mutator, key.c_str(), vertexIdx, value[i]);
        }
      }
    }
  }
  // this->NAtoms += NNewAtoms;
  this->NAtoms = static_cast<size_t>(igraph_vcount(mutator));
}

void
Universe::replaceAtom(const long int id, const Atom& replacement)
{
  const long int vertexIdx = this->getIdxByAtomId(id);
  if (replacement.getId() != id) {
    throw std::invalid_argument("The replacement atom's id must be the same "
                                "as the one of the atom to be replaced.");
  }
  // this->atomIdToVertexIdx[replacement.getId()] = vertexIdx;
  GraphMutator mutator = this->getMutableGraph();
  igraph_cattribute_VAN_set(mutator, "x", vertexIdx, replacement.getX());
  igraph_cattribute_VAN_set(mutator, "y", vertexIdx, replacement.getY());
  igraph_cattribute_VAN_set(mutator, "z", vertexIdx, replacement.getZ());
  igraph_cattribute_VAN_set(mutator, "nx", vertexIdx, replacement.getNX());
  igraph_cattribute_VAN_set(mutator, "ny", vertexIdx, replacement.getNY());
  igraph_cattribute_VAN_set(mutator, "nz", vertexIdx, replacement.getNZ());
  igraph_cattribute_VAN_set(mutator, "type", vertexIdx, replacement.getType());
  for (const auto& [key, value] : replacement.getExtraData()) {
    igraph_cattribute_VAN_set(mutator, key.c_str(), vertexIdx, value);
    this->atomsHaveCustomAttributes = true;
  }
}

void
Universe::replaceAtomType(const long int id, const int newType)
{
  const long int vertexIdx = this->getIdxByAtomId(id);
  igraph_cattribute_VAN_set(
    this->getMutableGraph(), "type", vertexIdx, newType);
}

void
Universe::resampleVelocities(const double mean,
                             const double variance,
                             std::string seed,
                             const bool is2d)
{
  // initialize randomness
  std::mt19937 e2;
  if (seed.empty()) {
    std::random_device rd;
    e2 = std::mt19937(rd());
  } else {
    std::seed_seq seed2(seed.begin(), seed.end());
    e2 = std::mt19937(seed2);
  }

  std::normal_distribution<double> dist(mean, variance);

  this->atomsHaveCustomAttributes = true;
  GraphMutator mutator = this->getMutableGraph();
  for (igraph_integer_t i = 0; i < static_cast<igraph_integer_t>(this->NAtoms);
       ++i) {
    igraph_cattribute_VAN_set(mutator, "vx", i, dist(e2));
    igraph_cattribute_VAN_set(mutator, "vy", i, dist(e2));
    if (!is2d) {
      igraph_cattribute_VAN_set(mutator, "vz", i, dist(e2));
    }
  }
}

void
Universe::removeAtoms(const std::vector<long int>& ids)
{
  igraph_vector_int_t vertexIds;
  igraph_vector_int_init(&vertexIds, static_cast<igraph_int_t>(ids.size()));
  for (size_t i = 0; i < ids.size(); ++i) {
    igraph_vector_int_set(
      &vertexIds, static_cast<igraph_int_t>(i), this->getIdxByAtomId(ids[i]));
  }
  GraphMutator mutator = this->getMutableGraph();
  igraph_delete_vertices(mutator, igraph_vss_vector(&vertexIds));
  igraph_vector_int_destroy(&vertexIds);

  // now, we need to update the id-atomId map
  this->atomIdToVertexIdx.clear();

  igraph_vector_t atomIds;
  igraph_vector_init(&atomIds, igraph_vcount(mutator));
  igraph_cattribute_VANV(mutator, "id", igraph_vss_all(), &atomIds);

  for (igraph_int_t i = 0; i < igraph_vector_size(&atomIds); i++) {
    long int atomId = castToIgraphInt(igraph_vector_get(&atomIds, i));
    this->atomIdToVertexIdx.emplace(atomId, i);
  }

  igraph_vector_destroy(&atomIds);

  assert(static_cast<size_t>(igraph_vcount(mutator)) ==
         this->NAtoms - ids.size());

  this->NAtoms = static_cast<size_t>(igraph_vcount(mutator));
  this->NBonds = static_cast<size_t>(igraph_ecount(mutator));
}

void
Universe::removeBonds(const std::vector<long int>& atomIdsFrom,
                      const std::vector<long int>& atomIdsTo)
{
  INVALIDARG_EXP_IFN(atomIdsFrom.size() == atomIdsTo.size(),
                     "Vertex ids from and to must have the same length.");
  GraphMutator mutator = this->getMutableGraph();
  for (size_t i = 0; i < atomIdsFrom.size(); ++i) {
    std::vector<igraph_integer_t> edgeIds = this->getEdgeIdsFromTo(
      this->getIdxByAtomId(atomIdsFrom[i]), this->getIdxByAtomId(atomIdsTo[i]));
    if (edgeIds.size() > 1) {
      const igraph_vector_int_t edgeIdsV = igraph_vector_int_view(
        edgeIds.data(), static_cast<igraph_int_t>(edgeIds.size()));
      igraph_delete_edges(mutator, igraph_ess_vector(&edgeIdsV));
    } else if (edgeIds.size() == 1) {
      assert(static_cast<size_t>(edgeIds[0]) < this->getNrOfBonds());
      igraph_delete_edges(mutator, igraph_ess_1(edgeIds[0]));
    }
  }

  this->NBonds = static_cast<size_t>(igraph_ecount(mutator));
}

void
Universe::removeBondsOfType(const int bondType)
{
  RUNTIME_EXP_IFN(igraph_cattribute_has_attr(
                    &this->getGraph(), IGRAPH_ATTRIBUTE_EDGE, "type"),
                  "The graph does not have any bond types associated.");
  // load types
  igraph_vector_t typesVec;
  igraph_vector_init(&typesVec,
                     static_cast<igraph_int_t>(this->getNrOfBonds()));
  REQUIRE_IGRAPH_SUCCESS(igraph_cattribute_EANV(
    &this->getGraph(), "type", igraph_ess_all(IGRAPH_EDGEORDER_ID), &typesVec));
  // enumerate the bonds to delete
  igraph_vector_int_t edges_to_remove;
  igraph_vector_int_init(&edges_to_remove, 0);
  for (igraph_int_t i = 0; i < igraph_vector_size(&typesVec); ++i) {
    int currentBondType = static_cast<int>(igraph_vector_get(&typesVec, i));
    if (currentBondType == bondType) {
      igraph_vector_int_push_back(&edges_to_remove, i);
    }
  }
  igraph_vector_destroy(&typesVec);

  // actually remove the bonds
  GraphMutator mutator = this->getMutableGraph();
  if (igraph_vector_int_size(&edges_to_remove) > 0) {
    igraph_delete_edges(mutator, igraph_ess_vector(&edges_to_remove));
  }
  igraph_vector_int_destroy(&edges_to_remove);
  this->NBonds = static_cast<size_t>(igraph_ecount(mutator));
}

void
Universe::addBonds(const std::vector<long int>& from,
                   const std::vector<long int>& to)
{
  this->addBonds(from.size(), from, to);
}

void
Universe::addBonds(const size_t NNewBonds,
                   const std::vector<long int>& from,
                   const std::vector<long int>& to)
{
  this->addBonds(NNewBonds, from, to, std::vector<int>());
}

void
Universe::addBonds(const std::vector<long int>& from,
                   const std::vector<long int>& to,
                   const std::vector<int>& types)
{
  this->addBonds(from.size(), from, to, types);
}

void
Universe::addBonds(const size_t NNewBonds,
                   const std::vector<long int>& from,
                   const std::vector<long int>& to,
                   const std::vector<int>& bondTypes,
                   const bool ignoreNonExistentAtoms,
                   const bool simplify)
{
  INVALIDARG_EXP_IFN(from.size() == to.size() && from.size() == NNewBonds &&
                       (bondTypes.size() == NNewBonds || bondTypes.size() == 0),
                     "All bond inputs must have the same size. Got " +
                       std::to_string(from.size()) + " atoms from, " +
                       std::to_string(to.size()) + " to, and " +
                       std::to_string(bondTypes.size()) + " types, alleged " +
                       std::to_string(NNewBonds) + ".");

  const size_t edgesSize = NNewBonds * 2;
  // translate from atomId to VertexIdx
  igraph_vector_int_t newEdges;
  size_t actualNrOfBondsAdded = 0;
  const bool hasExplicitBondTypes = (bondTypes.size() == NNewBonds);
  std::vector<int> addedBondTypes;
  if (hasExplicitBondTypes) {
    addedBondTypes.reserve(NNewBonds);
  }
  igraph_vector_int_init(&newEdges, static_cast<igraph_int_t>(edgesSize));
  igraph_integer_t innerIndex = 0;
  for (size_t i = 0; i < NNewBonds; ++i) {
    const std::optional<igraph_integer_t> idxFrom =
      this->tryGetIdxByAtomId(from[i]);
    const std::optional<igraph_integer_t> idxTo =
      idxFrom.has_value() ? this->tryGetIdxByAtomId(to[i]) : std::nullopt;
    if (!idxFrom.has_value() || !idxTo.has_value()) {
      if (!ignoreNonExistentAtoms) {
        igraph_vector_int_destroy(&newEdges);
        throw std::invalid_argument(
          "Bond with atom with id " + std::to_string(to[i]) + " and " +
          std::to_string(from[i]) + " impossible as atom is not added yet.");
      }
      continue;
    }
    igraph_vector_int_set(&newEdges, innerIndex, *idxFrom);
    innerIndex += 1;
    igraph_vector_int_set(&newEdges, innerIndex, *idxTo);
    innerIndex += 1;
    actualNrOfBondsAdded += 1;
    if (hasExplicitBondTypes) {
      addedBondTypes.push_back(bondTypes[i]);
    }
  }
  assert(static_cast<size_t>(innerIndex) == 2 * actualNrOfBondsAdded);
  if (!ignoreNonExistentAtoms) {
    assert(actualNrOfBondsAdded == NNewBonds);
  }
  igraph_vector_int_resize(&newEdges,
                           static_cast<igraph_int_t>(2 * actualNrOfBondsAdded));
  // add the new edges
  GraphMutator mutator = this->getMutableGraph();
  REQUIRE_IGRAPH_SUCCESS(igraph_add_edges(mutator, &newEdges, 0));
  igraph_vector_int_destroy(&newEdges);
  if (actualNrOfBondsAdded > 0) {
    // add attributes
    if (hasExplicitBondTypes) {
      const igraph_integer_t edgeCountAfter = igraph_ecount(mutator);
      const igraph_integer_t edgeCountBefore =
        edgeCountAfter - static_cast<igraph_integer_t>(actualNrOfBondsAdded);

      const bool hasTypeAttribute =
        igraph_cattribute_has_attr(mutator, IGRAPH_ATTRIBUTE_EDGE, "type");

      if (!hasTypeAttribute) {
        igraph_vector_t types_igraph_vec;
        igraph_vector_init(&types_igraph_vec, edgeCountAfter);
        igraph_vector_fill(&types_igraph_vec, -1.0);
        for (size_t i = 0; i < actualNrOfBondsAdded; ++i) {
          VECTOR(types_igraph_vec)
          [edgeCountBefore + static_cast<igraph_integer_t>(i)] =
            static_cast<igraph_real_t>(addedBondTypes[i]);
        }
        REQUIRE_IGRAPH_SUCCESS(
          igraph_cattribute_EAN_setv(mutator, "type", &types_igraph_vec));
        igraph_vector_destroy(&types_igraph_vec);
      } else {
        for (size_t i = 0; i < actualNrOfBondsAdded; ++i) {
          REQUIRE_IGRAPH_SUCCESS(igraph_cattribute_EAN_set(
            mutator,
            "type",
            edgeCountBefore + static_cast<igraph_integer_t>(i),
            addedBondTypes[i]));
        }
      }
    }
    // else: too risky to add bond attributes
    // simplify graph
    // this->NBonds += NNewBonds;
    if (simplify) {
      this->simplify();
    } else {
      this->NBonds = static_cast<size_t>(igraph_ecount(mutator));
    }
  }
}

/**
 * @brief Add additional angles to the universe
 *
 * @param from
 * @param via
 * @param to
 * @param types
 */
void
Universe::addAngles(const std::vector<long int>& from,
                    const std::vector<long int>& via,
                    const std::vector<long int>& to,
                    const std::vector<int>& types)
{
  if (!all_equal<size_t>(4, from.size(), to.size(), via.size(), types.size())) {
    throw std::invalid_argument("All angle inputs must have the same size.");
  }

  this->angleFrom.insert(
    std::end(this->angleFrom), std::begin(from), std::end(from));
  this->angleVia.insert(
    std::end(this->angleVia), std::begin(via), std::end(via));
  this->angleTo.insert(std::end(this->angleTo), std::begin(to), std::end(to));
  this->angleType.insert(
    std::end(this->angleType), std::begin(types), std::end(types));

  RUNTIME_EXP_IFN(all_equal<size_t>(4,
                                    this->angleFrom.size(),
                                    this->angleTo.size(),
                                    this->angleVia.size(),
                                    this->angleType.size()),
                  "Angles' state is inconsistent.");
}

void
Universe::removeAllAngles()
{
  this->angleFrom.clear();
  this->angleVia.clear();
  this->angleTo.clear();
  this->angleType.clear();
}

/**
 * @brief Add additional angles to the universe
 *
 * @param from
 * @param via1
 * @param via2
 * @param to
 * @param types
 */
void
Universe::addDihedralAngles(const std::vector<long int>& from,
                            const std::vector<long int>& via1,
                            const std::vector<long int>& via2,
                            const std::vector<long int>& to,
                            const std::vector<int>& types)
{
  INVALIDARG_EXP_IFN(
    all_equal<size_t>(
      5, from.size(), to.size(), via1.size(), via2.size(), types.size()),
    "All dihedral angle inputs must have the same size.");

  this->dihedralAngleFrom.insert(
    std::end(this->dihedralAngleFrom), std::begin(from), std::end(from));
  this->dihedralAngleVia1.insert(
    std::end(this->dihedralAngleVia1), std::begin(via1), std::end(via1));
  this->dihedralAngleVia2.insert(
    std::end(this->dihedralAngleVia2), std::begin(via2), std::end(via2));
  this->dihedralAngleTo.insert(
    std::end(this->dihedralAngleTo), std::begin(to), std::end(to));
  this->dihedralAngleType.insert(
    std::end(this->dihedralAngleType), std::begin(types), std::end(types));
}

void
Universe::removeAllDihedralAngles()
{
  this->dihedralAngleFrom.clear();
  this->dihedralAngleVia1.clear();
  this->dihedralAngleVia2.clear();
  this->dihedralAngleTo.clear();
  this->dihedralAngleType.clear();
}

void
Universe::inferCoordinates(const int crosslinkerType)
{
  // Copy by value intentionally: replaceAtom() mutates the graph and clears
  // cachedMolecules_.
  const std::vector<Molecule> molecules = this->getMolecules(crosslinkerType);
  for (const Molecule& molecule : molecules) {
    std::vector<Atom> linedUpAtoms =
      molecule.getAtomsLinedUp(crosslinkerType, true, false);
    for (const Atom& atom : linedUpAtoms) {
      this->replaceAtom(atom.getId(), atom);
    }
  }
};

/**
 * @brief Simplify the underlying graph by removing double edges etc.
 *
 */
void
Universe::simplify()
{
  igraph_attribute_combination_t comb;
  igraph_attribute_combination_init(&comb);
  // how to combine two edges and their attributes
  // currently, only the type attribute exists.
  // let's take the mean.
  REQUIRE_IGRAPH_SUCCESS(igraph_attribute_combination_add(
    &comb, NULL, IGRAPH_ATTRIBUTE_COMBINE_MEAN, NULL));
  GraphMutator mutator = this->getMutableGraph();
  igraph_simplify(mutator, /*multiple=*/1, /*loops=*/1, &comb);
  igraph_attribute_combination_destroy(&comb);
  this->NBonds = static_cast<size_t>(igraph_ecount(mutator));
}

/**
 * @brief Count how many of each atom type there are in the universe
 *
 * @return std::map<int, int>
 */
std::map<int, int>
Universe::countAtomTypes() const
{
  std::vector<int> atomTypes = this->getAtomTypes();
  std::map<int, int> result;
  for (int atomType : atomTypes) {
    result[atomType] += 1;
  }
  return result;
}

/**
 * @brief Count the number of atoms within a certain distance.
 *
 * @param distances
 * @param unwrapped
 * @return std::vector<size_t>
 */
std::vector<size_t>
Universe::countAtomsInSkinDistance(const std::vector<double>& distances,
                                   const bool unwrapped) const
{
  if (distances.size() <= 1) {
    return std::vector<size_t>();
  }
  std::vector<size_t> result =
    pylimer_tools::utils::initializeWithValue<size_t>(distances.size() - 1, 0);

  // first, validate the input distances
  INVALIDARG_EXP_IFN(distances[0] >= 0.0, "Distances must be positive.");
  for (size_t i = 1; i < distances.size(); ++i) {
    if (distances[i] <= distances[i - 1]) {
      throw std::invalid_argument(
        "Distances must be increasing and unique, got " +
        std::to_string(distances[i]) + " and " +
        std::to_string(distances[i - 1]) + " at i = " + std::to_string(i) +
        " and i-1.");
    }
  }

  const Box currentBox = this->getBox();
  const Eigen::VectorXd coordinates =
    unwrapped ? this->getUnwrappedVertexCoordinates(currentBox)
              : this->getVertexCoordinates();
  const double maxCutoff = pylimer_tools::utils::last<double>(distances);
  const double listCutoff = std::max(maxCutoff, 1e-2);
  const EigenNeighbourList neighbourList(coordinates, currentBox, listCutoff);

  const size_t nBins = distances.size() - 1;
  std::vector<double> distSquared(distances.size());
  for (size_t i = 0; i < distances.size(); ++i) {
    distSquared[i] = distances[i] * distances[i];
  }

  const size_t nAtoms = this->getNrOfAtoms();
#ifdef OPENMP_FOUND
#pragma omp parallel if (nAtoms > 64)
#endif
  {
    std::vector<size_t> localResult(nBins, 0);
    Eigen::ArrayXi neighbours = Eigen::ArrayXi::Zero(32);

#ifdef OPENMP_FOUND
#pragma omp for schedule(static)
#endif
    for (size_t a = 0; a < nAtoms; ++a) {
      const size_t nFound =
        static_cast<size_t>(neighbourList.getIndicesCloseToCoordinates(
          neighbours,
          coordinates.segment<3>(static_cast<Eigen::Index>(3 * a)),
          listCutoff,
          true));
      for (size_t k = 0; k < nFound; ++k) {
        const size_t b =
          static_cast<size_t>(neighbours[static_cast<Eigen::Index>(k)]);
        if (a == b) {
          continue;
        }
        Eigen::Vector3d d =
          coordinates.segment<3>(static_cast<Eigen::Index>(3 * b)) -
          coordinates.segment<3>(static_cast<Eigen::Index>(3 * a));
        if (!unwrapped) {
          currentBox.handlePBC(d);
        }
        const double d2 = d.squaredNorm();
        for (size_t i = 0; i < nBins; ++i) {
          if (d2 >= distSquared[i] && d2 <= distSquared[i + 1]) {
            localResult[i] += 1;
          }
        }
      }
    }

#ifdef OPENMP_FOUND
#pragma omp critical
#endif
    {
      for (size_t i = 0; i < nBins; ++i) {
        result[i] += localResult[i];
      }
    }
  }

  return result;
}

/**
 * @brief Set the masses of the atoms in this universe
 *
 * @param atomMassPerType the weight per type
 */
void
Universe::setMasses(const std::map<int, double>& atomMassPerType)
{
  this->massPerType = atomMassPerType;
  this->clearCaches();
}

void
Universe::setMassForType(const int atomType, const double mass)
{
  this->massPerType[atomType] = mass;
  this->clearCaches();
}

std::map<int, double>
Universe::getMasses()
{
  return this->massPerType;
};

void
Universe::adoptComponentGraph(
  igraph_t& graphToAdopt,
  std::unordered_map<long int, igraph_integer_t>&& idToVertexIdx,
  const bool hasCustomAttributes)
{
  this->adoptGraph(graphToAdopt);
  this->NAtoms = static_cast<size_t>(igraph_vcount(&this->getGraph()));
  this->NBonds = static_cast<size_t>(igraph_ecount(&this->getGraph()));
  this->atomIdToVertexIdx = std::move(idToVertexIdx);
  this->atomsHaveCustomAttributes = hasCustomAttributes;
}

/**
 * @brief Get the standalone components of the network
 *
 * @return std::vector<Universe>
 */
std::vector<Universe>
Universe::getClusters() const
{
  std::vector<Universe> clusters;
  if (this->getNrOfAtoms() == 0) {
    return clusters;
  }

  const size_t nrOfAngles = this->getNrOfAngles();
  const size_t nrOfDihedrals = this->getNrOfDihedralAngles();
  const ComponentDecomposition quickDecomp =
    computeConnectedComponents(this->getGraph(), nullptr);
  if (quickDecomp.nComponents == 1 && nrOfAngles == 0 && nrOfDihedrals == 0) {
    clusters.reserve(1);
    clusters.push_back(Universe(*this));
    return clusters;
  }

  clusters.reserve(quickDecomp.nComponents);
  const ComponentDecomposition decomp = materializeGraphComponents(
    this->getGraph(),
    nullptr,
    [this, &clusters](const size_t /*compIdx*/,
                      igraph_t& compGraph,
                      const igraph_integer_t* origVertices,
                      const size_t vCount,
                      const std::vector<igraph_real_t>& idValues,
                      const bool hasCustomAttributes) {
      std::unordered_map<long int, igraph_integer_t> idMap;
      idMap.reserve(vCount);
      for (size_t k = 0; k < vCount; ++k) {
        const long int atomId = igraphRealToInt<long int>(
          idValues[static_cast<size_t>(origVertices[k])]);
        idMap.emplace(atomId, static_cast<igraph_integer_t>(k));
      }
      Universe newUniverse(this->box);
      newUniverse.adoptComponentGraph(
        compGraph, std::move(idMap), hasCustomAttributes);
      newUniverse.massPerType = this->massPerType;
      newUniverse.timestep = this->timestep;
      clusters.push_back(std::move(newUniverse));
    });

  if (nrOfAngles > 0) {
    std::vector<std::vector<long int>> clusterAngleFrom(clusters.size());
    std::vector<std::vector<long int>> clusterAngleVia(clusters.size());
    std::vector<std::vector<long int>> clusterAngleTo(clusters.size());
    std::vector<std::vector<int>> clusterAngleType(clusters.size());

    for (size_t i = 0; i < nrOfAngles; ++i) {
      const std::optional<igraph_integer_t> vFrom =
        this->tryGetIdxByAtomId(this->angleFrom[i]);
      const std::optional<igraph_integer_t> vVia =
        this->tryGetIdxByAtomId(this->angleVia[i]);
      const std::optional<igraph_integer_t> vTo =
        this->tryGetIdxByAtomId(this->angleTo[i]);
      if (vFrom.has_value() && vVia.has_value() && vTo.has_value()) {
        const long int cFrom = decomp.compOfVertex[static_cast<size_t>(*vFrom)];
        const long int cVia = decomp.compOfVertex[static_cast<size_t>(*vVia)];
        const long int cTo = decomp.compOfVertex[static_cast<size_t>(*vTo)];
        if (cFrom >= 0 && cFrom == cVia && cFrom == cTo) {
          const size_t clusterIdx = static_cast<size_t>(cFrom);
          clusterAngleFrom[clusterIdx].push_back(this->angleFrom[i]);
          clusterAngleVia[clusterIdx].push_back(this->angleVia[i]);
          clusterAngleTo[clusterIdx].push_back(this->angleTo[i]);
          clusterAngleType[clusterIdx].push_back(this->angleType[i]);
        }
      }
    }

    for (size_t c = 0; c < clusters.size(); ++c) {
      if (!clusterAngleFrom[c].empty()) {
        clusters[c].addAngles(clusterAngleFrom[c],
                              clusterAngleVia[c],
                              clusterAngleTo[c],
                              clusterAngleType[c]);
      }
    }
  }

  if (nrOfDihedrals > 0) {
    std::vector<std::vector<long int>> clusterDihedralFrom(clusters.size());
    std::vector<std::vector<long int>> clusterDihedralVia1(clusters.size());
    std::vector<std::vector<long int>> clusterDihedralVia2(clusters.size());
    std::vector<std::vector<long int>> clusterDihedralTo(clusters.size());
    std::vector<std::vector<int>> clusterDihedralType(clusters.size());

    for (size_t i = 0; i < nrOfDihedrals; ++i) {
      const std::optional<igraph_integer_t> vFrom =
        this->tryGetIdxByAtomId(this->dihedralAngleFrom[i]);
      const std::optional<igraph_integer_t> vVia1 =
        this->tryGetIdxByAtomId(this->dihedralAngleVia1[i]);
      const std::optional<igraph_integer_t> vVia2 =
        this->tryGetIdxByAtomId(this->dihedralAngleVia2[i]);
      const std::optional<igraph_integer_t> vTo =
        this->tryGetIdxByAtomId(this->dihedralAngleTo[i]);
      if (vFrom.has_value() && vVia1.has_value() && vVia2.has_value() &&
          vTo.has_value()) {
        const long int cFrom = decomp.compOfVertex[static_cast<size_t>(*vFrom)];
        const long int cVia1 = decomp.compOfVertex[static_cast<size_t>(*vVia1)];
        const long int cVia2 = decomp.compOfVertex[static_cast<size_t>(*vVia2)];
        const long int cTo = decomp.compOfVertex[static_cast<size_t>(*vTo)];
        if (cFrom >= 0 && cFrom == cVia1 && cFrom == cVia2 && cFrom == cTo) {
          const size_t clusterIdx = static_cast<size_t>(cFrom);
          clusterDihedralFrom[clusterIdx].push_back(this->dihedralAngleFrom[i]);
          clusterDihedralVia1[clusterIdx].push_back(this->dihedralAngleVia1[i]);
          clusterDihedralVia2[clusterIdx].push_back(this->dihedralAngleVia2[i]);
          clusterDihedralTo[clusterIdx].push_back(this->dihedralAngleTo[i]);
          clusterDihedralType[clusterIdx].push_back(this->dihedralAngleType[i]);
        }
      }
    }

    for (size_t c = 0; c < clusters.size(); ++c) {
      if (!clusterDihedralFrom[c].empty()) {
        clusters[c].addDihedralAngles(clusterDihedralFrom[c],
                                      clusterDihedralVia1[c],
                                      clusterDihedralVia2[c],
                                      clusterDihedralTo[c],
                                      clusterDihedralType[c]);
      }
    }
  }

  return clusters;
}

size_t
Universe::getNrOfClusters() const
{
  if (this->getNrOfAtoms() == 0) {
    return 0;
  }
  return computeConnectedComponents(this->getGraph(), nullptr).nComponents;
}

std::vector<size_t>
Universe::getClusterSizes() const
{
  if (this->getNrOfAtoms() == 0) {
    return {};
  }
  return computeConnectedComponents(this->getGraph(), nullptr).compSizes;
}

StrandAffiliationInfo
Universe::getStrandAffiliation(const int crosslinkerType) const
{
  // reserve results
  StrandAffiliationInfo result;
  const size_t nAtoms = this->getNrOfAtoms();
  result.strandIdOfVertex =
    pylimer_tools::utils::initializeWithValue<long int>(nAtoms, -1);
  result.indexOfVertexInStrand =
    pylimer_tools::utils::initializeWithValue<long int>(nAtoms, -1);
  if (nAtoms == 0) {
    return result;
  }

  // find possible starting points for the strand walk
  const std::vector<int> vertexAtomTypes = this->getPropertyValues<int>("type");
  const std::vector<int> vertexDegree = this->getVertexDegrees();
  assert(vertexAtomTypes.size() == vertexDegree.size());
  assert(vertexAtomTypes.size() == nAtoms);

  // assemble the starting points
  std::vector<size_t> startingPoints;
  for (size_t i = 0; i < nAtoms; ++i) {
    if (vertexAtomTypes[i] == crosslinkerType || vertexDegree[i] != 2) {
      startingPoints.push_back(i);
    }
  }

  // variables to count
  long int currentStrandId = 0;

  igraph_adjlist_t adjlist;
  REQUIRE_IGRAPH_SUCCESS(igraph_adjlist_init(&this->getGraph(),
                                             &adjlist,
                                             IGRAPH_ALL,
                                             IGRAPH_LOOPS_TWICE,
                                             IGRAPH_MULTIPLE));
  std::vector<bool> visited =
    pylimer_tools::utils::initializeWithValue<bool>(nAtoms, false);

  const auto isJunction = [&](const size_t vertexIdx) -> bool {
    return vertexAtomTypes[vertexIdx] == crosslinkerType ||
           vertexDegree[vertexIdx] > 2;
  };

  const auto walkStrandFrom = [&](const size_t firstVertex) -> void {
    currentStrandId += 1;
    long int currentIndexOfVertexInStrand = 0;
    size_t currentVertex = firstVertex;

    while (true) {
      visited[currentVertex] = true;
      result.strandIdOfVertex[currentVertex] = currentStrandId;
      result.indexOfVertexInStrand[currentVertex] =
        currentIndexOfVertexInStrand;
      currentIndexOfVertexInStrand += 1;

      bool foundNext = false;
      const igraph_vector_int_t* neighbors = igraph_adjlist_get(
        &adjlist, static_cast<igraph_integer_t>(currentVertex));
      for (igraph_int_t j = 0; j < igraph_vector_int_size(neighbors); ++j) {
        const size_t neighborIdx =
          static_cast<size_t>(igraph_vector_int_get(neighbors, j));
        if (!visited[neighborIdx] && !isJunction(neighborIdx)) {
          currentVertex = neighborIdx;
          foundNext = true;
          break;
        }
      }
      if (!foundNext) {
        break;
      }
    }
  };

  for (const size_t startingPoint : startingPoints) {
    if (isJunction(startingPoint)) {
      const igraph_vector_int_t* neighbors = igraph_adjlist_get(
        &adjlist, static_cast<igraph_integer_t>(startingPoint));
      for (igraph_int_t j = 0; j < igraph_vector_int_size(neighbors); ++j) {
        const size_t neighborIdx =
          static_cast<size_t>(igraph_vector_int_get(neighbors, j));
        if (!visited[neighborIdx] && !isJunction(neighborIdx)) {
          walkStrandFrom(neighborIdx);
        }
      }
    } else if (!visited[startingPoint]) {
      walkStrandFrom(startingPoint);
    }
  }

  igraph_adjlist_destroy(&adjlist);

  return result;
}

/**
 * @brief Decompose this universe into chains/molecules by splitting them into
 * clusters
 *
 * @param atomTypeToOmit The atom type to remove to get more clusters
 * @return const std::vector<Molecule>&
 */
const std::vector<Molecule>&
Universe::getMolecules(const int atomTypeToOmit) const
{
  const std::unordered_map<int, std::vector<Molecule>>::const_iterator it =
    this->cachedMolecules_.find(atomTypeToOmit);
  if (it != this->cachedMolecules_.end()) {
    return it->second;
  }

  const size_t nAtoms = this->getNrOfAtoms();
  if (nAtoms == 0) {
    return this->cachedMolecules_[atomTypeToOmit];
  }

  const std::vector<int> vertexTypes = this->getPropertyValues<int>("type");
  std::vector<uint8_t> vertexIsOmitted(nAtoms, 0);
  size_t omittedCount = 0;
  for (size_t v = 0; v < nAtoms; ++v) {
    if (vertexTypes[v] == atomTypeToOmit) {
      vertexIsOmitted[v] = 1;
      omittedCount += 1;
    }
  }

  if (omittedCount == nAtoms) {
    return this->cachedMolecules_[atomTypeToOmit];
  }

  std::vector<Molecule> molecules;
  const std::vector<uint8_t>* omittedPtr =
    (omittedCount > 0) ? &vertexIsOmitted : nullptr;
  materializeGraphComponents(
    this->getGraph(),
    omittedPtr,
    [this, &molecules](const size_t /*compIdx*/,
                       igraph_t& compGraph,
                       const igraph_integer_t* origVertices,
                       const size_t vCount,
                       const std::vector<igraph_real_t>& idValues,
                       const bool hasCustomAttributes) {
      std::unordered_map<long int, long int> idMap;
      idMap.reserve(vCount);
      for (size_t k = 0; k < vCount; ++k) {
        const long int atomId = igraphRealToInt<long int>(
          idValues[static_cast<size_t>(origVertices[k])]);
        idMap.emplace(atomId, static_cast<long int>(k));
      }
      molecules.emplace_back(this->box,
                             compGraph,
                             std::move(idMap),
                             MoleculeType::UNDEFINED,
                             this->massPerType,
                             hasCustomAttributes);
    });

  std::vector<Molecule>& cachedMolecules =
    this->cachedMolecules_[atomTypeToOmit];
  cachedMolecules = std::move(molecules);
  return cachedMolecules;
}

std::vector<Molecule>
Universe::getMolecules(const std::vector<int>& atomTypesToOmit) const
{
  if (atomTypesToOmit.empty()) {
    return this->getMolecules(-1);
  }
  if (atomTypesToOmit.size() == 1) {
    return this->getMolecules(atomTypesToOmit[0]);
  }

  const size_t nAtoms = this->getNrOfAtoms();
  if (nAtoms == 0) {
    return {};
  }

  const std::vector<int> vertexTypes = this->getPropertyValues<int>("type");
  std::vector<uint8_t> vertexIsOmitted(nAtoms, 0);
  size_t omittedCount = 0;
  for (size_t v = 0; v < nAtoms; ++v) {
    if (std::find(atomTypesToOmit.begin(),
                  atomTypesToOmit.end(),
                  vertexTypes[v]) != atomTypesToOmit.end()) {
      vertexIsOmitted[v] = 1;
      omittedCount += 1;
    }
  }

  if (omittedCount == nAtoms) {
    return {};
  }

  std::vector<Molecule> molecules;
  const std::vector<uint8_t>* omittedPtr =
    (omittedCount > 0) ? &vertexIsOmitted : nullptr;
  materializeGraphComponents(
    this->getGraph(),
    omittedPtr,
    [this, &molecules](const size_t /*compIdx*/,
                       igraph_t& compGraph,
                       const igraph_integer_t* origVertices,
                       const size_t vCount,
                       const std::vector<igraph_real_t>& idValues,
                       const bool hasCustomAttributes) {
      std::unordered_map<long int, long int> idMap;
      idMap.reserve(vCount);
      for (size_t k = 0; k < vCount; ++k) {
        const long int atomId = igraphRealToInt<long int>(
          idValues[static_cast<size_t>(origVertices[k])]);
        idMap.emplace(atomId, static_cast<long int>(k));
      }
      molecules.emplace_back(this->box,
                             compGraph,
                             std::move(idMap),
                             MoleculeType::UNDEFINED,
                             this->massPerType,
                             hasCustomAttributes);
    });

  return molecules;
}

size_t
Universe::getNrOfMolecules(const int atomTypeToOmit) const
{
  const std::unordered_map<int, std::vector<Molecule>>::const_iterator it =
    this->cachedMolecules_.find(atomTypeToOmit);
  if (it != this->cachedMolecules_.end()) {
    return it->second.size();
  }

  const size_t nAtoms = this->getNrOfAtoms();
  if (nAtoms == 0) {
    return 0;
  }

  const std::vector<int> vertexTypes = this->getPropertyValues<int>("type");
  std::vector<uint8_t> vertexIsOmitted(nAtoms, 0);
  size_t omittedCount = 0;
  for (size_t v = 0; v < nAtoms; ++v) {
    if (vertexTypes[v] == atomTypeToOmit) {
      vertexIsOmitted[v] = 1;
      omittedCount += 1;
    }
  }

  if (omittedCount == nAtoms) {
    return 0;
  }

  const std::vector<uint8_t>* omittedPtr =
    (omittedCount > 0) ? &vertexIsOmitted : nullptr;
  return computeConnectedComponents(this->getGraph(), omittedPtr).nComponents;
}

/**
 * @brief Get a vertex selector to find all vertices with a certain type
 *
 * @param type the type to select
 * @return igraph_vs_t
 */
igraph_vs_t
Universe::getVerticesOfType(const int type) const
{
  std::vector<igraph_integer_t> indices =
    this->getIndicesWithAttribute("type", type);
  return this->getVerticesByIndices(indices);
}

/**
 * @brief Get a vertex selector to find all vertices with a certain index
 *
 * @param indices the vertex indices to select
 * @return igraph_vs_t
 */
igraph_vs_t
Universe::getVerticesByIndices(
  const std::vector<igraph_integer_t>& indices) const
{
  const igraph_vector_int_t indicesToSelect = igraph_vector_int_view(
    indices.data(), static_cast<igraph_int_t>(indices.size()));
  igraph_vs_t result;
  REQUIRE_IGRAPH_SUCCESS(igraph_vs_vector_copy(&result, &indicesToSelect));
  return result;
}

/**
 * @brief Decompose the network into clusters, re-adding the atoms omitted to
 * get more clusters
 *
 * @param crossLinkerType the type of the atoms to omit and re-add
 * @return const std::vector<Molecule>&
 */
const std::vector<Molecule>&
Universe::getChainsWithCrosslinker(const int crossLinkerType) const
{
  std::unordered_map<int, std::vector<Molecule>>::const_iterator it =
    this->cachedChainsWithCrosslinker_.find(crossLinkerType);
  if (it != this->cachedChainsWithCrosslinker_.end()) {
    return it->second;
  }

  if (this->getNrOfAtoms() == 0) {
    return this->cachedChainsWithCrosslinker_[crossLinkerType];
  }
  std::vector<Molecule> molecules;
  std::vector<bool> vertexIsJunction =
    pylimer_tools::utils::initializeWithValue(this->getNrOfAtoms(), false);
  // make a copy to remove junctions from
  igraph_t graphWithoutJunctions;
  REQUIRE_IGRAPH_SUCCESS(
    igraph_copy(&graphWithoutJunctions, &this->getGraph()));
  // select vertices of junctions type
  std::vector<int> vertexDegrees = this->getVertexDegrees();
  std::vector<int> vertexTypes = this->getPropertyValues<int>("type");
  std::vector<igraph_integer_t> indicesToRemove;
  for (size_t vIdx = 0; vIdx < this->getNrOfAtoms(); ++vIdx) {
    if (vertexDegrees[vIdx] > 2 || vertexTypes[vIdx] == crossLinkerType) {
      vertexIsJunction[vIdx] = true;
      indicesToRemove.push_back(static_cast<igraph_integer_t>(vIdx));
    }
  }
  std::sort(indicesToRemove.rbegin(), indicesToRemove.rend());
  if (indicesToRemove.size() > 0) {
    igraph_vs_t verticesToRemove = this->getVerticesByIndices(indicesToRemove);

    // remove elements of type
    REQUIRE_IGRAPH_SUCCESS(
      igraph_delete_vertices(&graphWithoutJunctions, verticesToRemove));

    igraph_vs_destroy(&verticesToRemove);
    RUNTIME_EXP_IFN(
      static_cast<size_t>(igraph_vcount(&graphWithoutJunctions)) ==
        this->getNrOfAtoms() - indicesToRemove.size(),
      "Expected all junctions to be removed from the graph.");
  }

  // load the properties that will need to be copied
  std::pair<std::vector<std::string>, std::vector<std::string>>
    vertexAndEdgeProperties = this->getVertexAndEdgePropertyNames();

  // split the copy into the separate components
  igraph_graph_list_t components;
  igraph_graph_list_init(&components, 1);
  if (igraph_decompose(
        &graphWithoutJunctions, &components, IGRAPH_STRONG, -1, 0)) {
    throw std::runtime_error("Failed to decompose graph.");
  }
  size_t NComponents = static_cast<size_t>(igraph_graph_list_size(&components));
  molecules.reserve(NComponents);
  for (size_t i = 0; i < NComponents; ++i) {
    // loop the chains to add the crossLinkers back
    igraph_t* chain =
      igraph_graph_list_get_ptr(&components, static_cast<igraph_int_t>(i));
    const igraph_integer_t moleculeLengthBefore = igraph_vcount(chain);
    // also select ones of degree 0 for dangling atoms
    std::vector<long int> endNodeIndices =
      this->getVerticesWithDegree(chain, { { 0, 1 } });
    MoleculeType molType = MoleculeType::UNDEFINED;
    bool isLoop = false;

    if (moleculeLengthBefore >= 1) {
      // this check is in case the primary loop is "free"
      isLoop = endNodeIndices.empty() &&
               (moleculeLengthBefore > 1 || igraph_ecount(chain) > 0);
      // collect atoms to add, since adding them would invalidate the iterator
      std::vector<long int> atomsToAdd;
      std::vector<std::vector<long int>> bondsToAdd;
      // loop end nodes
      for (const long int newEndNodeVertexId : endNodeIndices) {
        long int oldEndNodeId =
          igraphRealToInt<long int>(VAN(chain, "id", newEndNodeVertexId));
        long int originalEndNodeVertexId =
          this->atomIdToVertexIdx.at(oldEndNodeId);
        // this->findVertexIdForProperty("id", oldEndNodeId);
        igraph_vector_int_t neighbors;
        igraph_vector_int_init(&neighbors, 0);

        REQUIRE_IGRAPH_SUCCESS(igraph_neighbors(&this->getGraph(),
                                                &neighbors,
                                                originalEndNodeVertexId,
                                                IGRAPH_ALL,
                                                IGRAPH_LOOPS_TWICE,
                                                true));

        // loop neighbors of this end node
        for (igraph_integer_t neighIdx = 0;
             neighIdx < igraph_vector_int_size(&neighbors);
             ++neighIdx) {
          igraph_integer_t neighbourOriginalId =
            igraph_vector_int_get(&neighbors, neighIdx);

          if (vertexIsJunction[static_cast<size_t>(neighbourOriginalId)]) {
            // found a crosslinker neighbour
            atomsToAdd.push_back(neighbourOriginalId);
            bondsToAdd.push_back({ {
              originalEndNodeVertexId,
              newEndNodeVertexId,
              static_cast<long int>(neighbourOriginalId),
            } });
          }
        }

        igraph_vector_int_destroy(&neighbors);
      } // loop end nodes

      if (atomsToAdd.size() == 2 && atomsToAdd[0] == atomsToAdd[1]) {
        isLoop = true;
        // we only want to add it once -> remove
        atomsToAdd.pop_back();
      }

      std::unordered_map<long int, long int> newAtomsMap;
      // actually add the atoms...
      for (const long int atomToAddOriginalIdx : atomsToAdd) {
        REQUIRE_IGRAPH_SUCCESS(igraph_add_vertices(chain, 1, nullptr));
        long int newCrosslinkerVertexIdx = igraph_vcount(chain) - 1;
        newAtomsMap.insert_or_assign(atomToAddOriginalIdx,
                                     newCrosslinkerVertexIdx);

        // deprecated additional loop check
        long int originalNeighbourAtomId = igraphRealToInt<long int>(
          igraph_cattribute_VAN(&this->getGraph(), "id", atomToAddOriginalIdx));
        assert(originalNeighbourAtomId == 0 ||
               !pylimer_tools::utils::graphHasVertexWithProperty<long int>(
                 chain, "id", originalNeighbourAtomId));

        // including all attributes
        pylimer_tools::utils::copyVertexProperties(
          &this->getGraph(),
          atomToAddOriginalIdx,
          chain,
          newCrosslinkerVertexIdx,
          vertexAndEdgeProperties.first);
      }
      // ...and bonds
      for (const std::vector<long int>& bond : bondsToAdd) {
        REQUIRE_IGRAPH_SUCCESS(
          igraph_add_edge(chain, bond[1], newAtomsMap.at(bond[2])));
        // also copy the bond attributes
        std::vector<igraph_integer_t> oldEIds =
          this->getEdgeIdsFromTo(bond[0], bond[2]);
        RUNTIME_EXP_IFN(oldEIds.size() > 0,
                        "Expected at least one edge between the same atoms.");
        pylimer_tools::utils::copyEdgeProperties(
          &this->getGraph(),
          oldEIds[0],
          chain,
          igraph_ecount(chain) - 1,
          vertexAndEdgeProperties.second);
      }
    } // if molecule length
    // decide on molecule type
    const igraph_integer_t newMoleculeLength = igraph_vcount(chain);
    if (newMoleculeLength == moleculeLengthBefore) {
      molType = MoleculeType::FREE_CHAIN;
    } else if (newMoleculeLength == moleculeLengthBefore + 1) {
      molType = MoleculeType::DANGLING_CHAIN;
    } else if (newMoleculeLength == moleculeLengthBefore + 2) {
      molType = MoleculeType::NETWORK_STRAND;
    }
    if (isLoop) {
      molType = MoleculeType::PRIMARY_LOOP;
    }

    // finally, create the molecule/chain
    molecules.emplace_back(this->box, chain, molType, this->massPerType);
  }
  // what was neglected so far: springs between junctions!
  for (long int junctionIdx : indicesToRemove) {
    std::vector<igraph_integer_t> connections =
      this->getVertexIdxsConnectedTo(junctionIdx);
    std::vector<igraph_integer_t> edgeIds =
      this->getIncidentEdgeIds(junctionIdx);
    assert(connections.size() == edgeIds.size());
    bool hasPrimary = false;
    for (size_t i = 0; i < connections.size(); ++i) {
      long int connectedVertexIdx = connections[i];
      if (connectedVertexIdx == junctionIdx) {
        hasPrimary = true;
      }
      if (connectedVertexIdx > junctionIdx &&
          vertexIsJunction[static_cast<size_t>(connectedVertexIdx)]) {
        // new Molecule from just these two junctions
        MoleculeType molType = MoleculeType::UNDEFINED;
        if (this->getVertexDegree(junctionIdx) == 1 &&
            this->getVertexDegree(connectedVertexIdx) == 1) {
          molType = MoleculeType::FREE_CHAIN;
        } else if (this->getVertexDegree(junctionIdx) > 1 &&
                   this->getVertexDegree(connectedVertexIdx) > 1) {
          molType = MoleculeType::NETWORK_STRAND;
        } else if (this->getVertexDegree(junctionIdx) > 1 ||
                   this->getVertexDegree(connectedVertexIdx) > 1) {
          molType = MoleculeType::DANGLING_CHAIN;
        }

        // could also use igraph_induced_subgraph, but performance is very
        // bad for large structures, given how this is more or less O(1)
        igraph_t chain;
        REQUIRE_IGRAPH_SUCCESS(igraph_empty(&chain, 2, IGRAPH_UNDIRECTED));
        pylimer_tools::utils::copyVertexProperties(
          &this->getGraph(),
          junctionIdx,
          &chain,
          0,
          vertexAndEdgeProperties.first);
        pylimer_tools::utils::copyVertexProperties(
          &this->getGraph(),
          connectedVertexIdx,
          &chain,
          1,
          vertexAndEdgeProperties.first);
        REQUIRE_IGRAPH_SUCCESS(igraph_add_edge(&chain, 0, 1));
        pylimer_tools::utils::copyEdgeProperties(
          &this->getGraph(),
          edgeIds[i],
          &chain,
          0,
          vertexAndEdgeProperties.second);
        molecules.emplace_back(this->box, &chain, molType, this->massPerType);
        igraph_destroy(&chain);
      }
    }

    if (hasPrimary) {
      // new Molecule from just these two junctions
      std::vector<igraph_integer_t> primaryLoopEdgeIdsVec =
        this->getEdgeIdsFromTo(junctionIdx, junctionIdx);
      std::set<long int> primaryLoopEdgeIds(primaryLoopEdgeIdsVec.begin(),
                                            primaryLoopEdgeIdsVec.end());
      size_t nAdditionalChains = primaryLoopEdgeIds.size();
      assert(nAdditionalChains >= 1);

      MoleculeType molType = MoleculeType::PRIMARY_LOOP;

      for (long int edgeId : primaryLoopEdgeIds) {
        // could also use igraph_induced_subgraph, but performance is very
        // bad for large structures, given how this is more or less O(1)
        igraph_t chain;
        REQUIRE_IGRAPH_SUCCESS(igraph_empty(&chain, 1, IGRAPH_UNDIRECTED));
        pylimer_tools::utils::copyVertexProperties(
          &this->getGraph(),
          junctionIdx,
          &chain,
          0,
          vertexAndEdgeProperties.first);
        REQUIRE_IGRAPH_SUCCESS(igraph_add_edge(&chain, 0, 0));
        pylimer_tools::utils::copyEdgeProperties(
          &this->getGraph(), edgeId, &chain, 0, vertexAndEdgeProperties.second);
        molecules.emplace_back(this->box, &chain, molType, this->massPerType);
        igraph_destroy(&chain);
      }
    }
  }

  igraph_graph_list_destroy(&components);
  igraph_destroy(&graphWithoutJunctions);

  std::vector<Molecule>& cachedMolecules =
    this->cachedChainsWithCrosslinker_[crossLinkerType];
  cachedMolecules = std::move(molecules);
  return cachedMolecules;
};

pylimer_tools::sim::mehp::CrosslinkerUniverse
Universe::toCrosslinkerUniverse(const int crossLinkerType) const
{
  pylimer_tools::sim::mehp::CrosslinkerUniverse cu;
  if (this->getNrOfAtoms() == 0) {
    return cu;
  }

  const std::vector<int> vertexDegrees = this->getVertexDegrees();
  const std::vector<int> vertexTypes = this->getPropertyValues<int>("type");
  const size_t nAtoms = this->getNrOfAtoms();

  std::vector<long int> vertexToXlinkIdx(nAtoms, -1);
  size_t nXlinks = 0;
  for (size_t v = 0; v < nAtoms; ++v) {
    if (vertexTypes[v] == crossLinkerType || vertexDegrees[v] > 2) {
      vertexToXlinkIdx[v] = static_cast<long int>(nXlinks++);
    }
  }

  cu.xlinkX.resize(nXlinks);
  cu.xlinkY.resize(nXlinks);
  cu.xlinkZ.resize(nXlinks);
  cu.xlinkTypes.resize(nXlinks);
  cu.xlinkChainId.resize(nXlinks);
  cu.strandsOfXlink.resize(nXlinks);

  std::vector<int> moleculeIds;
  const bool hasMoleculeProp = this->vertexPropertyExists("molecule");
  if (hasMoleculeProp) {
    moleculeIds = this->getPropertyValues<int>("molecule");
  }

  for (size_t v = 0; v < nAtoms; ++v) {
    const long int xl = vertexToXlinkIdx[v];
    if (xl >= 0) {
      const size_t xlIdx = static_cast<size_t>(xl);
      const Atom atom =
        this->getAtomByVertexIdx(static_cast<igraph_integer_t>(v));
      cu.xlinkX[xlIdx] = atom.getX();
      cu.xlinkY[xlIdx] = atom.getY();
      cu.xlinkZ[xlIdx] = atom.getZ();
      cu.xlinkTypes[xlIdx] = vertexTypes[v];
      cu.xlinkChainId[xlIdx] =
        hasMoleculeProp ? moleculeIds[v] : static_cast<int>(xl);
    }
  }

  const std::vector<Molecule>& chains =
    this->getChainsWithCrosslinker(crossLinkerType);
  for (size_t c = 0; c < chains.size(); ++c) {
    const Molecule& chain = chains[c];

    std::vector<Atom> chainEnds = chain.getChainEnds(crossLinkerType, true);
    long int fromXlink = -1;
    long int toXlink = -1;

    std::vector<Atom> atoms =
      chain.getAtomsLinedUp(crossLinkerType, true, true);
    const int totalAtomsInStrand = static_cast<int>(atoms.size());

    if (chainEnds.size() >= 2) {
      const size_t v0 =
        static_cast<size_t>(this->getIdxByAtomId(chainEnds[0].getId()));
      const size_t v1 =
        static_cast<size_t>(this->getIdxByAtomId(chainEnds[1].getId()));
      fromXlink = vertexToXlinkIdx[v0];
      toXlink = vertexToXlinkIdx[v1];
    } else if (chainEnds.size() == 1) {
      const size_t v0 =
        static_cast<size_t>(this->getIdxByAtomId(chainEnds[0].getId()));
      fromXlink = vertexToXlinkIdx[v0];
      if (chain.getType() == MoleculeType::PRIMARY_LOOP) {
        toXlink = fromXlink;
      }
    }

    const int nCrosslinksInChain =
      (fromXlink >= 0 ? 1 : 0) + (toXlink >= 0 ? 1 : 0);
    const int internalBeads =
      std::max(0, totalAtomsInStrand - nCrosslinksInChain);

    double b2 = 1.0;
    if (chain.getNrOfBonds() > 0) {
      double bondDistSum = 0.0;
      int nBonds = 0;
      for (size_t b = 0; b + 1 < atoms.size(); ++b) {
        const double d = atoms[b].distanceTo(atoms[b + 1], this->getBox());
        bondDistSum += d * d;
        nBonds += 1;
      }
      if (nBonds > 0) {
        b2 = bondDistSum / static_cast<double>(nBonds);
      }
    }

    const size_t strandIdx = cu.strandFrom.size();
    cu.strandFrom.push_back(fromXlink);
    cu.strandTo.push_back(toXlink);
    cu.beadsInStrand.push_back(internalBeads);
    cu.meanSquaredBeadDistanceInStrand.push_back(b2);
    cu.beadDistanceInStrand.push_back(std::sqrt(b2));

    int beadType = 1;
    for (const Atom& a : atoms) {
      if (a.getType() != crossLinkerType) {
        beadType = a.getType();
        break;
      }
    }
    cu.strandBeadType.push_back(beadType);

    if (fromXlink >= 0) {
      cu.strandsOfXlink[static_cast<size_t>(fromXlink)].push_back(
        static_cast<long int>(strandIdx));
    }
    if (toXlink >= 0 && toXlink != fromXlink) {
      cu.strandsOfXlink[static_cast<size_t>(toXlink)].push_back(
        static_cast<long int>(strandIdx));
    }
  }

  return cu;
}

std::vector<bool>
Universe::peelTopologicalLeaves(const int crossLinkerType) const
{
  const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
    this->toCrosslinkerUniverse(crossLinkerType);
  return pylimer_tools::topo::entanglement_detection::peelTopologicalLeaves(cu);
}

std::vector<bool>
Universe::identifyActiveAtoms(const int crossLinkerType) const
{
  const size_t nAtoms = this->getNrOfAtoms();
  std::vector<bool> isActive(nAtoms, false);
  if (nAtoms == 0) {
    return isActive;
  }

  const pylimer_tools::sim::mehp::CrosslinkerUniverse cu =
    this->toCrosslinkerUniverse(crossLinkerType);
  const pylimer_tools::topo::entanglement_detection::
    TopologicalLeafPeelingResult peelResult = pylimer_tools::topo::
      entanglement_detection::peelTopologicalLeavesDetailed(cu);

  const std::vector<int> vertexDegrees = this->getVertexDegrees();
  const std::vector<int> vertexTypes = this->getPropertyValues<int>("type");

  size_t xlIdx = 0;
  for (size_t v = 0; v < nAtoms; ++v) {
    if (vertexTypes[v] == crossLinkerType || vertexDegrees[v] > 2) {
      if (xlIdx < peelResult.crosslinkerIsIgnored.size()) {
        isActive[v] = !peelResult.crosslinkerIsIgnored[xlIdx];
      }
      xlIdx++;
    }
  }

  const std::vector<Molecule>& chains =
    this->getChainsWithCrosslinker(crossLinkerType);
  const size_t nStrands =
    std::min(chains.size(), peelResult.strandIsIgnored.size());
  for (size_t strandIdx = 0; strandIdx < nStrands; ++strandIdx) {
    if (peelResult.strandIsIgnored[strandIdx]) {
      continue;
    }
    const std::vector<long int> atomIds =
      chains[strandIdx].getPropertyValues<long int>("id");
    for (const long int atomId : atomIds) {
      const size_t v = static_cast<size_t>(this->getIdxByAtomId(atomId));
      if (vertexTypes[v] != crossLinkerType && vertexDegrees[v] <= 2) {
        isActive[v] = true;
      }
    }
  }

  return isActive;
}

/**
 * Identify vertices associated with dangling and free chains.
 *
 * Note: There are special cases that fail here, in particular,
 * if you have a primary or secondary loops without internal beads,
 * sandwiched between two dangling chains.
 *
 * @return a list of molecule types,
 * for each vertex in the universe the anticipated type
 * of the corresponding molecule, if the type is either dangling or free chain.
 */
std::vector<pylimer_tools::entities::MoleculeType>
Universe::identifyObviouslyDanglingAtoms(const bool distinguishFree) const
{
  std::vector<pylimer_tools::entities::MoleculeType> result =
    pylimer_tools::utils::initializeWithValue(
      this->getNrOfAtoms(), pylimer_tools::entities::MoleculeType::UNDEFINED);

  // it works like this:
  // we find the definitive ends of dangling chains, namely f = 0 and 1 atoms.
  // from these ends, we walk along the chain, marking each encountered atom
  // as visited and dangling, iff it's not a junction.
  // it it's a junction, we require all but one of the neighbours to be
  // dangling, in order to mark the junction as dangling as well, and progress
  // with the walk down the remaining chain.
  std::vector<bool> vertexVisited =
    pylimer_tools::utils::initializeWithValue(this->getNrOfAtoms(), false);
  std::vector<bool> edgeVisited =
    pylimer_tools::utils::initializeWithValue(this->getNrOfBonds(), false);
  std::vector<int> vertexDegrees = this->getVertexDegrees();
  igraph_lazy_adjlist_t adjlist;
  REQUIRE_IGRAPH_SUCCESS(igraph_lazy_adjlist_init(&this->getGraph(),
                                                  &adjlist,
                                                  IGRAPH_ALL,
                                                  IGRAPH_LOOPS_TWICE,
                                                  IGRAPH_MULTIPLE));
  igraph_vector_int_t* neighbors = nullptr;
  igraph_lazy_inclist_t inclist;
  REQUIRE_IGRAPH_SUCCESS(igraph_lazy_inclist_init(
    &this->getGraph(), &inclist, IGRAPH_ALL, IGRAPH_LOOPS_TWICE));
  igraph_vector_int_t* neighbourEdges = nullptr;

  for (igraph_integer_t startingVertexIdx = 0;
       startingVertexIdx < static_cast<igraph_integer_t>(this->getNrOfAtoms());
       ++startingVertexIdx) {
    const size_t startingVertexSizeT = static_cast<size_t>(startingVertexIdx);
    if (vertexDegrees[startingVertexSizeT] > 1) {
      continue;
    }

    // free bead; we don't mark it as visited, but could in principle
    if (vertexDegrees[startingVertexSizeT] == 0) {
      result[startingVertexSizeT] =
        pylimer_tools::entities::MoleculeType::FREE_CHAIN;
      continue;
    }

    // finally an f = 1 bead we can start walking from, down the chain
    igraph_integer_t currentVertexIdx = startingVertexIdx;
    // actually start walking down the chain
    do {
      const size_t currentVertexSizeT = static_cast<size_t>(currentVertexIdx);
      assert(!vertexVisited[currentVertexSizeT]);
      vertexVisited[currentVertexSizeT] = true;
      neighbors = igraph_lazy_adjlist_get(&adjlist, currentVertexIdx);
      neighbourEdges = igraph_lazy_inclist_get(&inclist, currentVertexIdx);
      assert(vertexDegrees[currentVertexSizeT] ==
             igraph_vector_int_size(neighbors));
      assert(vertexDegrees[currentVertexSizeT] ==
             igraph_vector_int_size(neighbourEdges));
      size_t nVisitedNeighbours = 0;
      size_t nVisitedNeighbourEdges = 0;
      size_t nDanglingNeighbours = 0;
      igraph_integer_t unvisitedNeighbour = -1;
      igraph_integer_t unvisitedNeighbourEdge = -1;
      // check the neighbours
      for (igraph_integer_t neighbourIdx = 0;
           neighbourIdx < igraph_vector_int_size(neighbors);
           ++neighbourIdx) {
        igraph_integer_t neighbourVertex =
          igraph_vector_int_get(neighbors, neighbourIdx);
        igraph_integer_t neighbourEdge =
          igraph_vector_int_get(neighbourEdges, neighbourIdx);
        const size_t neighbourVertexSizeT =
          static_cast<size_t>(neighbourVertex);
        const size_t neighbourEdgeSizeT = static_cast<size_t>(neighbourEdge);

#ifndef NDEBUG
        // validate that the inclist & adjlist are actually compliant
        // by checking that such an edge exists in the graph
        igraph_integer_t a = 0;
        igraph_integer_t b = 0;
        igraph_edge(&this->getGraph(), neighbourEdge, &a, &b);
        assert(a == currentVertexIdx || b == currentVertexIdx);
        assert(a == neighbourVertex || b == neighbourVertex);
#endif

        nVisitedNeighbours += vertexVisited[neighbourVertexSizeT];
        nVisitedNeighbourEdges += edgeVisited[neighbourEdgeSizeT];
        nDanglingNeighbours +=
          (result[neighbourVertexSizeT] ==
           pylimer_tools::entities::MoleculeType::DANGLING_CHAIN);
        // we have to check both edges and vertices, since we could have,
        // for example, a dangling chain connected to a primary loop,
        // connected to a dangling chain, in which case we do not want to mark
        // the primary loop as dangling
        if (!vertexVisited[neighbourVertexSizeT] &&
            !edgeVisited[neighbourEdgeSizeT]) {
          unvisitedNeighbour = neighbourVertex;
          unvisitedNeighbourEdge = neighbourEdge;
        }
      }
      // if we found mostly dangling neighbour, we mark this vertex as dangling
      // as well
      if (static_cast<int>(nDanglingNeighbours) >=
          vertexDegrees[currentVertexSizeT] - 1) {
        result[currentVertexSizeT] =
          pylimer_tools::entities::MoleculeType::DANGLING_CHAIN;
      }
      // then, find where to continue the walk
      if ((static_cast<int>(nVisitedNeighbourEdges) ==
           vertexDegrees[currentVertexSizeT] - 1) &&
          (static_cast<int>(nVisitedNeighbours) ==
           vertexDegrees[currentVertexSizeT] - 1)) {
        assert(unvisitedNeighbour != -1);
        assert(unvisitedNeighbourEdge != -1);
        currentVertexIdx = unvisitedNeighbour;
        edgeVisited[static_cast<size_t>(unvisitedNeighbourEdge)] = true;
      } else {
        // we can't walk further from this vertex,
        // we need to go back to a start
        // however, we may revisit this vertex later, if needed
        vertexVisited[currentVertexSizeT] = false;
        break;
      }
    } while (true);
  }

  // then, when we have found all obviously dangling atoms,
  // some of them might be free chains instead.
  // We can find those by checking whether for a cluster of vertices
  // all vertices are considered dangling.
  if (distinguishFree) {
    // reset visited flags
    edgeVisited =
      pylimer_tools::utils::initializeWithValue(this->getNrOfBonds(), false);
    vertexVisited =
      pylimer_tools::utils::initializeWithValue(this->getNrOfAtoms(), false);
    std::vector<igraph_integer_t> verticesOfCluster;
    verticesOfCluster.reserve(this->getNrOfAtoms() / 100);

    for (igraph_integer_t startingVertexIdx = 0;
         startingVertexIdx <
         static_cast<igraph_integer_t>(this->getNrOfAtoms());
         ++startingVertexIdx) {
      const size_t startingVertexSizeT = static_cast<size_t>(startingVertexIdx);
      if (vertexVisited[startingVertexSizeT]) {
        continue;
      }
      if (vertexDegrees[startingVertexSizeT] == 1) {
        bool isFree = true;
        // start searching all connected vertices
        std::stack<igraph_integer_t> vertexSearchStack;
        vertexSearchStack.push(startingVertexIdx);
        do {
          igraph_integer_t currentVertex = vertexSearchStack.top();
          vertexSearchStack.pop();
          vertexVisited[static_cast<size_t>(currentVertex)] = true;
          verticesOfCluster.push_back(currentVertex);
          const igraph_vector_int_t* neighbours =
            igraph_lazy_adjlist_get(&adjlist, currentVertex);
          for (igraph_integer_t neighbourIdx = 0;
               neighbourIdx < igraph_vector_int_size(neighbours);
               ++neighbourIdx) {
            igraph_integer_t neighbourVertex =
              igraph_vector_int_get(neighbours, neighbourIdx);
            const size_t neighbourVertexSizeT =
              static_cast<size_t>(neighbourVertex);
            if (!vertexVisited[neighbourVertexSizeT]) {
              vertexSearchStack.push(neighbourVertex);
            }
            if (result[neighbourVertexSizeT] !=
                pylimer_tools::entities::MoleculeType::DANGLING_CHAIN) {
              isFree = false;
              break;
            }
          }
        } while (!vertexSearchStack.empty() && isFree);

        // propagate this change from dangling to free chains for all connected
        // vertices
        if (isFree) {
          for (const igraph_integer_t vertex : verticesOfCluster) {
            result[static_cast<size_t>(vertex)] =
              pylimer_tools::entities::MoleculeType::FREE_CHAIN;
          }
          verticesOfCluster.clear();
        }
      }
    }
  }

  igraph_lazy_adjlist_destroy(&adjlist);
  igraph_lazy_inclist_destroy(&inclist);

  return result;
}

/**
 * @brief Detect loops (cycles) in the graph
 *
 * @param crossLinkerType
 * @param maxLength
 * @param skipSelfLoops
 * @param edges
 * @return std::vector<std::vector<long int>> the list of vertices in each
 * loop
 */
std::vector<std::vector<igraph_integer_t>>
Universe::findLoops(const int crossLinkerType,
                    const int maxLength,
                    bool skipSelfLoops,
                    std::vector<std::vector<igraph_integer_t>>* edges) const
{
  // NOTE: There are exponentially many paths between two vertices of a graph,
  // and you may run out of memory when using this function, if your graph is
  // lattice-like.

  // TODO: shrink the graph by collapsing all 2-functional vertices?

  if (skipSelfLoops && maxLength >= 0 && maxLength < 2) {
    if (edges != nullptr) {
      edges->clear();
    }
    return {};
  }

  igraph_vector_int_list_t v_results;
  igraph_vector_int_list_init(&v_results, 0);
  igraph_vector_int_list_t e_results;
  igraph_vector_int_list_init(&e_results, 0);

  const igraph_integer_t minLength = skipSelfLoops ? 2 : -1;
  REQUIRE_IGRAPH_SUCCESS(igraph_simple_cycles(&this->getGraph(),
                                              &v_results,
                                              &e_results,
                                              IGRAPH_ALL,
                                              minLength,
                                              maxLength,
                                              IGRAPH_UNLIMITED));

  std::vector<std::vector<igraph_integer_t>> results;

  for (igraph_integer_t listIdx = 0;
       listIdx < igraph_vector_int_list_size(&v_results);
       ++listIdx) {
    std::vector<igraph_integer_t> currentPath;
    for (igraph_integer_t i = 0;
         i < igraph_vector_int_size(
               igraph_vector_int_list_get_ptr(&v_results, listIdx));
         ++i) {
      currentPath.push_back(igraph_vector_int_get(
        igraph_vector_int_list_get_ptr(&v_results, listIdx), i));
    }
    results.push_back(currentPath);
  }

  if (edges != nullptr) {
    edges->clear();
    for (igraph_integer_t listIdx = 0;
         listIdx < igraph_vector_int_list_size(&e_results);
         ++listIdx) {
      std::vector<igraph_integer_t> currentPath;
      for (igraph_integer_t i = 0;
           i < igraph_vector_int_size(
                 igraph_vector_int_list_get_ptr(&e_results, listIdx));
           ++i) {
        currentPath.push_back(igraph_vector_int_get(
          igraph_vector_int_list_get_ptr(&e_results, listIdx), i));
      }
      edges->push_back(currentPath);
    }
  }

  igraph_vector_int_list_destroy(&v_results);
  igraph_vector_int_list_destroy(&e_results);

  return results;
}

/**
 * @brief Detect loops (cycles) in the graph and count how long they are
 *
 * @param maxLength
 * @return std::map<int, int> the number of vertices per loop
 */
std::unordered_map<int, int>
Universe::countLoopLengths(const int maxLength) const
{
  // NOTE: There are exponentially many paths between two vertices of a graph,
  // and you may run out of memory when using this function, if your graph is
  // lattice-like.

  pylimer_tools::utils::Counter<int> loopLengths;

  // TODO: shrink the graph by collapsing all 2-functional vertices?
  REQUIRE_IGRAPH_SUCCESS(igraph_simple_cycles_callback(&this->getGraph(),
                                                       IGRAPH_ALL,
                                                       -1,
                                                       maxLength,
                                                       &count_found_cycle,
                                                       &loopLengths));

  return loopLengths.asMap();
}

/**
 * @brief Find the loops in the network
 *
 * NOTE: There are exponentially many paths between two vertices of a graph,
 * and you may run out of memory when using this function, if your graph is
 * lattice-like.
 *
 * @param crossLinkerType
 * @param maxLength
 * @return std::map<int, std::vector<std::vector<Atom>>>
 */
std::map<int, std::vector<std::vector<Atom>>>
Universe::findLoopsOfAtoms(const int crossLinkerType,
                           const int maxLength,
                           const bool skipSelfLoops) const
{
  // NOTE: There are exponentially many paths between two vertices of a graph,
  // and you may run out of memory when using this function, if your graph is
  // lattice-like.
  std::map<int, std::vector<std::vector<Atom>>> results;

  std::vector<std::vector<igraph_integer_t>> loops =
    this->findLoops(crossLinkerType, maxLength, skipSelfLoops);

  for (size_t i = 0; i < loops.size(); ++i) {
    std::vector<igraph_integer_t> loop = loops[i];
    std::vector<Atom> currentPath;
    currentPath.reserve(loop.size());
    int currentFunctionality = 0;
    for (size_t j = 0; j < loop.size(); ++j) {
      Atom newAtom = this->getAtomByVertexIdx(loop[j]);
      if (newAtom.getType() == crossLinkerType) {
        currentFunctionality += 1;
      }
      currentPath.push_back(newAtom);
    }
    results[currentFunctionality].push_back(currentPath);
  }

  return results;
};

/**
 * @brief Find the loops in the network starting with one connection
 *
 * NOTE: There are exponentially many paths between two vertices of a graph,
 * and you may run out of memory when using this function, if your graph is
 * lattice-like.
 *
 * @param loopStart
 * @param loopStep1
 * @param maxLength
 * @return std::vector<Atom>
 */
std::vector<Atom>
Universe::findMinimalOrderLoopFrom(const long int loopStart,
                                   const long int loopStep1,
                                   const int maxLength,
                                   const bool skipSelfLoops) const
{
  long int startingCrosslinkerVertexId = this->getIdxByAtomId(loopStart);
  long int nextStepVertexId = this->getIdxByAtomId(loopStep1);

  std::vector<Atom> minimalPath;

  // First, check the two simplest cases
  // check for self-loops
  if (!skipSelfLoops && loopStart == loopStep1) {
    std::vector<igraph_integer_t> crossLinkersBonds =
      this->getVertexIdxsConnectedTo(startingCrosslinkerVertexId);
    if (std::find(crossLinkersBonds.begin(),
                  crossLinkersBonds.end(),
                  startingCrosslinkerVertexId) != crossLinkersBonds.end()) {
      minimalPath.push_back(
        this->getAtomByVertexIdx(startingCrosslinkerVertexId));
      return minimalPath;
    }
  }

  // check for second order loops
  if (this->getEdgeIdsFromTo(startingCrosslinkerVertexId, nextStepVertexId)
        .size() > 1) {
    minimalPath.push_back(
      this->getAtomByVertexIdx(startingCrosslinkerVertexId));
    minimalPath.push_back(this->getAtomByVertexIdx(nextStepVertexId));
    return minimalPath;
  }

  // NOTE: There are exponentially many paths between two vertices of a graph,
  // and you may run out of memory when using this function, if your graph is
  // lattice-like.
  // note: this algorithm is not particularly efficient
  // it is of the order of O(n*n!)
  std::unordered_set<int> processedPathsKeys;

  // TODO: refactor to use igraph's cycle detection algorithm?
  // Currently, only internal use of
  // simple_cycles_search_callback_from_one_vertex

  // loop neighbours
  int currentMaxLength = 4;
  igraph_vector_int_list_t paths;
  igraph_vector_int_list_init(&paths, 0);
  while (igraph_vector_int_list_size(&paths) <= 4 &&
         (maxLength < 0 || currentMaxLength <= maxLength)) {
    // for this specified neighbour, we search the simple paths
    // (multiple times as we, for memory issue prevention, increase the )
    REQUIRE_IGRAPH_SUCCESS(
      igraph_get_all_simple_paths(&this->getGraph(),
                                  &paths,
                                  startingCrosslinkerVertexId,
                                  igraph_vss_1(nextStepVertexId),
                                  IGRAPH_ALL,
                                  -1,
                                  currentMaxLength,
                                  IGRAPH_UNLIMITED));
    if (currentMaxLength == maxLength || currentMaxLength < 1) {
      break;
    }
    currentMaxLength *= 2;
    if (maxLength > 0 && currentMaxLength > maxLength) {
      currentMaxLength = maxLength;
    }
    if (maxLength < 0 && currentMaxLength > 64) {
      currentMaxLength = -1;
    }
  }

  // translate the paths we found
  igraph_integer_t n_paths = igraph_vector_int_list_size(&paths);
  for (igraph_integer_t pathIdx = 0; pathIdx < n_paths; ++pathIdx) {
    igraph_vector_int_t* path = igraph_vector_int_list_get_ptr(&paths, pathIdx);

    // skip self-loops and duplicates
    bool allowedSelfLoop = (!skipSelfLoops || igraph_vector_int_size(path) > 2);
    bool secondOrderLoopValid =
      (igraph_vector_int_size(path) != 2 ||
       this->getEdgeIdsFromTo(startingCrosslinkerVertexId, nextStepVertexId)
           .size() > 1);
    if (allowedSelfLoop && secondOrderLoopValid) {
      bool pathIsNewMinimal =
        (static_cast<size_t>(igraph_vector_int_size(path)) <=
           minimalPath.size() &&
         igraph_vector_int_size(path) > 0) ||
        minimalPath.size() <= 1;
      if (pathIsNewMinimal) {
        minimalPath.clear();
        for (igraph_integer_t i = 0; i < igraph_vector_int_size(path); ++i) {
          minimalPath.push_back(
            this->getAtomByVertexIdx(igraph_vector_int_get(path, i)));
        }
      }
    }
  }

  igraph_vector_int_list_destroy(&paths);

  return minimalPath;
};

struct InfiniteStrandCheckData
{
  const Universe* universe;
  bool foundInfiniteStrand;
};

igraph_error_t
check_infinite_strand_cycle(const igraph_vector_int_t* vertices,
                            const igraph_vector_int_t* edges,
                            void* arg)
{
  InfiniteStrandCheckData* data = static_cast<InfiniteStrandCheckData*>(arg);

  if (igraph_vector_int_size(vertices) < 2) {
    return IGRAPH_SUCCESS;
  }

  const Box& box = data->universe->getBox();
  Eigen::Vector3d netPbcStep = Eigen::Vector3d::Zero();

  // Sum minimum-image steps along the cycle; a closed local loop sums to 0,
  // whereas a PBC-spanning infinite strand leaves a non-zero lattice vector.
  for (igraph_integer_t i = 0; i < igraph_vector_int_size(vertices); ++i) {
    igraph_integer_t currentVertex = igraph_vector_int_get(vertices, i);
    igraph_integer_t nextVertex = igraph_vector_int_get(
      vertices, (i + 1) % igraph_vector_int_size(vertices));

    Atom currentAtom = data->universe->getAtomByVertexIdx(currentVertex);
    Atom nextAtom = data->universe->getAtomByVertexIdx(nextVertex);

    Eigen::Vector3d step =
      nextAtom.getCoordinates() - currentAtom.getCoordinates();
    box.handlePBC(step);
    netPbcStep += step;
  }

  if (netPbcStep.squaredNorm() > 1e-12) {
    data->foundInfiniteStrand = true;
    return IGRAPH_STOP; // Stop searching once we find one
  }

  return IGRAPH_SUCCESS;
}

/**
 * @brief Check whether the universe contains a loop that crosses the periodic
 * boundaries an odd times
 *
 * NOTE: There are exponentially many paths between two vertices of a graph,
 * and you may run out of memory when using this function, if your graph is
 * lattice-like.
 *
 * @param crossLinkerType
 * @param maxLength the maximum length of the loop ()
 * @return true
 * @return false
 */
bool
Universe::hasInfiniteStrand(const int crossLinkerType,
                            const int maxLength) const
{
  InfiniteStrandCheckData checkData;
  checkData.universe = this;
  checkData.foundInfiniteStrand = false;

  // Use igraph's cycle detection with callback
  REQUIRE_IGRAPH_SUCCESS(
    igraph_simple_cycles_callback(&this->getGraph(),
                                  IGRAPH_ALL,
                                  -1,
                                  maxLength,
                                  &check_infinite_strand_cycle,
                                  &checkData));

  return checkData.foundInfiniteStrand;
}

/**
 * @brief Determine the maximum functionality per atom type
 *
 * @return std::map<int, int>
 */
std::map<int, int>
Universe::determineFunctionalityPerType() const
{
  std::map<int, int> result;
  igraph_vector_int_t degrees;
  REQUIRE_IGRAPH_SUCCESS(igraph_vector_int_init(&degrees, 0));
  igraph_vs_t allVertexIds;
  igraph_vs_all(&allVertexIds);
  // complexity: O(|v|*d)
  REQUIRE_IGRAPH_SUCCESS(igraph_degree(
    &this->getGraph(), &degrees, allVertexIds, IGRAPH_ALL, IGRAPH_NO_LOOPS));

  std::vector<int> types = this->getPropertyValues<int>("type");
  std::set<int> uniqueTypes(types.begin(), types.end());
  // make sure the keys are (re)set, for every type
  for (int type : uniqueTypes) {
    result[type] = 0;
  }
  for (const auto& [type, mass] : this->massPerType) {
    result[type] = 0;
  }

  // complexity: O(|V|)
  igraph_vit_t vit;
  REQUIRE_IGRAPH_SUCCESS(
    igraph_vit_create(&this->getGraph(), allVertexIds, &vit));
  while (!IGRAPH_VIT_END(vit)) {
    const size_t vertexId = static_cast<size_t>(IGRAPH_VIT_GET(vit));
    result[types[vertexId]] =
      std::max(static_cast<int>(igraph_vector_int_get(
                 &degrees, static_cast<igraph_int_t>(vertexId))),
               result[types[vertexId]]);
    IGRAPH_VIT_NEXT(vit);
  }
  igraph_vit_destroy(&vit);
  igraph_vs_destroy(&allVertexIds);
  igraph_vector_int_destroy(&degrees);

  return result;
}

/**
 * @brief determine the effective functionality of each atom type
 *
 * @return std::map<int, double>
 */
std::map<int, double>
Universe::determineEffectiveFunctionalityPerType() const
{
  std::map<int, double> result;
  igraph_vector_int_t degrees;
  REQUIRE_IGRAPH_SUCCESS(igraph_vector_int_init(&degrees, 0));

  igraph_vs_t allVertexIds;
  igraph_vs_all(&allVertexIds);
  // complexity: O(|v|*d)
  REQUIRE_IGRAPH_SUCCESS(igraph_degree(
    &this->getGraph(), &degrees, allVertexIds, IGRAPH_ALL, IGRAPH_NO_LOOPS));

  std::vector<int> types = this->getPropertyValues<int>("type");
  std::set<int> uniqueTypes(types.begin(), types.end());
  // make sure the keys are (re)set, for every type
  for (int type : uniqueTypes) {
    result[type] = 0;
  }

  // complexity: O(|V|)
  igraph_vit_t vit;
  REQUIRE_IGRAPH_SUCCESS(
    igraph_vit_create(&this->getGraph(), allVertexIds, &vit));
  while (!IGRAPH_VIT_END(vit)) {
    const size_t vertexId = static_cast<size_t>(IGRAPH_VIT_GET(vit));
    result[types[vertexId]] += static_cast<double>(
      igraph_vector_int_get(&degrees, static_cast<igraph_int_t>(vertexId)));
    IGRAPH_VIT_NEXT(vit);
  }
  igraph_vit_destroy(&vit);
  igraph_vs_destroy(&allVertexIds);
  igraph_vector_int_destroy(&degrees);

  std::map<int, int> typeCounts = this->countAtomTypes();
  for (const std::pair<const int, int>& typePair : typeCounts) {
    result[typePair.first] /= typePair.second;
  }

  return result;
}

/**
 * @brief Compute the weight fractions of each atom type in the network.
 *
 * @return std::map<int, double> $\\vec{W_i}$ (dict): using the type i as a
 * key, this dict contains the weight fractions ($\\frac{W_i}{W_{tot}}$)
 */
std::map<int, double>
Universe::computeWeightFractions() const
{
  std::map<int, double> partialMasses;
  if (this->getNrOfAtoms() == 0) {
    return partialMasses;
  }

  std::map<int, int> numberPerType = this->countAtomTypes();

  // if we do not have any masses stored, we return the "general" fractions
  if (this->massPerType.empty()) {
    // Cast the int_map to double_map
    for (const auto& [key, value] : numberPerType) {
      partialMasses[key] =
        static_cast<double>(value) / static_cast<double>(this->getNrOfAtoms());
    }
    return partialMasses;
  }

  double totalMass = 0.0;

  // make sure we have a record for all types
  for (const auto& [type, mass] : this->massPerType) {
    partialMasses[type] = 0.;
  }

  for (const auto& [type, count] : numberPerType) {
    totalMass += this->massPerType.at(type) * count;
    partialMasses[type] += this->massPerType.at(type) * count;
  }

  if (totalMass == 0.0) {
    return partialMasses;
  }

  //  loop to turn partial masses into weight fractions
  for (const std::pair<const int, double>& partialMassPair : partialMasses) {
    partialMasses[partialMassPair.first] = partialMassPair.second / totalMass;
  }

  return partialMasses;
}

/**
 * @brief Compute the weight fraction of clusters which contain one of the
 * atoms given
 *
 * @param atomIds
 * @return double
 */
double
Universe::computeWeightFractionOfClustersAssociatedWith(
  std::vector<long int> atomIds) const
{
  const size_t nAtoms = this->getNrOfAtoms();
  if (nAtoms == 0) {
    return 0.0;
  }

  const ComponentDecomposition decomp =
    computeConnectedComponents(this->getGraph(), nullptr);
  const std::vector<int> types = this->getAtomTypes();

  std::vector<double> clusterMass(decomp.nComponents, 0.0);
  double totalMass = 0.0;
  for (size_t v = 0; v < nAtoms; ++v) {
    const double atomMass = this->massPerType.at(types[v]);
    totalMass += atomMass;
    const long int c = decomp.compOfVertex[v];
    if (c >= 0) {
      clusterMass[static_cast<size_t>(c)] += atomMass;
    }
  }

  if (totalMass <= 0.0) {
    return 0.0;
  }

  std::vector<uint8_t> clusterAssociated(decomp.nComponents, 0);
  for (const long int atomId : atomIds) {
    const std::optional<igraph_integer_t> vIdx =
      this->tryGetIdxByAtomId(atomId);
    if (vIdx.has_value()) {
      const long int c = decomp.compOfVertex[static_cast<size_t>(*vIdx)];
      if (c >= 0) {
        clusterAssociated[static_cast<size_t>(c)] = 1;
      }
    }
  }

  double partialMass = 0.0;
  for (size_t c = 0; c < decomp.nComponents; ++c) {
    if (clusterAssociated[c] != 0) {
      partialMass += clusterMass[c];
    }
  }

  return partialMass / totalMass;
}

/**
 * @brief Get an atom id by its vertex index
 *
 * @param vertexId
 * @return long int
 */
long int
Universe::getAtomIdByIdx(const igraph_integer_t vertexId) const
{
  return igraphRealToInt<long int>(VAN(&this->getGraph(), "id", vertexId));
}

/**
 * @brief Get a vertex index by the atom id
 *
 * @param atomId
 * @return long int
 */
igraph_integer_t
Universe::getIdxByAtomId(const long int atomId) const
{
  // if (!pylimer_tools::utils::map_has_key(this->atomIdToVertexIdx, atomId))
  // {
  //   throw std::invalid_argument(
  //     "Universe cannot return idx of atom id: atom with this id (" +
  //     std::to_string(atomId) + ") does not exist");
  // }
  return this->atomIdToVertexIdx.at(atomId);
}

/**
 * @brief Try to get the vertex index for a given atom id without throwing
 *
 * @param atomId
 * @return std::optional<igraph_integer_t>
 */
std::optional<igraph_integer_t>
Universe::tryGetIdxByAtomId(const long int atomId) const
{
  const auto it = this->atomIdToVertexIdx.find(atomId);
  if (it == this->atomIdToVertexIdx.end()) {
    return std::nullopt;
  }
  return it->second;
}

/**
 * @brief Check whether the given atom id is present in this universe
 *
 * @param atomId
 * @return true
 * @return false
 */
bool
Universe::containsAtomWithId(const long int atomId) const
{
  return pylimer_tools::utils::map_has_key(this->atomIdToVertexIdx, atomId);
}

/**
 * @brief Check whether the given atom is present in this universe
 *
 * @param atom
 * @return true
 * @return false
 */
bool
Universe::containsAtom(const Atom& atom) const
{
  return this->containsAtomWithId(atom.getId()) &&
         (this->getAtom(static_cast<int>(atom.getId())) == atom);
}

/**
 * @brief Get an atom by its id
 *
 * @param atomId
 * @return Atom
 */
Atom
Universe::getAtom(const int atomId) const
{
  return this->getAtomByVertexIdx(this->getIdxByAtomId(atomId));
}

/**
 * @brief Get all atoms in this universe
 *
 * @return std::vector<Atom>
 */
std::vector<Atom>
Universe::getAtoms() const
{
  std::vector<Atom> atoms;
  atoms.reserve(this->getNrOfAtoms());
  igraph_vit_t vit;
  REQUIRE_IGRAPH_SUCCESS(
    igraph_vit_create(&this->getGraph(), igraph_vss_all(), &vit));
  while (!IGRAPH_VIT_END(vit)) {
    long int vertexId = static_cast<long int>(IGRAPH_VIT_GET(vit));
    atoms.push_back(this->getAtomByVertexIdx(vertexId));
    IGRAPH_VIT_NEXT(vit);
  }
  igraph_vit_destroy(&vit);
  return atoms;
}

/**
 * @brief Get all angles stored in this universe
 *
 * @return std::map<std::string, std::vector<long int>>
 */
std::map<std::string, std::vector<long int>>
Universe::getAngles() const
{
  RUNTIME_EXP_IFN(all_equal<size_t>(4,
                                    this->angleFrom.size(),
                                    this->angleTo.size(),
                                    this->angleVia.size(),
                                    this->angleType.size()),
                  "Angles' state is inconsistent.");
  std::map<std::string, std::vector<long int>> results;
  results.insert_or_assign("angle_from", this->angleFrom);
  results.insert_or_assign("angle_to", this->angleTo);
  results.insert_or_assign("angle_via", this->angleVia);
  std::vector<long int> angleTypes(this->angleType.begin(),
                                   this->angleType.end());
  results.insert_or_assign("angle_type", angleTypes);

  return results;
}

/**
 * @brief Compute the magnitude of the angles stored in this universe
 *
 * @return std::vector<double>
 */
std::vector<double>
Universe::computeAngles() const
{
  RUNTIME_EXP_IFN(all_equal<size_t>(4,
                                    this->angleFrom.size(),
                                    this->angleTo.size(),
                                    this->angleVia.size(),
                                    this->angleType.size()),
                  "Angles' state is inconsistent.");
  std::vector<double> results;
  results.reserve(this->getNrOfAngles());
  for (size_t i = 0; i < this->angleFrom.size(); ++i) {
    Eigen::Vector3d vec1 =
      this->getAtom(static_cast<int>(this->angleVia[i]))
        .vectorTo(this->getAtom(static_cast<int>(this->angleTo[i])),
                  this->getBox());
    Eigen::Vector3d vec2 =
      this->getAtom(static_cast<int>(this->angleVia[i]))
        .vectorTo(this->getAtom(static_cast<int>(this->angleFrom[i])),
                  this->getBox());
    results.push_back(std::acos(vec1.dot(vec2) / (vec1.norm() * vec2.norm())));
  }
  return results;
}

/**
 * @brief Get all dihedral angles stored in this universe
 *
 * @return std::map<std::string, std::vector<long int>>
 */
std::map<std::string, std::vector<long int>>
Universe::getDihedralAngles() const
{
  RUNTIME_EXP_IFN(all_equal<size_t>(5,
                                    this->dihedralAngleFrom.size(),
                                    this->dihedralAngleTo.size(),
                                    this->dihedralAngleVia1.size(),
                                    this->dihedralAngleVia2.size(),
                                    this->dihedralAngleType.size()),
                  "Dihedral angles' state is inconsistent.");
  std::map<std::string, std::vector<long int>> results;
  results.insert_or_assign("dihedral_angle_from", this->dihedralAngleFrom);
  results.insert_or_assign("dihedral_angle_via1", this->dihedralAngleVia1);
  results.insert_or_assign("dihedral_angle_via2", this->dihedralAngleVia2);
  results.insert_or_assign("dihedral_angle_to", this->dihedralAngleTo);
  std::vector<long int> angleTypes(this->dihedralAngleType.begin(),
                                   this->dihedralAngleType.end());
  results.insert_or_assign("dihedral_angle_type", angleTypes);

  return results;
}

/**
 * @brief Find all angles that appear in this universe
 *
 * @return std::map<std::string, std::vector<long int>>
 */
std::map<std::string, std::vector<long int>>
Universe::detectAngles() const
{
  std::vector<long int> angleFromFound;
  std::vector<long int> angleToFound;
  std::vector<long int> angleViaFound;
  std::vector<long int> angleTypeFound;
  // query all atoms
  igraph_vit_t vit;
  REQUIRE_IGRAPH_SUCCESS(
    igraph_vit_create(&this->getGraph(), igraph_vss_all(), &vit));
  while (!IGRAPH_VIT_END(vit)) {
    const igraph_integer_t vertexIdx = IGRAPH_VIT_GET(vit);
    // find the connected atoms
    std::vector<igraph_integer_t> connections =
      this->getVertexIdxsConnectedTo(vertexIdx);
    // with 1 or 0 connections, there is no angle
    if (connections.size() < 2) {
      IGRAPH_VIT_NEXT(vit);
      continue;
    }
    // loop the connections to find angles
    for (size_t connectionI = 0; connectionI < connections.size();
         ++connectionI) {
      for (size_t connectionJ = connectionI + 1;
           connectionJ < connections.size();
           ++connectionJ) {
        // TODO: check again that we do not get duplicates this way
        int atomTypeFrom =
          this->getPropertyValue<int>("type", connections[connectionI]);
        int atomTypeVia = this->getPropertyValue<int>("type", vertexIdx);
        int atomTypeTo =
          this->getPropertyValue<int>("type", connections[connectionJ]);
        angleFromFound.push_back(
          this->getAtomIdByIdx(connections[connectionI]));
        angleViaFound.push_back(this->getAtomIdByIdx(vertexIdx));
        angleToFound.push_back(this->getAtomIdByIdx(connections[connectionJ]));
        angleTypeFound.push_back(
          this->hashAngleType(atomTypeFrom, atomTypeVia, atomTypeTo));
      }
    }
    IGRAPH_VIT_NEXT(vit);
  }
  igraph_vit_destroy(&vit);

  std::map<std::string, std::vector<long int>> results;
  results.insert_or_assign("angle_from", angleFromFound);
  results.insert_or_assign("angle_to", angleToFound);
  results.insert_or_assign("angle_via", angleViaFound);
  results.insert_or_assign("angle_type", angleTypeFound);

  return results;
}

/**
 * @brief Find all dihedral angles that appear in this universe
 *
 * @return std::map<std::string, std::vector<long int>>
 */
std::map<std::string, std::vector<long int>>
Universe::detectDihedralAngles() const
{
  std::vector<long int> angleFromFound;
  std::vector<long int> angleVia1Found;
  std::vector<long int> angleVia2Found;
  std::vector<long int> angleToFound;
  std::vector<long int> angleTypeFound;
  // query all atoms
  igraph_vit_t vit;
  REQUIRE_IGRAPH_SUCCESS(
    igraph_vit_create(&this->getGraph(), igraph_vss_all(), &vit));
  while (!IGRAPH_VIT_END(vit)) {
    const long int vertexIdx = static_cast<long int>(IGRAPH_VIT_GET(vit));
    // find the connected atoms
    igraph_vector_int_list_t dihedral_paths_v;
    igraph_vector_int_list_init(&dihedral_paths_v, 4);
    REQUIRE_IGRAPH_SUCCESS(igraph_get_all_simple_paths(&this->getGraph(),
                                                       &dihedral_paths_v,
                                                       vertexIdx,
                                                       igraph_vss_all(),
                                                       IGRAPH_ALL,
                                                       3,
                                                       5,
                                                       IGRAPH_UNLIMITED));

    std::vector<std::vector<igraph_int_t>> dihedral_sets;
    // std::cout << "Found paths: " <<
    // igraph_vector_int_size(&dihedral_paths_v)
    //           << std::endl;
    dihedral_sets.reserve(
      static_cast<size_t>(igraph_vector_int_list_size(&dihedral_paths_v)));
    for (igraph_int_t i = 0; i < igraph_vector_int_list_size(&dihedral_paths_v);
         i++) {
      igraph_vector_int_t* current_path =
        igraph_vector_int_list_get_ptr(&dihedral_paths_v, i);
      // we only want paths of length 4
      if (igraph_vector_int_size(current_path) != 4) {
        continue;
      }
      std::vector<igraph_int_t> current_path_vec;
      current_path_vec.reserve(4);
      for (igraph_int_t j = 0; j < igraph_vector_int_size(current_path); j++) {
        current_path_vec.push_back(igraph_vector_int_get(current_path, j));
      }
      dihedral_sets.push_back(current_path_vec);
    }

    igraph_vector_int_list_destroy(&dihedral_paths_v);

    // std::cout << "Found dihedral paths: " << dihedral_sets.size() <<
    // std::endl;

    for (const std::vector<igraph_int_t>& dihedral_path : dihedral_sets) {
      RUNTIME_EXP_IFN(dihedral_path.size() == 4,
                      "Expected 4 neighbors, got " +
                        std::to_string(dihedral_path.size()) +
                        " when detecting dihedrals.");
      long int vertexIdxFrom = dihedral_path[0];
      long int vertexIdxVia1 = dihedral_path[1];
      long int vertexIdxVia2 = dihedral_path[2];
      long int vertexIdxTo = dihedral_path[3];
      RUNTIME_EXP_IFN(
        vertexIdxFrom == vertexIdx || vertexIdxTo == vertexIdx,
        "Expected the original vertex to be found in the neighbourhood.");
      if (vertexIdxFrom < vertexIdxTo) {
        // we list every dihedral twice otherwise
        continue;
        // std::swap(vertexIdxFrom, vertexIdxTo);
        // std::swap(vertexIdxVia1, vertexIdxVia2);
      }

      int atomTypeFrom = this->getPropertyValue<int>("type", vertexIdxFrom);
      int atomTypeVia1 = this->getPropertyValue<int>("type", vertexIdxVia1);
      int atomTypeVia2 = this->getPropertyValue<int>("type", vertexIdxVia2);
      int atomTypeTo = this->getPropertyValue<int>("type", vertexIdxTo);

      angleFromFound.push_back(this->getAtomIdByIdx(vertexIdxFrom));
      angleVia1Found.push_back(this->getAtomIdByIdx(vertexIdxVia1));
      angleVia2Found.push_back(this->getAtomIdByIdx(vertexIdxVia2));
      angleToFound.push_back(this->getAtomIdByIdx(vertexIdxTo));
      angleTypeFound.push_back(this->hashDihedralAngleType(
        atomTypeFrom, atomTypeVia1, atomTypeVia2, atomTypeTo));
    }
    IGRAPH_VIT_NEXT(vit);
  }
  igraph_vit_destroy(&vit);

  std::map<std::string, std::vector<long int>> results;
  results.insert_or_assign("dihedral_angle_from", angleFromFound);
  results.insert_or_assign("dihedral_angle_to", angleToFound);
  results.insert_or_assign("dihedral_angle_via1", angleVia1Found);
  results.insert_or_assign("dihedral_angle_via2", angleVia2Found);
  results.insert_or_assign("dihedral_angle_type", angleTypeFound);

  return results;
}

/**
 * @brief Reduce the network to crosslinkers only.
 * Includes self-loops (from primary ones).
 * You can remove them using #simplify
 *
 * @param crossLinkerType the atom type of the crosslinker beads
 * @return Universe
 */
Universe
Universe::getNetworkOfCrosslinker(const int crossLinkerType) const
{
  // TODO: prevent duplicate of self-loops
  // How this works:
  // 1. find all crossLinkers
  // 2. from each crossLinker, walk in all directions
  // 3. if the walk reaches another crossLinker, we found a
  //    crossLinker-crossLinker connection.
  //    To reduce duplicates, we only take the ones where we started from a
  //    crossLinker with a smaller (or equal, for self-/primary-loops)
  //    vertex index
  Universe newUniverse = Universe(this->box);
  std::vector<long int> bondFrom;
  std::vector<long int> bondTo;
  std::vector<igraph_integer_t> crossLinkers =
    this->getIndicesWithAttribute("type", crossLinkerType);
  for (long int crossLinker : crossLinkers) {
    std::vector<igraph_integer_t> connections =
      this->getVertexIdxsConnectedTo(crossLinker);
    for (long int connection : connections) {
      long int currentCenter = connection;
      long int lastCenter = crossLinker;
      std::vector<igraph_integer_t> subConnections =
        this->getVertexIdxsConnectedTo(currentCenter);
      while (subConnections.size() > 0) {
        if (this->getPropertyValue<int>("type", currentCenter) ==
            crossLinkerType) {
          // found crosslinker
          if (currentCenter >= crossLinker) {
            bondFrom.push_back(
              this->getPropertyValue<int>("id", currentCenter));
            bondTo.push_back(this->getPropertyValue<int>("id", crossLinker));
          }
          break;
        }

        if (subConnections.size() == 1) {
          break;
        }
        // we assume a functionality of 2 for ordinary strands
        assert(subConnections.size() == 2);
        const size_t subConnectionDirection =
          (subConnections[0] == lastCenter) ? 1 : 0;
        lastCenter = currentCenter;
        currentCenter = subConnections[subConnectionDirection];
        subConnections = this->getVertexIdxsConnectedTo(currentCenter);
      }
    }
  }

  assert(bondTo.size() == bondFrom.size());
  // with the algorithm above, self-loops are counted twice.
  // let's just remove the second (and/or fourth) one where needed
  // NOTE: some assumptions are made here that could be problematic;
  // for example, that there are not more than 1 self-loops per crosslink
  // in the beginning
  std::vector<size_t> indicesToRemove;
  std::map<long int, int> nrOfSelfLoops;
  for (size_t i = 0; i < bondTo.size(); ++i) {
    if (bondTo[i] == bondFrom[i]) {
      if (!pylimer_tools::utils::map_has_key(nrOfSelfLoops, bondTo[i])) {
        nrOfSelfLoops.emplace(bondTo[i], 0);
      }
      nrOfSelfLoops[bondTo[i]] += 1;
      if (nrOfSelfLoops.at(bondTo[i]) % 2 == 0) {
        indicesToRemove.push_back(i);
      }
    }
  }
  // actually remove them. Reverse in order to not mess with the indices
  if (indicesToRemove.size() > 0) {
    // CAUTION: do not use size_t here!
    for (long int i = static_cast<long int>(indicesToRemove.size()) - 1; i >= 0;
         --i) {
      const std::vector<long int>::difference_type removeOffset =
        static_cast<std::vector<long int>::difference_type>(
          indicesToRemove[static_cast<size_t>(i)]);
      bondTo.erase(bondTo.begin() + removeOffset);
      bondFrom.erase(bondFrom.begin() + removeOffset);
    }
  }

  std::vector<int> zeros =
    pylimer_tools::utils::initializeWithValue(crossLinkers.size(), 0);

  newUniverse.addAtoms(this->getPropertyValues<long int>("id", crossLinkers),
                       this->getPropertyValues<int>("type", crossLinkers),
                       this->getPropertyValues<double>("x", crossLinkers),
                       this->getPropertyValues<double>("y", crossLinkers),
                       this->getPropertyValues<double>("z", crossLinkers),
                       zeros,
                       zeros,
                       zeros);
  newUniverse.addBonds(
    bondFrom.size(),
    bondFrom,
    bondTo,
    pylimer_tools::utils::initializeWithValue(bondFrom.size(), 0),
    false,
    false);

  return newUniverse;
};

/**
 * @brief Combine vertices along a bond, for a certain bond type.
 *
 * This function replaces two vertices that are connected by an edge of the type
 * `bondType` with a single vertex.
 *
 * @param bondType
 * @return Universe
 */
Universe
Universe::contractVerticesAlongBondType(const int bondType) const
{
  Universe result = Universe(*this);

  bool lastRoundDidRemove = true;

  std::vector<std::string> edgeProperties =
    this->getVertexAndEdgePropertyNames().second;

  igraph_vector_int_t edgesToCopy;
  igraph_vector_int_init(&edgesToCopy, 0);
  while (lastRoundDidRemove) {
    lastRoundDidRemove = false;

    // Collect all operations to batch them
    std::vector<igraph_integer_t> edgesToAdd;
    std::vector<std::pair<igraph_integer_t, igraph_integer_t>>
      edgePropertyCopyPairs; // (old_edge, new_edge_offset)
    std::vector<igraph_integer_t> edgesToDelete;
    std::vector<igraph_integer_t> verticesToDelete;
    std::vector<bool> vertexAffectedThisIteration =
      pylimer_tools::utils::initializeWithValue<bool>(
        static_cast<size_t>(igraph_vcount(&result.getGraph())), false);

    for (igraph_integer_t edgeIdx = 0;
         edgeIdx < igraph_ecount(&result.getGraph());
         ++edgeIdx) {
      if (result.getEdgePropertyValue<int>("type", edgeIdx) == bondType) {
        lastRoundDidRemove = true;

        igraph_integer_t vertex1OfEdge;
        igraph_integer_t vertex2OfEdge;
        REQUIRE_IGRAPH_SUCCESS(igraph_edge(
          &result.getGraph(), edgeIdx, &vertex1OfEdge, &vertex2OfEdge));

        if (vertexAffectedThisIteration[static_cast<size_t>(vertex1OfEdge)] ||
            vertexAffectedThisIteration[static_cast<size_t>(vertex2OfEdge)]) {
          // This vertex was already processed in this round, skip it
          continue;
        }

        vertexAffectedThisIteration[static_cast<size_t>(vertex1OfEdge)] = true;
        vertexAffectedThisIteration[static_cast<size_t>(vertex2OfEdge)] = true;

        if (vertex1OfEdge == vertex2OfEdge) {
          // Self-loop case
          edgesToDelete.push_back(edgeIdx);
        } else {
          // Get incident edges of vertex1 to redirect to vertex2
          REQUIRE_IGRAPH_SUCCESS(igraph_incident(&result.getGraph(),
                                                 &edgesToCopy,
                                                 vertex1OfEdge,
                                                 IGRAPH_ALL,
                                                 IGRAPH_LOOPS_TWICE));

          for (igraph_int_t i = 0; i < igraph_vector_int_size(&edgesToCopy);
               ++i) {
            igraph_integer_t edgeToCopy = VECTOR(edgesToCopy)[i];
            if (edgeToCopy != edgeIdx) {
              // Add new edge from vertex2 to the other end
              igraph_integer_t otherVertex =
                IGRAPH_OTHER(&result.getGraph(), edgeToCopy, vertex1OfEdge);
              edgesToAdd.push_back(vertex2OfEdge);
              edgesToAdd.push_back(otherVertex);

              vertexAffectedThisIteration[static_cast<size_t>(otherVertex)] =
                true;

              // Record which edge properties to copy later
              edgePropertyCopyPairs.emplace_back(
                edgeToCopy,
                static_cast<igraph_integer_t>((edgesToAdd.size() / 2) - 1));
            }
          }

          edgesToDelete.push_back(edgeIdx);
          verticesToDelete.push_back(vertex1OfEdge);
        }
      }
    }

    if (!lastRoundDidRemove) {
      break;
    }

    GraphMutator mutator = result.getMutableGraph();

    // Batch add all new edges at once
    if (!edgesToAdd.empty()) {
      const igraph_vector_int_t newEdgesVec = igraph_vector_int_view(
        edgesToAdd.data(), static_cast<igraph_int_t>(edgesToAdd.size()));

      igraph_integer_t edgeCountBefore = igraph_ecount(mutator);
      REQUIRE_IGRAPH_SUCCESS(igraph_add_edges(mutator, &newEdgesVec, nullptr));

      // Copy edge properties for all new edges
      for (const std::pair<igraph_integer_t, igraph_integer_t>& copyPair :
           edgePropertyCopyPairs) {
        igraph_integer_t newEdgeIdx = edgeCountBefore + copyPair.second;
        pylimer_tools::utils::copyEdgeProperties(
          mutator, copyPair.first, mutator, newEdgeIdx, edgeProperties);
      }
    }

    // Batch delete vertices (this also removes incident edges)
    if (!verticesToDelete.empty()) {
      // Sort and remove duplicates
      std::sort(verticesToDelete.begin(), verticesToDelete.end());
      verticesToDelete.erase(
        std::unique(verticesToDelete.begin(), verticesToDelete.end()),
        verticesToDelete.end());

      const igraph_vector_int_t verticesToDeleteVec = igraph_vector_int_view(
        verticesToDelete.data(),
        static_cast<igraph_int_t>(verticesToDelete.size()));

      REQUIRE_IGRAPH_SUCCESS(igraph_delete_vertices(
        mutator, igraph_vss_vector(&verticesToDeleteVec)));
    }
  }

  igraph_vector_int_destroy(&edgesToCopy);
  result.NAtoms = static_cast<size_t>(igraph_vcount(&result.getGraph()));
  result.NBonds = static_cast<size_t>(igraph_ecount(&result.getGraph()));
  result.resetAtomIdMapping();
  result.removeAllAngles();
  result.removeAllDihedralAngles();

  return result;
}

/**
 * @brief Get the number of angles stored in this universe.
 *
 * @return const int
 */
size_t
Universe::getNrOfAngles() const
{
  RUNTIME_EXP_IFN(all_equal<size_t>(4,
                                    this->angleFrom.size(),
                                    this->angleTo.size(),
                                    this->angleVia.size(),
                                    this->angleType.size()),
                  "Invalid internal state: The angle info is not consistent");
  return this->angleFrom.size();
}

/**
 * @brief Get the number of angles stored in this universe.
 *
 * @return const int
 */
size_t
Universe::getNrOfDihedralAngles() const
{
  RUNTIME_EXP_IFN(
    all_equal<size_t>(5,
                      this->dihedralAngleFrom.size(),
                      this->dihedralAngleTo.size(),
                      this->dihedralAngleVia1.size(),
                      this->dihedralAngleVia2.size(),
                      this->dihedralAngleType.size()),
    "Invalid internal state: The dihedral info is not consistent");
  return this->dihedralAngleFrom.size();
}

/**
 * @brief Find the vertex id where the vertex has a certain property
 *
 * @tparam IN the type of the property you want the vertex to have
 * @param propertyName the name of the property
 * @param propertyValue the objective value
 * @return long int the vertex index, -1 if not found.
 */
template<typename IN>
long int
Universe::findVertexIdForProperty(const char* propertyName,
                                  IN propertyValue) const
{
  igraph_vector_t allValues;
  REQUIRE_IGRAPH_SUCCESS(igraph_vector_init(
    &allValues, static_cast<igraph_int_t>(this->getNrOfAtoms())));
  VANV(&this->getGraph(), propertyName, &allValues);
  for (igraph_int_t i = 0; i < static_cast<igraph_int_t>(this->NAtoms); ++i) {
    if (VECTOR(allValues)[i] == propertyValue) {
      igraph_vector_destroy(&allValues);
      return i;
    }
  }
  igraph_vector_destroy(&allValues);
  return -1;
}

/**
 * @brief An algorithm to determine whether two loops are entangled
 *
 * @param vertexIndicesLoop1
 * @param vertexIndicesLoop2
 * @return true
 * @return false
 */
std::vector<LoopIntersectionInfo>
Universe::findLoopEntanglements(
  const std::vector<igraph_integer_t>& vertexIndicesLoop1,
  const std::vector<igraph_integer_t>& vertexIndicesLoop2,
  const std::vector<igraph_integer_t>& edgeIndicesLoop1,
  const std::vector<igraph_integer_t>& edgeIndicesLoop2) const
{
  INVALIDARG_EXP_IFN(
    (edgeIndicesLoop1.size() == vertexIndicesLoop1.size()) ||
      edgeIndicesLoop1.empty(),
    "Every loop must consist of equal number of edges and vertices");
  INVALIDARG_EXP_IFN(
    (edgeIndicesLoop2.size() == vertexIndicesLoop2.size()) ||
      edgeIndicesLoop2.empty(),
    "Every loop must consist of equal number of edges and vertices");

  std::vector<LoopIntersectionInfo> results;
  if (vertexIndicesLoop1.size() < 3 || vertexIndicesLoop2.size() < 3) {
    return results;
  }

  const auto unwrapLoop = [this](const std::vector<igraph_integer_t>& vIdxs,
                                 std::vector<Eigen::Vector3d>& outPts,
                                 std::vector<Eigen::Vector3d>& outSegs,
                                 Eigen::Vector3d& outNetClosure) {
    const size_t n = vIdxs.size();
    outPts.resize(n);
    outSegs.resize(n);
    outPts[0] = this->getPositionVectorForVertex(static_cast<int>(vIdxs[0]));
    for (size_t i = 1; i < n; ++i) {
      Eigen::Vector3d step =
        this->getPositionVectorForVertex(static_cast<int>(vIdxs[i])) -
        this->getPositionVectorForVertex(static_cast<int>(vIdxs[i - 1]));
      this->box.handlePBC(step);
      outSegs[i - 1] = step;
      outPts[i] = outPts[i - 1] + step;
    }
    Eigen::Vector3d closingStep =
      this->getPositionVectorForVertex(static_cast<int>(vIdxs[0])) -
      this->getPositionVectorForVertex(static_cast<int>(vIdxs[n - 1]));
    this->box.handlePBC(closingStep);
    outSegs[n - 1] = closingStep;
    outNetClosure = (outPts[n - 1] + closingStep) - outPts[0];
  };

  std::vector<Eigen::Vector3d> pts1;
  std::vector<Eigen::Vector3d> segs1;
  Eigen::Vector3d net1 = Eigen::Vector3d::Zero();
  unwrapLoop(vertexIndicesLoop1, pts1, segs1, net1);

  std::vector<Eigen::Vector3d> pts2;
  std::vector<Eigen::Vector3d> segs2;
  Eigen::Vector3d net2 = Eigen::Vector3d::Zero();
  unwrapLoop(vertexIndicesLoop2, pts2, segs2, net2);

  const bool closed1 = net1.squaredNorm() <= 1e-6;
  const bool closed2 = net2.squaredNorm() <= 1e-6;
  if (!closed1 && !closed2) {
    return results;
  }

  // Triangulate a contractible loop; swap roles internally if only loop2 closes
  const bool swapped = (!closed1 && closed2);
  const std::vector<igraph_integer_t>& diskVerts =
    swapped ? vertexIndicesLoop2 : vertexIndicesLoop1;
  const std::vector<igraph_integer_t>& rayVerts =
    swapped ? vertexIndicesLoop1 : vertexIndicesLoop2;
  const std::vector<igraph_integer_t>& diskEdges =
    swapped ? edgeIndicesLoop2 : edgeIndicesLoop1;
  const std::vector<igraph_integer_t>& rayEdges =
    swapped ? edgeIndicesLoop1 : edgeIndicesLoop2;
  const std::vector<Eigen::Vector3d>& diskPts = swapped ? pts2 : pts1;
  const std::vector<Eigen::Vector3d>& rayPts = swapped ? pts1 : pts2;
  const std::vector<Eigen::Vector3d>& raySegs = swapped ? segs1 : segs2;

  const size_t nDisk = diskPts.size();
  const size_t nRay = rayPts.size();

  Eigen::Vector3d diskMin = diskPts[0];
  Eigen::Vector3d diskMax = diskPts[0];
  Eigen::Vector3d diskCentroid = Eigen::Vector3d::Zero();
  for (size_t i = 0; i < nDisk; ++i) {
    diskMin = diskMin.cwiseMin(diskPts[i]);
    diskMax = diskMax.cwiseMax(diskPts[i]);
    diskCentroid += diskPts[i];
  }
  diskCentroid /= static_cast<double>(nDisk);

  Eigen::Vector3d rayMin = rayPts[0];
  Eigen::Vector3d rayMax = rayPts[0];
  for (size_t j = 0; j < nRay; ++j) {
    rayMin = rayMin.cwiseMin(rayPts[j]);
    rayMax = rayMax.cwiseMax(rayPts[j]);
    rayMin = rayMin.cwiseMin(rayPts[j] + raySegs[j]);
    rayMax = rayMax.cwiseMax(rayPts[j] + raySegs[j]);
  }

  const double shiftMag =
    std::max(1e-5 * 0.5 * (diskMax - diskMin).norm(), 1e-5);
  const double pad = 2.0 * shiftMag + 1e-6;
  const Eigen::Vector3d diffMin = (diskMin - rayMax).array() - pad;
  const Eigen::Vector3d diffMax = (diskMax - rayMin).array() + pad;
  const Eigen::Vector3d diffCenter = 0.5 * (diffMin + diffMax);
  const Eigen::Vector3d diffHalf = 0.5 * (diffMax - diffMin);

  const Eigen::Matrix3d& H = this->box.getCellMatrix();
  const Eigen::Matrix3d& HInv = this->box.getInverseCellMatrix();
  const Eigen::Vector3d fracCenter = HInv * diffCenter;
  const Eigen::Vector3d fracHalf = HInv.cwiseAbs() * diffHalf;

  const long int nxMin =
    static_cast<long int>(std::floor(fracCenter[0] - fracHalf[0] - 1e-6));
  const long int nxMax =
    static_cast<long int>(std::ceil(fracCenter[0] + fracHalf[0] + 1e-6));
  const long int nyMin =
    static_cast<long int>(std::floor(fracCenter[1] - fracHalf[1] - 1e-6));
  const long int nyMax =
    static_cast<long int>(std::ceil(fracCenter[1] + fracHalf[1] + 1e-6));
  const long int nzMin =
    static_cast<long int>(std::floor(fracCenter[2] - fracHalf[2] - 1e-6));
  const long int nzMax =
    static_cast<long int>(std::ceil(fracCenter[2] + fracHalf[2] + 1e-6));

  struct RawHit
  {
    size_t diskIdx = 0;
    size_t diskPrevIdx = 0;
    size_t rayIdx = 0;
    size_t rayPrevIdx = 0;
    Eigen::Vector3d intersectionPoint = Eigen::Vector3d::Zero();
    int sign = 0;
    double signedDot = 0.0;
  };

  const std::array<Eigen::Vector3d, 5>& apexDirs =
    pylimer_tools::topo::getFanApexPerturbationDirs();

  for (long int nx = nxMin; nx <= nxMax; ++nx) {
    for (long int ny = nyMin; ny <= nyMax; ++ny) {
      for (long int nz = nzMin; nz <= nzMax; ++nz) {
        const Eigen::Vector3d shiftVec =
          H * Eigen::Vector3d(static_cast<double>(nx),
                              static_cast<double>(ny),
                              static_cast<double>(nz));
        if ((diskMax.array() + pad < (rayMin + shiftVec).array()).any() ||
            ((rayMax + shiftVec).array() + pad < diskMin.array()).any()) {
          continue;
        }

        std::vector<RawHit> bestHits;
        int bestNetLk = 0;
        size_t bestGrazeCount = std::numeric_limits<size_t>::max();

        for (size_t attempt = 0; attempt < apexDirs.size(); ++attempt) {
          const Eigen::Vector3d apex =
            diskCentroid + shiftMag * apexDirs[attempt];
          std::vector<RawHit> hits;
          int netLk = 0;
          size_t grazeCount = 0;

          for (size_t i = 0; i < nDisk; ++i) {
            const size_t iPrev = (i == 0) ? (nDisk - 1) : (i - 1);
            const Eigen::Vector3d& v0 = diskPts[iPrev];
            const Eigen::Vector3d& v1 = diskPts[i];
            const Eigen::Vector3d triMin = apex.cwiseMin(v0).cwiseMin(v1);
            const Eigen::Vector3d triMax = apex.cwiseMax(v0).cwiseMax(v1);

            for (size_t j = 0; j < nRay; ++j) {
              const size_t jPrev = (j == 0) ? (nRay - 1) : (j - 1);
              if (nx == 0 && ny == 0 && nz == 0 &&
                  (diskVerts[iPrev] == rayVerts[jPrev] ||
                   diskVerts[iPrev] == rayVerts[j] ||
                   diskVerts[i] == rayVerts[jPrev] ||
                   diskVerts[i] == rayVerts[j])) {
                continue;
              }
              const Eigen::Vector3d segStart = rayPts[jPrev] + shiftVec;
              const Eigen::Vector3d segEnd = segStart + raySegs[jPrev];
              const Eigen::Vector3d segMin = segStart.cwiseMin(segEnd);
              const Eigen::Vector3d segMax = segStart.cwiseMax(segEnd);
              if ((triMax.array() + 1e-6 < segMin.array()).any() ||
                  (segMax.array() + 1e-6 < triMin.array()).any()) {
                continue;
              }

              Eigen::Vector3d intersectionPt;
              int sign = 0;
              bool grazed = false;
              if (pylimer_tools::topo::segmentIntersectsTriangleSigned(
                    segStart,
                    segEnd,
                    apex,
                    v0,
                    v1,
                    intersectionPt,
                    sign,
                    grazed)) {
                const Eigen::Vector3d triNormal = (v0 - apex).cross(v1 - apex);
                const double signedDot = triNormal.dot(segEnd - segStart);
                hits.push_back(RawHit{
                  i, iPrev, j, jPrev, intersectionPt, sign, signedDot });
                netLk += sign;
              }
              if (grazed) {
                grazeCount += 1;
              }
            }
          }

          if (grazeCount == 0) {
            bestHits = std::move(hits);
            bestNetLk = netLk;
            break;
          }
          if (grazeCount < bestGrazeCount) {
            bestGrazeCount = grazeCount;
            bestHits = std::move(hits);
            bestNetLk = netLk;
          }
        }

        if (bestNetLk == 0) {
          continue;
        }

        const int targetSign = (bestNetLk > 0) ? 1 : -1;
        std::vector<RawHit> majorityHits;
        std::vector<RawHit> minorityHits;
        for (const RawHit& hit : bestHits) {
          if (hit.sign == targetSign) {
            majorityHits.push_back(hit);
          } else {
            minorityHits.push_back(hit);
          }
        }

        for (const RawHit& minHit : minorityHits) {
          if (majorityHits.empty()) {
            break;
          }
          size_t closestIdx = 0;
          double closestDistSq = std::numeric_limits<double>::infinity();
          for (size_t k = 0; k < majorityHits.size(); ++k) {
            const double dSq =
              (majorityHits[k].intersectionPoint - minHit.intersectionPoint)
                .squaredNorm();
            if (dSq < closestDistSq) {
              closestDistSq = dSq;
              closestIdx = k;
            }
          }
          majorityHits.erase(majorityHits.begin() +
                             static_cast<std::ptrdiff_t>(closestIdx));
        }

        for (const RawHit& hit : majorityHits) {
          LoopIntersectionInfo info;
          info.involvedAtoms.reserve(4);
          if (!swapped) {
            info.involvedAtoms.push_back(
              this->getAtomByVertexIdx(diskVerts[hit.diskIdx]));
            info.involvedAtoms.push_back(
              this->getAtomByVertexIdx(diskVerts[hit.diskPrevIdx]));
            info.involvedAtoms.push_back(
              this->getAtomByVertexIdx(rayVerts[hit.rayIdx]));
            info.involvedAtoms.push_back(
              this->getAtomByVertexIdx(rayVerts[hit.rayPrevIdx]));
            info.edge1 = diskEdges.empty() ? -1 : diskEdges[hit.diskPrevIdx];
            info.edge2 = rayEdges.empty() ? -1 : rayEdges[hit.rayPrevIdx];
          } else {
            info.involvedAtoms.push_back(
              this->getAtomByVertexIdx(rayVerts[hit.rayIdx]));
            info.involvedAtoms.push_back(
              this->getAtomByVertexIdx(rayVerts[hit.rayPrevIdx]));
            info.involvedAtoms.push_back(
              this->getAtomByVertexIdx(diskVerts[hit.diskIdx]));
            info.involvedAtoms.push_back(
              this->getAtomByVertexIdx(diskVerts[hit.diskPrevIdx]));
            info.edge1 = rayEdges.empty() ? -1 : rayEdges[hit.rayPrevIdx];
            info.edge2 = diskEdges.empty() ? -1 : diskEdges[hit.diskPrevIdx];
          }
          Eigen::Vector3d wrappedPt = hit.intersectionPoint;
          this->box.handlePBC(wrappedPt);
          info.intersectionPoint = wrappedPt;
          info.direction = hit.signedDot;
          results.push_back(std::move(info));
        }
      }
    }
  }

  return results;
}

std::vector<std::pair<size_t, size_t>>
Universe::interpolateEdges(const int crossLinkerType,
                           const double interpolationFactor) const
{
  INVALIDARG_EXP_IFN(interpolationFactor >= 0.0,
                     "Negative interpolation factor does not make sense");
  std::vector<long int> vertexIdToNewIdx =
    pylimer_tools::utils::initializeWithValue<long int>(this->getNrOfAtoms(),
                                                        -1);
  size_t currentMaxIdx = 0;
  std::vector<std::pair<size_t, size_t>> results;
  const std::vector<Molecule>& chainsToInterpolate =
    this->getChainsWithCrosslinker(crossLinkerType);
  for (const Molecule& chain : chainsToInterpolate) {
    std::vector<Atom> ends = chain.getChainEnds(crossLinkerType, true);
    RUNTIME_EXP_IFN(ends.size() == 2, "Chain must have exactly two ends");
    const size_t end0 =
      static_cast<size_t>(this->getIdxByAtomId(ends[0].getId()));
    const size_t end1 =
      static_cast<size_t>(this->getIdxByAtomId(ends[1].getId()));
    if (vertexIdToNewIdx[end0] == -1) {
      vertexIdToNewIdx[end0] = static_cast<long int>(currentMaxIdx);
      currentMaxIdx += 1;
    }
    size_t previousId = static_cast<size_t>(vertexIdToNewIdx[end0]);
    size_t numExtraBonds = static_cast<size_t>(std::round(
      static_cast<double>(chain.getNrOfBonds()) * interpolationFactor));
    for (size_t i = 1; i < numExtraBonds; ++i) {
      results.emplace_back(previousId, currentMaxIdx);
      previousId = currentMaxIdx;
      currentMaxIdx += 1;
    }
    if (vertexIdToNewIdx[end1] == -1) {
      vertexIdToNewIdx[end1] = static_cast<long int>(currentMaxIdx);
      currentMaxIdx += 1;
    }
    results.emplace_back(vertexIdToNewIdx[end1], previousId);
  }

  return results;
}

/**
 * @brief Compute the x distance for all bonds passed in
 *
 * @param bondFrom
 * @param bondTo
 * @return std::vector<double>
 */
std::vector<double>
Universe::computeDxs(const std::vector<long int>& bondFrom,
                     const std::vector<long int>& bondTo) const
{
  return this->computeDs(bondFrom, bondTo, "x", this->box.getLx());
};

/**
 * @brief Compute the y distance for all bonds passed in
 *
 * @param bondFrom
 * @param bondTo
 * @return std::vector<double>
 */
std::vector<double>
Universe::computeDys(const std::vector<long int>& bondFrom,
                     const std::vector<long int>& bondTo) const
{
  return this->computeDs(bondFrom, bondTo, "y", this->box.getLy());
};

/**
 * @brief Compute the z distance for all bonds passed in
 *
 * @param bondFrom
 * @param bondTo
 * @return std::vector<double>
 */
std::vector<double>
Universe::computeDzs(const std::vector<long int>& bondFrom,
                     const std::vector<long int>& bondTo) const
{
  return this->computeDs(bondFrom, bondTo, "z", this->box.getLz());
};

/**
 * @brief Compute the distance for all bonds passed in in a certain
 * direction
 *
 * @param bondFrom
 * @param bondTo
 * @param direction
 * @param boxLimit
 * @return std::vector<double>
 */
std::vector<double>
Universe::computeDs(const std::vector<long int>& bondFrom,
                    const std::vector<long int>& bondTo,
                    const std::string& direction,
                    const double boxLimit) const
{
  INVALIDARG_EXP_IFN(bondFrom.size() == bondTo.size(),
                     "bond from and bond to must have the same size");
  INVALIDARG_EXP_IFN(direction == "x" || direction == "y" || direction == "z",
                     "direction must be 'x', 'y', or 'z'");

  const size_t nBonds = bondFrom.size();
  if (nBonds == 0) {
    return {};
  }

  std::vector<igraph_integer_t> fromIdxs(nBonds);
  std::vector<igraph_integer_t> toIdxs(nBonds);
  for (size_t i = 0; i < nBonds; ++i) {
    fromIdxs[i] = this->atomIdToVertexIdx.at(bondFrom[i]);
    toIdxs[i] = this->atomIdToVertexIdx.at(bondTo[i]);
  }

  const igraph_int_t nBondsIgraph = static_cast<igraph_int_t>(nBonds);
  const igraph_vector_int_t vertexIdFrom =
    igraph_vector_int_view(fromIdxs.data(), nBondsIgraph);
  const igraph_vector_int_t vertexIdTo =
    igraph_vector_int_view(toIdxs.data(), nBondsIgraph);

  if (this->box.isOrthogonal()) {
    igraph_vector_t dValuesFrom;
    REQUIRE_IGRAPH_SUCCESS(igraph_vector_init(&dValuesFrom, nBondsIgraph));
    igraph_vector_t dValuesTo;
    REQUIRE_IGRAPH_SUCCESS(igraph_vector_init(&dValuesTo, nBondsIgraph));

    REQUIRE_IGRAPH_SUCCESS(
      igraph_cattribute_VANV(&this->getGraph(),
                             direction.c_str(),
                             igraph_vss_vector(&vertexIdFrom),
                             &dValuesFrom));
    REQUIRE_IGRAPH_SUCCESS(
      igraph_cattribute_VANV(&this->getGraph(),
                             direction.c_str(),
                             igraph_vss_vector(&vertexIdTo),
                             &dValuesTo));

    std::vector<double> results;
    results.reserve(nBonds);
    const double invLimit = 1.0 / boxLimit;

    for (igraph_int_t i = 0; i < nBondsIgraph; ++i) {
      const double currentD =
        static_cast<double>(igraph_vector_get(&dValuesTo, i)) -
        static_cast<double>(igraph_vector_get(&dValuesFrom, i));
      results.push_back(currentD -
                        (boxLimit * std::nearbyint(currentD * invLimit)));
    }

    igraph_vector_destroy(&dValuesFrom);
    igraph_vector_destroy(&dValuesTo);

    return results;
  }

  Eigen::Index axis = 0;
  if (direction == "y") {
    axis = 1;
  } else if (direction == "z") {
    axis = 2;
  }

  igraph_vector_t xFrom, yFrom, zFrom, xTo, yTo, zTo;
  REQUIRE_IGRAPH_SUCCESS(igraph_vector_init(&xFrom, nBondsIgraph));
  REQUIRE_IGRAPH_SUCCESS(igraph_vector_init(&yFrom, nBondsIgraph));
  REQUIRE_IGRAPH_SUCCESS(igraph_vector_init(&zFrom, nBondsIgraph));
  REQUIRE_IGRAPH_SUCCESS(igraph_vector_init(&xTo, nBondsIgraph));
  REQUIRE_IGRAPH_SUCCESS(igraph_vector_init(&yTo, nBondsIgraph));
  REQUIRE_IGRAPH_SUCCESS(igraph_vector_init(&zTo, nBondsIgraph));

  REQUIRE_IGRAPH_SUCCESS(igraph_cattribute_VANV(
    &this->getGraph(), "x", igraph_vss_vector(&vertexIdFrom), &xFrom));
  REQUIRE_IGRAPH_SUCCESS(igraph_cattribute_VANV(
    &this->getGraph(), "y", igraph_vss_vector(&vertexIdFrom), &yFrom));
  REQUIRE_IGRAPH_SUCCESS(igraph_cattribute_VANV(
    &this->getGraph(), "z", igraph_vss_vector(&vertexIdFrom), &zFrom));
  REQUIRE_IGRAPH_SUCCESS(igraph_cattribute_VANV(
    &this->getGraph(), "x", igraph_vss_vector(&vertexIdTo), &xTo));
  REQUIRE_IGRAPH_SUCCESS(igraph_cattribute_VANV(
    &this->getGraph(), "y", igraph_vss_vector(&vertexIdTo), &yTo));
  REQUIRE_IGRAPH_SUCCESS(igraph_cattribute_VANV(
    &this->getGraph(), "z", igraph_vss_vector(&vertexIdTo), &zTo));

  std::vector<double> results;
  results.reserve(nBonds);
  for (igraph_int_t i = 0; i < nBondsIgraph; ++i) {
    Eigen::Vector3d d(igraph_vector_get(&xTo, i) - igraph_vector_get(&xFrom, i),
                      igraph_vector_get(&yTo, i) - igraph_vector_get(&yFrom, i),
                      igraph_vector_get(&zTo, i) -
                        igraph_vector_get(&zFrom, i));
    this->box.handlePBC(d);
    results.push_back(d[axis]);
  }

  igraph_vector_destroy(&xFrom);
  igraph_vector_destroy(&yFrom);
  igraph_vector_destroy(&zFrom);
  igraph_vector_destroy(&xTo);
  igraph_vector_destroy(&yTo);
  igraph_vector_destroy(&zTo);

  return results;
};

double
Universe::computeTemperature(const int dimensions, const double kb) const
{
  INVALIDARG_EXP_IFN(this->vertexPropertyExists("vx") &&
                       this->vertexPropertyExists("vy") &&
                       this->vertexPropertyExists("vz"),
                     "Velocities are not present in this universe. Cannot "
                     "compute temperature.");
  std::vector<Atom> atoms = this->getAtoms();
  double kineticEnergy = 0.;
  for (const Atom& atom : atoms) {
    Eigen::Vector3d velocity;
    velocity << atom.getProperty("vx"), atom.getProperty("vy"),
      atom.getProperty("vz");
    kineticEnergy +=
      0.5 * this->massPerType.at(atom.getType()) * velocity.squaredNorm();
  }

  return kineticEnergy / ((static_cast<double>(dimensions) / 2.) *
                          static_cast<double>(atoms.size()) * kb);
}

/**
 * @brief Get the mean number of beads between beads with the passed type
 *
 * @param crossLinkerType
 * @return double
 */
double
Universe::getMeanStrandLength(const int crossLinkerType) const
{
  const std::vector<Molecule>& molecules = this->getMolecules(crossLinkerType);
  if (molecules.empty()) {
    return 0.0;
  }

  double sumStrandLength = 0.0;
  for (const Molecule& molecule : molecules) {
    sumStrandLength += static_cast<double>(molecule.getLength());
  }

  return sumStrandLength / static_cast<double>(molecules.size());
}

/**
 * @brief Get the mean end to end distance
 *
 * Does not take loops into account as a contributor to the mean.
 * Returns 0 for systems without any qualifying strands.
 *
 * @param crossLinkerType
 * @return double
 */
std::vector<double>
Universe::computeEndToEndDistances(const int crossLinkerType,
                                   bool implyImageFlags) const
{
  const std::vector<Molecule>& molecules =
    this->getChainsWithCrosslinker(crossLinkerType);

  std::vector<double> distances;
  distances.reserve(molecules.size());
  std::transform(
    molecules.begin(),
    molecules.end(),
    std::back_inserter(distances),
    [crossLinkerType, implyImageFlags](const Molecule& molecule) {
      return implyImageFlags
               ? molecule.computeEndToEndDistanceWithDerivedImageFlags(
                   crossLinkerType)
               : molecule.computeEndToEndDistance();
    });

  return distances;
}

/**
 * @brief Get the mean end to end distance
 *
 * Does not take loops into account as a contributor to the mean.
 * Returns 0 for systems without any qualifying strands.
 *
 * @param crossLinkerType
 * @return double
 */
double
Universe::computeMeanEndToEndDistance(const int crossLinkerType,
                                      const bool implyImageFlags) const
{
  const pylimer_tools::utils::EndToEndStats stats =
    this->computeEndToEndStats(crossLinkerType,
                               pylimer_tools::utils::StrandCategory::ALL,
                               implyImageFlags);
  return stats.meanEndToEndDistance;
}

/**
 * @brief Get the mean square end to end distance
 *
 * Does not take loops into account as a contributor to the mean.
 * Returns 0 for systems without any qualifying strands.
 *
 * @param crossLinkerType
 * @return double
 */
double
Universe::computeMeanSquareEndToEndDistance(
  const int crossLinkerType,
  const bool onlyThoseWithTwoCrosslinkers,
  const bool implyImageFlags) const
{
  const pylimer_tools::utils::StrandCategory category =
    onlyThoseWithTwoCrosslinkers
      ? pylimer_tools::utils::StrandCategory::NETWORK_STRAND
      : pylimer_tools::utils::StrandCategory::ALL;
  const pylimer_tools::utils::EndToEndStats stats =
    this->computeEndToEndStats(crossLinkerType, category, implyImageFlags);
  return stats.meanSquaredEndToEndDistance;
}

/**
 * @brief Compute the total mass of this universe
 *
 * @return double
 */
double
Universe::computeTotalMass() const
{
  return this->computeTotalMassWithMasses(this->massPerType);
}

double
Universe::computeTotalMassWithMasses(
  std::map<int, double> massPerTypeToUse) const
{
  std::vector<int> types = this->getAtomTypes();
  double weight = 0.0;
  for (size_t i = 0; i < types.size(); i++) {
    weight += massPerTypeToUse.at(types[i]);
  }
  return weight;
}

/**
 * @brief Compute the mean of all bond lengths
 *
 * @return double
 */
double
Universe::computeMeanBondLength() const
{
  return this->computeBondLengthStats().meanBondLength;
}

pylimer_tools::utils::BondLengthStats
Universe::computeBondLengthStats() const
{
  pylimer_tools::utils::BondLengthStats stats;
  const igraph_integer_t nBonds =
    static_cast<igraph_integer_t>(this->getNrOfBonds());
  if (nBonds == 0) {
    return stats;
  }

  const std::vector<double> xs = this->getPropertyValues<double>("x");
  const std::vector<double> ys = this->getPropertyValues<double>("y");
  const std::vector<double> zs = this->getPropertyValues<double>("z");
  const igraph_t& graphRef = this->getGraph();

  double sumB = 0.0;
  double sumB2 = 0.0;
  for (igraph_integer_t edgeId = 0; edgeId < nBonds; ++edgeId) {
    const size_t fromIdx = static_cast<size_t>(IGRAPH_FROM(&graphRef, edgeId));
    const size_t toIdx = static_cast<size_t>(IGRAPH_TO(&graphRef, edgeId));
    Eigen::Vector3d distance(xs[toIdx] - xs[fromIdx],
                             ys[toIdx] - ys[fromIdx],
                             zs[toIdx] - zs[fromIdx]);
    this->box.handlePBC(distance);
    const double len2 = distance.squaredNorm();
    const double len = std::sqrt(len2);
    if (stats.nrOfBonds == 0) {
      stats.minBondLength = len;
      stats.maxBondLength = len;
    } else {
      stats.minBondLength = std::min(stats.minBondLength, len);
      stats.maxBondLength = std::max(stats.maxBondLength, len);
    }
    stats.nrOfBonds += 1;
    sumB += len;
    sumB2 += len2;
  }

  if (stats.nrOfBonds > 0) {
    const double invN = 1.0 / static_cast<double>(stats.nrOfBonds);
    stats.meanBondLength = sumB * invN;
    stats.meanSquaredBondLength = sumB2 * invN;
  }
  return stats;
}

namespace {

  bool moleculeMatchesCategory(
    const MoleculeType molType,
    const pylimer_tools::utils::StrandCategory category)
  {
    using pylimer_tools::utils::StrandCategory;
    switch (category) {
      case StrandCategory::ALL:
        return true;
      case StrandCategory::NETWORK_STRAND:
        return molType == MoleculeType::NETWORK_STRAND;
      case StrandCategory::TWO_CROSSLINKERS_INCLUDING_LOOPS:
        return molType == MoleculeType::NETWORK_STRAND ||
               molType == MoleculeType::PRIMARY_LOOP;
      case StrandCategory::DANGLING_CHAIN:
        return molType == MoleculeType::DANGLING_CHAIN;
      case StrandCategory::FREE_CHAIN:
        return molType == MoleculeType::FREE_CHAIN;
      case StrandCategory::PRIMARY_LOOP:
        return molType == MoleculeType::PRIMARY_LOOP;
      default:
        return false;
    }
    return false;
  }

} // namespace

pylimer_tools::utils::EndToEndStats
Universe::computeEndToEndStats(
  const int crossLinkerType,
  const pylimer_tools::utils::StrandCategory category,
  const bool implyImageFlags) const
{
  const std::vector<Molecule>& molecules =
    this->getChainsWithCrosslinker(crossLinkerType);

  pylimer_tools::utils::EndToEndStats stats;
  double sumR = 0.0;
  double sumR2 = 0.0;

  for (const Molecule& molecule : molecules) {
    if (!moleculeMatchesCategory(molecule.getType(), category)) {
      continue;
    }
    const double dist =
      implyImageFlags
        ? molecule.computeEndToEndDistanceWithDerivedImageFlags(crossLinkerType)
        : molecule.computeEndToEndDistance();
    if (dist > 0.0) {
      stats.nrOfStrands += 1;
      sumR += dist;
      sumR2 += dist * dist;
    } else {
      stats.nrOfExcludedZeroLength += 1;
    }
  }

  if (stats.nrOfStrands > 0) {
    const double invN = 1.0 / static_cast<double>(stats.nrOfStrands);
    stats.meanEndToEndDistance = sumR * invN;
    stats.meanSquaredEndToEndDistance = sumR2 * invN;
  }
  return stats;
}
/**
 * @brief Compute the weight average molecular weight
 *
 * @source https://www.pslc.ws/macrog/average.htm
 *
 * @param crossLinkerType
 * @return double
 */
double
Universe::computeWeightAverageMolecularWeight(const int crossLinkerType) const
{
  double weightAverage = 0.0;

  const std::vector<Molecule>& molecules = this->getMolecules(crossLinkerType);
  std::map<int, double> massPerTypeToUse(this->massPerType);
  massPerTypeToUse[crossLinkerType] = 0.0;
  const double totalMass = this->computeTotalMassWithMasses(massPerTypeToUse);
  const double massDivisor = 1.0 / totalMass;
  for (const Molecule& molecule : molecules) {
    const double moleculeMass = molecule.computeTotalMass();
    weightAverage += moleculeMass * moleculeMass * massDivisor;
  }

  return weightAverage;
};

/**
 * @brief Compute the number average molecular weight
 *
 * @source https://www.pslc.ws/macrog/average.htm
 *
 * @param crossLinkerType
 * @return double
 */
double
Universe::computeNumberAverageMolecularWeight(const int crossLinkerType) const
{
  const std::vector<Molecule>& molecules = this->getMolecules(crossLinkerType);
  std::map<int, double> massPerTypeToUse(this->massPerType);
  massPerTypeToUse[crossLinkerType] = 0.0;
  const double totalMass = this->computeTotalMassWithMasses(massPerTypeToUse);

  return totalMass / static_cast<double>(molecules.size());
};

/**
 * @brief Compute the polydispersity index (weight average molecular weight
 * over number average molecular weight)
 *
 * @source https://www.pslc.ws/macrog/average.htm
 *
 * @param crossLinkerType
 * @return double
 */
double
Universe::computePolydispersityIndex(const int crossLinkerType) const
{
  // TODO: check assembly whether the double getMolecules() and
  // computeTotalMass() is cancelled out or not
  return this->computeWeightAverageMolecularWeight(crossLinkerType) /
         this->computeNumberAverageMolecularWeight(crossLinkerType);
}

void
Universe::resetAtomIdMapping()
{
  this->atomIdToVertexIdx.clear();
  const igraph_integer_t nAtoms = igraph_vcount(&this->getGraph());
  igraph_vector_t allIds;
  igraph_vector_init(&allIds, nAtoms);
  if (igraph_cattribute_VANV(
        &this->getGraph(), "id", igraph_vss_all(), &allIds)) {
    igraph_vector_destroy(&allIds);
    throw std::runtime_error(
      "Universe's graph's attribute id is not accessible.");
  }
  const igraph_integer_t nIds = igraph_vector_size(&allIds);
  assert(nIds == nAtoms);
  this->atomIdToVertexIdx.reserve(static_cast<size_t>(nIds));
  for (igraph_integer_t i = 0; i < nIds; ++i) {
    this->atomIdToVertexIdx.emplace(
      static_cast<long int>(igraph_vector_get(&allIds, i)), i);
  }
  igraph_vector_destroy(&allIds);
}

/**
 * @brief check whether the internal counts are equal to those of the graph
 *
 * @throws std::runtime_error if the validation fails
 * @return true
 */
bool
Universe::validate() const
{
  RUNTIME_EXP_IFN(this->getNrOfAtoms() ==
                    static_cast<size_t>(igraph_vcount(&this->getGraph())),
                  "Validation failed: " + std::to_string(this->getNrOfAtoms()) +
                    " atoms for " +
                    std::to_string(igraph_vcount(&this->getGraph())) +
                    " vertices.");

  RUNTIME_EXP_IFN(this->getNrOfBonds() ==
                    static_cast<size_t>(igraph_ecount(&this->getGraph())),
                  "Validation failed: " + std::to_string(this->getNrOfBonds()) +
                    " bonds for " +
                    std::to_string(igraph_ecount(&this->getGraph())) +
                    " edges.");

  return true;
}

/**
 * @brief Compute the volume of the underlying box
 *
 * @return double
 */
double
Universe::getVolume() const
{
  return this->box.getVolume();
}

size_t
Universe::getNrOfAtoms() const
{
  return this->NAtoms;
  // return this->getNrOfVertices();
}

size_t
Universe::getNrOfBonds() const
{
  return this->NBonds;
  // return this->getNrOfEdges();
}

void
Universe::setBox(const Box& passedBox, const bool rescaleAtomCoordinates)
{
  this->clearCaches();
  if (rescaleAtomCoordinates && this->getNrOfAtoms() > 0) {
    const igraph_int_t nAtomsIgraph =
      static_cast<igraph_int_t>(this->getNrOfAtoms());
    igraph_vector_t xValueVec;
    REQUIRE_IGRAPH_SUCCESS(igraph_vector_init(&xValueVec, nAtomsIgraph));
    REQUIRE_IGRAPH_SUCCESS(igraph_cattribute_VANV(
      &this->getGraph(), "x", igraph_vss_all(), &xValueVec));

    igraph_vector_t yValueVec;
    REQUIRE_IGRAPH_SUCCESS(igraph_vector_init(&yValueVec, nAtomsIgraph));
    REQUIRE_IGRAPH_SUCCESS(igraph_cattribute_VANV(
      &this->getGraph(), "y", igraph_vss_all(), &yValueVec));

    igraph_vector_t zValueVec;
    REQUIRE_IGRAPH_SUCCESS(igraph_vector_init(&zValueVec, nAtomsIgraph));
    REQUIRE_IGRAPH_SUCCESS(igraph_cattribute_VANV(
      &this->getGraph(), "z", igraph_vss_all(), &zValueVec));

    Eigen::VectorXd coords(3 * static_cast<Eigen::Index>(nAtomsIgraph));
    for (igraph_int_t i = 0; i < nAtomsIgraph; ++i) {
      const Eigen::Index base = 3 * static_cast<Eigen::Index>(i);
      coords[base] = igraph_vector_get(&xValueVec, i);
      coords[base + 1] = igraph_vector_get(&yValueVec, i);
      coords[base + 2] = igraph_vector_get(&zValueVec, i);
    }

    this->box.adjustPositionsTo(coords, passedBox);

    for (igraph_int_t i = 0; i < nAtomsIgraph; ++i) {
      const Eigen::Index base = 3 * static_cast<Eigen::Index>(i);
      igraph_vector_set(&xValueVec, i, coords[base]);
      igraph_vector_set(&yValueVec, i, coords[base + 1]);
      igraph_vector_set(&zValueVec, i, coords[base + 2]);
    }

    GraphMutator mutator = this->getMutableGraph();
    REQUIRE_IGRAPH_SUCCESS(
      igraph_cattribute_VAN_setv(mutator, "x", &xValueVec));
    REQUIRE_IGRAPH_SUCCESS(
      igraph_cattribute_VAN_setv(mutator, "y", &yValueVec));
    REQUIRE_IGRAPH_SUCCESS(
      igraph_cattribute_VAN_setv(mutator, "z", &zValueVec));

    igraph_vector_destroy(&xValueVec);
    igraph_vector_destroy(&yValueVec);
    igraph_vector_destroy(&zValueVec);
  }
  this->box = passedBox;
}

void
Universe::setBoxLengths(const double Lx,
                        const double Ly,
                        const double Lz,
                        const bool rescaleAtomCoordinates)
{
  this->setBox(Box(Lx, Ly, Lz), rescaleAtomCoordinates);
}

Box
Universe::getBox() const
{
  return this->box;
}
} // namespace pylimer_tools::entities
