#pragma once

#ifdef CEREALIZABLE

#include "../utils/CerealUtils.h"
#include "Universe.h"
#include "UniverseState.h"

#include <cereal/types/map.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/unordered_map.hpp>
#include <cereal/types/vector.hpp>

#include <memory>
#include <utility>

namespace pylimer_tools::entities {

template<class Archive>
void
save(Archive& ar, const Box& box)
{
  const Eigen::Vector3d origin = box.getOrigin();
  ar(origin, box.getCellMatrix());
}

template<class Archive>
void
load(Archive& ar, Box& box)
{
  Eigen::Vector3d origin = Eigen::Vector3d::Zero();
  Eigen::Matrix3d cellMat = Eigen::Matrix3d::Identity();
  ar(origin, cellMat);
  box = Box(cellMat, origin);
}

template<class Archive>
void
save(Archive& ar, const AtomTable& atoms)
{
  ar(atoms.ids,
     atoms.types,
     atoms.coords,
     atoms.nx,
     atoms.ny,
     atoms.nz,
     atoms.extraProps);
}

template<class Archive>
void
load(Archive& ar, AtomTable& atoms)
{
  ar(atoms.ids,
     atoms.types,
     atoms.coords,
     atoms.nx,
     atoms.ny,
     atoms.nz,
     atoms.extraProps);
  atoms.rebuildIdIndex();
}

template<class Archive>
void
save(Archive& ar, const BondGraph& graph)
{
  ar(graph.nrOfVertices,
     graph.edgeFrom,
     graph.edgeTo,
     graph.edgeTypes,
     graph.extraEdgeProps);
}

template<class Archive>
void
load(Archive& ar, BondGraph& graph)
{
  ar(graph.nrOfVertices,
     graph.edgeFrom,
     graph.edgeTo,
     graph.edgeTypes,
     graph.extraEdgeProps);
  graph.invalidateCsr();
}

template<class Archive>
void
serialize(Archive& ar, AngleList& angles)
{
  ar(angles.from, angles.via, angles.to, angles.type);
}

template<class Archive>
void
serialize(Archive& ar, DihedralList& dihedrals)
{
  ar(dihedrals.from,
     dihedrals.via1,
     dihedrals.via2,
     dihedrals.to,
     dihedrals.type);
}

template<class Archive>
void
save(Archive& ar, const UniverseState& state)
{
  const BondGraph emptyGraph;
  const BondGraph& graphRef =
    state.graph != nullptr ? *state.graph : emptyGraph;
  ar(state.atoms,
     graphRef,
     state.box,
     state.massPerType,
     state.angles,
     state.dihedrals,
     state.timestep);
}

template<class Archive>
void
load(Archive& ar, UniverseState& state)
{
  state.graph = std::make_shared<BondGraph>();
  ar(state.atoms,
     *state.graph,
     state.box,
     state.massPerType,
     state.angles,
     state.dihedrals,
     state.timestep);
}

template<class Archive>
void
save(Archive& ar, const Universe& u)
{
  ar(*u.sharedState());
}

template<class Archive>
void
load(Archive& ar, Universe& u)
{
  std::shared_ptr<UniverseState> state = std::make_shared<UniverseState>();
  ar(*state);
  u = Universe(std::move(state));
  u.clearCaches();
}

} // namespace pylimer_tools::entities

#endif // CEREALIZABLE
