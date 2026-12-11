#pragma once

#include "../../src/pylimer_tools_cpp/sim/MEHPSimulator.h"

/**
 * @brief Stress trace of the equilibrated network in the limit of entanglement
 * springs that are stiff compared to the strands, rescaled to be comparable
 * with the one of the unmodified network.
 *
 * The contour length of an entanglement spring is fixed to 1, hence, all other
 * contour lengths are stretched instead. In this limit, entanglement springs
 * must behave like entanglement links.
 */
inline double
getStiffEntanglementStressTrace(pylimer_tools::sim::mehp::MEHPNetwork net)
{
  constexpr double stretch = 1e4;
  for (Eigen::Index i = 0; i < net.springContourLength.size(); ++i) {
    if (!net.springIsEntanglement[i]) {
      net.springContourLength[i] *= stretch;
    }
  }
  for (size_t i = 0; i < net.nrOfStrands; ++i) {
    if (!net.isEntanglementStrand(i)) {
      net.strandContourLength[static_cast<Eigen::Index>(i)] *= stretch;
    }
  }

  pylimer_tools::sim::mehp::MEHPSimulator sim(net);
  pylimer_tools::sim::mehp::MEHPLinearSolverConfig cfg;
  cfg.residualReduction = 1e-12;
  sim.run(cfg);
  return stretch * sim.getStressTensor().trace();
}
