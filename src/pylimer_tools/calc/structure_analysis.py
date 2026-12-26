"""
This module provides functions to compute various quantities related to polymer networks from their structure.

.. note::
    Two quantities are commonly called :math:`p`. With :math:`N_A` reactive sites on
    the crosslinkers, :math:`N_B` on the strands, and :math:`r = N_A / N_B`
    (:func:`compute_stoichiometric_imbalance`):

    - The crosslinker conversion :math:`p_A` (:func:`compute_crosslinker_conversion`) is the
      fraction of the crosslinker sites that have reacted. It cannot exceed :math:`\\min(1, 1/r)`.
      This is the :math:`p` of :mod:`pylimer_tools.calc.miller_macosko_theory`.
    - The extent of reaction (:func:`compute_extent_of_reaction`) is the fraction of the sites of
      the minority species that have reacted, i.e.,
      :math:`\\max(p_A, p_B) = p_A \\max(1, r)` with :math:`p_B = r p_A`. It reaches 1 for any :math:`r`.

    They are equal for :math:`r \\leq 1` only, as long as crosslinkers do not bond to each other directly.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
import math
import warnings
from typing import TYPE_CHECKING

import numpy as np
import numpy.typing as npt

if TYPE_CHECKING:
    from pylimer_tools_cpp import Universe


def determine_chain_functionality_per_type(
    network: Universe,
    crosslinker_type: int = 2,
) -> dict[int, int]:
    """
    Determine the reactive chain functionality for each atom type in the network.

    Unlike :meth:`pylimer_tools_cpp.Universe.determine_functionality_per_type`, which
    returns the maximum vertex degree per atom type (and therefore reports ``2`` for
    internal beads of multi-bead monofunctional and solvent chains), this function
    infers non-crosslinker chain functionalities from the maximum number of bonds
    to crosslinker atoms observed across chains of each atom type:

    - ``crosslinker_type``: maximum vertex degree of crosslinker atoms (:math:`f`)
    - bifunctional (:math:`B_2`) chain types: ``2`` (up to 2 crosslinker bonds per chain)
    - monofunctional (:math:`B_1`) chain types: ``1`` (at most 1 crosslinker bond per chain)
    - solvent (:math:`B_0`) chain types: ``0`` (no crosslinker bonds)

    If no bonds between crosslinkers and non-crosslinker chains exist anywhere in the
    network (completely unreacted system), non-crosslinker atom types default to ``2``.

    .. note::
        - Each chain species (:math:`B_2`, :math:`B_1`, :math:`B_0`) is assumed to have
          distinct atom type(s) representing the chain's reactive functionality (rather
          than sharing interior backbone atom types across species or using distinct
          per-bead end-cap types).
        - Because functionalities are inferred from *observed* attachments in ``network``,
          partially reacted / low-conversion networks in which no chain or crosslinker of a
          given type has yet formed its maximum number of bonds will underestimate that
          type's target functionality; pass ``functionality_per_type`` explicitly in those
          cases.

    :param network: The polymer network to analyze
    :param crosslinker_type: The atom type of crosslinker beads
    :return: Dictionary mapping atom type to its chain/crosslinker functionality
    :rtype: dict[int, int]
    """
    return network.determine_chain_functionality_per_type(crosslinker_type)


def _resolve_chain_functionality_per_type(
    network: Universe,
    crosslinker_type: int,
    functionality_per_type: Mapping[int, int | None] | None,
    warn_missing_crosslinker: bool = False,
) -> dict[int, int]:
    """
    Resolve a complete chain functionality map for all atom types in ``network``.

    Explicit entries in ``functionality_per_type`` take precedence; any missing
    atom types are inferred via :func:`determine_chain_functionality_per_type`.
    When ``functionality_per_type`` already covers every atom type present in
    ``network``, chain decomposition is skipped entirely.
    """
    if functionality_per_type is not None:
        if warn_missing_crosslinker and (
            crosslinker_type not in functionality_per_type
            or functionality_per_type[crosslinker_type] is None
        ):
            warnings.warn(
                f"Crosslinker type {crosslinker_type} not found in passed "
                "functionality_per_type; inferring its functionality from the network."
            )
        atom_types_in_net = network.count_atom_types()
        if all(
            t in functionality_per_type and functionality_per_type[t] is not None
            for t in atom_types_in_net
        ):
            return {
                int(atype): int(func)
                for atype, func in functionality_per_type.items()
                if func is not None
            }

    inferred = determine_chain_functionality_per_type(
        network, crosslinker_type=crosslinker_type
    )
    if functionality_per_type is None:
        return inferred
    resolved = dict(inferred)
    for atype, func in functionality_per_type.items():
        if func is not None:
            resolved[int(atype)] = int(func)
    return resolved


def count_strands_by_functionality(
    network: Universe,
    crosslinker_type: int = 2,
    functionality_per_type: Mapping[int, int | None] | None = None,
    ignore_types: Sequence[int] | None = None,
) -> dict[int, int]:
    """
    Count precursor strands (after splitting at ``crosslinker_type``) grouped by
    their reactive functionality (e.g. ``0`` for solvent, ``1`` for :math:`B_1`,
    ``2`` for :math:`B_2`).

    :param network: The polymer network to analyze
    :param crosslinker_type: The atom type of crosslinker beads
    :param functionality_per_type: Optional mapping from atom type to functionality
    :param ignore_types: Optional sequence of atom types to treat as non-reactive (functionality 0)
    :return: Dictionary mapping strand functionality to number of strands
    :rtype: dict[int, int]
    """
    if network.get_nr_of_atoms() == 0:
        return {}
    return network.count_strands_by_functionality(
        crosslinker_type,
        _resolve_chain_functionality_per_type(
            network, crosslinker_type, functionality_per_type
        ),
        list(ignore_types) if ignore_types is not None else [],
    )


def compute_stoichiometric_imbalance(
    network: Universe,
    crosslinker_type: int = 2,
    functionality_per_type: Mapping[int, int | None] | None = None,
    ignore_types: Sequence[int] | None = None,
    effective: bool = False,
) -> float:
    """
    Compute the stoichiometric imbalance
    ( nr. of bonds formable of crosslinker / (nr. of bonds formable of precursor chains) )

    r > 1 means an excess of crosslinkers, whereas r = 0 implies that there are not crosslinkers in the network.

    .. note::
        - if your system has a non-integer number of possible bonds (e.g. one site non-bonded),
          this will not be rounded/respected in any way.
        - Only one type of crosslinker is supported.
        - Monofunctional (:math:`B_1`) and solvent (:math:`B_0`) chains are accounted for
          using ``functionality_per_type`` or inferred from crosslinker attachments;
          you can also use ``ignore_types`` to explicitly exclude atom types.

    :param network: The polymer network to do the computation for
    :param crosslinker_type: The type of the junctions/crosslinkers to select them in the network
    :param functionality_per_type: A dictionary with key: type, and value: functionality of this atom type.
        If `None`: will infer chain functionalities from the network.
    :param ignore_types: A sequence of integers, the types to ignore for the imbalance (e.g. solvent atom types)
    :param effective: Whether to use the effective functionality (if crosslinker functionality is not passed)
        or the maximum functionality of the crosslinkers.
    :return: The stoichiometric imbalance. If the network is empty, or no crosslinkers are present 0. is returned.
    :rtype: float
    """
    if network.get_nr_of_atoms() == 0:
        return 0.0

    counts = network.count_atom_types()
    crosslinker_explicit = (
        functionality_per_type is not None
        and crosslinker_type in functionality_per_type
        and functionality_per_type[crosslinker_type] is not None
    )

    chain_func_per_type = _resolve_chain_functionality_per_type(
        network,
        crosslinker_type,
        functionality_per_type,
        warn_missing_crosslinker=True,
    )

    if crosslinker_type not in counts:
        return 0.0

    if not crosslinker_explicit and effective:
        crosslinker_func: float = (
            network.determine_effective_functionality_per_type().get(
                crosslinker_type, 0.0
            )
        )
    else:
        crosslinker_func = float(chain_func_per_type[crosslinker_type])

    strand_counts = count_strands_by_functionality(
        network, crosslinker_type, chain_func_per_type, ignore_types
    )
    crosslinker_formable_bonds = counts[crosslinker_type] * crosslinker_func
    other_formable_bonds = sum(
        func * cnt for func, cnt in strand_counts.items() if func > 0
    )

    if other_formable_bonds == 0:
        return math.inf

    return crosslinker_formable_bonds / other_formable_bonds


def compute_extent_of_reaction(
    network: Universe,
    crosslinker_type: int = 2,
    functionality_per_type: Mapping[int, int | None] | None = None,
    ignore_types: Sequence[int] | None = None,
) -> float:
    """
    Compute the extent of the polymerization reaction
    (nr. of formed bonds in reaction / max. nr. of bonds formable), i.e.,
    the conversion of the minority species, :math:`\\max(p_A, p_B)`.

    .. note::
        - This is not the :math:`p` of the functions in :mod:`pylimer_tools.calc.miller_macosko_theory`:
          those expect the crosslinker conversion :math:`p_A`, see :func:`compute_crosslinker_conversion`,
          which is smaller by the factor :math:`r` if there is an excess of crosslinkers (:math:`r > 1`).
        - if your system has a non-integer number of possible bonds (e.g. one site non-bonded),
          this will not be rounded/respected in any way
        - Monofunctional (:math:`B_1`) and solvent (:math:`B_0`) chains are accounted for
          using ``functionality_per_type`` or inferred from crosslinker attachments;
          you can also use ``ignore_types`` to explicitly exclude atom types.
        - if you have multiple crosslinker types, be sure to replace them by one type only

    :param network: The polymer network to do the computation for
    :param crosslinker_type: The atom type of crosslinker beads
    :param functionality_per_type: A dictionary with key: type, and value: functionality of this atom type.
        If None: will infer chain functionalities from the network.
    :param ignore_types: A sequence of integers, the types to ignore (e.g. solvent atom types)
    :return: The extent of reaction
    :rtype: float
    """
    if network.get_nr_of_atoms() == 0:
        return 1.0

    num_crosslinkers = network.count_atom_types().get(crosslinker_type, 0)
    if num_crosslinkers == 0:
        return 0.0

    crosslinker_explicit = (
        functionality_per_type is not None
        and crosslinker_type in functionality_per_type
        and functionality_per_type[crosslinker_type] is not None
    )
    chain_func_per_type = _resolve_chain_functionality_per_type(
        network,
        crosslinker_type,
        functionality_per_type,
        warn_missing_crosslinker=True,
    )
    strand_counts = count_strands_by_functionality(
        network, crosslinker_type, chain_func_per_type, ignore_types
    )
    other_formable_bonds = sum(
        func * cnt for func, cnt in strand_counts.items() if func > 0
    )

    actually_formed_bonds = network.count_bonds_between_crosslinkers_and_strands(
        crosslinker_type, list(ignore_types) if ignore_types is not None else []
    )
    crosslinker_formable_bonds = (
        num_crosslinkers * chain_func_per_type[crosslinker_type]
    )
    max_formable_bonds = min(other_formable_bonds, crosslinker_formable_bonds)

    if max_formable_bonds == 0:
        if (
            not crosslinker_explicit
            and chain_func_per_type[crosslinker_type] == 0
            and other_formable_bonds > 0
            and actually_formed_bonds == 0
        ):
            return 0.0
        return 1.0

    return actually_formed_bonds / max_formable_bonds


def compute_fraction_of_bifunctional_reactive_sites(
    network: Universe,
    crosslinker_type: int = 2,
    functionality_per_type: Mapping[int, int | None] | None = None,
) -> float:
    """
    Compute the mole fraction of reactive sites in B2
    among all reactive sites in a mixture of B1 and B2.
    Uses the network to detect monofunctional and solvent chains,
    and then counts the monofunctional and bifunctional ones.

    :param network: The polymer network to do the computation for
    :param crosslinker_type: The atom type of crosslinker beads
    :param functionality_per_type: A dictionary with key: type, and value: functionality of this atom type
    :return: The mole fraction of reactive sites in B2 among all reactive sites in a mixture of B1 and B2
    :rtype: float
    """
    if network.get_nr_of_atoms() == 0:
        return 1.0

    strand_counts = count_strands_by_functionality(
        network, crosslinker_type, functionality_per_type
    )
    n_monofunctional_chains = strand_counts.get(1, 0)
    n_bifunctional_chains = strand_counts.get(2, 0)

    total_reactive_sites = n_monofunctional_chains + 2 * n_bifunctional_chains
    if total_reactive_sites == 0:
        return 1.0
    return (2 * n_bifunctional_chains) / total_reactive_sites


def compute_mean_end_to_end_distances(
    networks: Sequence[Universe], crosslinker_type: int = 2
) -> dict[str, float]:
    """
    Compute the norm of the mean end-to-end vector of each strand between two crosslinkers.

    :param networks: The different configurations of the polymer network to do the computation for
    :type networks: Sequence[Universe]
    :param crosslinker_type: The atom type to compute the in-between vectors for
    :type crosslinker_type: int

    :return: a dictionary with the same keys as :func:`compute_end_to_end_vectors`,
        and value: The norm of the mean end-to-end vector (not the mean of the norms)
    :rtype: dict[str, float]
    """
    mean_vectors = compute_mean_end_to_end_vectors(networks, crosslinker_type)
    # the shape is ambiguous without any strands
    stacked_vectors = np.array(list(mean_vectors.values())).reshape(-1, 3)
    return dict(zip(mean_vectors, np.linalg.norm(stacked_vectors, axis=1).tolist()))


def compute_mean_end_to_end_vectors(
    networks: Sequence[Universe], crosslinker_type: int = 2
) -> dict[str, npt.NDArray[np.float64]]:
    """
    Compute the mean end-to-end vector of each strand between two crosslinkers
    over several configurations, e.g., the frames of a trajectory.

    :param networks: The different configurations of the polymer network to do the computation for
    :type networks: Sequence[Universe]
    :param crosslinker_type: The atom type to compute the in-between vectors for
    :type crosslinker_type: int

    :return: a dictionary with the same keys as :func:`compute_end_to_end_vectors`,
        and value: The mean end-to-end vector
    :rtype: dict[str, numpy.ndarray]
    :raises ValueError: If the strands are not the same in all configurations
    """
    if len(networks) == 0:
        return {}
    first_vectors = compute_end_to_end_vectors(networks[0], crosslinker_type)
    keys = first_vectors.keys()
    # the shape is ambiguous without any strands
    vector_sum = np.array(list(first_vectors.values())).reshape(-1, 3)
    for i in range(1, len(networks)):
        vectors = compute_end_to_end_vectors(networks[i], crosslinker_type)
        if vectors.keys() != keys:
            raise ValueError(
                f"The strands of network {i} are not the same as those of the first network."
            )
        vector_sum += np.array([vectors[key] for key in keys]).reshape(-1, 3)
    return dict(zip(keys, vector_sum / len(networks)))


def compute_end_to_end_vectors(
    network: Universe, crosslinker_type: int = 2
) -> dict[str, npt.NDArray[np.float64]]:
    """
    Compute the end-to-end vector of each strand between two crosslinkers.

    The vectors are the sum of the bond vectors along the strand, which requires
    all bonds (but not the strands) to be shorter than half the box.
    Primary loops are included. Their vector is zero,
    unless they wind around the periodic box. Dangling and free chains are not.

    The vectors point from the crosslinker with the lower ID to the other one.
    Primary loops are walked starting with the neighbour of the crosslinker
    that has the lower atom ID. This keeps the directions consistent between timesteps.

    :param network: The polymer network to do the computation for
    :type network: Universe
    :param crosslinker_type: The atom type to compute the in-between vectors for
    :type crosslinker_type: int

    :return: a dictionary with key: the sorted IDs of all atoms of the strand, joined by "-"
        (see :meth:`pylimer_tools_cpp.Molecule.get_key`), and value: The end-to-end vector.
        Parallel strands without beads have the same atoms; from the second one on,
        "#2", "#3", ... is appended to their key.
    :rtype: dict[str, numpy.ndarray]
    """
    return network.compute_end_to_end_vectors_by_key(crosslinker_type)


def compute_crosslinker_conversion(
    network: Universe,
    crosslinker_type: int = 2,
    f: int | None = None,
    functionality_per_type: Mapping[int, int | None] | None = None,
) -> float:
    """
    Compute the crosslinker conversion :math:`p_A`
    (actual functionality of the crosslinkers divided by their target functionality).

    This is the :math:`p` of the functions in :mod:`pylimer_tools.calc.miller_macosko_theory`.
    With an excess of crosslinkers (:math:`r > 1`), it cannot exceed :math:`1/r`, in contrast to
    the extent of reaction, see :func:`compute_extent_of_reaction`.

    :param network: The polymer network to do the computation for
    :param crosslinker_type: The type of the junctions/crosslinkers to select them in the network
    :param f: The (target) functionality of the crosslinkers
    :param functionality_per_type: A dictionary with key: type, and value: (target) functionality of this atom type
    :return: The (mean) crosslinker conversion
    :rtype: float
    """
    if f is None:
        inferred_from_network = functionality_per_type is None
        if functionality_per_type is None:
            functionality_per_type = network.determine_functionality_per_type()
        if (
            crosslinker_type not in functionality_per_type
            or functionality_per_type[crosslinker_type] is None
        ):
            return 0.0
        f = functionality_per_type[crosslinker_type]
        if (
            inferred_from_network
            and f == 0
            and compute_effective_crosslinker_functionality(network, crosslinker_type)
            == 0.0
        ):
            return 0.0

    if f is None or f <= 0.0 or not math.isfinite(f):
        raise ValueError(f"Crosslinker functionality = {f} is not reasonable.")

    return compute_effective_crosslinker_functionality(network, crosslinker_type) / f


def compute_effective_crosslinker_functionality(
    network: Universe, crosslinker_type: int = 2
) -> float:
    """
    Compute the mean crosslinker functionality

    :param network: The polymer network to do the computation for
    :param crosslinker_type: The type of the junctions/crosslinkers to select them in the network
    :return: The (mean) effective crosslinker functionality
    :rtype: float
    """
    if network.get_nr_of_atoms() == 0:
        return 0.0
    return network.determine_effective_functionality_per_type().get(
        crosslinker_type, 0.0
    )


def compute_effective_crosslinker_functionalities(
    network: Universe, crosslinker_type: int = 2
) -> list[int]:
    """
    Compute the functionality of every crosslinker in the network

    Bonds of a crosslinker with itself are not counted, parallel bonds are counted individually, consistent with
    :meth:`pylimer_tools_cpp.Universe.determine_effective_functionality_per_type`
    (see the definition of functionality in the nomenclature).

    :param network: The polymer network to do the computation for
    :param crosslinker_type: The type of the junctions/crosslinkers to select them in the network
    :return: The functionality of every crosslinker
    :rtype: list[int]
    """
    return network.get_functionalities_of_type(crosslinker_type).tolist()


def compute_weight_fractions(network: Universe) -> dict:
    """
    Compute the weight fractions of each atom type in the network.
    Kept for compatibility reasons; just call
    :func:`pylimer_tools_cpp.Universe.compute_weight_fractions()` instead.

    :param network: The polymer network to do the computation for
    :return: Using the type i as a key, this dict contains the weight fractions (:math:`\\frac{W_i}{W_{tot}}`)
    :rtype: dict
    """
    return network.compute_weight_fractions()


def measure_weight_fraction_of_backbone(
    network: Universe,
    crosslinker_type: int = 2,
    rel_tol: float = 0.5,
    abs_tol: float | None = None,
) -> float:
    """
    Compute the weight fraction of network backbone in infinite network,
    i.e., of everything that is neither dangling nor soluble.

    Dangling chains of soluble clusters are subtracted only once.

    :param network: The network to compute the weight fraction for
    :param crosslinker_type: The atom type to use to split the molecules
    :param rel_tol: The fraction of the maximum cluster weight that counts as soluble. Ignored if abs_tol is specified
    :param abs_tol: The weight from which on a cluster is not soluble anymore
    :return: The weight fraction, between 0 and 1. 0 for an empty network, 1 if the total weight is 0
    :rtype: float

    See also:
      - :func:`pylimer_tools.calc.structure_analysis.measure_weight_fraction_of_dangling_chains()`
      - :func:`pylimer_tools.calc.structure_analysis.measure_weight_fraction_of_soluble_material()`
    """
    return network.compute_backbone_weight_fraction(
        crosslinker_type, soluble_rel_tol=rel_tol, soluble_abs_tol=abs_tol
    )


def measure_weight_fraction_of_dangling_chains(
    network: Universe, crosslinker_type: int = 2
) -> tuple[float, float]:
    """
    Compute the weight fraction of dangling strands in infinite network

    .. note::
        Currently, only primary dangling chains are taken into account.
        There are other methods that incorporate more.
        The crosslinker of a dangling chain counts as dangling.
        Dangling chains of soluble clusters are included.

    :param network: The network to compute the weight fraction for
    :param crosslinker_type: The atom type to use to split the molecules
    :return: A tuple containing (weightDangling/weightTotal, numDangling/numTotal)
    :rtype: Tuple[float, float]
    """
    return network.compute_dangling_chain_weight_fraction(crosslinker_type)


def measure_weight_fraction_of_soluble_material(
    network: Universe, rel_tol: float = 0.5, abs_tol: float | None = None
) -> float:
    """
    Compute the weight fraction of soluble material by counting.
    Effectively, this method counts the weight of clusters
    that have a weight less than a certain fraction of the total weight.

    :param network: The polymer network to do the computation for
    :param rel_tol: The fraction of the maximum weight that counts as soluble. Ignored if abs_tol is specified
    :param abs_tol: The weight from which on a component is not soluble anymore
    :return: The weight fraction of soluble material as counted. 0 for an empty network
    :rtype: float
    """
    if network.get_nr_of_atoms() == 0:
        return 0.0

    weights = network.get_cluster_masses()
    total_weight = weights.sum()
    if total_weight == 0:
        return 0.0

    threshold = abs_tol if abs_tol is not None else rel_tol * weights.max()
    return float(weights[weights < threshold].sum() / total_weight)


def measure_lower_bound_weight_fraction_of_soluble_material(
    network: Universe,
    crosslinker_type: int = 2,
    rel_tol: float = 0.75,
    abs_tol: float | None = None,
) -> float:
    """
    Compute a lower bound on the weight fraction of soluble material by counting.
    This is ones as such: only clusters, which do not contain loops and are smaller than the rel_tol of the biggest,
    are counted as soluble

    :param network: The polymer network to do the computation for
    :param crosslinker_type: The type of the junctions/crosslinkers to select them in the network (kept for backward compatibility)
    :param rel_tol: The fraction of the maximum weight that counts as soluble. Ignored if abs_tol is specified
    :param abs_tol: The weight from which on a component is not soluble anymore
    :return: The weight fraction of soluble material as counted. 0 for an empty network
    :rtype: float
    """
    _ = crosslinker_type
    return network.compute_lower_bound_soluble_weight_fraction(
        rel_tol=rel_tol, abs_tol=abs_tol
    )
