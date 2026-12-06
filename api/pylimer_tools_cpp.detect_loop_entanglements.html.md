# detect_loop_entanglements

### pylimer_tools_cpp.detect_loop_entanglements(universe: [pylimer_tools_cpp.Universe](pylimer_tools_cpp.Universe.html.md#pylimer_tools_cpp.Universe), crosslinker_type: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 2, max_cycle_order: [SupportsInt](https://docs.python.org/3/library/typing.html#typing.SupportsInt) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 8, upper_cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = -1.0, same_strand_cutoff: [SupportsFloat](https://docs.python.org/3/library/typing.html#typing.SupportsFloat) | [SupportsIndex](https://docs.python.org/3/library/typing.html#typing.SupportsIndex) = 3.0, cycle_mode: [pylimer_tools_cpp.LoopCycleMode](pylimer_tools_cpp.LoopCycleMode.html.md#pylimer_tools_cpp.LoopCycleMode) = LoopCycleMode.MINIMUM_CYCLE_BASIS, filtering_mode: [pylimer_tools_cpp.EntanglementFilteringMode](pylimer_tools_cpp.EntanglementFilteringMode.html.md#pylimer_tools_cpp.EntanglementFilteringMode) = EntanglementFilteringMode.OMIT_INACTIVE) → [pylimer_tools_cpp.LoopEntanglementResult](pylimer_tools_cpp.LoopEntanglementResult.html.md#pylimer_tools_cpp.LoopEntanglementResult)

Detect non-unraveling topological entanglements across a Universe by
extracting contractible polymer cycles, computing signed Gauss linking
numbers under periodic boundary conditions, and deduplicating multi-cycle
strand-pair hooks.

* **Parameters:**
  * **universe** – The polymer network Universe.
  * **crosslinker_type** – Atom type ID for chemical crosslinkers (default: 2).
  * **max_cycle_order** – Maximum number of strands per cycle (default: 8).
  * **upper_cutoff** – Optional maximum 3D bead-pair distance (< 0 disables, default: -1.0).
  * **same_strand_cutoff** – Minimum bond separation between entangled beads (default: 3.0).
  * **cycle_mode** – Cycle basis extraction mode (default: LoopCycleMode.MINIMUM_CYCLE_BASIS).
  * **filtering_mode** – Filtering mode for inactive/soluble rings (default: EntanglementFilteringMode.OMIT_INACTIVE).
* **Returns:**
  LoopEntanglementResult
