"""
Deformation Experiment
======================

This example shows how to use the `MEHPSimulator` class in a deformation experiment.

It also shows, that deformation is an equivalent method to the :math:`\\Gamma` factor to obtain the modulus.
"""

import copy
import math
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

if "__file__" in globals():
    _examples_dir = str(Path(__file__).resolve().parents[1])
    if _examples_dir not in sys.path:
        sys.path.insert(0, _examples_dir)

from _example_cache import find_fixtures_dir  # noqa: E402
from pylimer_tools.io.bead_spring_parameter_provider import (  # noqa: E402
    ParameterType,
    Parameters,
    get_parameters_for_polymer,
)
from pylimer_tools.io.read_lammps_output_file import read_data_file  # noqa: E402
from pylimer_tools_cpp import (  # noqa: E402
    Box,
    EntanglementFilteringMode,
    EntanglementMode,
    MEHPLinearSolverConfig,
    MEHPSimulator,
    Universe,
)

# Get parameters for conversion factors
params = get_parameters_for_polymer("PDMS", parameter_type=ParameterType.GAUSSIAN)
assert isinstance(params, Parameters)

_fixtures_dir = find_fixtures_dir()
universe = read_data_file(
    str(_fixtures_dir / "structure/network_100_a_46.structure.out")
)
assert isinstance(universe, Universe)

# Hookean springs with fixed entanglement links
mehp_fb = MEHPSimulator.construct_with_random_entanglements(
    universe,
    nr_of_entanglements_to_sample=int(
        params.get_entanglement_density() * universe.get_volume()
    ),
    upper_sampling_cutoff=params.get_sampling_cutoff(),
    same_strand_cutoff=3.0,
    seed="42",
    entanglement_mode=EntanglementMode.MERGED_LINKS,
    filtering_mode=EntanglementFilteringMode.OMIT_INACTIVE,
)
mehp_fb.run(MEHPLinearSolverConfig())

print("Final residual (should be close to 0):", mehp_fb.get_residual_norm())

# apply conversion factors, measure resulting shear modulus
r02_slope = params.get("R02")
r02_slope_magnitude = r02_slope.to(params.get("distance_units") ** 2).magnitude
gamma_conversion_factor = float(
    params.get_gamma_conversion_factor().to("MPa").magnitude
)

shear_modulus = (
    gamma_conversion_factor
    * np.sum(mehp_fb.get_gamma_factors(r02_slope_magnitude))
    / universe.get_volume()
)
print("Shear Modulus from Equilibrium [MPa]: ", shear_modulus)

moduli_deformed = []
lmbdas = [1.2, 1.5, 2.0, 3.0, 4.0]

box_0 = universe.get_box()
l0 = box_0.get_lx()

assert math.isclose(l0, box_0.get_ly())
assert math.isclose(l0, box_0.get_lz())

mehp_fb_original = copy.copy(mehp_fb)

for lmbda in lmbdas:
    this_moduli_deformed = []

    for dir in range(3):
        mehp_fb = copy.copy(mehp_fb_original)
        # deform the box in one direction
        new_box = Box(
            l0 * lmbda if dir == 0 else l0 * 1 / (lmbda**0.5),
            l0 * lmbda if dir == 1 else l0 * 1 / (lmbda**0.5),
            l0 * lmbda if dir == 2 else l0 * 1 / (lmbda**0.5),
        )
        assert math.isclose(box_0.get_volume(), new_box.get_volume())
        mehp_fb.deform_to(new_box)

        mehp_fb.run(MEHPLinearSolverConfig())

        stress_tensor = mehp_fb.get_stress_tensor()

        # remove the isotropic pressure contribution using the true (Cauchy) deviatoric stress
        sigma_n = (
            stress_tensor[dir][dir]
            - (
                stress_tensor[(dir + 1) % 3][(dir + 1) % 3]
                + stress_tensor[(dir + 2) % 3][(dir + 2) % 3]
            )
            / 2
        )

        # compute the shear modulus from the true (Cauchy) deviatoric stress
        this_moduli_deformed.append(sigma_n / (lmbda**2 - 1 / lmbda))

    assert len(this_moduli_deformed) == 3
    moduli_deformed.append(
        np.mean(this_moduli_deformed) * params.get_fb_stress_conversion()
    )

# plot deformation results
plt.figure()
plt.plot(lmbdas, moduli_deformed, marker="o", label="From Deformation")
plt.axhline(y=shear_modulus, color="r", linestyle="--", label="From Equilibrium")
plt.xlabel("Deformation Ratio (λ)")
plt.ylabel("Shear Modulus [MPa]")
plt.ylim(0, max(moduli_deformed) * 1.1)
plt.xlim(1, max(lmbdas) * 1.1)
plt.legend()
plt.show()

# %%
# Rather than evaluating the uniaxial true (Cauchy) deviatoric stress difference
# manually, you can also use the stress tensor directly to compute the shear modulus.
# Therewith, you could try to investigate e.g. the Mooney-Rivlin behaviour.
