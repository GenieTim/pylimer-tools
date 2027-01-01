import math
from enum import Enum

import pint
from pint import Quantity, UnitRegistry

from pylimer_tools.io.unit_styles import UnitStyleFactory


class ParameterType(Enum):
    """
    Enum for parameter types used in the Parameters class.
    """

    #: Gaussian chain model parameters for ideal bead-spring polymer chains
    GAUSSIAN = "Gaussian"
    #: Kremer-Grest model parameters with Lennard-Jones units
    KG_LJ = "Kremer-Grest, Lennard-Jones"
    #: Kuhn segment model parameters
    KUHN = "Kuhn"


class Parameters:
    def __init__(self, data: dict, ureg: UnitRegistry, name: str = ""):
        """
        Initialize a Parameters object with polymer-related data.

        This constructor initializes a Parameters object with a dictionary of polymer-related
        quantities, a unit registry for unit conversions, and an optional name.

        :param data: A dictionary containing polymer-related quantities. Each value must be
            a Pint Quantity object. It must include the keys "Mw", "<b>", "rho" and "<b^2>".
            Depending on the parametrization, additional parameters such as "R02", "kb" and
            "C_inf" may also be included. If "R02" is not provided, it is set to the value
            of "<b^2>"; "kb" defaults to the Boltzmann constant, and "C_inf" to 1.0.
            "distance_units" must have magnitude 1; define a unit for other lengths.
        :type data: dict
        :param ureg: A Pint UnitRegistry used for unit conversions within the class.
        :type ureg: UnitRegistry
        :param name: An optional name for this set of parameters.
        :type name: str
        :raises TypeError: If any value in the data dictionary is not a Quantity object.
        :raises ValueError: If any required parameter is missing, has invalid dimensions,
            or if the magnitude of "distance_units" is not 1.
        """
        data = dict(data)
        for key, value in data.items():
            if not isinstance(value, Quantity):
                raise TypeError(
                    f"Invalid value for parameter '{key}': expected pint.Quantity, got {type(value).__name__} ({value!r})"
                )

        # validate parameters
        required_params = ["Mw", "<b>", "<b^2>", "rho"]
        for param in required_params:
            if param not in data:
                raise ValueError(f"Missing required parameter: {param}")

        if not (data["Mw"].check("[mass]/[substance]") or data["Mw"].check("[mass]")):
            raise ValueError(
                f"Parameter 'Mw' must have dimensions [mass]/[substance] or [mass], got {data['Mw']}"
            )
        if not data["<b>"].check("[length]"):
            raise ValueError(
                f"Parameter '<b>' must have dimensions [length], got {data['<b>']}"
            )
        if not data["<b^2>"].check("[length] ** 2"):
            raise ValueError(
                f"Parameter '<b^2>' must have dimensions [length] ** 2, got {data['<b^2>']}"
            )
        if not (
            data["rho"].check("[mass]/[volume]")
            or data["rho"].check("[substance]/[volume]")
        ):
            raise ValueError(
                f"Parameter 'rho' must have dimensions [mass]/[volume] or [substance]/[volume], got {data['rho']}"
            )

        # Pint's `.to(quantity)` ignores the magnitude of the quantity
        if "distance_units" in data and data["distance_units"].magnitude != 1:
            raise ValueError(
                "The magnitude of `distance_units` must be 1, got "
                f"{data['distance_units']}. Define a unit in the registry instead."
            )

        if "R02" not in data:
            data["R02"] = data["<b^2>"]

        if "kb" not in data:
            data["kb"] = (1 * ureg.boltzmann_constant).to("joule / kelvin")

        if "C_inf" not in data:
            data["C_inf"] = ureg.Quantity(1.0, "")
        elif not data["C_inf"].check(""):
            raise ValueError(
                f"Parameter 'C_inf' must be dimensionless, got {data['C_inf']}"
            )

        self.data = data
        self.name = name
        self.ureg = ureg

    def get_unit_registry(self) -> UnitRegistry:
        return self.ureg

    def get_name(self) -> str:
        return self.name

    def get(self, name: str) -> Quantity:
        """
        Returns the Quantity associated with the given parameter.
        """
        if name in self.data:
            return self.data[(name)]
        synonyms = [
            ["Mw", "bead_mass", "bead_molar_mass"],
            ["rho", "density"],
            ["Ge", "g_e_1", "entanglement_modulus"],
            ["T", "temperature"],
            ["C_inf", "characteristic_ratio"],
            ["<b>", "bead_distance", "bond_length", "mean_bead_distance"],
            ["<b^2>", "mean_squared_bead_distance"],
        ]
        for synonym_group in synonyms:
            if name in synonym_group:
                for synonym in synonym_group:
                    if synonym in self.data:
                        return self.data[synonym]
        raise ValueError(f"Unknown parameter: {name}")

    def get_kappa(self) -> Quantity:
        return 3 * self.get("kb") * self.get("T") / self.get("R02")

    def get_sampling_cutoff(self) -> float:
        cutoff = self.ureg.Quantity(
            -0.45 * math.log(self.get("Ge").to("MPa").magnitude) + 1.97,
            "nm",
        )
        distance_units_to_nm = (
            (1 * self.get("distance_units")).to("nanometer").magnitude
        )
        return cutoff.magnitude / distance_units_to_nm

    def get_bead_density(self) -> float:
        """
        Returns the number of segments/beads per unit volume of this particular parameter set.
        """
        density = self.get("rho") / self.get("Mw")
        density *= self.get("distance_units") ** 3
        density = density.to_reduced_units()
        # if the density unit involves a mole, convert to number of beads
        if density.check("[substance]"):
            return (density * self.ureg.avogadro_constant).to_reduced_units().magnitude
        if not density.check("[dimensionless]"):
            raise ValueError(
                f"Expected dimensionless bead density after unit reduction, got {density}"
            )
        return density.magnitude

    def get_base_distance_units(self) -> pint.Quantity:
        return self.get("distance_units")

    def get_entanglement_density(self, g_e: pint.Quantity | None = None) -> float:
        """
        Returns the number of entanglements per unit volume of this particular parameter set.

        Parameters:
        - g_e: the entanglement modulus
        """
        if g_e is None:
            g_e = self.get("Ge")

        entanglement_density = g_e / (self.get("kb") * self.get("T"))
        return (entanglement_density * self.get("distance_units") ** 3).to("").magnitude

    def get_gamma_conversion_factor(self) -> Quantity:
        """
        Returns the conversion factor for shear modulus from the gamma factors
        used in the force balance method to MPa.

        Apply as:

        .. code-block:: python

            shear_modulus = gamma_conversion_factor * sum(gamma_factors) / universe.get_volume()

        where `gamma_factors` are the gamma factors calculated from the force balance method,
        using the appropriate `b02`, which can be obtained from the parameters as such:

        .. code-block:: python

            b02 = params.get("R02").to(params.get("distance_units") ** 2).magnitude
        """
        kbt = self.get("T") * self.get("kb")
        gamma_conversion_factor = (kbt / ((self.get("distance_units")) ** 3)).to("MPa")
        return gamma_conversion_factor  # type: ignore

    def get_fb_stress_conversion(self) -> float:
        return (self.get_kappa() / (1 * self.get("distance_units"))).to("MPa").magnitude

    def __getattr__(self, name: str):
        if name.startswith("get_"):

            def method(*args, **kwargs):
                return self.get(name[4:])

            return method
        raise AttributeError(f"'Parameters' object has no attribute '{name}'")


def assemble_gaussian_parameters_from_kuhn(
    ureg: UnitRegistry,
    kuhn_length: Quantity,
    kuhn_mass: Quantity,
    density: Quantity,
    entanglement_modulus: Quantity,
    characteristic_ratio: Quantity,
    temperature: Quantity | None = None,
    name: str = "",
) -> Parameters:
    """
    Assembles a Parameters object from Kuhn length, mass, density, entanglement modulus, and an optional temperature.

    Parameters:
    - ureg (UnitRegistry): A Pint UnitRegistry instance for unit conversion.
    - kuhn_length (Quantity): The Kuhn length of the polymer chain.
    - kuhn_mass (Quantity): The Kuhn mass of the polymer chain.
    - density (Quantity): The density of the polymer solution.
    - entanglement_modulus (Quantity): The entanglement modulus of the polymer.
    - characteristic_ratio (Quantity): The characteristic ratio of the polymer.
    - temperature (Quantity, optional): The temperature of the polymer solution. Defaults to 298 Kelvin.
    - name (str, optional): An optional name for this set of parameters. Defaults to an empty string.

    Returns:
    - Parameters: A Parameters object containing the calculated parameters.

    Raises:
    - ValueError: If any input quantity has incompatible physical dimensions.
    """
    alpha = 3 * math.pi / 8.0
    if not kuhn_length.check("[length]"):
        raise ValueError(
            f"Parameter 'kuhn_length' must have dimensions [length], got {kuhn_length}"
        )
    if not kuhn_mass.check("[mass]/[substance]"):
        raise ValueError(
            f"Parameter 'kuhn_mass' must have dimensions [mass]/[substance], got {kuhn_mass}"
        )
    if not density.check("[mass]/[volume]"):
        raise ValueError(
            f"Parameter 'density' must have dimensions [mass]/[volume], got {density}"
        )
    if not entanglement_modulus.check("[pressure]"):
        raise ValueError(
            f"Parameter 'entanglement_modulus' must have dimensions [pressure], got {entanglement_modulus}"
        )
    if not characteristic_ratio.check(""):
        raise ValueError(
            f"Parameter 'characteristic_ratio' must be dimensionless, got {characteristic_ratio}"
        )
    return Parameters(
        {
            "R02": alpha * ((kuhn_length / alpha) ** 2),
            "Mw": kuhn_mass / alpha,
            "<b>": kuhn_length / alpha,
            "<b^2>": alpha * ((kuhn_length / alpha) ** 2),
            "T": temperature if temperature is not None else 298 * ureg.kelvin,
            "kb": (1 * ureg.boltzmann_constant).to("joule / kelvin"),
            "distance_units": 1 * ureg.nanometer,
            "rho": density,
            "Ge": entanglement_modulus,
            "C_inf": characteristic_ratio,
        },
        ureg,
        name,
    )


def get_parameters_for_polymer(
    polymer_name: str, parameter_type: ParameterType
) -> Parameters:
    """
    Returns a Parameters object for the specified polymer and parameter type.
    """
    if parameter_type == ParameterType.GAUSSIAN:
        return get_gaussian_parameters_for_polymer(polymer_name)
    elif parameter_type == ParameterType.KG_LJ:
        return get_kg_lj_parameters_for_polymer(polymer_name)
    elif parameter_type == ParameterType.KUHN:
        return get_kuhn_parameters_for_polymer(polymer_name)
    else:
        raise ValueError(f"Unsupported parameter type: {parameter_type}")


def get_kg_lj_parameters_for_polymer(polymer_name: str) -> Parameters:
    """
    Returns a Parameters object containing
    the parameters for a Kremer-Grest model with Lennard-Jones units
    for the specified polymer.
    """
    unit_style_factory = UnitStyleFactory()
    unit_style = unit_style_factory.get_unit_style("lj", polymer=polymer_name)
    ureg = unit_style.get_underlying_unit_registry()

    row = _get_relevant_everaers_row(polymer_name)

    bead_mass = row["Mb"] * ureg("g/mol")

    # Sigma must be a unit of its own, for `.to(distance_units)` to convert to it
    sigma_in_nm = unit_style.distance.to("nanometer").magnitude
    ureg.define(f"lj_sigma = {sigma_in_nm} * nanometer")
    sigma = 1 * ureg.lj_sigma

    return Parameters(
        {
            "distance_units": sigma,
            "Mw": bead_mass,
            "<b>": 0.975 * sigma,
            "<b^2>": (
                row["R_to_2_over_M_c"] * ureg("angstrom^2 * mol / g") * bead_mass
            ).to(sigma**2),
            "rho": unit_style.density,
            "T": row["T_ref"] * ureg.kelvin,
            "kb": unit_style.kb,
            "Ge": row["G_e"] * ureg.megapascal,
            "C_inf": row["C_inf"] * ureg(""),
        },
        ureg,
        name=f"kg-lj-{polymer_name}",
    )


def get_kuhn_parameters_for_polymer(
    polymer_name: str, ureg: UnitRegistry | None = None
) -> Parameters:
    """
    Returns a Parameters object containing
    the parameters for a Kuhn segment model
    for the specified polymer.
    """
    if ureg is None:
        ureg = UnitRegistry()

    row = _get_relevant_everaers_row(polymer_name)

    density = row["rho_bulk"] * ureg("g/cm^3")  # kg/cm^3
    temperature = row["T_ref"] * ureg("K")  # Kelvin
    ge_1 = row["G_e"] * ureg("MPa")  # MPa
    kuhn_length = row["l_K"] * ureg("angstrom")  # °A
    kuhn_bead_mass = row["M_k"] * ureg("g/mol")  # kg/mol
    characteristic_ratio = row["C_inf"] * ureg("")

    return Parameters(
        {
            "Mw": kuhn_bead_mass,
            "<b>": kuhn_length.to("nm"),
            "<b^2>": (
                row["R_to_2_over_M_c"] * ureg("angstrom^2 * mol / g") * kuhn_bead_mass
            ).to("nm^2"),
            "rho": density,
            "T": temperature,
            "Ge": ge_1,
            "C_inf": characteristic_ratio,
            "distance_units": 1 * ureg.nanometer,
        },
        ureg,
        name=f"kuhn-si-{polymer_name}",
    )


def get_gaussian_parameters_for_polymer(
    polymer_name: str, ureg: UnitRegistry | None = None
) -> Parameters:
    """
    Returns a Parameters object containing
    the parameters for a Gaussian chain model,
    (the ideal bead-spring polymer chain model)
    for the specified polymer.
    """
    if ureg is None:
        ureg = UnitRegistry()

    row = _get_relevant_everaers_row(polymer_name)

    density = row["rho_bulk"] * ureg("g/cm^3")  # kg/cm^3
    # rng.uniform(0.7, 1.5, 1)[0] * ureg("kg/cm^3")  # kg/cm^3
    temperature = row["T_ref"] * ureg("K")  # Kelvin
    ge_1 = row["G_e"] * ureg("MPa")  # MPa
    kuhn_length = row["l_K"] * ureg("angstrom")  # °A
    kuhn_bead_mass = row["M_k"] * ureg("g/mol")  # kg/mol
    characteristic_ratio = row["C_inf"] * ureg("")

    return assemble_gaussian_parameters_from_kuhn(
        ureg,
        kuhn_length=kuhn_length.to("nm"),  # type: ignore
        kuhn_mass=kuhn_bead_mass,
        density=density,
        entanglement_modulus=ge_1,
        characteristic_ratio=characteristic_ratio,
        temperature=temperature,
        name=f"si-{polymer_name}",
    )


def get_supported_polymer_names() -> list[str]:
    """
    Returns a list of supported polymer names based on the Everaers et al. data.
    """
    from .polymer_data import get_available_polymers

    # Convert to the format used by this module
    available_polymers = get_available_polymers()
    return [
        "".join(filter(str.isalnum, str(name))).lower() for name in available_polymers
    ]


def _get_relevant_everaers_row(polymer_name: str) -> dict:
    """
    Returns the relevant row from the Everaers et al. data for the specified polymer name.
    """
    from .polymer_data import get_polymer_by_name

    return get_polymer_by_name(polymer_name).to_dict()
