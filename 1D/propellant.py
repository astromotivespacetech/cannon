import numpy as np
from gas import R_UNIVERSAL, AIR_GAMMA, AIR_GAS_CONSTANT


def constant_gamma(value):
    def gamma(density, momentum, energy):
        return value
    return gamma


def energy_gamma(density, momentum, energy):
    # Room-temperature air, about 2.1e5 J/kg, stays at 1.4. The flame
    # energy of this powder, 4e6 J/kg, is 1.25. Hotter gas moves toward 1.20.
    if density <= 0.0:
        return 1.25
    kinetic = momentum**2 / (2.0 * density)
    internal = max(energy - kinetic, 0.0) / density
    cold = 2.1e5
    flame = 4.0e6
    if internal <= cold:
        return 1.4
    if internal >= flame:
        extra = (internal - flame) / flame
        return max(1.20, 1.25 - 0.05 * extra)
    x = (internal - cold) / (flame - cold)
    return 1.4 + (1.25 - 1.4) * x


def constant_rate(kg_per_s):
    """A burn rate that returns the same mass per second on every call.

    kg_per_s is that rate. pressure and web_fraction match linear_burn so
    release can call either function the same way. Both are ignored.
    """
    def rate(pressure, web_fraction):
        return kg_per_s
    return rate


def linear_burn(charge_mass, web, burn_coefficient, form_factor):
    """The mass rate from the linear burn law, kilograms per second.

    charge_mass is c, web is D, burn_coefficient is beta, and form_factor
    is theta. pressure and web_fraction are the breech pressure and the
    remaining web fraction at the call.
    """
    def rate(pressure, web_fraction):
        f = web_fraction
        theta = form_factor
        return charge_mass * (1 - theta + 2 * theta * f) * burn_coefficient * pressure / web
    rate.web = web 
    rate.burn_coefficient = burn_coefficient
    return rate


def _build(name, burn_rate, molar_mass, temperature, gamma, from_state):
    gas_constant = R_UNIVERSAL / molar_mass
    flame_gamma = 1.25
    specific_energy = 0.0
    for _ in range(12):
        specific_energy = gas_constant / (flame_gamma - 1.0) * temperature
        flame_gamma = gamma(1.0, 0.0, specific_energy)
    return {
        "name": name,
        "burn_rate": burn_rate,
        "molar_mass": molar_mass,
        "gas_constant": gas_constant,
        "temperature": temperature,
        "gamma": gamma,
        "flame_gamma": flame_gamma,
        "specific_energy": specific_energy,
        "from_state": from_state,
    }


PROPELLANTS = {
    "single_base": _build("single_base", constant_rate(0.2), 0.025, 3000.0, constant_gamma(1.25), False),
    "energy_dependent": _build("energy_dependent", constant_rate(0.2), 0.025, 3000.0, energy_gamma, True),
    "p5": _build(
        "p5",
        linear_burn(153.427, 0.00635, 1.2194e-9, 1.0),
        0.02346, 3090.0, constant_gamma(1.248), False,
    ),
}


def choose(name):
    if name not in PROPELLANTS:
        known = ", ".join(PROPELLANTS)
        raise ValueError(f"unknown propellant: {name}. Choose from {known}.")
    return PROPELLANTS[name]


def release(propellant, density, momentum, energy, gamma, gas_constant, dx, area, dt, remaining, pressure=0.0, web_fraction=1.0, chamber_last=0):
    added = min(remaining, propellant["burn_rate"](pressure, web_fraction) * dt)
    volume = area * dx
    share = added / (chamber_last + 1)
    for i in range(chamber_last + 1):
        old_mass = density[i] * volume
        density[i] = density[i] + share / volume
        energy[i] = energy[i] + share * propellant["specific_energy"] / volume
        new_mass = old_mass + share
        if new_mass > 0.0 and not propellant["from_state"]:
            cv_cell = gas_constant[i] / (gamma[i] - 1.0)
            cv_products = propellant["gas_constant"] / (propellant["flame_gamma"] - 1.0)
            cv = (old_mass * cv_cell + share * cv_products) / new_mass
            gas_constant[i] = (old_mass * gas_constant[i] + share * propellant["gas_constant"]) / new_mass
            gamma[i] = 1.0 + gas_constant[i] / cv
        elif propellant["from_state"]:
            gamma[i] = propellant["gamma"](density[i], momentum[i], energy[i])
    remaining = remaining - added


    coefficient = getattr(propellant["burn_rate"], "burn_coefficient", None)
    
    if coefficient is not None and web_fraction > 0.0:
        web_fraction = web_fraction - coefficient * pressure / propellant["burn_rate"].web * dt
        if web_fraction < 0.0:
            web_fraction = 0.0

    return density, momentum, energy, gamma, gas_constant, remaining, web_fraction


def refresh_gamma(propellant, density, momentum, energy, gamma, last):
    if not propellant["from_state"]:
        return gamma
    for i in range(last + 1):
        gamma[i] = propellant["gamma"](density[i], momentum[i], energy[i])
    return gamma


if __name__ == "__main__":
    powder = choose("single_base")
    density = np.zeros(1)
    momentum = np.zeros(1)
    energy = np.zeros(1)
    gamma = np.array([AIR_GAMMA])
    gas_constant = np.array([AIR_GAS_CONSTANT])
    density, momentum, energy, gamma, gas_constant, remaining, web_fraction = release(
        powder, density, momentum, energy, gamma, gas_constant, 0.1, 0.01, 0.1, 1.0
    )
    print(powder["name"], powder["flame_gamma"], powder["specific_energy"])
    print(density[0], energy[0], gamma[0], remaining, web_fraction)
