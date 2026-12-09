import numpy as np


def chamber_volume(d, l):
    return np.pi * (d/2)**2 * l

def chamber_pressure(v, mol, r, t):
    return mol * r * t / v


if __name__ == "__main__":
    # Universal gas constant, not a property of the powder.
    # psi·in³ / (lb-mol·°R), with temperature in degrees Rankine.
    r = 18544.0

    # Ballpark single-base smokeless powder after it has burned.
    # Molar mass is the average for the product gas. Flame temperature
    # is a closed-bomb value, 3000 K = 5400 °R.
    molar_mass = 25.0  # lb/lb-mol
    temperature = 5400.0  # °R

    # A chamber packed with grains, not the density of a solid grain
    # (about 1.6 g/cm³). 1 g/cm³ = 0.036127 lb/in³.
    fill_density = 0.9 * 0.036127  # lb/in³

    d = 2.0  # in
    length = 4.0  # in
    volume = chamber_volume(d, length)
    mass = fill_density * volume
    moles = mass / molar_mass
    pressure = chamber_pressure(volume, moles, r, temperature)

    print(f"volume {volume:.2f} in^3")
    print(f"mass {mass:.3f} lb")
    print(f"moles {moles:.5f} lb-mol")
    print(f"pressure {pressure:,.0f} psi")



