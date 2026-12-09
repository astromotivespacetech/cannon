import numpy as np

R_UNIVERSAL = 8.314 # J/(mol·K)
AIR_GAMMA = 1.4
AIR_MOLAR_MASS = 0.029 # kg/mol
AIR_GAS_CONSTANT = R_UNIVERSAL / AIR_MOLAR_MASS
gamma = AIR_GAMMA


def bore_fill(kind):
    if kind == "air":
        # Room-temperature air, about 1 atm.
        return 1.2, 0.0, 1e5
    if kind == "evacuated":
        # Trace of the same air. Density has to stay positive because the
        # solver divides by it; this is about 0.008% of an atmosphere.
        return 1.0e-4, 0.0, 8.4
    raise ValueError(f"unknown bore fill: {kind}")


def calc_velocity(density, momentum):
    return momentum / density

def calc_pressure(density, momentum, energy, gas_gamma=None):
    if gas_gamma is None:
        gas_gamma = gamma
    return (gas_gamma - 1) * (energy - momentum**2 / (2 * density))

def calc_sound_speed(density, pressure, gas_gamma=None):
    if gas_gamma is None:
        gas_gamma = gamma
    return np.sqrt(gas_gamma * pressure / density)

def conserve(density, velocity, pressure, gas_gamma=None):
    if gas_gamma is None:
        gas_gamma = gamma
    momentum = density * velocity
    energy = pressure / (gas_gamma - 1) + 0.5 * density * velocity**2
    return density, momentum, energy

if __name__ == "__main__":

    # still cell check 
    print("--------------------------------")
    print("Still cell check:")
    print("--------------------------------")

    density = 1.0 # air placeholder 
    velocity = 0.0 # no movement placeholder
    pressure = 1e5 # 100 kPa placeholder

    print(f"Density: {density}, Velocity: {velocity}, Pressure: {pressure}")

    density, momentum, energy = conserve(density, velocity, pressure)

    print(f"Density: {density}, Momentum: {momentum}, Energy: {energy}")
    
    velocity = calc_velocity(density, momentum)
    print(f"Velocity: {velocity}")

    pressure = calc_pressure(density, momentum, energy)
    print(f"Pressure: {pressure}")

    sound_speed = calc_sound_speed(density, pressure)
    print(f"Sound Speed: {sound_speed}")


    # moving cell check
    print("--------------------------------")
    print("Moving cell check:")
    print("--------------------------------")

    density = 1.2 # air placeholder 
    velocity = 100.0 # 100 m/s placeholder
    pressure = 101325 # 100 kPa placeholder

    print(f"Density: {density}, Velocity: {velocity}, Pressure: {pressure}")

    density, momentum, energy = conserve(density, velocity, pressure)

    print(f"Density: {density}, Momentum: {momentum}, Energy: {energy}")

    velocity = calc_velocity(density, momentum)
    print(f"Velocity: {velocity}")
    
    pressure = calc_pressure(density, momentum, energy)
    print(f"Pressure: {pressure}")

    sound_speed = calc_sound_speed(density, pressure)
    print(f"Sound Speed: {sound_speed}")
    print("--------------------------------")
    
    
