import numpy as np
from gas import calc_velocity, calc_pressure, calc_sound_speed, conserve


def minmod(a, b):
    if a * b > 0:
        if (abs(a) < abs(b)):
            return a
        return b
    elif a * b <= 0:
        return 0

def physical_flux(density, momentum, energy, gas_gamma=None):
    mass_flux = momentum 
    velocity = calc_velocity(density, momentum)
    pressure = calc_pressure(density, momentum, energy, gas_gamma)
    momentum_flux = momentum * velocity + pressure
    energy_flux = velocity * (energy + pressure)

    return mass_flux, momentum_flux, energy_flux


def wave_speed(density, momentum, energy, gas_gamma=None):
    velocity = calc_velocity(density, momentum)
    pressure = calc_pressure(density, momentum, energy, gas_gamma)
    sound_speed = calc_sound_speed(density, pressure, gas_gamma)

    return abs(velocity) + sound_speed


def rusanov(left, right, gamma_left=None, gamma_right=None):
    flux_left = physical_flux(left[0], left[1], left[2], gamma_left) 
    flux_right = physical_flux(right[0], right[1], right[2], gamma_right)
    s = max(wave_speed(*left, gamma_left), wave_speed(*right, gamma_right))

    mass = 0.5 * (flux_left[0] + flux_right[0]) - 0.5 * s * (right[0] - left[0])
    momentum = 0.5 * (flux_left[1] + flux_right[1]) - 0.5 * s * (right[1] - left[1])
    energy = 0.5 * (flux_left[2] + flux_right[2]) - 0.5 * s * (right[2] - left[2])
    
    return mass, momentum, energy



def slopes(q):

    slopes = np.zeros(len(q))

    for i in range(1, len(q)-1):
        slopes[i] = minmod(q[i] - q[i-1], q[i+1] - q[i])

    return slopes
        

        
def timestep(density, momentum, energy, dx, cfl=0.5, gamma=None, last=None, length=None):

    if last is None:
        last = len(density) - 1
    if length is None:
        length = dx

    a = 0

    for i in range(last + 1):
        gas_gamma = None if gamma is None else gamma[i]
        a = max(a, wave_speed(density[i], momentum[i], energy[i], gas_gamma))

    dt = cfl * min(dx, length) / a
    return dt




def update(density, momentum, energy, dx, dt, last=None, wall_speed=0.0, gamma=None, length=None):

    n = len(density)
    if last is None:
        last = n - 1
    if length is None:
        length = dx

    velocity = np.zeros(n)
    pressure = np.zeros(n)
    for i in range(last + 1):
        gas_gamma = None if gamma is None else gamma[i]
        velocity[i] = calc_velocity(density[i], momentum[i])
        pressure[i] = calc_pressure(density[i], momentum[i], energy[i], gas_gamma)

    gas = slice(0, last + 1)
    d_slopes = slopes(density[gas])
    v_slopes = slopes(velocity[gas])
    p_slopes = slopes(pressure[gas])

    mass_flux = np.zeros(n + 1)
    momentum_flux = np.zeros(n + 1)
    energy_flux = np.zeros(n + 1)

    for i in range(last):
        gamma_left = None if gamma is None else gamma[i]
        gamma_right = None if gamma is None else gamma[i + 1]
        left = conserve(
            density[i] + 0.5 * d_slopes[i],
            velocity[i] + 0.5 * v_slopes[i],
            pressure[i] + 0.5 * p_slopes[i],
            gamma_left,
        )
        right = conserve(
            density[i + 1] - 0.5 * d_slopes[i + 1],
            velocity[i + 1] - 0.5 * v_slopes[i + 1],
            pressure[i + 1] - 0.5 * p_slopes[i + 1],
            gamma_right,
        )
        mass_flux[i + 1], momentum_flux[i + 1], energy_flux[i + 1] = rusanov(left, right, gamma_left, gamma_right)

    mass_flux[0] = 0.0
    momentum_flux[0] = pressure[0]
    energy_flux[0] = 0.0
    mass_flux[last + 1] = 0.0
    momentum_flux[last + 1] = pressure[last]
    energy_flux[last + 1] = pressure[last] * wall_speed

    new_density = density.copy()
    new_momentum = momentum.copy()
    new_energy = energy.copy()
    for i in range(last):
        new_density[i] = density[i] - dt / dx * (mass_flux[i + 1] - mass_flux[i])
        new_momentum[i] = momentum[i] - dt / dx * (momentum_flux[i + 1] - momentum_flux[i])
        new_energy[i] = energy[i] - dt / dx * (energy_flux[i + 1] - energy_flux[i])

    length_new = length + wall_speed * dt
    new_density[last] = (density[last] * length - dt * (mass_flux[last + 1] - mass_flux[last])) / length_new
    new_momentum[last] = (momentum[last] * length - dt * (momentum_flux[last + 1] - momentum_flux[last])) / length_new
    new_energy[last] = (energy[last] * length - dt * (energy_flux[last + 1] - energy_flux[last])) / length_new

    return new_density, new_momentum, new_energy


def face(x_p, dx, fraction=0.5):
    """Index and length of the gas cell that ends on the projectile.

    h is how far the projectile has entered the cell it sits in. A sliver
    shorter than fraction*dx is folded into the cell behind it, so the
    length stays between dx and dx + fraction*dx. Otherwise the last cell
    is the partial one, and its length is h.
    """
    m = int(x_p / dx)
    h = x_p - m * dx
    if h < fraction * dx:
        return m - 1, dx + h
    return m, h



if __name__ == "__main__":
    import matplotlib.pyplot as plt

    n = 200
    length = 1.0
    dx = length / n
    x = (np.arange(n) + 0.5) * dx

    density = np.ones(n)
    velocity = np.zeros(n)
    pressure = np.ones(n)
    right = x >= 0.5
    density[right] = 0.125
    pressure[right] = 0.1

    momentum = np.zeros(n)
    energy = np.zeros(n)
    for i in range(n):
        _, momentum[i], energy[i] = conserve(density[i], velocity[i], pressure[i])

    t = 0.0
    t_end = 0.2
    while t < t_end:
        dt = timestep(density, momentum, energy, dx)
        if t + dt > t_end:
            dt = t_end - t
        density, momentum, energy = update(density, momentum, energy, dx, dt)
        t += dt

    for i in range(n):
        velocity[i] = calc_velocity(density[i], momentum[i])
        pressure[i] = calc_pressure(density[i], momentum[i], energy[i])

    middle = (x > 0.7) & (x < 0.8)
    print(f"t = {t:.3f}")
    print(f"middle pressure = {pressure[middle].mean():.3f}")

    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(7, 8), constrained_layout=True)
    axes[0].plot(x, density)
    axes[0].set_ylabel("density")
    axes[1].plot(x, velocity)
    axes[1].set_ylabel("velocity")
    axes[2].plot(x, pressure)
    axes[2].set_ylabel("pressure")
    axes[2].set_xlabel("x")
    fig.suptitle("Sod shock tube, t = 0.2")
    plt.show()
