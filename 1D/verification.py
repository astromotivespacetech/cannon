import numpy as np
import matplotlib.pyplot as plt
from gas import calc_velocity, calc_pressure, conserve
from muscl import timestep, update


def shock_tube(left, right, t_end, n=200):
    length = 1.0
    dx = length / n
    x = (np.arange(n) + 0.5) * dx

    density = np.empty(n)
    velocity = np.empty(n)
    pressure = np.empty(n)
    right_of_diaphragm = x >= 0.5
    for i in range(n):
        state = right if right_of_diaphragm[i] else left
        density[i], velocity[i], pressure[i] = state

    momentum = np.zeros(n)
    energy = np.zeros(n)
    for i in range(n):
        _, momentum[i], energy[i] = conserve(density[i], velocity[i], pressure[i])

    t = 0.0
    while t < t_end:
        dt = timestep(density, momentum, energy, dx)
        if t + dt > t_end:
            dt = t_end - t
        density, momentum, energy = update(density, momentum, energy, dx, dt)
        t += dt

    for i in range(n):
        velocity[i] = calc_velocity(density[i], momentum[i])
        pressure[i] = calc_pressure(density[i], momentum[i], energy[i])
    return x, density, velocity, pressure


def mean_between(x, values, lo, hi):
    window = (x > lo) & (x < hi)
    return float(values[window].mean())


def report(name, rows):
    print(name)
    print(f"  {'quantity':<22} {'known':>12} {'solver':>12}")
    for label, known, solver in rows:
        print(f"  {label:<22} {known:12.5f} {solver:12.5f}")
    print()


if __name__ == "__main__":
    # Sod, t = 0.2. The flat region between the contact (x = 0.685)
    # and the shock (x = 0.850) is the post-shock state.
    # The flat region between the rarefaction tail (x = 0.486)
    # and the contact is the post-rarefaction state.
    x, density, velocity, pressure = shock_tube(
        left=(1.0, 0.0, 1.0),
        right=(0.125, 0.0, 0.1),
        t_end=0.2,
    )
    report("Sod shock tube, t = 0.2", (
        ("post-shock density", 0.26557, mean_between(x, density, 0.70, 0.80)),
        ("post-shock velocity", 0.92745, mean_between(x, velocity, 0.70, 0.80)),
        ("post-shock pressure", 0.30313, mean_between(x, pressure, 0.70, 0.80)),
        ("post-rarefaction density", 0.42632, mean_between(x, density, 0.52, 0.65)),
    ))
    sod = (x, density, velocity, pressure)

    # Einfeldt, t = 0.15. Two rarefactions leave a near-vacuum
    # between x = 0.448 and x = 0.552. Velocity there is 0.
    x, density, velocity, pressure = shock_tube(
        left=(1.0, -2.0, 0.4),
        right=(1.0, 2.0, 0.4),
        t_end=0.15,
    )
    report("Einfeldt rarefaction, t = 0.15", (
        ("center density", 0.02185, mean_between(x, density, 0.48, 0.52)),
        ("center velocity", 0.0, mean_between(x, velocity, 0.48, 0.52)),
        ("center pressure", 0.00189, mean_between(x, pressure, 0.48, 0.52)),
    ))
    print(f"  lowest density {density.min():.5f}")
    print(f"  lowest pressure {pressure.min():.5f}")

    fig, axes = plt.subplots(3, 2, sharex=True, figsize=(10, 8), constrained_layout=True)
    for column, (name, result) in enumerate((
        ("Sod, t = 0.2", sod),
        ("Einfeldt, t = 0.15", (x, density, velocity, pressure)),
    )):
        xs, rho, u, p = result
        axes[0, column].plot(xs, rho)
        axes[1, column].plot(xs, u)
        axes[2, column].plot(xs, p)
        axes[0, column].set_title(name)
    axes[0, 0].set_ylabel("density")
    axes[1, 0].set_ylabel("velocity")
    axes[2, 0].set_ylabel("pressure")
    axes[2, 0].set_xlabel("x")
    axes[2, 1].set_xlabel("x")
    plt.show()
