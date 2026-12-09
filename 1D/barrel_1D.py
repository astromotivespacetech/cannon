import numpy as np
from muscl import timestep, update, face
from propellant import choose, release, refresh_gamma
from gas import bore_fill, calc_pressure, conserve, AIR_GAMMA, AIR_GAS_CONSTANT


def progress(fraction, width=40):
    """Overwrite one terminal line with a bar for a fraction from 0 to 1."""
    fraction = min(max(fraction, 0.0), 1.0)
    filled = int(width * fraction)
    if filled == getattr(progress, "filled", -1) and fraction < 1.0:
        return
    progress.filled = filled
    bar = "#" * filled + "-" * (width - filled)
    print(f"\r[{bar}] {100 * fraction:5.1f}%", end="", flush=True)


def open_cells(last, opened, density, momentum, energy, gamma, gas_constant):
    """Copy the live cell into any cell that just unfolded.

    opened is the highest index that already holds bore gas. A cell at or
    behind that index is left alone.
    """
    if last <= opened:
        return opened
    for i in range(opened + 1, last + 1):
        density[i] = density[opened]
        momentum[i] = momentum[opened]
        energy[i] = energy[opened]
        gamma[i] = gamma[opened]
        gas_constant[i] = gas_constant[opened]
    return last


if __name__ == "__main__":

    length = 15.74 # meters
    n = 600 # number of cells
    dx = length / n # meters
    diameter = 0.3556 # meters
    area = np.pi * (diameter / 2)**2 # meters^2
    remaining = 153.427 # kg
    t_end = 0.1 # s
    t = 0 # s

    fill = "evacuated" # "air" or "evacuated"
    powder = choose("p5") # "single_base" or "energy_dependent"
    rho0, u0, p0 = bore_fill(fill)

    x_p = 2.646 # meters
    v_p = 0.0 # meters/s
    m_p = 721.2 # kg
    p_out = 0 # pressure on the nose of the shot
    web_fraction = 0.999

    density = np.zeros(n)
    momentum = np.zeros(n)
    energy = np.zeros(n)
    gamma = np.full(n, AIR_GAMMA)
    gas_constant = np.full(n, AIR_GAS_CONSTANT)

    for i in range(n):
        density[i], momentum[i], energy[i] = conserve(rho0, u0, p0)
    x = np.linspace(0, length, n) # meters

    times = []
    positions = []
    velocities = []
    breech = []
    base = []

    def record():
        times.append(t)
        positions.append(x_p)
        velocities.append(v_p)
        breech.append(p_breech)
        base.append(p_base)

    x_start = x_p
    last, cell_length = face(x_p, dx)
    chamber_last = last
    opened = last

    burned = remaining * (1.0 - web_fraction * web_fraction)
    remaining = remaining - burned
    column = chamber_last * dx + cell_length
    rho = burned / (area * column)
    pressure = (powder["flame_gamma"] - 1.0) * rho * powder["specific_energy"]
    for i in range(chamber_last + 1):
        density[i], momentum[i], energy[i] = conserve(rho, 0.0, pressure, powder["flame_gamma"])
        gamma[i] = powder["flame_gamma"]
        gas_constant[i] = powder["gas_constant"]

    p_breech = calc_pressure(density[0], momentum[0], energy[0], gamma[0])
    p_base = calc_pressure(density[last], momentum[last], energy[last], gamma[last])
    record()
    progress(0.0)

    while t < t_end and x_p < length:
        last, cell_length = face(x_p, dx)
        opened = open_cells(last, opened, density, momentum, energy, gamma, gas_constant)

        dt = timestep(density, momentum, energy, dx, gamma=gamma, last=last, length=cell_length)
        if t + dt > t_end:
            dt = t_end - t
        m = int(x_p / dx)
        h = x_p - m * dx
        if h < 0.5 * dx:
            x_stop = m * dx + 0.5 * dx
        else:
            x_stop = (m + 1) * dx + 0.5 * dx
        room = x_stop - x_p
        clipped = v_p > 0.0 and room > 0.0 and v_p * dt > room
        if clipped:
            dt = room / v_p

        p_breech = calc_pressure(density[0], momentum[0], energy[0], gamma[0])
        density, momentum, energy, gamma, gas_constant, remaining, web_fraction = release(
            powder, density, momentum, energy, gamma, gas_constant, dx, area, dt, remaining,
            p_breech, web_fraction, chamber_last,
        )
        gamma = refresh_gamma(powder, density, momentum, energy, gamma, last)
        advance = v_p * dt
        density, momentum, energy = update(
            density, momentum, energy, dx, dt, last, v_p, gamma, cell_length,
        )
        p_base = calc_pressure(density[last], momentum[last], energy[last], gamma[last])
        v_p = v_p + (p_base - p_out) * area / m_p * dt
        if clipped:
            x_p = x_stop
        else:
            x_p = x_p + advance
        t += dt
        record()
        fraction = max(t / t_end, (x_p - x_start) / (length - x_start))
        progress(fraction)

    progress(1.0)
    print()
    np.savez(
        "barrel_run.npz",
        times=np.array(times),
        x=x,
        projectile=np.array(positions),
        velocity=np.array(velocities),
        breech=np.array(breech),
        base=np.array(base),
    )
    print(powder["name"], "flame gamma", round(powder["flame_gamma"], 3), "specific energy", round(powder["specific_energy"]))
    print(f"computed {len(times)} steps")
    print("wrote barrel_run.npz")
