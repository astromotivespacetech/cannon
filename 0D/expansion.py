import numpy as np


def pressure(travel, burnout_travel, burnout_pressure, chamber_length, gamma):
    """The pressure after charge burnout, p = pBc * ((xc + l) / (x + l))**gamma.

    travel is x, burnout_travel is xc, and burnout_pressure is the pressure at
    the instant the web reaches zero. chamber_length is l. gamma is the ratio
    of specific heats.

    This is an isentropic expansion of the ideal gas left in the bore. The
    Lagrange ratios do not change with travel, so the same power applies
    whether burnout_pressure is the breech pressure, the base pressure, or
    the space-mean pressure. At x = xc the result is the burnout pressure.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.141)"""

    x = travel
    xc = burnout_travel
    pB = burnout_pressure
    l = chamber_length
    y = gamma

    return pB * ((xc + l) / (x + l))**y


def expansion_velocity(travel, burnout_travel, burnout_velocity, chamber_length, force, charge_mass, projectile_mass, gamma):
    """The projectile velocity after charge burnout.

    With r = (xc + l) / (x + l),

    V^2 = Vc^2 + (force * c / (w1 + c/3)) * (2 / (gamma - 1)) * (1 - r**(gamma - 1)).

    travel is x, burnout_travel is xc, and burnout_velocity is Vc.
    chamber_length is l. force is the propellant force, charge_mass is c,
    and projectile_mass is w1. gamma is the ratio of specific heats.

    The added term is the work done on the projectile and the gas from xc
    to x, with the gas kinetic energy counted as c/3. At x = xc, r = 1 and
    the velocity is Vc. For the book's imperial data, pass the force
    multiplied by g = 32.2 ft/s^2 so it is in ft^2/s^2, and pass Vc in ft/s.
    x and l may stay in inches, because r is dimensionless.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.147, 3.150)"""

    x = travel
    xc = burnout_travel
    vc = burnout_velocity
    l = chamber_length
    F = force
    c = charge_mass
    w1 = projectile_mass
    y = gamma

    r = (xc + l) / (x + l)

    return np.sqrt(vc*vc + (F * c / (w1 + c/3)) * (2 / (y-1)) * (1 - r**(y-1)))


if __name__ == "__main__":
    from lagrange import chamber_length

    # Problem 5. British 14-inch Mark VII, after burnout. gamma = 1.248.
    # The book lists the burnout state. It does not list the muzzle state.
    g = 32.2 # ft/s^2
    bore_area = 3.141592653589793 * 7**2 # in^2
    charge_mass = 338.25 # lbm
    projectile_mass = 1590 # lbm
    force = 366246 * g # ft^2/s^2
    gamma = 1.248
    l = chamber_length(22000, charge_mass, 0.0567, bore_area)
    xc = 293.7 # in
    p_c = 25080 # psi
    v_c = 2128 # ft/s
    x_muzzle = 515.68 # in

    p_burnout = pressure(xc, xc, p_c, l, gamma)
    v_burnout = expansion_velocity(xc, xc, v_c, l, force, charge_mass, projectile_mass, gamma)
    p_muzzle = pressure(x_muzzle, xc, p_c, l, gamma)
    v_muzzle = expansion_velocity(x_muzzle, xc, v_c, l, force, charge_mass, projectile_mass, gamma)

    rows = (
        ("burnout breech pressure, psi", f"{p_burnout:.0f}", "25080"),
        ("burnout velocity, ft/s", f"{v_burnout:.0f}", "2128"),
        ("muzzle breech pressure, psi", f"{p_muzzle:.0f}", "-"),
        ("muzzle velocity, ft/s", f"{v_muzzle:.0f}", "-"),
    )
    print(f"{'':<32} {'computed':>10} {'book':>10}")
    for name, computed, book in rows:
        print(f"{name:<32} {computed:>10} {book:>10}")
