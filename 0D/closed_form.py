from lagrange import *
from burning import *
from expansion import *



def burning_state(web_fraction, chamber_length, central_ballistic_parameter, pressure_factor, form_factor, bore_area, web, burn_coefficient, charge_mass, projectile_mass, g):
    """One station while the web remains.

    The return is web fraction, fraction burned, travel, velocity, breech
    pressure, base pressure, and space-mean pressure. The web fraction is
    the input. chamber_length l, central_ballistic_parameter M, and
    pressure_factor Q are computed once by the caller. form_factor is theta,
    bore_area is A, web is D, and burn_coefficient is beta. charge_mass is c
    and projectile_mass is w1.

    Velocity comes from burning_velocity. g converts that result to ft/s
    when the other inputs are the book's inches and psi. Breech pressure
    comes from Q, the fraction burned, and the travel. Base pressure and
    space-mean pressure are the Lagrange conversions of that breech value.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.2)"""

    phi = fraction_burned(web_fraction, form_factor)
    x = travel(web_fraction, chamber_length, central_ballistic_parameter, form_factor)
    v = g * burning_velocity(web_fraction, bore_area, web, burn_coefficient, projectile_mass, charge_mass)
    pB = breech_pressure(pressure_factor, phi, chamber_length, x)
    pS = base_pressure(pB, charge_mass, projectile_mass)
    p_mean = space_mean_pressure(pB, charge_mass, projectile_mass)
    
    return web_fraction, phi, x, v, pB, pS, p_mean


def expansion_state(travel, burnout_travel, burnout_pressure, burnout_velocity, chamber_length, force, charge_mass, projectile_mass, gamma):
    """One station after the web is gone.

    The return is the same order as burning_state. The web fraction is 0
    and the fraction burned is 1. travel is x. burnout_travel, burnout_pressure,
    and burnout_velocity are the travel, breech pressure, and velocity from
    burning_state at a web fraction of 0. chamber_length is l. force is the
    propellant force in ft^2/s^2, the book value times g. charge_mass is c,
    projectile_mass is w1, and gamma is the ratio of specific heats.

    Breech pressure and velocity come from the isentropic expansion. Base
    pressure and space-mean pressure are the Lagrange conversions of the
    new breech pressure.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.141, 3.150)"""

    phi = 1
    pB = pressure(travel, burnout_travel, burnout_pressure, chamber_length, gamma)
    v = expansion_velocity(travel, burnout_travel, burnout_velocity, chamber_length, force, charge_mass, projectile_mass, gamma)
    pS = base_pressure(pB, charge_mass, projectile_mass)
    p_mean = space_mean_pressure(pB, charge_mass, projectile_mass)

    return 0, phi, travel, v, pB, pS, p_mean



def shot(bore_area, chamber_volume, solid_density, muzzle_travel, web, charge_mass, projectile_mass, force, burn_coefficient, form_factor, gamma, g=32.2, n=21):
    """The stations from ignition to the muzzle for one gun and one charge.

    force is the propellant force in ft-lbf/lbm. g is 32.2 ft/s^2 for the
    book's pounds-mass data. n is the number of web fractions, counting both
    ends. The other arguments are the bore, the chamber, the charge, and the
    projectile, in the same units as the Problem 5 check.

    Each station is the tuple from burning_state: web fraction, fraction
    burned, travel, velocity, breech pressure, base pressure, and space-mean
    pressure. The first station is ignition. If the web is still burning at
    the muzzle, the last station is that muzzle and the fraction burned is
    less than 1. If burnout comes first, the web-fraction-0 station is kept
    and the list continues with the isentropic expansion out to the muzzle.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.2)"""

    # l, M, RL, and Q do not change along the bore. The factor 12 puts the
    # force in in-lbf/lbm so Q is in psi when the free volume is in in^3.
    # Multiplying M by g accounts for the pounds-mass equation of motion.
    l = chamber_length(chamber_volume, charge_mass, solid_density, bore_area)
    M = g * central_ballistic_parameter(bore_area, web, charge_mass, projectile_mass, force, burn_coefficient)
    RL = lagrange_ratio(charge_mass, projectile_mass)
    Q = pressure_factor(force * 12, charge_mass, RL, bore_area * l)

    # Web fraction runs from 1 at ignition to 0 at burnout. The peak fraction
    # is inserted so the record contains the exact maximum pressure.
    fractions = [1 - i / (n - 1) for i in range(n)]
    f_peak = web_at_peak(M, form_factor)
    if 0 < f_peak < 1:
        fractions.append(f_peak)
    fractions = sorted(fractions, reverse=True)

    # Burning. state[2] is the travel. Past the muzzle, replace that station
    # with the web fraction still remaining at the muzzle and stop.
    stations = []
    for f in fractions:
        state = burning_state(f, l, M, Q, form_factor, bore_area, web, burn_coefficient, charge_mass, projectile_mass, g)
        if state[2] < muzzle_travel:
            stations.append(state)
            continue
        f_muzzle = web_fraction_at_travel(muzzle_travel, l, M, form_factor)
        stations.append(burning_state(f_muzzle, l, M, Q, form_factor, bore_area, web, burn_coefficient, charge_mass, projectile_mass, g))
        return stations

    # Burnout is inside the bore. Index 2 is travel, 3 is velocity, and 4 is
    # breech pressure. Expand from just after that travel to the muzzle.
    # force * g is the propellant force in ft^2/s^2.
    burnout = stations[-1]
    xc, v_c, p_c = burnout[2], burnout[3], burnout[4]
    for i in range(1, n):
        x = xc + (muzzle_travel - xc) * i / (n - 1)
        stations.append(expansion_state(x, xc, p_c, v_c, l, force * g, charge_mass, projectile_mass, gamma))
    return stations





if __name__ == "__main__":
    # Problem 5. British 14-inch Mark VII. theta = 1, gamma = 1.248.
    # Muzzle travel is 515.68 in. The book does not list the muzzle state.
    g = 32.2 # ft/s^2
    bore_area = 3.141592653589793 * 7**2 # in^2
    web = 0.25 # in
    charge_mass = 338.25 # lbm
    projectile_mass = 1590 # lbm
    force = 366246 # ft-lbf/lbm
    burn_coefficient = 0.000331 # (in/s)/psi
    form_factor = 1
    gamma = 1.248
    x_muzzle = 515.68 # in

    l = chamber_length(22000, charge_mass, 0.0567, bore_area)
    M = g * central_ballistic_parameter(
        bore_area, web, charge_mass, projectile_mass, force, burn_coefficient
    )
    RL = lagrange_ratio(charge_mass, projectile_mass)
    Q = pressure_factor(force * 12, charge_mass, RL, bore_area * l)

    peak = burning_state(
        web_at_peak(M, form_factor), l, M, Q, form_factor,
        bore_area, web, burn_coefficient, charge_mass, projectile_mass, g
    )
    burnout = burning_state(
        0, l, M, Q, form_factor,
        bore_area, web, burn_coefficient, charge_mass, projectile_mass, g
    )
    muzzle = expansion_state(
        x_muzzle, burnout[2], burnout[4], burnout[3],
        l, force * g, charge_mass, projectile_mass, gamma
    )

    rows = (
        ("peak travel, in", f"{peak[2]:.1f}", "79.5"),
        ("peak velocity, ft/s", f"{peak[3]:.0f}", "1082"),
        ("peak breech pressure, psi", f"{peak[4]:.0f}", "41200"),
        ("peak base pressure, psi", f"{peak[5]:.0f}", "37240"),
        ("burnout travel, in", f"{burnout[2]:.1f}", "293.7"),
        ("burnout velocity, ft/s", f"{burnout[3]:.0f}", "2128"),
        ("burnout breech pressure, psi", f"{burnout[4]:.0f}", "25080"),
        ("burnout base pressure, psi", f"{burnout[5]:.0f}", "22670"),
        ("muzzle breech pressure, psi", f"{muzzle[4]:.0f}", "-"),
        ("muzzle velocity, ft/s", f"{muzzle[3]:.0f}", "-"),
    )
    print(f"{'':<32} {'computed':>10} {'book':>10}")
    for name, computed, book in rows:
        print(f"{name:<32} {computed:>10} {book:>10}")

