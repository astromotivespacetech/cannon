import numpy as np


def fraction_burned(web_fraction, form_factor):
    """The fraction of the charge burned, phi = (1 - f) * (1 + theta * f).

    web_fraction is f, the fraction of the web still remaining. form_factor is
    theta. At ignition f = 1 and phi = 0. At burnout f = 0 and phi = 1.
    For a neutral grain, theta = 0, so phi = 1 - f. The factor (1 + theta * f)
    accounts for a surface that grows or shrinks as the web burns. Positive
    theta is regressive, negative theta is progressive.

    phi is what the breech-pressure equation scales. Travel and velocity are
    written in f, and this function converts f into the burned mass fraction
    those pressures require.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.77)"""

    f = web_fraction
    theta = form_factor

    return (1-f) * (1 + theta * f)


def burning_velocity(web_fraction, bore_area, web, burn_coefficient, projectile_mass, charge_mass):
    """The projectile velocity while the charge is burning, Equation 3.85.

    V = (A * D / (beta * w1 * (1 + c/(2*w1)))) * (1 - f).

    web_fraction is f. bore_area is A, web is D, and burn_coefficient is beta
    in the linear burn law D*df/dt = -beta*p. projectile_mass is w1 and
    charge_mass is c. At f = 1 the velocity is 0. The form factor does not
    appear: velocity depends on how much web is left, not on the grain shape.

    With area in in^2, web in in, and beta in (in/s)/psi, multiply the result
    by g = 32.2 ft/s^2 to get ft/s. velocity_at_burnout is this same velocity
    at f = 0, computed from M instead of from A, D, and beta.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.85)"""

    f = web_fraction
    A = bore_area
    D = web
    B = burn_coefficient
    w1 = projectile_mass
    c = charge_mass

    return (A * D / (B * w1 * (1 + c/(2 * w1)))) * (1-f)


def travel(web_fraction, chamber_length, central_ballistic_parameter, form_factor):
    """The projectile travel while the charge is burning.

    web_fraction is f, chamber_length is l, and central_ballistic_parameter
    is M. form_factor is theta. For a neutral grain, theta = 0,

    x = l * (exp(M * (1 - f)) - 1).

    For any other theta,

    x = l * (((1 + theta) / (1 + theta * f)) ** (M / theta) - 1).

    Travel is measured in the fictitious bore-diameter tube of length l.
    f = 1 puts the shot at x = 0. These two expressions are the integral of
    the burning law against the Lagrange energy equation, with M carrying
    the gun, charge, and projectile.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.104, 3.105)"""

    f = web_fraction
    l = chamber_length
    M = central_ballistic_parameter
    theta = form_factor

    if theta == 0:
        return l * (np.exp(M * (1-f))-1)
    else:
        return l * (((1+theta) / (1+theta*f))**(M/theta) - 1)


def breech_pressure(pressure_factor, fraction_burned, chamber_length, travel):
    """The breech pressure while the charge is burning, pB = Q * phi * l / (x + l).

    pressure_factor is Q. fraction_burned is phi, from fraction_burned, not
    the web fraction. chamber_length is l and travel is x.

    Q holds the propellant force, the charge mass, and the Lagrange ratio.
    phi says how much of the charge has burned, and l / (x + l) is the
    expansion of the free volume past its initial value. Call fraction_burned
    and travel first, then pass the results here. Peak pressure is this
    function evaluated at the web fraction from web_at_peak.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.107)"""

    Q = pressure_factor
    f = fraction_burned
    l = chamber_length
    x = travel

    return Q * f * l / (x + l)


def web_at_peak(central_ballistic_parameter, form_factor):
    """The web fraction still remaining when breech pressure is highest.

    f_m = (M + theta - 1) / (M + 2 * theta).

    central_ballistic_parameter is M and form_factor is theta. For theta = 0
    this is 1 - 1/M. Peak travel, velocity, and breech pressure are the
    burning functions evaluated at f_m. If f_m lies outside the open interval
    from 0 to 1, the maximum is at burnout or at the muzzle rather than
    during burning.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.117)"""

    M = central_ballistic_parameter
    theta = form_factor

    return (M + theta - 1) / (M + 2*theta)


def velocity_at_burnout(central_ballistic_parameter, force, charge_mass, projectile_mass):
    """The projectile velocity at charge burnout, from M alone.

    V^2 = M * force * c / (w1 + c/3).

    central_ballistic_parameter is M, force is the propellant force,
    charge_mass is c, and projectile_mass is w1. The form factor does not
    appear. This is the check on velocity at f = 0: both must agree.

    For the book's imperial data, pass the M that has already been multiplied
    by g = 32.2 ft/s^2, and pass the force multiplied by that same g so it is
    in ft^2/s^2. The square root is then in ft/s.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.154)"""

    M = central_ballistic_parameter
    F = force
    c = charge_mass
    w1 = projectile_mass

    return np.sqrt( M * F * c / (w1 + c/3))


def web_fraction_at_travel(travel, chamber_length, central_ballistic_parameter, form_factor):
    """The web fraction remaining at a given travel. The inverse of travel.

    travel is x, chamber_length is l, and central_ballistic_parameter is M.
    form_factor is theta. For theta = 0,

    f = 1 - ln((x + l) / l) / M.

    For any other theta,

    f = ((1 + theta) / ((x + l) / l) ** (theta / M) - 1) / theta.

    Use this when the muzzle is reached while f is still above 0. The burning
    functions then give velocity and breech pressure at that station. For a
    neutral grain the argument of the logarithm is (x + l) / l.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.104, 3.105)"""

    x = travel
    l = chamber_length
    M = central_ballistic_parameter
    theta = form_factor

    if theta == 0:
        return 1 - np.log((x+l)/l) / M
    else:
        return ( (1+theta) / ((x+l)/l)**(theta/M) - 1) / theta


if __name__ == "__main__":
    from lagrange import chamber_length, central_ballistic_parameter, lagrange_ratio, pressure_factor

    # Problem 5. British 14-inch Mark VII, cylindrical grain, theta = 1.
    g = 32.2 # ft/s^2
    bore_area = 3.141592653589793 * 7**2 # in^2
    web = 0.25 # in
    charge_mass = 338.25 # lbm
    projectile_mass = 1590 # lbm
    force = 366246 # ft-lbf/lbm
    burn_coefficient = 0.000331 # (in/s)/psi
    form_factor = 1
    chamber_volume = 22000 # in^3
    solid_density = 0.0567 # lbm/in^3

    l = chamber_length(chamber_volume, charge_mass, solid_density, bore_area)
    M = g * central_ballistic_parameter(
        bore_area, web, charge_mass, projectile_mass, force, burn_coefficient
    )
    RL = lagrange_ratio(charge_mass, projectile_mass)
    Q = pressure_factor(force * 12, charge_mass, RL, bore_area * l)

    f = web_at_peak(M, form_factor)
    phi = fraction_burned(f, form_factor)
    x_peak = travel(f, l, M, form_factor)
    v_peak = g * burning_velocity(f, bore_area, web, burn_coefficient, projectile_mass, charge_mass)
    p_peak = breech_pressure(Q, phi, l, x_peak)

    f = 0
    phi = fraction_burned(f, form_factor)
    x_burnout = travel(f, l, M, form_factor)
    v_burnout = g * burning_velocity(f, bore_area, web, burn_coefficient, projectile_mass, charge_mass)
    p_burnout = breech_pressure(Q, phi, l, x_burnout)
    v_from_m = velocity_at_burnout(M, force * g, charge_mass, projectile_mass)
    f_recovered = web_fraction_at_travel(x_burnout, l, M, form_factor)

    rows = (
        ("peak travel, in", f"{x_peak:.1f}", "79.5"),
        ("peak velocity, ft/s", f"{v_peak:.0f}", "1082"),
        ("peak breech pressure, psi", f"{p_peak:.0f}", "41200"),
        ("burnout travel, in", f"{x_burnout:.1f}", "293.7"),
        ("burnout velocity, ft/s", f"{v_burnout:.0f}", "2128"),
        ("burnout breech pressure, psi", f"{p_burnout:.0f}", "25080"),
        ("velocity from M, ft/s", f"{v_from_m:.0f}", "2128"),
        ("web fraction at burnout", f"{f_recovered:.4f}", "0"),
    )
    print(f"{'':<32} {'computed':>10} {'book':>10}")
    for name, computed, book in rows:
        print(f"{name:<32} {computed:>10} {book:>10}")
