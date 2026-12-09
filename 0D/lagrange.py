

def lagrange_ratio(charge_mass, projectile_mass):
    """The Lagrange ratio, RL = pB / p_mean.

    charge_mass is c, the mass of the propellant gas. projectile_mass is w1, the
    projectile mass. The numerator 1 + c/(2*w1) is the breech pressure divided by
    the base pressure. The denominator 1 + c/(3*w1) is the space-mean pressure
    divided by the base pressure.

    The burning equations give the space-mean pressure: propellant force spread
    over the volume behind the shot, after the gas has taken its share of the
    kinetic energy. The breech is what a gauge measures and what the closed-form
    pressure Q is built from, Q = force * charge_mass * RL / free_volume. RL
    converts that space-mean result into breech pressure. The linear velocity
    field fixes the shape of the pressure curve, so this ratio stays constant
    while the shot moves and the charge burns. The projectile itself feels the
    base pressure, pB / (1 + c/(2*w1)).

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.106)"""

    c = charge_mass
    w1 = projectile_mass

    return (1 + c/(2 * w1)) / ( 1 + c/(3 * w1)) 



def base_pressure(breech_pressure, charge_mass, projectile_mass):
    """The pressure on the projectile base, pS = pB / (1 + c/(2*w1)).

    breech_pressure is pB. charge_mass is c, the mass of the propellant gas.
    projectile_mass is w1, the projectile mass. The factor 1 + c/(2*w1) is the
    breech pressure divided by the base pressure.

    The shot is accelerated by pS, through w1 * acceleration = bore_area * pS
    when bore resistance is left out. Gauges read pB, so this function is the
    conversion from the measured pressure to the pressure in the equation of
    motion. With the same charge and projectile it is pB divided by the
    numerator of lagrange_ratio.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.73)"""

    pB = breech_pressure
    c = charge_mass
    w1 = projectile_mass

    return pB / (1 + c/(2 * w1))



def space_mean_pressure(breech_pressure, charge_mass, projectile_mass):
    """The space-mean pressure, p_mean = pB / RL.

    breech_pressure is pB. charge_mass is c and projectile_mass is w1. RL is
    lagrange_ratio(c, w1). Equivalently, p_mean = pS * (1 + c/(3*w1)), where
    pS is the base pressure.

    p_mean is the average of the parabolic Lagrange pressure curve from breech
    to base. It is the pressure that does the work on the projectile and on
    the gas. The burning solution is written for breech pressure, and this
    function recovers the average from that breech value.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.59)"""

    pB = breech_pressure
    c = charge_mass
    w1 = projectile_mass

    return pB / lagrange_ratio(c, w1)


def chamber_length(chamber_volume, charge_mass, solid_density, bore_area):
    """The fictitious chamber length, l = (U - c/rho) / A.

    chamber_volume is U, the empty chamber volume. charge_mass is c and
    solid_density is rho, so c/rho is the volume of the unburned solid.
    bore_area is A. The return value times A is the initial free volume.

    Section 3.2 replaces the real chamber with a bore-diameter tube of length
    l whose volume equals that free volume. Travel is measured in this tube.
    The free volume A*l is what pressure_factor takes. Chambrage later puts
    the real chamber shape back.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.108)"""

    V = chamber_volume
    c = charge_mass
    rho = solid_density
    A = bore_area

    return (V - c / rho) / A



def central_ballistic_parameter(bore_area, web, charge_mass, projectile_mass, force, burn_coefficient):
    """The central ballistic parameter, M.

    M = A^2 * D^2 * (1 + c/(3*w1)) / (w1 * c * force * beta^2 * (1 + c/(2*w1))^2).

    bore_area is A, web is D, charge_mass is c, and projectile_mass is w1.
    force is the propellant force, energy per mass. burn_coefficient is beta
    in the linear burn law D*df/dt = -beta*p. Area, web, force, and beta must
    share one unit system. M is then dimensionless.

    M is the single dimensionless group for a gun, charge, and projectile. It
    sets travel against remaining web: for a neutral grain, x + l = l*exp(M*(1-f)).
    A smaller web or a larger beta makes M smaller and the peak breech pressure
    higher. Velocity at burnout is fixed by M, the force, and the two masses.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.94)"""

    A = bore_area 
    D = web
    c = charge_mass
    w1 = projectile_mass
    F = force
    B = burn_coefficient

    return A*A * D*D * (1 + c/(3 * w1)) / (w1 * c * F * B*B * (1 + c/(2 * w1))**2)


def pressure_factor(force, charge_mass, lagrange_ratio, free_volume):
    """The breech-pressure factor, Q = force * c * RL / free_volume.

    force is the propellant force. charge_mass is c. lagrange_ratio is the
    number RL returned by lagrange_ratio, and free_volume is A*l, the initial
    free volume from chamber_length. During burning the breech pressure is
    pB = Q * fraction_burned * l / (x + l).

    Q collects everything about the charge and the pressure gradient that does
    not change with travel. Fraction burned and travel then scale it. At the
    start of the shot, fraction burned is 0, so pB is 0. For a neutral grain
    the peak value is Q / (M*e).

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.111)"""

    F = force
    c = charge_mass
    RL = lagrange_ratio
    V = free_volume

    return F * c * RL / V


if __name__ == "__main__":
    # Problem 2. A 155 mm launch. Breech pressure 55,000 psi, shot 102 lbm, charge 28 lbm.
    mean_pressure = space_mean_pressure(55000, 28, 102)

    # Problem 5. British 14-inch Mark VII. Charge 338.25 lbm, shot 1590 lbm.
    base_peak = base_pressure(41200, 338.25, 1590)
    base_burnout = base_pressure(25080, 338.25, 1590)
    # Lengths in inches, burn coefficient in (in/s)/psi, force in ft-lbf/lbm.
    # Multiply by g because the equation of motion is written in pounds-mass.
    g = 32.2 # ft/s^2
    bore_area = 3.141592653589793 * 7**2 # in^2
    M = g * central_ballistic_parameter(bore_area, 0.25, 338.25, 1590, 366246, 0.000331)

    rows = (
        ("P2 space-mean pressure, psi", f"{mean_pressure:.0f}", "52787"),
        ("P5 base pressure, peak, psi", f"{base_peak:.0f}", "37240"),
        ("P5 base pressure, burnout, psi", f"{base_burnout:.0f}", "22670"),
        ("P5 central ballistic parameter", f"{M:.3f}", "1.933"),
    )
    print(f"{'':<36} {'computed':>10} {'book':>10}")
    for name, computed, book in rows:
        print(f"{name:<36} {computed:>10} {book:>10}")
