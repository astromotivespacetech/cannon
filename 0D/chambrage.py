from powders import *
from burning import fraction_burned
from sizing import chamber_area, bore_start


def area(x, chamber_area, bore_area, bore_start):
    """The cross-sectional area of the empty weapon at a distance x from the breech.

    x is measured from the breech face. chamber_area is the chamber cross-section
    and bore_area is the bore cross-section. bore_start is the distance from the
    breech to where the bore begins. The chamber is a cylinder back to bore_start,
    and the barrel is a cylinder of the bore area after that.

    The chambrage is the square root of chamber_area / bore_area. The projectile
    and the charge do not change this area.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.3)"""

    if x <= bore_start:
        return chamber_area
    else:
        return bore_area


def volume(x, chamber_area, bore_area, bore_start):
    """The empty volume from the breech out to x.

    The arguments are the same as area. At the breech the volume is 0. At
    bore_start the volume is the chamber volume, chamber_area * bore_start.
    Beyond bore_start each additional length adds one bore area.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.3)"""

    if x <= bore_start:
        return chamber_area * x
    return chamber_area * bore_start + bore_area * (x - bore_start)

    
def j1(xs, chamber_area, bore_area, bore_start):
    """The first chambrage integral at the projectile base, J1(xs).

    xs is the projectile base, at or past bore_start. The other arguments are
    the same as area. Inside this cylindrical chamber, J1 at bore_start is
    bore_start squared over 2. The remaining terms extend that integral through
    the bore.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.156, 3.157)"""

    length = xs - bore_start
    v0 = volume(bore_start, chamber_area, bore_area, bore_start)

    return bore_start**2 / 2 + (v0 * length + bore_area / 2 * length**2) / bore_area


def j2(xs, chamber_area, bore_area, bore_start):
    """The second chambrage integral at the projectile base, J2(xs).

    xs is the projectile base. The return is the square of the empty volume
    behind the base divided by the bore area. In a straight tube this is the
    square of the distance from the breech.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.158)"""

    return (volume(xs, chamber_area, bore_area, bore_start) / bore_area)**2


def j3(xs, chamber_area, bore_area, bore_start):
    """The third chambrage integral at the projectile base, J3(xs).

    xs is the projectile base, at or past bore_start. J3 at bore_start for this
    cylindrical chamber is chamber_area times bore_start cubed over 6. The
    remaining terms extend that integral through the bore.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.159)"""

    length = xs - bore_start
    v0 = volume(bore_start, chamber_area, bore_area, bore_start)
    j1_0 = bore_start**2 / 2
    j3_0 = chamber_area * bore_start**3 / 6

    return j3_0 + bore_area * j1_0 * length + v0 / 2 * length**2 + bore_area / 6 * length**3


def j4(xs, chamber_area, bore_area, bore_start):
    """The fourth chambrage integral at the projectile base, J4(xs).

    xs is the projectile base, at or past bore_start. J4 at bore_start for this
    cylindrical chamber is chamber_area times bore_start cubed over 3. The
    remaining term is the bore contribution, the change in the cube of the
    volume divided by three bore areas squared.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.160)"""

    v0 = volume(bore_start, chamber_area, bore_area, bore_start)
    v = volume(xs, chamber_area, bore_area, bore_start)
    j4_0 = chamber_area * bore_start**3 / 3

    return j4_0 + (v**3 - v0**3) / (3 * bore_area**2)


def a1(charge_mass, bore_area, volume, velocity, projectile_mass, resistive_pressure):
    """The part of the chambrage factor a(t) that does not multiply the base pressure.

    charge_mass is c and bore_area is the bore cross-section. volume is the empty
    volume behind the projectile base. velocity is the projectile velocity.
    projectile_mass is the shot mass. resistive_pressure is the pressure opposing
    the shot; the closed form uses 0.

    With resistive_pressure at 0, b is minus one half of this value. Equation 3.161
    adds a2 times the base pressure to this term.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.162)"""

    bracket = bore_area * velocity**2 / volume + charge_mass * bore_area * resistive_pressure / projectile_mass
    
    return charge_mass * bore_area / volume**2 * bracket


def a2(charge_mass, bore_area, volume, projectile_mass):
    """The coefficient of base pressure in the chambrage factor a(t).

    charge_mass is c and bore_area is the bore cross-section. volume is the empty
    volume behind the projectile base. projectile_mass is the shot mass. Equation
    3.161 forms a(t) as a1 plus this value times the base pressure.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.163)"""

    return -charge_mass * bore_area**2 / (projectile_mass * volume**2)


def b(charge_mass, bore_area, volume, velocity):
    """The chambrage kinetic-energy factor b(t).

    charge_mass is c and bore_area is the bore cross-section. volume is the empty
    volume behind the projectile base. velocity is the projectile velocity. In a
    straight tube the gas kinetic energy is c times velocity squared over 6, and
    this factor carries that energy for a chamber that is not a straight tube.

    With resistive_pressure at 0, this is minus one half of a1.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.164)"""

    return -charge_mass * bore_area**2 * velocity**2 / (2 * volume**3)



def mean_pressure(force, charge_mass, fraction_burned, free_volume):
    """The space-mean pressure from the propellant force and the free volume.

    force is the propellant force in ft-lbf/lbm. The factor 12 converts it to
    in-lbf/lbm, so the return is psi when free_volume is in in^3. charge_mass
    is c. fraction_burned is phi. free_volume is the empty volume behind the
    projectile base used to compute the chambrage integrals.

    The chambrage gradient turns this mean into the base and breech pressures.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.3)"""

    return force * 12 * charge_mass * fraction_burned / free_volume


def base_pressure(mean, xs, velocity, charge_mass, projectile_mass, chamber_area, bore_area, bore_start, g):
    """The pressure on the projectile base for one chambrage state.

    mean is the space-mean pressure. xs is the projectile base. velocity is the
    projectile velocity in in/s. charge_mass is c and projectile_mass is the
    shot mass. The chamber arguments are the same as area. g is 32.2 * 12 in/s^2
    when the lengths are inches.

    On a straight tube with velocity 0, mean / base equals
    1 + charge_mass / (3 * projectile_mass).

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.3)"""

    vol = volume(xs, chamber_area, bore_area, bore_start)
    span = vol * j1(xs, chamber_area, bore_area, bore_start) - j3(xs, chamber_area, bore_area, bore_start)
    alpha = charge_mass * bore_area**2 * span / (projectile_mass * vol**3)
    vs2 = velocity**2
    dynamic = charge_mass / (g * vol**2) * (
        -span * bore_area**2 * vs2 / vol**2
        + vol * vs2 / 2
        - bore_area**2 * vs2 * j4(xs, chamber_area, bore_area, bore_start) / (2 * vol**2)
    )

    return (mean - dynamic) / (1 + alpha)


def breech_pressure(base, xs, velocity, charge_mass, projectile_mass, chamber_area, bore_area, bore_start, g):
    """The breech pressure for one chambrage state.

    base is the pressure on the projectile. xs is the projectile base. velocity
    is the projectile velocity in in/s. charge_mass is c and projectile_mass is
    the shot mass. The chamber arguments are the same as area. g is 32.2 * 12
    in/s^2 when the lengths are inches.

    On a straight tube with velocity 0, breech / base equals
    1 + charge_mass / (2 * projectile_mass).

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.3)"""

    vol = volume(xs, chamber_area, bore_area, bore_start)
    factor = j1(xs, chamber_area, bore_area, bore_start)
    vs2 = velocity**2
    
    return base * (1 + charge_mass * factor * bore_area**2 / (projectile_mass * vol**2)) + charge_mass * vs2 / (2 * g * vol) - charge_mass * factor * bore_area**2 * vs2 / (g * vol**3)


def advance(xs, velocity, web_fraction, dt, chamber_area, bore_area, bore_start, web, charge_mass, projectile_mass, force, burn_coefficient, form_factor, g):
    """One time step while the web is still burning.

    xs is the projectile base and velocity is its velocity in in/s. web_fraction
    is the web still remaining. dt is the time step in seconds. The chamber
    arguments are the same as area. web is the grain web, charge_mass is c, and
    projectile_mass is the shot mass. force is the propellant force in
    ft-lbf/lbm. burn_coefficient is beta. form_factor is theta. g is 32.2 * 12
    in/s^2 when the lengths are inches.

    The burn law uses the breech pressure. The return is the new base position,
    the new velocity, the new web fraction, and the breech pressure at the
    start of the step. A web fraction of 1 has no burned propellant, so a march
    has to start slightly below 1.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.3)"""

    phi = fraction_burned(web_fraction, form_factor)
    free = volume(xs, chamber_area, bore_area, bore_start)
    mean = mean_pressure(force, charge_mass, phi, free)
    base = base_pressure(mean, xs, velocity, charge_mass, projectile_mass, chamber_area, bore_area, bore_start, g)
    breech = breech_pressure(base, xs, velocity, charge_mass, projectile_mass, chamber_area, bore_area, bore_start, g)
    velocity = velocity + g * bore_area * base / projectile_mass * dt
    xs = xs + velocity * dt
    web_fraction = web_fraction - burn_coefficient * breech / web * dt
    if web_fraction < 0:
        web_fraction = 0
    return xs, velocity, web_fraction, breech


def expand(xs, velocity, dt, burnout_volume, burnout_mean, gamma, chamber_area, bore_area, bore_start, charge_mass, projectile_mass, g):
    """One time step after the web is gone.

    xs is the projectile base and velocity is its velocity in in/s. dt is the
    time step in seconds. burnout_volume and burnout_mean are the free volume
    and the space-mean pressure at the first instant the web fraction is 0.
    gamma is the ratio of specific heats. The chamber arguments are the same as
    area. charge_mass is c and projectile_mass is the shot mass. g is
    32.2 * 12 in/s^2 when the lengths are inches.

    The mean pressure is the burnout mean scaled by the free-volume ratio to
    the power gamma. Base and breech pressures still follow from that mean.
    The return is the new base position, the new velocity, and the breech
    pressure at the start of the step.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.141)"""

    free = volume(xs, chamber_area, bore_area, bore_start)
    mean = burnout_mean * (burnout_volume / free)**gamma
    base = base_pressure(mean, xs, velocity, charge_mass, projectile_mass, chamber_area, bore_area, bore_start, g)
    breech = breech_pressure(base, xs, velocity, charge_mass, projectile_mass, chamber_area, bore_area, bore_start, g)
    velocity = velocity + g * bore_area * base / projectile_mass * dt
    xs = xs + velocity * dt

    return xs, velocity, breech



def march(bore_area, chamber_volume, solid_density, muzzle_travel, web, charge_mass, projectile_mass, force, burn_coefficient, form_factor, gamma, chambrage=1.0, g=32.2, dt=1e-5):
    """The stations from ignition to the muzzle for one chambrage.

    The arguments through gamma are the same as shot. chambrage is the chamber
    diameter divided by the bore diameter. g is 32.2 ft/s^2. dt is the time
    step in seconds.

    The projectile starts at bore_start with a web fraction of 0.999. Each
    station is recorded before the step: web fraction, fraction burned, travel
    in inches, velocity in ft/s, breech pressure, base pressure, and space-mean
    pressure. After the web reaches 0 the mean pressure follows the burnout state.

    BALLISTICS THEORY AND DESIGN OF GUNS AND AMMUNITION (3.3)"""

    chamber = chamber_area(bore_area, chambrage)
    start = bore_start(chamber_volume, charge_mass, solid_density, chamber)
    g_in = g * 12
    xs = start
    velocity = 0.0
    web_fraction = 0.999
    stations = []

    while web_fraction > 0:
        phi = fraction_burned(web_fraction, form_factor)
        free = volume(xs, chamber, bore_area, start)
        mean = mean_pressure(force, charge_mass, phi, free)
        base = base_pressure(mean, xs, velocity, charge_mass, projectile_mass, chamber, bore_area, start, g_in)
        breech = breech_pressure(base, xs, velocity, charge_mass, projectile_mass, chamber, bore_area, start, g_in)
        stations.append((web_fraction, phi, xs - start, velocity / 12, breech, base, mean))
        xs, velocity, web_fraction, breech = advance(
            xs, velocity, web_fraction, dt, chamber, bore_area, start, web,
            charge_mass, projectile_mass, force, burn_coefficient, form_factor, g_in)

    free = volume(xs, chamber, bore_area, start)
    mean = mean_pressure(force, charge_mass, 1.0, free)
    base = base_pressure(mean, xs, velocity, charge_mass, projectile_mass, chamber, bore_area, start, g_in)
    breech = breech_pressure(base, xs, velocity, charge_mass, projectile_mass, chamber, bore_area, start, g_in)
    stations.append((0.0, 1.0, xs - start, velocity / 12, breech, base, mean))
    burnout_volume = free
    burnout_mean = mean

    while xs < start + muzzle_travel:
        free = volume(xs, chamber, bore_area, start)
        mean = burnout_mean * (burnout_volume / free)**gamma
        base = base_pressure(mean, xs, velocity, charge_mass, projectile_mass, chamber, bore_area, start, g_in)
        breech = breech_pressure(base, xs, velocity, charge_mass, projectile_mass, chamber, bore_area, start, g_in)
        stations.append((0.0, 1.0, xs - start, velocity / 12, breech, base, mean))
        xs, velocity, breech = expand(
            xs, velocity, dt, burnout_volume, burnout_mean, gamma,
            chamber, bore_area, start, charge_mass, projectile_mass, g_in)

    return stations