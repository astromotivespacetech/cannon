import numpy as np


def bore_area(diameter):
    """The bore area, pi*d^2/4.

    diameter is the bore diameter. The return uses the square of those length units.
    """
    return np.pi * diameter**2 / 4


def chamber_area(bore_area, chambrage):
    """The chamber cross-section.

    bore_area is the bore cross-section. chambrage is the chamber diameter
    divided by the bore diameter. A chambrage of 1 returns the bore area.
    """
    return chambrage*chambrage * bore_area


def bore_start(chamber_volume, charge_mass, solid_density, chamber_area):
    """The distance from the breech face to where the bore begins.

    chamber_volume is the empty chamber volume. charge_mass / solid_density
    is the solid charge volume, and the difference is the free volume. That
    free volume divided by chamber_area is the chamber length. The projectile
    starts at this station, so the volume there is the free volume.
    """
    free = chamber_volume - charge_mass / solid_density
    return free / chamber_area


def shot_dict(design):
    """The dict shot accepts for one design.

    design holds the powder, the chambrage, and the arguments of gun.
    The powder and the chambrage are removed. gun builds the bore area,
    the chamber volume, the muzzle travel, and both masses.
    """
    choices = dict(design)
    powder = choices.pop("powder")
    choices.pop("chambrage", None)
    return gun(powder, **choices)



def projectile_mass(diameter, density, length_over_diameter):
    """The mass of a cylindrical projectile.

    diameter is the bore diameter. density is mass per volume. length_over_diameter
    is the projectile length divided by the bore diameter. A hollow shell uses a
    density below the solid material.
    """
    length = length_over_diameter * diameter
    return density * bore_area(diameter) * length


def charge_mass(projectile_mass, charge_ratio):
    """The propellant charge mass.

    charge_ratio is the charge mass divided by the projectile mass.
    """
    return charge_ratio * projectile_mass


def chamber_volume(charge_mass, loading_density):
    """The empty chamber volume, charge mass divided by loading density.

    loading_density is the charge mass divided by the empty chamber volume.
    It has to stay below the powder solid density, or the free volume vanishes.
    """
    return charge_mass / loading_density


def muzzle_travel(diameter, calibers):
    """The projectile travel to the muzzle.

    calibers is that travel divided by the bore diameter.
    """
    return calibers * diameter


def gun(powder, diameter, length_over_diameter, projectile_density, charge_ratio, loading_fraction, travel_calibers, web, form_factor):
    """The dict shot accepts for one gun, one charge, and one powder.

    powder is a dict from powders.py. diameter is the bore. length_over_diameter
    and projectile_density set the projectile. charge_ratio is c/w.
    loading_fraction is the loading density divided by the powder solid density,
    and it has to stay below 1 or the free volume vanishes. travel_calibers is
    the muzzle travel in bore diameters. web is the grain web. form_factor is theta.

    g and n are left off. shot supplies them.
    """
    if loading_fraction >= 1:
        raise ValueError("loading fraction must stay below 1")
    mass = projectile_mass(diameter, projectile_density, length_over_diameter)
    charge = charge_mass(mass, charge_ratio)
    loading_density = loading_fraction * powder["solid_density"]
    return {
        **powder,
        "bore_area": bore_area(diameter),
        "chamber_volume": chamber_volume(charge, loading_density),
        "muzzle_travel": muzzle_travel(diameter, travel_calibers),
        "web": web,
        "charge_mass": charge,
        "projectile_mass": mass,
        "form_factor": form_factor,
    }
