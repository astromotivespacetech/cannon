import matplotlib.pyplot as plt

from closed_form import shot
from cases import *
from sizing import shot_dict


def peak_station(stations):
    """The station with the highest breech pressure."""
    return max(stations, key=lambda station: station[4])


def burnout_station(stations):
    """The first station at web fraction 0, or None if the muzzle comes first."""
    for station in stations:
        if station[0] == 0:
            return station
    return None


def plot_travel(case):
    """Breech pressure, base pressure, and velocity against travel.

    A solid vertical line marks the peak breech pressure. A dashed line marks
    burnout when the web is gone before the muzzle.
    """
    stations = shot(**case)
    travel = [station[2] for station in stations]
    velocity = [station[3] for station in stations]
    breech = [station[4] for station in stations]
    base = [station[5] for station in stations]

    figure, pressure_axis = plt.subplots(figsize=(8, 4.5), constrained_layout=True)
    pressure_axis.plot(travel, breech, label="breech")
    pressure_axis.plot(travel, base, label="base")
    pressure_axis.set_xlabel("travel, in")
    pressure_axis.set_ylabel("pressure, psi")

    velocity_axis = pressure_axis.twinx()
    velocity_axis.plot(travel, velocity, color="black", label="velocity")
    velocity_axis.set_ylabel("velocity, ft/s")

    peak = peak_station(stations)
    pressure_axis.axvline(peak[2], color="0.45", linewidth=0.8, label="peak")
    burnout = burnout_station(stations)
    if burnout is not None and burnout[2] < case["muzzle_travel"]:
        pressure_axis.axvline(burnout[2], color="0.45", linewidth=0.8, linestyle="--", label="burnout")

    handles, labels = pressure_axis.get_legend_handles_labels()
    more_handles, more_labels = velocity_axis.get_legend_handles_labels()
    figure.legend(handles + more_handles, labels + more_labels, loc="outside upper center", ncols=5, frameon=False)
    return figure


def plot_web(case, webs):
    """Peak breech pressure and muzzle velocity against web thickness."""
    peak_pressure = []
    muzzle_velocity = []
    for web in webs:
        trial = dict(case)
        trial["web"] = float(web)
        stations = shot(**trial)
        peak_pressure.append(peak_station(stations)[4])
        muzzle_velocity.append(stations[-1][3])

    figure, pressure_axis = plt.subplots(figsize=(8, 4.5), constrained_layout=True)
    pressure_axis.plot(webs, peak_pressure, marker="o", label="peak breech")
    pressure_axis.axvline(case["web"], color="0.45", linewidth=0.8, label="case web")
    pressure_axis.set_xlabel("web, in")
    pressure_axis.set_ylabel("peak breech pressure, psi")

    velocity_axis = pressure_axis.twinx()
    velocity_axis.plot(webs, muzzle_velocity, color="black", marker="o", label="muzzle velocity")
    velocity_axis.set_ylabel("muzzle velocity, ft/s")

    handles, labels = pressure_axis.get_legend_handles_labels()
    more_handles, more_labels = velocity_axis.get_legend_handles_labels()
    figure.legend(handles + more_handles, labels + more_labels, loc="outside upper center", ncols=3, frameon=False)
    return figure


if __name__ == "__main__":
    case = shot_dict(mark_2)
    plot_travel(case)
    plt.show()