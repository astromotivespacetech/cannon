from scipy.optimize import differential_evolution

from chambrage import march
from closed_form import shot
from sizing import gun


def performance(case):
    """Muzzle velocity and peak breech pressure for one shot dict.

    The velocity is the last station. The pressure is the highest breech
    pressure in the record, which includes the web fraction at peak pressure.
    """
    stations = shot(**case)
    peak = max(stations, key=lambda station: station[4])
    return stations[-1][3], peak[4]


def best_design(study):
    """The charge that maximizes muzzle velocity without exceeding the study limit.

    study carries the design, the vary bounds, and peak_pressure. Keys in vary
    are arguments of gun and are free. The remaining gun arguments stay at the
    design values. powder and chambrage are not passed to gun.

    A design over the limit is penalized, so the search prefers a slower
    charge that the gun can hold. The return is the shot dict, the muzzle
    velocity, the peak breech pressure, and the gun arguments that produced them.
    """
    design = study["design"]
    vary = study["vary"]
    peak_pressure = study["peak_pressure"]
    powder = design["powder"]
    held = {key: value for key, value in design.items() if key not in vary and key not in ("powder", "chambrage")}
    names = list(vary)

    def objective(values):
        choices = dict(held)
        for name, value in zip(names, values):
            choices[name] = float(value)
        velocity, pressure = performance(gun(powder, **choices))
        over = max(0.0, pressure - peak_pressure)
        return -velocity + 1000.0 * over

    result = differential_evolution(
        objective,
        [vary[name] for name in names],
        seed=0,
        popsize=20,
        mutation=(0.5, 1.0),
        recombination=0.7,
        atol=0.0,
        tol=0.001,
    )
    choices = dict(held)
    for name, value in zip(names, result.x):
        choices[name] = float(value)
    case = gun(powder, **choices)
    velocity, pressure = performance(case)
    return case, velocity, pressure, choices


def matched_design(study, rounds=6, tolerance=500):
    """The closed-form charge whose marched peak meets the study pressure cap.

    study["score"] selects the run. "closed" solves best_design once at the
    study cap. "march" solves it, marches that charge at the design chambrage,
    and raises or lowers the closed-form limit by the ratio of the two peaks.
    The next solve uses that limit. The loop stops when the marched peak is
    within tolerance of the cap, when the closed-form peak is already under
    its limit, or after rounds solves. A slack limit means the velocity
    maximum inside the box sits under the cap, so a higher limit will not
    move the charge.

    The four varied parameters move because each round is a new search. The
    return is the shot dict, the closed-form muzzle velocity and peak, the gun
    arguments, the marched muzzle velocity, and the marched peak.
    """
    score = study.get("score", "closed")
    if score not in ("closed", "march"):
        raise ValueError("score must be 'closed' or 'march'")
    cap = study["peak_pressure"]
    limit = cap
    n = 1 if score == "closed" else rounds
    if score == "march":
        print(f"{'limit, psi':>12} {'closed, psi':>12} {'marched, psi':>12}")
    for _ in range(n):
        trial = dict(study)
        trial["peak_pressure"] = limit
        case, velocity, pressure, choices = best_design(trial)
        stations = march(**case, chambrage=study["design"]["chambrage"])
        marched_velocity = stations[-1][3]
        marched_peak = max(station[4] for station in stations)
        if score == "march":
            print(f"{limit:12.0f} {pressure:12.0f} {marched_peak:12.0f}")
        if abs(marched_peak - cap) < tolerance or pressure < limit - tolerance:
            break
        limit = pressure * cap / marched_peak
    return case, velocity, pressure, choices, marched_velocity, marched_peak


if __name__ == "__main__":
    from cases import mark_2_study

    case, velocity, pressure, choices, marched_velocity, marched_peak = matched_design(mark_2_study)
    print(f"{'muzzle velocity, ft/s':<28} {velocity:10.0f}")
    print(f"{'peak breech pressure, psi':<28} {pressure:10.0f}")
    print(f"{'marched muzzle, ft/s':<28} {marched_velocity:10.0f}")
    print(f"{'marched peak, psi':<28} {marched_peak:10.0f}")
    for name in mark_2_study["vary"]:
        print(f"{name:<28} {choices[name]:10.4f}")
    print(f"{'charge mass, lbm':<28} {case['charge_mass']:10.3f}")
    print(f"{'chamber volume, in^3':<28} {case['chamber_volume']:10.2f}")