import numpy as np
from powders import *



# British 14-inch Mark VII. Charge 338.25 lbm, shot 1590 lbm. 
mark_14 = {
    **P5,
    "bore_area": np.pi * 7*7, # in^2
    "chamber_volume": 22000, # in^3
    "muzzle_travel": 515.68, # in
    "web": 0.25, # in
    "charge_mass": 338.25, # lbm
    "projectile_mass": 1590, # lbm
    "form_factor": 1.0,
}


mark_2 = {
    "powder": P5,
    "diameter": 2.0,
    "length_over_diameter": 0.7,
    "projectile_density": 0.283,
    "charge_ratio": 3.0,
    "loading_fraction": 0.45,
    "travel_calibers": 250.0,
    "web": 0.075,
    "form_factor": 1.0,
    "chambrage": 1.0,
}

mark_2_study = {
    "design": mark_2,
    "vary": {
        "web": (0.02, 0.15),
        "loading_fraction": (0.2, 0.45),
        "charge_ratio": (0.3, 3.0),
        "form_factor": (-0.8, 1.0),
    },
    "peak_pressure": 80000,
    "score": "march",
}