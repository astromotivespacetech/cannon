# Rarefaction correction for the 0D model

Status: not implemented. The 0D shot, the chambrage march, and the optimizer stay as they are until this is taken up again.

The design goal is 2.4 km/s, which is 7874 ft/s. For the P5 powder that goal is just past twice the unexpanded sound speed. The 0D model has no sound speed in its pressure split, so a muzzle velocity in that band is an upper bound, not a design point.

## Why the 0D velocity is high

`lagrange.py` fixes the breech-to-base split from the charge and the projectile mass alone. On a straight tube

```text
p_breech / p_base = 1 + c / (2 w)
```

and that ratio does not change with travel or with velocity. `chambrage.py` changes the split through the area step and through `Vs²` terms. Those terms are the kinetic energy of an assumed velocity field that is taken as already established at every station. They are not a wave.

While the web remains, the space-mean pressure is `force · c · φ / V`. After burnout, `expansion.py` and `chambrage.expand` cool the gas with the volume ratio:

```text
p = p_c · ((x_c + l) / (x + l))^γ
V² = V_c² + (force · c / (w + c/3)) · (2 / (γ - 1)) · (1 - r^(γ - 1))
```

`γ` enters as that exponent and as the energy factor. A longer barrel still adds velocity. The only ceiling is the energy limit as `r → 0`, when the remaining internal energy has been assigned to the projectile and to the gas kinetic energy `c/3`. Gas at the breech is assumed to keep doing work all the way to the muzzle.

The missing relation is the centered rarefaction. Along a C₊ characteristic

```text
u + 2 a / (γ - 1) = 2 a₀ / (γ - 1)
```

and the base pressure of that single fan is

```text
p / p_breech = (1 - (γ - 1) / 2 · u / a₀) ^ (2 γ / (γ - 1))
```

Signals travel at `u ± a`. Once the projectile velocity is comparable to `a`, the breech state cannot restore the base pressure in the travel time that is left. The 0D expansion does not apply that cut, so it keeps trading bore length for velocity after the projectile has outrun those signals.

Chapter 3.4 of Carlucci names the one-dimensional wave model and does not write it. Chapter 2 records the rarefaction and `a = sqrt(γ R T)`. Neither chapter supplies a coefficient that corrects the Lagrange split for Mach number.

## Where the goal sits

P5, from `0D/powders.py`: force 366246 ft-lbf/lbm, `γ = 1.248`. With `g = 32.2` ft/s²,

```text
a₀ = sqrt(γ · force · g) ≈ 3836 ft/s ≈ 1169 m/s
2 a₀ ≈ 7673 ft/s ≈ 2.34 km/s
```

So 2.4 km/s is `2.05 a₀`. At that speed the single-fan pressure ratio is about 0.057.

The vacuum limit of one rarefaction is `2 a₀ / (γ - 1) ≈ 8.06 a₀ ≈ 30900 ft/s ≈ 9.4 km/s`. The goal is inside that limit. Rarefaction does not forbid 2.4 km/s. It forbids trusting the Lagrange base pressure all the way there.

P5's force is about 1.1 MJ/kg, already a double-base impetus. A hotter lot raises `a₀` only as the square root of force. A 5% increase in force moves `2 a₀` up to about 2.4 km/s. The powder knob does not, by itself, put this goal back into the low-Mach band.

For `mark_2`'s charge ratio near 3, `1 + c / (2 w) = 2.5`, so the Lagrange base pressure is `0.4` of the breech pressure. The single fan falls below that Lagrange value near `0.7 a₀`, about 2700 ft/s.

The runs already in hand are past the line. The closed-form search of `mark_2` at chambrage 1 reports about 9071 ft/s (`2.4 a₀`) with a peak near 79900 psi. The march of that charge agrees within a few feet per second. At chambrage 1.3 the matched march is about 8942 ft/s. Problem 5, about 2550 ft/s, is below `a₀`, and the Lagrange split matches the book there. The early shot is the part the 0D model is entitled to.

## Correction that should not be coded

Do not replace the base pressure with the single-fan formula, and do not take `min(p_Lagrange, p_fan)`.

For this charge ratio the fan undercuts the Lagrange base pressure from about 2700 ft/s onward, and by `2 a₀` it has cut the base pressure to roughly one seventh of the Lagrange value. Integrated over the bore, that stall lands short of a velocity powder guns of this class can reach. The fan describes one expansion from a stagnant reservoir. A closed breech returns reflected waves down the bore, so the base pressure is not that one-fan value.

Carlucci does not give a Pidduck–Kent or other series coefficient for the Mach correction to the Lagrange ratio. Do not invent that coefficient inside `base_pressure` or `chambrage.base_pressure`.

A hard velocity cap at `2 a₀` is also the wrong governor. The goal itself is just above `2 a₀`, so a cap there would reject every design that meets the goal.

## Work to do when this is resumed

1. Report the sound speed with the shot, without changing the pressure or the velocity. During burning, `p / ρ` equals the force, so `a = a₀`. After burnout, `a = a₀ (V_burnout / V)^((γ - 1) / 2)`. Each station, or at least the muzzle station, should carry `a` and `V / a`. Put the helper next to the expansion functions. `shot` and `march` both need it, because both are used as design results.

2. Mark a result provisional when the muzzle velocity exceeds `2 a₀`. The printout from `optimize_shot.py` should show `V / a₀` beside the muzzle velocity. A design past that line remains printable. It is an upper bound pending a wave solution.

3. Stop the search from spending pressure margin on velocity past `2 a₀`. `matched_design` maximizes closed-form muzzle velocity. That is what walks `mark_2` toward 9000 ft/s. For this goal the objective should reward velocity up to 2.4 km/s and stop paying for more. The pressure cap stays. Chambrage stays a held design input, checked by the march after the search, not a search variable.

4. Correct the base pressure with a wave solution of the parked design, not with a new factor in the Lagrange split. `1D/` is a different model (its own gas, propellant, and burn law) and is not a drop-in check of `shot`. Either extend that solver until it can take a shot dict, or write a one-dimensional characteristic march for the same powder, bore, and charge. Compare its muzzle velocity and base pressure with the 0D result at the 2.4 km/s design. The difference is the correction. Only if that comparison produces a simple, repeating factor should a Mach term be added to the 0D base pressure, and the factor has to be written down with the comparison that fixed it.

## Left alone

The Problem 5 checks in `closed_form.py`, `lagrange.py`, `burning.py`, and `expansion.py` stay on the book solution. That muzzle is below `a₀`. Chambrage integrals and `expand` stay the quasi-static model. Hot-tube yield strength does not apply to a single firing. Covolume stays out of this correction.
