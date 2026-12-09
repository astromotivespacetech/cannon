import numpy as np
import matplotlib.pyplot as plt


# The ferrule is a conical frustum on a rod that is radially rigid and
# axially free. The large end faces the pressure. Gas on that face drives
# the ferrule into a matching conical seat; the small end is free. alpha
# is the cone half-angle from the rod axis. A slice at a given station is
# treated as a tube of that outer radius. Seat friction is Coulomb and
# fully mobilized against insertion. The rod floats: bore friction only
# transfers the gas load on the rod end into the ferrule, opposing
# blow-out, and the tail beyond the ferrule is unloaded. Gas does not act
# on the cone.


def frustum(bore, r_small, r_large, alpha):
    """Length and areas of the conical ferrule.

    bore is the rod radius, which is also the ferrule bore once the bore
    is seated. r_small and r_large are the outer radii at the two ends.
    alpha is the half-angle from the axis, in radians. The projected area
    is the annulus the seat reaction acts through axially. The face area
    is the annulus the gas (or a follower) loads.
    """
    if not (0.0 < alpha < 0.5 * np.pi):
        raise ValueError("half-angle has to lie between 0 and 90 degrees")
    if not (bore < r_small < r_large):
        raise ValueError("radii have to increase from the rod to the small end to the large end")
    return {
        "length": (r_large - r_small) / np.tan(alpha),
        "slant": (r_large - r_small) / np.sin(alpha),
        "projected": np.pi * (r_large**2 - r_small**2),
        "face": np.pi * (r_large**2 - bore**2),
    }


def face_force(pressure, r_large, bore):
    """Axial compressive load on the large face.

    pressure acts on the annulus between the rod and the large radius.
    """
    return pressure * np.pi * (r_large**2 - bore**2)


def slice_response(bore, outer, modulus, poisson, crush, axial_stress, bore_growth=0.0):
    """Contact pressures in one axial slice, from Lamé's solution.

    outer is the outer radius at this station. crush is how far the seat
    has displaced that surface inward. bore_growth is how far the bore has
    expanded onto the rod; a bore machined to the rod radius uses zero.
    axial_stress is signed, tension positive.

    The radial displacement is

        u(r) = r/E * [(1-nu)*C1 + (1+nu)*C2/r**2 - nu*axial_stress]

    with sigma_r = C1 - C2/r**2 and sigma_theta = C1 + C2/r**2.
    u(bore) = bore_growth and u(outer) = -crush.

    With both displacements held at zero, both contact pressures equal
    nu/(1-nu) times the axial compression. That is the confined-washer
    result, recovered here as a special case.
    """
    if outer <= bore:
        raise ValueError("outer radius has to exceed the bore")
    a = 1.0 - poisson
    b = 1.0 + poisson
    c2 = (
        modulus * (bore_growth / bore + crush / outer)
        * bore**2 * outer**2
        / (b * (outer**2 - bore**2))
    )
    c1 = (modulus * bore_growth / bore + poisson * axial_stress - b * c2 / bore**2) / a
    sigma_r_bore = c1 - c2 / bore**2
    sigma_r_outer = c1 - c2 / outer**2
    sigma_theta_bore = c1 + c2 / bore**2
    sigma_theta_outer = c1 + c2 / outer**2
    return {
        "p_rod": -sigma_r_bore,
        "p_outer": -sigma_r_outer,
        "sigma_r_bore": sigma_r_bore,
        "sigma_r_outer": sigma_r_outer,
        "sigma_theta_bore": sigma_theta_bore,
        "sigma_theta_outer": sigma_theta_outer,
        "c1": c1,
        "c2": c2,
    }


def von_mises(sigma_r, sigma_theta, sigma_z):
    """Equivalent stress from the three principal stresses."""
    return np.sqrt(
        0.5 * (
            (sigma_r - sigma_theta) ** 2
            + (sigma_theta - sigma_z) ** 2
            + (sigma_z - sigma_r) ** 2
        )
    )


def cone_pressure(p_outer, alpha, mu_seat):
    """Normal pressure on the cone from the tube's outer pressure.

    Resolving the cone traction onto a cylindrical surface gives

        p_outer = p_cone * (1 - mu_seat * tan(alpha))

    The term in parentheses has to stay positive. Past that point friction
    on the cone cancels the inward load and the slice model does not apply.
    """
    scale = 1.0 - mu_seat * np.tan(alpha)
    if scale <= 0.0:
        raise ValueError("seat friction cancels the inward load; reduce mu or open the angle")
    return p_outer / scale


def march(bore, r_small, r_large, alpha, crush, modulus, poisson, mu_seat, mu_rod, force, rod_end, stations=201):
    """Carry the axial load from the large end down to the small end.

    force is the gas load on the ferrule face. rod_end is the gas load on
    the rod end. The rod is floating and stuck, so bore friction delivers
    rod_end into the ferrule, spread evenly along the grip, in the seating
    direction. Each station then reacts its share through the cone. A free
    small end is seated when the remainder there is zero.

    The walk uses the force entering each slice and the mid-slice radius.
    capacity is the friction that slice could supply if slip were fully
    developed. The rod sticks when the sum of those exceeds rod_end.
    """
    radii = np.linspace(r_large, r_small, stations)
    cot = 1.0 / np.tan(alpha)
    tan = np.tan(alpha)
    length = (r_large - r_small) / tan
    remaining = force
    rows = []
    for i in range(stations - 1):
        dr = radii[i] - radii[i + 1]
        dz = dr / tan
        outer = 0.5 * (radii[i] + radii[i + 1])
        share = rod_end * dz / length
        remaining += share
        area = np.pi * (outer**2 - bore**2)
        axial_stress = -remaining / area
        local = slice_response(bore, outer, modulus, poisson, crush, axial_stress)
        # Negative contact is tension on the boundary. It is kept so the
        # crush solve stays linear; a seated ferrule has both pressures positive.
        p_cone = cone_pressure(local["p_outer"], alpha, mu_seat)
        p_rod = local["p_rod"]
        seat = p_cone * (2.0 * np.pi * outer * dr) * (1.0 + mu_seat * cot)
        capacity = mu_rod * max(p_rod, 0.0) * (2.0 * np.pi * bore * dz)
        z0 = (r_large - radii[i]) / tan
        z1 = (r_large - radii[i + 1]) / tan
        remaining -= seat
        vm = max(
            von_mises(local["sigma_r_bore"], local["sigma_theta_bore"], axial_stress),
            von_mises(local["sigma_r_outer"], local["sigma_theta_outer"], axial_stress),
        )
        rows.append({
            "outer": outer,
            "p_rod": p_rod,
            "p_cone": p_cone,
            "p_outer": local["p_outer"],
            "von_mises": vm,
            "axial_stress": axial_stress,
            "c1": local["c1"],
            "c2": local["c2"],
            "z0": z0,
            "z1": z1,
            "seat": seat,
            "rod_share": share,
            "capacity": capacity,
        })
    return {"remaining": remaining, "slices": rows}


def seated_crush(bore, r_small, r_large, alpha, modulus, poisson, mu_seat, mu_rod, force, rod_end):
    """The inward crush at which the small end is free of axial load.

    Contact pressure is linear in the crush, and the floating rod adds a
    fixed end load, so two marches give the slope and the crush that leaves
    zero force at the small end. A negative result means the applied load
    does not seat the ferrule.
    """
    trial = 1e-4
    at_zero = march(
        bore, r_small, r_large, alpha, 0.0, modulus, poisson, mu_seat, mu_rod, force, rod_end
    )
    at_trial = march(
        bore, r_small, r_large, alpha, trial, modulus, poisson, mu_seat, mu_rod, force, rod_end
    )
    slope = (at_trial["remaining"] - at_zero["remaining"]) / trial
    return -at_zero["remaining"] / slope


def yielded_pressure(r_small, r_large, alpha, mu_seat, pressure):
    """One normal pressure once the ferrule can carry no shear.

    A yielded ferrule with no shear strength puts the same normal pressure
    on the bore and on the cone. The seat carries the gas on the whole
    large circle: the ferrule face directly, and the rod end through bore
    friction. Seat friction adds axial resistance:

        P * pi * r_large**2 = p * projected * (1 + mu_seat * cot(alpha))
    """
    projected = np.pi * (r_large**2 - r_small**2)
    total = pressure * np.pi * r_large**2
    cot = 1.0 / np.tan(alpha)
    return total / (projected * (1.0 + mu_seat * cot))


def stick_pressure(pressure, bore, mu_rod, length):
    """Bore pressure at which even friction balances the rod end load.

    The end load is spread evenly along the grip. The shear stress is
    P*bore/(2*length), so the contact pressure has to reach

        P * bore / (2 * mu_rod * length)

    everywhere. Above that the rod sticks and the friction falls back to
    the end load. Below it, the rod slides out.
    """
    return pressure * bore / (2.0 * mu_rod * length)


def plot_cross_section(bore, r_small, r_large, alpha, pressure, slices, housing_radius, yield_stress):
    """Diametral section of the rod, ferrule, and housing.

    z = 0 is the loaded face. z increases toward the low-pressure side.
    The chamber gas is hydrostatic at the gas pressure. The ferrule uses
    the Lamé field of each march slice. The housing at each station is a
    tube under the seat's radial pressure, plus the axial force collected
    from its own face and from the cone. The rod floats. Gas compresses
    the wetted stub. Along the grip, bore friction takes that end load
    out of the rod and into the ferrule, so the axial force falls from
    the end load to zero. The tail is unloaded.

    Signed stresses use tension positive and a scale of ±yield. von Mises
    uses 0 to yield. A value past the scale is clipped. The axial panel
    marks the unloaded tail.
    """
    if housing_radius <= r_large:
        raise ValueError("housing radius has to clear the large end of the ferrule")
    length = (r_large - r_small) / np.tan(alpha)
    tan = np.tan(alpha)
    z_lo = -0.25 * length
    z_hi = length + 0.45 * length
    ny, nz = 420, 720
    y = np.linspace(-housing_radius, housing_radius, ny)
    z = np.linspace(z_lo, z_hi, nz)
    Z, Y = np.meshgrid(z, y)
    radius = np.abs(Y)

    sigma_r = np.full(Z.shape, np.nan)
    sigma_theta = np.full(Z.shape, np.nan)
    sigma_z = np.full(Z.shape, np.nan)

    gas = (Z < 0.0) & (Z >= z_lo) & (radius > bore) & (radius <= housing_radius)
    sigma_r[gas] = -pressure
    sigma_theta[gas] = -pressure
    sigma_z[gas] = -pressure

    # Housing. The cone is the seat over the ferrule; past the tip the
    # bore is a straight hole at r_small and the small end is clear of it.
    cone = r_large - Z * tan
    seat = (Z >= 0.0) & (Z <= length)
    inner = np.where(seat, cone, r_small)
    housing = (Z >= 0.0) & (Z <= z_hi) & (radius > inner) & (radius <= housing_radius)
    face = pressure * np.pi * (housing_radius**2 - r_large**2)
    carried = face
    for row in slices:
        band = (Z >= row["z0"]) & (Z < row["z1"]) & housing
        ri = np.clip(r_large - Z * tan, 1e-6, None)
        wall = housing_radius**2 - ri**2
        radial = row["p_outer"] * ri**2 / wall
        rr = radius[band]
        sigma_r[band] = radial[band] * (1.0 - housing_radius**2 / rr**2)
        sigma_theta[band] = radial[band] * (1.0 + housing_radius**2 / rr**2)
        sigma_z[band] = -carried / (np.pi * wall[band])
        carried += row["seat"]
    downstream = (Z >= length) & housing
    ri_hole = r_small
    sigma_r[downstream] = 0.0
    sigma_theta[downstream] = 0.0
    sigma_z[downstream] = -carried / (np.pi * (housing_radius**2 - ri_hole**2))

    # Ferrule, overwriting any housing pixels on the shared cone line.
    for index, row in enumerate(slices):
        z_stop = row["z1"] if index < len(slices) - 1 else row["z1"] + 1e-15
        band = (Z >= row["z0"]) & (Z < z_stop)
        ferrule = band & (radius >= bore) & (radius <= r_large - Z * tan)
        rr = radius[ferrule]
        sigma_r[ferrule] = row["c1"] - row["c2"] / rr**2
        sigma_theta[ferrule] = row["c1"] + row["c2"] / rr**2
        sigma_z[ferrule] = row["axial_stress"]

    # Rod. The stub carries the end load. Friction along the grip, stored
    # as rod_share, feeds that load into the ferrule, and the tail is free.
    area = np.pi * bore**2
    stub = (radius <= bore) & (Z < 0.0) & (Z >= z_lo)
    sigma_r[stub] = -pressure
    sigma_theta[stub] = -pressure
    sigma_z[stub] = -pressure
    carried_off = 0.0
    end = pressure * area
    for index, row in enumerate(slices):
        z_stop = row["z1"] if index < len(slices) - 1 else row["z1"] + 1e-15
        band = (radius <= bore) & (Z >= row["z0"]) & (Z < z_stop)
        sigma_r[band] = -row["p_rod"]
        sigma_theta[band] = -row["p_rod"]
        sigma_z[band] = -(end - carried_off) / area
        carried_off += row["rod_share"]
    tail = (radius <= bore) & (Z >= length) & (Z <= z_hi)
    sigma_r[tail] = 0.0
    sigma_theta[tail] = 0.0
    sigma_z[tail] = 0.0

    equivalent = np.full(Z.shape, np.nan)
    known = np.isfinite(sigma_r) & np.isfinite(sigma_theta) & np.isfinite(sigma_z)
    equivalent[known] = von_mises(sigma_r[known], sigma_theta[known], sigma_z[known])
    equivalent[gas] = np.nan

    signed = plt.cm.coolwarm.copy()
    signed.set_bad("white")
    shear = plt.cm.magma.copy()
    shear.set_bad("white")
    extent = [z_lo, z_hi, -housing_radius, housing_radius]
    fields = (
        (sigma_r, "Radial stress", signed, -yield_stress, yield_stress),
        (sigma_theta, "Hoop stress", signed, -yield_stress, yield_stress),
        (sigma_z, "Axial stress", signed, -yield_stress, yield_stress),
        (equivalent, "von Mises stress", shear, 0.0, yield_stress),
    )

    fig, axes = plt.subplots(2, 2, figsize=(12, 7.4), constrained_layout=True)
    for ax, (field, title, cmap, vmin, vmax) in zip(axes.ravel(), fields):
        image = ax.imshow(
            field,
            extent=extent,
            origin="lower",
            cmap=cmap,
            interpolation="nearest",
            vmin=vmin,
            vmax=vmax,
            aspect="equal",
        )
        _section_outline(ax, bore, r_small, r_large, length, housing_radius, z_lo, z_hi, tan)
        ax.set_xlim(z_lo, z_hi)
        ax.set_ylim(-housing_radius, housing_radius)
        ax.set_xlabel("z (in)")
        ax.set_ylabel("y (in)")
        ax.set_title(title)
        label = dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="none", alpha=0.85)
        ax.text(0.55 * z_lo, 0.62 * housing_radius, "gas", ha="center", va="center", fontsize=8, bbox=label)
        ax.text(0.55 * length, 0.78 * housing_radius, "housing", ha="center", va="center", fontsize=8, bbox=label)
        cbar = fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="psi")
        cbar.ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _pos: f"{v:,.0f}"))

    z_label = 0.25 * length
    r_label = r_large - z_label * tan
    axes[0, 0].annotate(
        "ferrule",
        xy=(z_label, 0.5 * (bore + r_label)),
        xytext=(z_label, 0.72 * housing_radius),
        ha="center",
        va="bottom",
        fontsize=8,
        arrowprops=dict(arrowstyle="->", color="0.2", shrinkB=2),
        bbox=dict(boxstyle="round,pad=0.2", facecolor="white", edgecolor="0.6", alpha=0.95),
    )

    axes[1, 0].annotate(
        "rod tail 0 psi",
        xy=(0.5 * (length + z_hi), 0.0),
        xytext=(0.5 * (length + z_hi), 0.55 * housing_radius),
        ha="center",
        va="bottom",
        fontsize=8,
        arrowprops=dict(arrowstyle="->", color="0.2", shrinkB=2),
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="0.6", alpha=0.95),
    )
    fig.suptitle(
        f"Diametral section, rod radius {bore:g} in, ferrule {r_small:g}–{r_large:g} in, "
        f"half-angle {np.rad2deg(alpha):.0f}°\n"
        f"gas {pressure:,.0f} psi on the left; color scale to yield {yield_stress:,.0f} psi; "
        f"compression is negative"
    )
    return fig


def _section_outline(ax, bore, r_small, r_large, length, housing_radius, z_lo, z_hi, tan):
    """Black edges of the rod, the ferrule, and the housing."""
    z_cone = np.array([0.0, length])
    r_cone = r_large - z_cone * tan
    for sign in (1.0, -1.0):
        ax.plot([z_lo, z_hi], [sign * bore, sign * bore], color="k", lw=0.6)
        ax.plot(z_cone, sign * r_cone, color="k", lw=0.7)
        ax.plot([0.0, 0.0], [sign * bore, sign * r_large], color="k", lw=0.7)
        ax.plot([length, length], [sign * bore, sign * r_small], color="k", lw=0.7)
        ax.plot([0.0, 0.0], [sign * r_large, sign * housing_radius], color="k", lw=0.7)
        ax.plot([length, z_hi], [sign * r_small, sign * r_small], color="k", lw=0.7)
        ax.plot([z_hi, z_hi], [sign * r_small, sign * housing_radius], color="k", lw=0.7)
        ax.plot([0.0, z_hi], [sign * housing_radius, sign * housing_radius], color="k", lw=0.7)


if __name__ == "__main__":
    rod_radius = 0.01  # in
    r_small = 0.02  # in, outer radius at the free end
    r_large = 0.05  # in, outer radius at the loaded face
    half_angle = np.deg2rad(10.0)
    pressure = 80000.0  # psi
    mu_seat = 0.15
    mu_rod = 0.15
    modulus = 30.0e6  # psi, steel ferrule
    poisson = 0.29
    yield_stress = 150000.0  # psi
    housing_radius = 0.10  # in, outer radius of the bulkhead in the section

    # Step 1. Cone geometry. The pocket is this cone, deeper than `length`
    # so the small end does not bottom and steal axial load from the seat.
    shape = frustum(rod_radius, r_small, r_large, half_angle)
    print("step 1  geometry")
    print(f"  axial length       {shape['length']:.4f} in")
    print(f"  slant height       {shape['slant']:.4f} in")
    print(f"  face area          {shape['face']:.6f} in^2")
    print(f"  projected area     {shape['projected']:.6f} in^2")

    # Step 2. Load on the large face. The floating rod's own end load is
    # separate; bore friction brings it into the ferrule along the grip.
    force = face_force(pressure, r_large, rod_radius)
    rod_end = pressure * np.pi * rod_radius**2
    print("step 2  axial load on the large face")
    print(f"  ferrule face       {force:.1f} lbf")
    print(f"  rod end            {rod_end:.1f} lbf")
    print(f"  face stress        {force / shape['face']:.0f} psi")

    # Step 3. Crush that puts the face load and the rod end into the seat.
    crush = seated_crush(
        rod_radius, r_small, r_large, half_angle, modulus, poisson, mu_seat, mu_rod, force, rod_end
    )
    advance = crush / np.tan(half_angle)
    print("step 3  radial crush that frees the small end")
    print(f"  crush              {crush:.6e} in")
    print(f"  axial advance      {advance:.6e} in")

    # Step 4. Contact pressures along the cone at that crush.
    seated = march(
        rod_radius, r_small, r_large, half_angle, crush, modulus, poisson,
        mu_seat, mu_rod, force, rod_end,
    )
    p_rod = np.array([row["p_rod"] for row in seated["slices"]])
    p_cone = np.array([row["p_cone"] for row in seated["slices"]])
    vm = np.array([row["von_mises"] for row in seated["slices"]])
    print("step 4  elastic contact along the cone")
    print(f"  force left at tip  {seated['remaining']:.3e} lbf")
    print(f"  rod pressure       {p_rod.min():.0f} to {p_rod.max():.0f} psi")
    print(f"  cone pressure      {p_cone.min():.0f} to {p_cone.max():.0f} psi")
    print(f"  peak von Mises     {vm.max():.0f} psi")

    # Step 5. If the wall has yielded, the elastic pressures are not the ones
    # to size to. A ferrule with no shear strength carries one normal pressure,
    # fixed by axial equilibrium alone.
    yielded = vm.max() > yield_stress
    p_yielded = yielded_pressure(r_small, r_large, half_angle, mu_seat, pressure)
    print("step 5  yield check")
    print(f"  yield stress       {yield_stress:.0f} psi")
    print(f"  yielded            {yielded}")
    print(f"  no-shear pressure  {p_yielded:.0f} psi on both faces")

    # Step 6. Both faces have to stay above the gas pressure. The elastic
    # comparison counts only while the wall is below yield. Past yield the
    # no-shear pressure is the floor on the contact.
    elastic_contact = min(p_rod.min(), p_cone.min())
    print("step 6  seal")
    print(f"  elastic minimum    {elastic_contact:.0f} psi")
    print(f"  elastic / gas      {elastic_contact / pressure:.3f}")
    print(f"  elastic seals      {elastic_contact > pressure and not yielded}")
    print(f"  no-shear / gas     {p_yielded / pressure:.3f}")
    print(f"  no-shear seals     {p_yielded > pressure}")

    # Step 7. The taper stays put after the load comes off when the seat
    # friction's axial part exceeds the normal's axial part: tan(alpha) < mu.
    locks = np.tan(half_angle) < mu_seat
    print("step 7  self-locking")
    print(f"  friction angle     {np.rad2deg(np.arctan(mu_seat)):.2f} deg")
    print(f"  half-angle         {np.rad2deg(half_angle):.2f} deg")
    print(f"  stays seated       {locks}")

    # Step 8. The rod is free. It sticks where the bore pressure is at least
    # the even-shear value, and the tail beyond the ferrule carries nothing.
    need = stick_pressure(pressure, rod_radius, mu_rod, shape["length"])
    print("step 8  floating rod")
    print(f"  end force          {rod_end:.2f} lbf")
    print(f"  contact needed     {need:.0f} psi")
    print(f"  minimum contact    {p_rod.min():.0f} psi")
    print(f"  rod sticks         {bool(p_rod.min() >= need)}")
    print(f"  tail stress        0 psi")

    plot_cross_section(
        rod_radius, r_small, r_large, half_angle, pressure,
        seated["slices"], housing_radius, yield_stress,
    )
    plt.show()
