import numpy as np
import matplotlib.pyplot as plt

def radial_stress(ro, ri, r, p):
    return p*ri**2 / (ro**2 - ri**2) * (1 - ro**2 / r**2)

def hoop_stress(ro, ri, r, p):
    return p*ri**2 / (ro**2 - ri**2) * (1 + ro**2 / r**2)

def thickness(ri, sigma, p):
    return ri * (np.sqrt((sigma + p)/(sigma - p)) - 1)


if __name__ == "__main__":
    ri = 2 # inches
    t = 2 # inches
    ro = ri + t 
    p = 80000.0 #psi 
    n = 600 # number of points  
    yield_stress = 150000 # psi
    safety_factor = 1.5
    max_allowable_stress = yield_stress / safety_factor

    x = np.linspace(-ro, ro, n)
    y = np.linspace(-ro, ro, n)
    X, Y = np.meshgrid(x, y)
    R = np.hypot(X, Y)
    wall = (R >= ri) & (R <= ro)

    # Leave the bore and the exterior blank. Stress depends only on radius.
    sigma_r = np.full(R.shape, np.nan)
    sigma_theta = np.full(R.shape, np.nan)
    sigma_r[wall] = radial_stress(ro, ri, R[wall], p)
    sigma_theta[wall] = hoop_stress(ro, ri, R[wall], p)

    cmap = plt.cm.coolwarm.copy()
    cmap.set_bad("white")
    theta = np.linspace(0, 2 * np.pi, 400)

    fig, axes = plt.subplots(1, 2, figsize=(11, 5.4), constrained_layout=True)
    for ax, field, title, stress in (
        (axes[0], sigma_theta, "Hoop stress", hoop_stress),
        (axes[1], sigma_r, "Radial stress", radial_stress),
    ):
        image = ax.imshow(
            field,
            extent=(-ro, ro, -ro, ro),
            origin="lower",
            cmap=cmap,
            interpolation="nearest",
            vmin=-max_allowable_stress,
            vmax=max_allowable_stress,
        )
        ax.plot(ri * np.cos(theta), ri * np.sin(theta), color="k", lw=0.8)
        ax.plot(ro * np.cos(theta), ro * np.sin(theta), color="k", lw=0.8)

        inner = float(stress(ro, ri, ri, p))
        outer = float(stress(ro, ri, ro, p))
        for value, radius, angle, name in (
            (max(inner, outer), ri if inner >= outer else ro, 125, "max"),
            (min(inner, outer), ri if inner <= outer else ro, 55, "min"),
        ):
            ang = np.deg2rad(angle)
            where = "bore" if radius == ri else "outside"
            ax.annotate(
                f"{name} {value:,.0f} psi\n{where}",
                xy=(radius * np.cos(ang), radius * np.sin(ang)),
                xytext=(ro * 1.55 * np.cos(ang), ro * 1.55 * np.sin(ang)),
                ha="center",
                va="center",
                fontsize=8,
                arrowprops=dict(arrowstyle="->", color="0.2", shrinkB=2),
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="0.6", alpha=0.95),
            )

        ax.set_aspect("equal")
        ax.set_xlim(-ro * 2.15, ro * 2.15)
        ax.set_ylim(-ro * 1.9, ro * 1.9)
        ax.set_xlabel("x (in)")
        ax.set_ylabel("y (in)")
        ax.set_title(title)
        cbar = fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04, label="psi")
        cbar.ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _pos: f"{v:,.0f}"))

    fig.suptitle(
        f"Cylinder cross-section, ri = {ri:g} in, ro = {ro:g} in, p = {p:,.0f} psi\n"
        f"color scale ±{max_allowable_stress:,.0f} psi allowable "
        f"(yield {yield_stress:,.0f} psi / {safety_factor:g})"
    )
    plt.show()