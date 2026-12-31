"""Noninteractive diagnostics, drawn directly from numerical arrays."""

from matplotlib import colormaps
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, Normalize
from matplotlib.figure import Figure
from matplotlib.patches import Patch
import numpy as np

from .boundaries import BOUNDARIES, SOURCES
from .continents import PROVINCES
from .diagnostics import narrow_cells
from .grid import Grid


def elevation_style(sea_level):
    # Separate shallow water and low land even within a few meters of zero.
    colors = [
        (0, "#091b40"), (.22, "#155582"), (.42, "#319abd"),
        (.5, "#a5ece6"), (.5, "#528154"), (.60, "#9faf63"),
        (.71, "#d9c078"), (.83, "#aa7152"), (1, "#fffbf0"),
    ]
    return dict(cmap=LinearSegmentedColormap.from_list("relief", colors, N=2048),
                norm=Normalize(sea_level - 6000, sea_level + 6000))


def draw_map(ax, field, title, **style):
    ax.set_title(title, loc="left", pad=12, weight="bold")
    ax.set_xticks([])
    ax.set_yticks([])
    return ax.imshow(field, interpolation="nearest", aspect="equal", **style)


def elevation_key(fig, axes, image, sea_level):
    key = fig.colorbar(image, ax=axes, orientation="horizontal", aspect=42,
                       shrink=.85, pad=.06, extend="both")
    key.set_label(f"Elevation (m)    /    Sea level {sea_level:g} m")
    key.ax.axvline(sea_level, color="black", lw=1)


def render_surface(out, grid: Grid, elevation, sea_level, *, seam_only=False):
    for seams in ((True,) if seam_only else (False, True)):
        fig = Figure(figsize=(9, 1.2 + 9 * min(1, grid.nz / grid.nx)), layout="constrained")
        ax = fig.subplots()
        if seams:
            dx, dz = grid.nx // 2, grid.nz // 2
            field = grid.translate(elevation, dx, dz)
            title = "Wrapped view    /    Original cuts meet between the red ticks"
            # Mark only the margins so no pixels along a join are hidden.
            for side in (0, 1):
                ax.plot(dx - .5, side * grid.nz - .5, "|", color="#fa3949",
                        ms=16, mew=3, clip_on=False, zorder=3)
                ax.plot(side * grid.nx - .5, dz - .5, "_", color="#fa3949",
                        ms=16, mew=3, clip_on=False, zorder=3)
        else:
            field = elevation
            title = f"Periodic test surface    /    {grid.nx} × {grid.nz} cells"
        image = draw_map(ax, field, title, **elevation_style(sea_level))
        elevation_key(fig, ax, image, sea_level)
        path = out / ("seams.png" if seams else "elevation.png")
        fig.savefig(path, dpi=140, bbox_inches="tight")


def render_world(out, grid, frames, elevations, sea_level, trace):
    """Comparable time slices and numerical diagnostics for the multi-plate run."""
    aspect = min(1, grid.nz / grid.nx)
    style = elevation_style(sea_level)
    comparison = Figure(figsize=(15, 5 * aspect + 1.5), layout="constrained")
    panels = comparison.subplots(1, 3)
    for panel, (name, state) in zip(panels, frames.items(), strict=True):
        title = f"{name.capitalize()}    /    Step {state.step}"
        overview = draw_map(panel, elevations[name], title, **style)
        fig = Figure(figsize=(9, 9 * aspect + 1.6), layout="constrained")
        ax = fig.subplots()
        image = draw_map(ax, elevations[name], title, **style)
        elevation_key(fig, ax, image, sea_level)
        fig.savefig(out / f"{name}_elevation.png", dpi=140, bbox_inches="tight")
    elevation_key(comparison, panels, overview, sea_level)
    comparison.savefig(out / "evolution.png", dpi=140, bbox_inches="tight")
    render_surface(out, grid, elevations["end"], sea_level, seam_only=True)
    render_boundary(out, frames["end"], trace, aspect)
    fig = Figure(figsize=(10, 10 * aspect + 1), layout="constrained")
    ax = fig.subplots()
    colors = ["#11283e", "#97adb9", "#43cbda", "#e69836", "#ff4269", "#9d78ec", "#faf3be", "#bffc63"]
    draw_map(ax, trace["boundary_type"], "Final contacts and raster events",
             cmap=ListedColormap(colors), vmin=-.5, vmax=7.5)
    fig.legend(handles=[Patch(color=c, label=l) for c, l in zip(colors, BOUNDARIES)],
               loc="outside lower center", ncols=4, frameon=False)
    fig.savefig(out / "boundary_type.png", dpi=140, bbox_inches="tight")

    provinces = ListedColormap(["#153954", "#c7b887", "#318779", "#9565bb", "#ff682d"])
    count = max(8, 1 + max(int(f.plate_id.max()) for f in frames.values()))
    palette = list(colormaps["tab10"].colors) + list(colormaps["tab20b"].colors)
    diagnostics = [
        ("birth_source", "Sample origin", ListedColormap(
            ["#102537", "#2186b5", "#ff6240", "#f5ca49", "#73c29d"]), -.5, 4.5),
        ("plate_id", "Plate ID", ListedColormap([palette[i % len(palette)] for i in range(count)]), -.5, count-.5),
        ("crust_type", "Crust type", ListedColormap(["#154770", "#deb66b"]), -.5, 1.5),
        ("age_steps", "Crust age (steps)", "viridis", 0, 350 + frames["end"].step),
        ("uplift_m", "Collision uplift (m)", "magma", 0, 5400),
        ("thickness_m", "Crust thickness (m)", "viridis", 0, 65000),
        ("extension", "Accumulated continental extension (log area ratio)", "inferno", 0, 1.2),
        ("new_ocean", "Oceanic crust formed since step 0",
         ListedColormap(["#11283e", "#47d7c0"]), -.5, 1.5),
        ("province", "Province   /   Active collision takes precedence", provinces, -.5, 4.5),
    ]
    if any(f.rift_damage.any() for f in frames.values()):
        diagnostics.append(("rift_damage", "Tensile damage  /  failure at 1", "inferno", 0, 1.5))
    for key, label, cmap, low, high in diagnostics:
        fig = Figure(figsize=(15, 5 * aspect + 1.5), layout="constrained")
        axes = fig.subplots(1, 3)
        for ax, (name, state) in zip(axes, frames.items(), strict=True):
            image = draw_map(ax, getattr(state, key), f"{name.capitalize()}    /    Step {state.step}",
                             cmap=cmap, vmin=low, vmax=high)
        bar = fig.colorbar(image, ax=axes, orientation="horizontal", aspect=42,
                           shrink=.75, pad=.06, label=label)
        if key == "plate_id":
            bar.set_ticks(range(count))
        if key == "birth_source":
            bar.set_ticks(range(5), labels=SOURCES)
        if key == "crust_type":
            bar.set_ticks([0, 1], labels=["Oceanic", "Continental"])
        if key == "new_ocean":
            bar.set_ticks([0, 1], labels=["Other crust", "New ocean floor"])
        if key == "province":
            bar.set_ticks(range(5), labels=PROVINCES)
        fig.savefig(out / f"{key}.png", dpi=140, bbox_inches="tight")


def render_boundary(out, end, trace, aspect):
    fig = Figure(figsize=(16, 10 * aspect + 1.8), layout="constrained")
    axes = fig.subplots(2, 3)
    categories = ListedColormap(["#11283e", "#36b4c1", "#f6af40"])
    arrivals = trace["arrivals"]
    new = end.new_ocean
    for ax, field, title, labels in [
        (axes[0, 0], np.minimum(arrivals, 2), "Last step arrivals",
         ["Gap", "One", "Overlap"]),
        (axes[0, 1], new.astype(int) + narrow_cells(new), "Surviving new ocean floor",
         ["Other", "New", "Narrow"]),
    ]:
        image = draw_map(ax, field, title, cmap=categories, vmin=-.5, vmax=2.5)
        key = fig.colorbar(image, ax=ax, orientation="horizontal", aspect=30, pad=.05)
        key.set_ticks([0, 1, 2], labels=labels)
    for ax, key, title, high in [
        (axes[0, 2], "gaps", "Gap count by site", end.step),
        (axes[1, 0], "overlaps", "Overlap count by site", end.step),
        (axes[1, 1], "collision_load_m", "Final merged thickness (m)", 65000),
        (axes[1, 2], "thickening_m", "Last step thickening (m)", 4000),
    ]:
        image = draw_map(ax, trace[key], title, cmap="inferno", vmin=0, vmax=high)
        fig.colorbar(image, ax=ax, orientation="horizontal", aspect=30, pad=.05, extend="max")
    fig.savefig(out / "boundary.png", dpi=140, bbox_inches="tight")


def render_spreading(out, grid, frames, elevations):
    """Use a single absolute ocean-floor scale for all three times."""
    ocean = LinearSegmentedColormap.from_list(
        "ocean", ["#081b3a", "#174c82", "#178fa9", "#58cfbf", "#f5f4c4"]
    )
    style = dict(cmap=ocean, norm=Normalize(-5400, -1600))
    height = min(1, grid.nz / grid.nx)
    colors = ["#503781", "#b3a2da", "#ae481e", "#ffc073"]
    labels = ["Plate 1 · initial", "Plate 1 · new", "Plate 2 · initial", "Plate 2 · new"]
    size = (14, 4.6 * height + 1.35)
    plates = Figure(figsize=size, layout="constrained")
    axes = plates.subplots(1, 3)
    comparison = Figure(figsize=size, layout="constrained")
    panels = comparison.subplots(1, 3)
    for ax, overview, (name, crust) in zip(axes, panels, frames.items(), strict=True):
        title = f"{name.capitalize()}    /    Step {crust.step}"
        overview_image = draw_map(overview, elevations[name], title, **style)
        fig = Figure(figsize=(9, 9 * height + 1.6), layout="constrained")
        panel = fig.subplots()
        image = draw_map(panel, elevations[name], title, **style)
        fig.colorbar(image, ax=panel, orientation="horizontal", aspect=42,
                     shrink=.85, pad=.06, label="Ocean floor elevation (m)")
        fig.savefig(out / f"{name}_elevation.png", dpi=140, bbox_inches="tight")

        new = crust.crust_id >= grid.nx * grid.nz
        classes = 2 * (crust.plate_id - 1) + new
        draw_map(ax, classes, title, cmap=ListedColormap(colors), vmin=0, vmax=3)
    comparison.colorbar(overview_image, ax=panels, orientation="horizontal",
                        aspect=50, shrink=.75, pad=.06, label="Ocean floor elevation (m)")
    comparison.savefig(out / "evolution.png", dpi=140, bbox_inches="tight")
    plates.suptitle("Plate ownership and crust created since step 0", weight="bold")
    plates.legend(handles=[Patch(color=c, label=l) for c, l in zip(colors, labels)],
                  loc="outside lower center", ncols=4, frameon=False)
    plates.savefig(out / "plate_ids.png", dpi=140, bbox_inches="tight")


def clean_map(elevation, datum, path, *, cut_x=0, cut_z=0):
    """Write one RGB pixel per sample, with the requested top-left cell."""
    from PIL import Image

    field = np.roll(elevation, (-cut_z, -cut_x), axis=(0, 1))
    style = elevation_style(datum)
    # The two palette halves meet at the datum. Equality belongs to water.
    scaled = style["norm"](field)
    scaled[field == datum] = np.nextafter(.5, 0.)
    rgb = style["cmap"](scaled, bytes=True)[..., :3]
    path.parent.mkdir(parents=True, exist_ok=True)
    Image.fromarray(rgb).save(path, format="PNG")
