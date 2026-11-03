#!/usr/bin/env python
# -*- coding: utf-8 -*-

import argparse
import os

import numpy as np

FIELD_OPTIONS = {
    "x": {
        "data": "STD_top_x_vel.cra",
        "timer": "Timer_STD_top_x_vel.cra",
        "label": r"$v^{top}_x$",
        "name": "x velocity",
        "basename": "vx",
        "log_transform": False,
    },
    "y": {
        "data": "STD_top_y_vel.cra",
        "timer": "Timer_STD_top_y_vel.cra",
        "label": r"$v^{top}_y$",
        "name": "y velocity",
        "basename": "vy",
        "log_transform": False,
    },
    "z": {
        "data": "STD_top_z_vel.cra",
        "timer": "Timer_STD_top_z_vel.cra",
        "label": r"$v^{top}_z$",
        "name": "z velocity",
        "basename": "vz",
        "log_transform": False,
    },
    "state": {
        "data": "STD_state_variable.cra",
        "timer": "Timer_STD_state_variable.cra",
        "label": r"$\theta$",
        "label_transformed": r"$\log_{10}(\theta)$",
        "name": "state variable",
        "basename": "state",
        "log_transform": True,
    },
}


def parse_plot_args():
    parser = argparse.ArgumentParser(
        description="Run the mode III RAS simulation and generate selected field plots."
    )
    parser.add_argument(
        "--field",
        choices=sorted(FIELD_OPTIONS.keys()),
        default="z",
        help="Field to plot: x, y, z, or state.",
    )
    parser.add_argument(
        "--duration",
        type=float,
        default=10.0,
        help="Animation duration in seconds.",
    )
    parser.add_argument(
        "--no-static",
        action="store_true",
        help="Skip initial/final PNG plots.",
    )
    parser.add_argument(
        "--no-animation",
        action="store_true",
        help="Skip MP4 animation generation.",
    )
    parser.add_argument(
        "--beta",
        type=float,
        default=0.4,
        help="Beta parameter for the simulation (default: 0.4).",
    )
    parser.add_argument(
        "--output-folder",
        type=str,
        default="output_mode_III_RAS_3D/",
        help="Folder to save output data and plots (default: output_mode_III_RAS_3D).",
    )
    parser.add_argument(
        "--method",
        choices=["hybrid", "classic", "exp"],
        default="hybrid",
        help="Method for state evolution: hybrid, classic, or exp (default: hybrid).",
    )
    return parser.parse_args()


def _load_field(field_option, nx, nz, folder="."):
    if field_option not in FIELD_OPTIONS:
        valid = ", ".join(FIELD_OPTIONS.keys())
        raise ValueError(
            f"Unknown field option '{field_option}'. Valid options: {valid}"
        )

    field = FIELD_OPTIONS[field_option]
    data_path = os.path.join(folder, field["data"])
    timer_path = os.path.join(folder, field["timer"])
    if not os.path.exists(data_path):
        raise FileNotFoundError(f"Missing data file: {data_path}")
    if not os.path.exists(timer_path):
        raise FileNotFoundError(f"Missing timer file: {timer_path}")

    timer = np.loadtxt(timer_path)
    timer = timer - timer[0]
    nt = len(timer)

    values = np.loadtxt(data_path)
    expected_size = nt * nx * nz
    if values.size != expected_size:
        raise ValueError(
            f"Unexpected data size for {field['data']}: got {values.size}, expected {expected_size}"
        )
    values = np.reshape(values, (nt, nx, nz))
    return field, timer, values


def _prepare_plot_values(values, field):
    if field["log_transform"]:
        positive = values[values > 0]
        if positive.size == 0:
            raise ValueError(
                "State plotting requires positive values for log10 transform."
            )
        min_positive = np.min(positive)
        return np.log10(np.clip(values, min_positive, None))

    return values


def _compute_scale_limits(values):
    vmin = np.min(values)
    vmax = np.max(values)

    if np.isclose(vmin, vmax):
        vmax = vmin * (1.0 + 1e-9) if vmin != 0 else 1e-12

    return vmin, vmax


def _plot_surface_frame(ax, X, Z, frame, timer_value, field, vmin, vmax, wx, wz):
    # Imported here so the simulation part can run without plotting dependencies
    import matplotlib.pyplot as plt

    surf = ax.plot_surface(
        Z,
        X,
        frame,
        cmap="viridis",
        edgecolor="none",
        vmin=vmin,
        vmax=vmax,
    )

    ax.set_xlabel(r"$z$")
    ax.set_ylabel(r"$x$")
    z_label = (
        field.get("label_transformed", field["label"])
        if field["log_transform"]
        else field["label"]
    )
    ax.set_zlabel(z_label)
    ax.set_xlim(0, wz)
    ax.set_ylim(0, wx)
    ax.set_zlim(vmin, vmax)
    ax.set_title(f"{field['name'].title()} at t = {timer_value:.6f}")

    cbar = plt.colorbar(surf, ax=ax, shrink=0.5, aspect=5)
    cbar.mappable.set_clim(vmin, vmax)
    cbar.set_label(z_label)


def _save_static_plots(field, timer, values, X, Z, vmin, vmax, wx, wz, folder="."):
    import matplotlib.pyplot as plt

    os.makedirs(folder, exist_ok=True)
    first_fig = plt.figure()
    first_ax = first_fig.add_subplot(111, projection="3d")
    _plot_surface_frame(
        first_ax, X, Z, values[0, :, :], timer[0], field, vmin, vmax, wx, wz
    )
    first_file = os.path.join(folder, f"initial_{field['basename']}.png")
    first_fig.savefig(first_file, dpi=300, bbox_inches="tight")
    plt.close(first_fig)

    last_fig = plt.figure()
    last_ax = last_fig.add_subplot(111, projection="3d")
    _plot_surface_frame(
        last_ax, X, Z, values[-1, :, :], timer[-1], field, vmin, vmax, wx, wz
    )
    last_file = os.path.join(folder, f"final_{field['basename']}.png")
    last_fig.savefig(last_file, dpi=300, bbox_inches="tight")
    plt.close(last_fig)

    scale_msg = (
        "log10-transformed (linear axis)" if field["log_transform"] else "linear scale"
    )
    print(
        f"Saved static plots for {field['name']} ({scale_msg}): {first_file}, {last_file}"
    )


def plotVelocity(
    field_option="z",
    make_static=True,
    nx=128,
    nz=128,
    wx=2.0,
    wz=2.0,
    output_folder=".",
):
    field, timer, values = _load_field(field_option, nx, nz, folder=output_folder)
    x = np.linspace(0, wx, nx)
    z = np.linspace(0, wz, nz)
    X, Z = np.meshgrid(z, x)

    plot_values = _prepare_plot_values(values, field)
    vmin, vmax = _compute_scale_limits(plot_values)

    if make_static:
        _save_static_plots(
            field, timer, plot_values, X, Z, vmin, vmax, wx, wz, folder=output_folder
        )


def gifVelocity(
    field_option="z",
    make_static=True,
    make_animation=True,
    duration=10.0,
    nx=128,
    nz=128,
    wx=2.0,
    wz=2.0,
    output_folder=".",
):
    field, timer, values = _load_field(field_option, nx, nz, folder=output_folder)
    x = np.linspace(0, wx, nx)
    z = np.linspace(0, wz, nz)
    X, Z = np.meshgrid(z, x)

    plot_values = _prepare_plot_values(values, field)
    vmin, vmax = _compute_scale_limits(plot_values)

    if make_static:
        _save_static_plots(
            field, timer, plot_values, X, Z, vmin, vmax, wx, wz, folder=output_folder
        )
        print(
            f"Plotting {field['name']} with vmin={vmin:.3e}, vmax={vmax:.3e} (log transform: {field['log_transform']})"
        )

    if not make_animation:
        return

    os.makedirs(output_folder, exist_ok=True)
    temp_dir = os.path.join(output_folder, f"temp_frames_{field['basename']}")
    os.makedirs(temp_dir, exist_ok=True)
    filenames = []

    scale_msg = (
        "log10-transformed (linear axis)" if field["log_transform"] else "linear scale"
    )
    print(f"Using {scale_msg} for {field['name']}.")

    print(f"Generating frames for {field['name']} MP4...")
    import matplotlib.pyplot as plt

    for i in range(len(timer)):
        fig = plt.figure(figsize=(10, 8))
        ax = fig.add_subplot(111, projection="3d")
        _plot_surface_frame(
            ax,
            X,
            Z,
            plot_values[i, :, :],
            timer[i],
            field,
            vmin,
            vmax,
            wx,
            wz,
        )

        filename = f"{temp_dir}/frame_{i:04d}.png"
        fig.savefig(filename, dpi=150, bbox_inches="tight")
        filenames.append(filename)
        plt.close(fig)

    print(f"Creating MP4 for {field['name']}...")
    import imageio.v2 as imageio

    images = [imageio.imread(filename) for filename in filenames]
    fps = max(1.0, len(images) / duration)
    output_file = os.path.join(output_folder, f"{field['basename']}_evolution.mp4")
    imageio.mimsave(output_file, images, fps=fps)

    for filename in filenames:
        os.remove(filename)
    os.rmdir(temp_dir)

    print(f"MP4 saved as {output_file}")
