import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Button, Slider


if __name__ == "__main__":

    run = np.load("barrel_run.npz")
    times = run["times"]
    projectile = run["projectile"]
    velocity = run["velocity"]
    breech = run["breech"]
    base = run["base"]
    n_frames = len(times)
    state = {"frame": 0, "playing": False, "speed": 8, "from_timer": False}

    fig, axes = plt.subplots(3, 1, sharex=True, figsize=(11, 5.6))
    fig.subplots_adjust(left=0.10, right=0.96, top=0.90, bottom=0.24, hspace=0.28)
    axes[0].plot(times, projectile, color="black")
    axes[0].set_ylabel("projectile (m)")
    axes[1].plot(times, velocity, color="black")
    axes[1].set_ylabel("velocity (m/s)")
    axes[2].plot(times, breech, color="firebrick", label="breech")
    axes[2].plot(times, base, color="steelblue", label="base")
    axes[2].set_ylabel("pressure (Pa)")
    axes[2].set_xlabel("t (s)")
    axes[2].legend(frameon=False, loc="upper right")

    cursors = [ax.axvline(times[0], color="black", linewidth=1) for ax in axes]
    title = fig.suptitle(
        f"t = {times[0]:.5f} s    projectile = {projectile[0]:.3f} m"
    )

    def show_frame(i):
        i = int(np.clip(i, 0, n_frames - 1))
        state["frame"] = i
        for cursor in cursors:
            cursor.set_xdata([times[i], times[i]])
        title.set_text(
            f"t = {times[i]:.5f} s    projectile = {projectile[i]:.3f} m"
            f"    velocity = {velocity[i]:.1f} m/s"
        )
        fig.canvas.draw_idle()

    frame_slider = Slider(
        fig.add_axes([0.12, 0.10, 0.58, 0.03]),
        "frame",
        0,
        max(n_frames - 1, 1),
        valinit=0,
        valstep=1,
    )
    speed_slider = Slider(
        fig.add_axes([0.12, 0.04, 0.58, 0.03]),
        "speed",
        1,
        40,
        valinit=state["speed"],
        valstep=1,
    )
    play_button = Button(fig.add_axes([0.76, 0.07, 0.09, 0.06]), "Play")
    stop_button = Button(fig.add_axes([0.87, 0.07, 0.09, 0.06]), "Stop")

    def on_frame(value):
        if state["from_timer"]:
            return
        state["playing"] = False
        play_button.label.set_text("Play")
        show_frame(value)

    def on_speed(value):
        state["speed"] = int(value)

    def on_play(_event):
        if state["frame"] >= n_frames - 1:
            state["frame"] = 0
        state["playing"] = not state["playing"]
        play_button.label.set_text("Pause" if state["playing"] else "Play")
        fig.canvas.draw_idle()

    def on_stop(_event):
        state["playing"] = False
        play_button.label.set_text("Play")
        state["from_timer"] = True
        frame_slider.set_val(0)
        state["from_timer"] = False
        show_frame(0)

    def on_key(event):
        if event.key == " ":
            on_play(None)
        elif event.key == "left":
            on_frame(state["frame"] - 1)
            state["from_timer"] = True
            frame_slider.set_val(state["frame"])
            state["from_timer"] = False
        elif event.key == "right":
            on_frame(state["frame"] + 1)
            state["from_timer"] = True
            frame_slider.set_val(state["frame"])
            state["from_timer"] = False

    def tick():
        if not state["playing"]:
            return
        nxt = state["frame"] + state["speed"]
        if nxt >= n_frames:
            nxt = n_frames - 1
            state["playing"] = False
            play_button.label.set_text("Play")
        state["from_timer"] = True
        frame_slider.set_val(nxt)
        state["from_timer"] = False
        show_frame(nxt)

    frame_slider.on_changed(on_frame)
    speed_slider.on_changed(on_speed)
    play_button.on_clicked(on_play)
    stop_button.on_clicked(on_stop)
    fig.canvas.mpl_connect("key_press_event", on_key)
    timer = fig.canvas.new_timer(interval=30)
    timer.add_callback(tick)
    timer.start()
    plt.show()
