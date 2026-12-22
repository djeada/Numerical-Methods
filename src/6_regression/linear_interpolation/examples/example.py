"""Reading a calibration table in both directions.

A thermistor's resistance falls as it warms up. The maker lists the resistance
for a few temperatures. Swapping the two columns turns the same table into a
thermometer: measure the resistance and read off the temperature.

Run: python example.py
"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve()
sys.path[:0] = [str(HERE.parents[1]), str(HERE.parents[4] / "tools")]
from implementation.linear_interpolation import linear_interpolation
from numviz import C, use_style


def main():
    use_style()
    temperature = np.array([0.0, 10, 20, 30, 40, 50])  # degrees Celsius
    resistance = np.array([32.65, 19.90, 12.49, 8.06, 5.33, 3.60])  # kilo-ohm
    measured = 10.0

    # The nodes must increase, so the swapped table is reversed.
    reading = linear_interpolation(resistance[::-1], temperature[::-1], measured)
    back = linear_interpolation(temperature, resistance, reading)
    print(f"{measured} kilo-ohm means {reading:.2f} degrees")
    print(f"and {reading:.2f} degrees means {back:.2f} kilo-ohm")

    fig, ax = plt.subplots(layout="constrained")
    ax.plot(temperature, resistance, "o-", color=C.orange, label="table, joined by chords")
    ax.plot([0, reading, reading], [measured, measured, 0], "--", color=C.gray, lw=1.5)
    ax.plot(reading, measured, "o", color=C.red, ms=9, label=f"{measured:.0f} kΩ is {reading:.1f} °C")
    ax.annotate("measure", (3, measured + 0.7), color=C.gray)
    ax.annotate("read off", (reading + 0.7, 1.5), color=C.gray)
    ax.set(xlabel="temperature (°C)", ylabel="resistance (kΩ)", xlim=(0, 52), ylim=(0, 35))
    ax.set_title("A table can be read backwards")
    ax.legend()
    plt.show()


if __name__ == "__main__":
    main()
