"""Figures for checksum.md. Run: python plot_checksum.py"""

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "src" / "9_cryptography")]
from checksum.implementation.checksum import adler32, crc32, fletcher16, luhn_checksum, luhn_validate
from numviz import BLUES, C, save, use_style

use_style()


def luhn_swaps():
    """Swap two adjacent digits in real numbers and ask luhn_validate."""
    caught = np.zeros((10, 10))
    for a in range(10):
        for b in range(10):
            payload = f"4{a}{b}7"
            good = payload + str(luhn_checksum(payload))
            swapped = good[0] + good[2] + good[1] + good[3:]
            caught[a, b] = 0 if a == b else (1 if not luhn_validate(swapped) else 2)
    fig, ax = plt.subplots(figsize=(5.6, 5.2))
    for value, color, label in (
        (1, "#9dc8f7", "swap detected"),
        (2, C.red, "swap missed"),
        (0, "#ececec", "same digit, no error"),
    ):
        rows, cols = np.nonzero(caught == value)
        ax.scatter(cols, rows, s=330, marker="s", color=color, label=label)
    ax.set(xticks=range(10), yticks=range(10), xlabel="second digit", ylabel="first digit", title="Luhn misses only 09 and 90")
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.grid(False)
    ax.legend(loc="upper left", bbox_to_anchor=(1.0, 1.0), markerscale=0.5)
    save(fig, __file__, "checksum_luhn_swaps.svg")


def byte_sum(data):
    return sum(data) % 256


def corrupt(data, kind, rng):
    """Return a damaged copy of ``data`` (a list of byte values)."""
    d = list(data)
    i = int(rng.integers(8, len(d) - 8))
    if kind == "one bit flipped":
        d[i] ^= 1 << int(rng.integers(8))
    elif kind == "neighbouring bytes swapped":
        d[i], d[i + 1] = d[i + 1], d[i]
    elif kind == "+1 on one byte, -1 on another":
        d[i] += 1
        d[i + 3] -= 1
    elif kind == "+1, -2, +1 on neighbours":
        d[i] += 1
        d[i + 1] -= 2
        d[i + 2] += 1
    elif kind == "a 0x00 byte read as 0xFF":
        d[i] = 0xFF
    elif kind == "multiple of the CRC polynomial":
        for k, bit in enumerate(f"{0x104C11DB7:b}"):
            d[i + k // 8] ^= int(bit) << (k % 8)
    return d


KINDS = (
    "one bit flipped",
    "neighbouring bytes swapped",
    "+1 on one byte, -1 on another",
    "+1, -2, +1 on neighbours",
    "a 0x00 byte read as 0xFF",
    "multiple of the CRC polynomial",
)
RULES = (("byte sum", byte_sum), ("Fletcher-16", fletcher16), ("Adler-32", adler32), ("CRC-32", crc32))


def missed_table(trials=300):
    """Percentage of damaged messages that each checksum accepts."""
    rng = np.random.default_rng(4)
    missed = np.zeros((len(KINDS), len(RULES)))
    for row, kind in enumerate(KINDS):
        for _ in range(trials):
            data = rng.integers(2, 254, 64).tolist()
            if "0x00" in kind:
                data = [0 if 8 <= k < 56 else v for k, v in enumerate(data)]
            bad = corrupt(data, kind, rng)
            while bad == data:  # swapping two equal bytes is not an error
                bad = corrupt(data, kind, rng)
            for col, (_, rule) in enumerate(RULES):
                missed[row, col] += rule(bytes(data)) == rule(bytes(bad))
    return 100 * missed / trials


def blind_spots():
    missed = missed_table()
    fig, ax = plt.subplots(figsize=(7.6, 4.4))
    ax.imshow(missed, cmap=BLUES, vmin=0, vmax=130, aspect="auto")
    for (row, col), value in np.ndenumerate(missed):
        ax.text(col, row, f"{value:.0f}%", ha="center", va="center", color="white" if value > 50 else C.ink)
    ax.set(
        xticks=range(len(RULES)),
        xticklabels=[name for name, _ in RULES],
        yticks=range(len(KINDS)),
        yticklabels=KINDS,
        title="Share of damaged messages that pass unnoticed",
    )
    ax.grid(False)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    save(fig, __file__, "checksum_blind_spots.svg")


def short_messages():
    rng = np.random.default_rng(5)
    messages = [bytes(rng.integers(97, 123, 20).tolist()) for _ in range(600)]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.7), sharey=True)
    for ax, rule, title in ((axes[0], adler32, "Adler-32"), (axes[1], crc32, "CRC-32")):
        v = np.array([rule(m) for m in messages])
        ax.plot(v & 0xFFFF, v >> 16, ".", ms=4, color=C.orange)
        ax.set(title=title, xlabel="low 16 bits", xlim=(-1500, 67000), ylim=(-1500, 67000), xticks=[0, 32768, 65535], yticks=[0, 32768, 65535])
        ax.set_aspect("equal")
    axes[0].set_ylabel("high 16 bits")
    axes[0].annotate("all 600 values\nare in here", (3300, 24500), xytext=(16000, 42000), color=C.ink, arrowprops=dict(arrowstyle="->", color=C.gray))
    fig.tight_layout()
    save(fig, __file__, "checksum_short_messages.svg")


if __name__ == "__main__":
    luhn_swaps()
    blind_spots()
    short_messages()
