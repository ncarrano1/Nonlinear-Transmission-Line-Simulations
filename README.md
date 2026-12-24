# Nonlinear Transmission Line Simulations

A nonlinear transmission line (NLTL) sharpens a slow voltage edge into a fast one using only inductors and diodes. This project designs one that turns an 8 ns edge into **1.72 ns at 300 V**, with real diodes, inside their ratings, and with the board layout included. A second design reaches **1.6 ps at 4.4 V** on a gallium arsenide chip.

Everything here is simulated. Nothing has been built or measured.

![Board layout and output edge](results/layout.png)

## Findings

- **The diode's dV/dt rating sets the limit, not its voltage rating.** Dropping real silicon carbide diodes into the basic design put 802 V/ns across parts rated for 200 V/ns.
- **Two diodes in series fix it.** Each one sees half the voltage and half the dV/dt.
- **The board matters as much as the circuit.** Capacitance under the diode pads slowed the same design to about 6 ns on a thin 4-layer board. One diode on each side of the board, with the parts retuned, brought it back to 1.72 ns.
- **Speed costs voltage.** Picosecond edges need tiny on-chip diodes that only survive a few volts.

## Results

| Design | Input edge | Output edge | Voltage | Inside diode ratings? |
|---|---|---|---|---|
| Real diodes, direct swap | 8 ns | 0.98 ns | 300 V | No |
| Two diodes in series, before layout | 8 ns | 1.68 ns | 300 V | Yes |
| **Two in series, with board layout** | 8 ns | **1.72 ns** | **300 V** | **Yes** |
| **Gallium arsenide chip** | 20 ps | **1.6 ps** | **4.4 V** | Generic diode, in the published range |

LTspice and a separate Python solver agree within about 1.5% on these rise times. The board design stayed inside its ratings in all 3,000 runs with random part values.

## How it works

Each section is an inductor in series and a reverse-biased diode to ground. The diode's capacitance falls as voltage rises, and the delay per section is $\sqrt{L\,C(V)}$. The top of the edge therefore travels faster than the bottom and catches up with it, so the edge gets steeper as it moves down the line.

## Try it

- **LTspice:** open `ltspice/nltl_sic_fast.asc` and run it. For the version with board effects, run `ltspice/layout_check.cir`.
- **KiCad:** open `kicad/nltl_section.kicad_pro` for the one-section layout.
- **Python:** `pip install -r requirements.txt`, then `python python/layout.py`.

## More

The [design report](docs/NLTL_Design_Report.pdf) is a PDF summary, with a comparison to published circuits. [Design details](docs/DETAILS.md) has the full results, methods, assumptions, file guide and references. The silicon carbide diode is the Wolfspeed C3D02065E, modeled from its public datasheet. The main assumptions are its package inductance and the part tolerances. One section was laid out, not the full 24.

This is an independent study based on openly published circuit theory. The designs do not represent any specific machine or product.
