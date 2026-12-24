# Nonlinear Transmission Line Simulations

Simulated nonlinear transmission lines (NLTLs) that sharpen rising edges into 50 Ω, from nanoseconds at 300 V to picoseconds at a few volts. Each is modeled in LTspice and checked against a separate Python solver.

| Design | Input edge | Output edge | Output | Realistic part? |
|---|---|---|---|---|
| Generic diode, 24 sections | 8 ns | 0.54 ns | 300 V | No, ideal diode |
| Real SiC diode, direct swap, 24 sections | 8 ns | 0.98 ns | 300 V | No, exceeds ratings |
| Real SiC diode, redesigned, 6 sections | 8 ns | 2.75 ns | 300 V | Yes |
| Real SiC diode, fast, 22 sections, 2 in series | 8 ns | 1.68 ns | 300 V | Yes, before board layout |
| **Fast design on a real board layout, 24 sections** | 8 ns | **1.72 ns** | **300 V** | **Yes, with extracted strays** |
| **GaAs chip, 70 sections** | 20 ps | **1.6 ps** | **4.4 V** | **Generic values, in the published range** |

![Input and output waveforms](results/nltl_basic.png)

## How it works

The line is 24 sections, each a series inductor and a reverse-biased diode to ground. The diode acts as a capacitor that shrinks as voltage rises:

$$C(V)=\frac{C_{J0}}{(1+V/V_J)^{M}}$$

The delay per section is $\sqrt{L\,C(V)}$, so the high-voltage part of the edge travels faster than the low-voltage part and catches up with it. The edge steepens until the discrete sections limit it.

The inductor is chosen so a full 0 to 300 V step sees 50 Ω, using the average capacitance over that step:

$$C_\text{eff}=\frac{1}{V}\int_0^V C(v)\,dv = 10.9\ \text{pF},\qquad L=Z_0^2\,C_\text{eff}=27.2\ \text{nH}$$

## Generic diode

| Quantity | LTspice | Python |
|---|---|---|
| Output rise time, 10–90% | 0.541 ns | 0.534 ns |
| Output peak | 324 V | 325 V |

Replacing the diodes with fixed capacitors leaves the edge at 8.0 ns, so the sharpening comes from the nonlinearity.

Effect of section count (Python):

| Sections | Rise time (ns) | Output peak (V) |
|---|---|---|
| 8 | 4.80 | 302 |
| 12 | 3.51 | 302 |
| 16 | 3.03 | 306 |
| 20 | 0.72 | 316 |
| **24** | **0.53** | **325** |
| 28 | 0.46 | 342 |
| 32 | 0.42 | 370 |

### Limitations

- **Internal overvoltage:** nodes inside the line reach about 489 V, well above the 300 V output.
- **Ringing:** the top of the pulse rings because the line is made of discrete sections.
- **Falling edge:** it slows from 8 ns to about 15.6 ns. Only the rising edge is sharpened.

## Real SiC diode

The diode is the Wolfspeed C3D02065E, a 650 V, 2 A SiC Schottky. Its model is fitted to typical values in the [public datasheet](https://assets.wolfspeed.com/uploads/2020/12/C3D02065E.pdf) (Rev. 7). It is not the manufacturer's SPICE model.

| Quantity | Datasheet | Fitted model |
|---|---|---|
| Capacitance at 0 V | 175 pF | 175.0 pF |
| Capacitance at 200 V | 10.5 pF | 10.5 pF |
| Capacitance at 400 V | 8.5 pF | 8.5 pF |
| Capacitive charge at 400 V | 5.8 nC | 5.8 nC |
| Stored energy at 400 V | 0.8 µJ | 0.82 µJ |

![Output edges and diode stress](results/nltl_sic.png)

Swapping this diode into the 24-section line gives a fast edge but overstresses the diode. The first redesign uses fewer sections, two diodes in parallel and a damping resistor in each section. The fast version puts two diodes in series, so each one sees half the voltage and half the dV/dt.

| LTspice result | Limit | Direct swap | Redesigned | Fast |
|---|---|---|---|---|
| Sections | | 24 | 6 | 22 |
| Diodes per section | | 1 | 2 parallel | 2 series |
| Total diodes | | 24 | 12 | 44 |
| Inductor | | 41 nH | 82 nH | 24 nH |
| Damping resistor | | none | 6.2 Ω | 15 Ω |
| Output rise time, 10–90% | | 0.98 ns | 2.75 ns | 1.68 ns |
| Output peak | | 450 V | 305 V | 307 V |
| Peak voltage per diode | 650 V | 650 V | 330 V | 164 V |
| Peak dV/dt per diode | 200 V/ns | 802 V/ns | 158 V/ns | 150 V/ns |

The Python solver agrees within about 1.5% on every simulated value in this table.

**Why it slows down:** the sharpened edge is itself a dV/dt stress. With one diode across the full 300 V, 200 V/ns corresponds to a 10–90% edge of at least $0.8 \times 300 / 200 = 1.2$ ns. Voltages inside the line run higher than at the output, so the practical limit is slower than that. Diodes in series get around this by splitting the voltage.

## Speed limit

![Fastest rise time against stack height and package inductance](results/limits.png)

A numerical search looked for the fastest edge at 300 V that kept each diode at or below 165 V/ns and 520 V, with at most 10% overshoot and no dip below 90%.

- **One diode deep:** about 2 ns. The dV/dt rating sets the limit, and lower package inductance does not help.
- **Two in series:** about 1.6 ns with 5 nH packages. More diodes in series give no real gain, because package inductance becomes the limit.
- **Low-inductance packages:** at 1 nH, four in series reach about 0.85 ns, but that takes 172 diodes.

These are the best designs found, not a proven minimum.

### Tolerance check

Each design was run 3,000 times with random part values: diode capacitance ±10% by lot and ±10% by part, inductors and resistors ±5%, package inductance ±30%, load ±2%. These ranges are assumed.

| Design | Rise time, 1–99% | Worst dV/dt | Inside ratings |
|---|---|---|---|
| 6 sections | 2.63–2.96 ns | 176 V/ns | 100% |
| **22 sections, 24 nH, 15 Ω** | **1.55–1.85 ns** | **190 V/ns** | **100%** |
| 22 sections, 22 nH, 12 Ω | 1.44–1.75 ns | 204 V/ns | 99.8% |

### Board checks

The fast design was rerun in LTspice with effects a real board would add. The rise times here are relative to the settled output, 297 V.

| Case | Rise time | Peak dV/dt per diode |
|---|---|---|
| Baseline | 1.67 ns | 150 V/ns |
| +1 nH stray per section | 1.70 ns | 150 V/ns |
| +2 nH stray per section | 1.74 ns | 149 V/ns |
| +4 nH stray per section | 1.80 ns | 147 V/ns |
| +0.5 pF stray per section | 1.70 ns | 146 V/ns |
| +1 pF stray per section | 1.73 ns | 142 V/ns |
| +2 pF stray per section | 1.79 ns | 134 V/ns |
| +2 nH and +1 pF per section | 1.79 ns | 141 V/ns |
| Diode resistance doubled (hot) | 1.68 ns | 149 V/ns |
| 40 Ω load | 1.72 ns | 133 V/ns |
| 60 Ω load | 1.63 ns | 165 V/ns |

Every case stays inside the ratings. These cases do not include the capacitance of the diode pads, which turned out to matter more than anything in this table. The next section covers it.

## Board layout

![Section layout and output edge](results/layout.png)

Each diode's cathode tab sits on a large copper pad, and that pad is a capacitor to ground. With the parts chosen above, the board alone can slow the edge from 1.68 ns to almost 6 ns.

Four ways to lay out one section were extracted and simulated. The last column retunes the inductor, damping resistor and number of sections for each layout.

| Layout | Pad capacitance, D1 and D2 | Branch loop | Original parts | Retuned |
|---|---|---|---|---|
| One side, 2-layer, solid ground | 2.2 and 2.4 pF | 11.6 nH | 2.32 ns | 1.74 ns, 26 sections |
| One side, 4-layer, ground 0.2 mm below | 11.9 and 13.0 pF | 4.4 nH | 5.98 ns | 1.73 ns, 30 sections |
| One side, ground removed under the diodes | 0.9 and 1.1 pF | 16.4 nH | 2.17 ns | 1.94 ns, 26 sections |
| **One diode on each side** | **0.8 and 0.4 pF** | **9.8 nH** | **1.96 ns** | **1.63 ns, 24 sections** |

- **Removing ground under the pads** cuts capacitance but makes the current loop bigger, so it helps less than expected.
- **One diode on each side** folds the current back on itself, which keeps both low.
- **Retuning matters more than the layout.** A plain 2-layer, one-sided board gets within about 0.1 ns once the parts are chosen for it.

The chosen layout is in `kicad/`: one section, 2-layer, 1.6 mm, with a real inductor (Coilcraft 0908SQ-22N, 21.5 nH) and a 10 Ω 1206 resistor. It passes KiCad's electrical and design rule checks with 1.25 mm clearance on the high-voltage nets. The rise time is slightly slower than in the table above because this board uses more damping for rating margin, and its extraction covers more of the copper. Extracted from that file:

| Result, 24 sections | LTspice | Python |
|---|---|---|
| Output rise time, 10–90% | 1.72 ns | 1.72 ns |
| Output peak | 322 V | 320 V |
| Peak voltage per diode | 179 V | 179 V |
| Peak dV/dt per diode | 156 V/ns | 156 V/ns |

In 3,000 random cases the rise time was 1.53 to 1.91 ns (1–99%), the worst dV/dt was 193 V/ns, and every case stayed inside the ratings.

**Method:** capacitance comes from a field solver in `python/layout.py`, which is within 4% of the standard microstrip formula. Loop inductance comes from FastHenry. Each diode is modeled as a flat metal strap plus 1.5 nH (assumed) for its bond wire. Coupling between neighboring sections is included and is small, about 0.2 nH.

## Limitations of the SiC designs

- **Package inductance is assumed:** the datasheet does not give it, so 5 nH per diode is used. From 2 to 10 nH, the 6-section rise time only moves from 2.74 to 2.84 ns, but the fast design moves from 1.52 to 2.00 ns.
- **Temperature:** only a doubled diode resistance was checked. Capacitance is assumed not to change.
- **Series diodes:** the models share voltage by capacitance only. Leakage mismatch and balancing resistors are not included.
- **Layout:** one section was laid out and extracted, not the full 24-section board. The inside of the diode package is still an assumption.
- **Not built or measured:** all results are simulated.

## Picosecond version

![Input and picosecond output edge](results/nltl_gaas.png)

Picosecond edges need a different technology: GaAs Schottky diodes built directly on a chip, with femtofarads of capacitance and almost no package inductance. The cost is voltage, because diodes that small break down at roughly 8 to 13 V.

The model has 70 diodes along a high-impedance line. Diodes and spacing shrink toward the output (zero-bias capacitance 69 to 4.6 fF, spacing 171 to 11 µm), so the line can carry a faster edge as the edge sharpens.

Line loss includes the skin effect, for gold with an effective width of 10 µm (assumed).

| Quantity | LTspice | Python |
|---|---|---|
| Output rise time, 10–90% | 1.63 ps | 1.63 ps |
| Settled output | 4.39 V | 4.39 V |
| Output peak | 4.43 V | 4.43 V |

With fixed capacitors, the same line gives 24.9 ps.

What limits it, from the Python model:

| Change | Rise time |
|---|---|
| Base design, 5 V drive, 1.7 THz diodes | 1.63 ps |
| 7 V drive | 1.13 ps |
| 5 THz diodes | 0.83 ps |
| 1 THz diodes | 2.90 ps |
| Lower line loss, 20 µm effective width | 1.29 ps |
| Higher line loss, 7 µm effective width | 2.21 ps |

**Tolerance:** 500 random chips gave 1.31 to 2.09 ps (1–99%), with a median of 1.62 ps. Assumed ranges: diode capacitance ±10% per chip and ±2% per diode, diode resistance ±15%, line loss ±20%.

Published chips land in the same range: 1.3 ps with 1.7 THz diodes [3], 0.93 ps at 7.2 V [4], and 0.68 ps at 3.7 V [5]. This model is not a copy of any of them.

**LTspice note:** LTspice adds a damping resistor across inductors by default. At this scale it smears the edge to 20 ps. The schematic sets `Rpar=1g` on every inductor to turn it off.

**Limitations:** the conductor width that sets the loss is assumed, not taken from a layout. Carrier velocity limits in the diodes, coupling into the chip surface and process variation are not included.

## Running it

**LTspice:** open a schematic in `ltspice/`, run it, and plot `V(gen)` and the last node (`V(n24)`, `V(n22)`, `V(n6)` or `V(n70)`). In the SiC versions, `V(vj)` is the voltage across the most stressed diode. The settings are the `.param` lines on the schematic. The measurements appear in the log.

**Python:**

```
pip install -r requirements.txt
python python/nltl.py    # generic diode
python python/sic.py     # real SiC diode
python python/gaas.py    # picosecond GaAs chip, add --tolerance for the 500-chip run
python python/layout.py  # board extraction, add --options or --tolerance for the longer runs
python python/limits.py  # speed limit and tolerance check, needs a C compiler
```

Each prints its results and redraws its plot. `limits.py --search` also repeats the design search, which takes much longer. To change a design, edit `P` in `nltl.py` (12 or more sections) `DIRECT`, `RATED` and `FAST` in `sic.py`, or `G` in `gaas.py`, then run `python python/make_asc.py` to regenerate the schematics.

## Files

| Path | Contents |
|---|---|
| `ltspice/nltl_basic.asc` | Generic diode |
| `ltspice/nltl_sic_direct.asc` | SiC diode, direct swap |
| `ltspice/nltl_sic_rated.asc` | SiC diode, redesigned |
| `ltspice/nltl_sic_fast.asc` | SiC diode, 2 in series |
| `ltspice/nltl_gaas.asc` | GaAs chip, picoseconds |
| `ltspice/board_checks.cir` | Stray, temperature and load checks on the fast design |
| `ltspice/layout_check.cir` | 24 sections with extracted board strays |
| `kicad/` | KiCad project for one section |
| `python/layout.py` | Board extraction and layout comparison |
| `python/nltl.py` | Python solver, generic design and section sweep |
| `python/sic.py` | Datasheet fit, SiC designs and ratings check |
| `python/gaas.py` | Picosecond GaAs design |
| `python/limits.py`, `python/nltl_fast.c` | Speed limit search and tolerance check |
| `python/make_asc.py` | Generates the schematics from the Python parameters |
| `results/` | Plots and the LTspice points used in them |

## Status

The simulation phase is complete. What's left would make the models more realistic:

- [x] Replace the generic diode with a real SiC Schottky
- [x] Reduce the ringing and internal overvoltage
- [x] Check part tolerance
- [x] Sweep board parasitics, temperature and load
- [ ] Compare against the manufacturer's SPICE model
- [x] Add frequency-dependent loss to the GaAs line
- [x] Lay out one section and extract its real parasitics
- [ ] Cross-check the extraction in Q3D

## Scope

This is an independent, simulation-only study based on openly published circuit theory. The designs do not represent any specific machine or product.

## References

1. R. Landauer, "Shock Waves in Nonlinear Transmission Lines and Their Effect on Parametric Amplification," *IBM Journal of Research and Development*, vol. 4, pp. 391–401, 1960.
2. M. J. W. Rodwell et al., "Active and Nonlinear Wave Propagation Devices in Ultrafast Electronics and Optoelectronics," *Proceedings of the IEEE*, vol. 82, no. 7, pp. 1037–1059, 1994. [doi:10.1109/5.293161](https://doi.org/10.1109/5.293161)
3. M. J. W. Rodwell et al., "Millimeter-Wave Network Analysis Using Nonlinear Transmission Lines," 1993. [PDF](https://web.ece.ucsb.edu/Faculty/rodwell/publications_and_presentations/publications/1993_8_4_rodwell_cornell.pdf)
4. M. M. Dwyer, "Ultrafast High-Voltage Schottky Varactors for Nonlinear Transmission Line Terahertz Generation, Detection and Sensing," PhD dissertation, University of Wisconsin–Madison, 2017. [PDF](https://asset.library.wisc.edu/1711.dl/YFLBCQVTZLTPU8R/R/file-f4434.pdf)
5. M. J. W. Rodwell, "Ultrafast Optoelectronics and Electronics," CLEO short course, 1999. [PDF](https://web.ece.ucsb.edu/Faculty/rodwell/publications_and_presentations/publications/cleo_Final.pdf)
