# Nonlinear Transmission Line Simulations

Simulated nonlinear transmission lines (NLTLs) that sharpen an 8 ns rising edge at 300 V into 50 Ω. Each is modeled in LTspice and checked against a separate Python solver.

| Design | Output rise time | Within diode ratings? |
|---|---|---|
| Generic diode, 24 sections | 0.54 ns | Not a real part |
| Real SiC diode, direct swap, 24 sections | 0.98 ns | No |
| **Real SiC diode, redesigned, 6 sections** | **2.75 ns** | **Yes** |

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

Swapping this diode into the 24-section line gives a fast edge but overstresses the diode. The redesign uses fewer sections, two diodes in parallel and a damping resistor in each section.

| LTspice result | Limit | Direct swap | Redesigned |
|---|---|---|---|
| Sections | | 24 | 6 |
| Diodes per section | | 1 | 2 |
| Inductor | | 41 nH | 82 nH |
| Damping resistor | | none | 6.2 Ω |
| Output rise time, 10–90% | | 0.98 ns | 2.75 ns |
| Output peak | | 450 V | 305 V |
| Peak diode voltage | 650 V | 650 V | 330 V |
| Peak diode dV/dt | 200 V/ns | 802 V/ns | 158 V/ns |

The Python solver agrees within about 1.5% on every simulated value in this table.

**Why it slows down:** the sharpened edge is itself a dV/dt stress. At 300 V, 200 V/ns corresponds to a 10–90% edge of at least $0.8 \times 300 / 200 = 1.2$ ns. Voltages inside the line run higher than at the output, so the practical limit is slower than that.

### Limitations

- **Package inductance is assumed:** the datasheet does not give it, so 5 nH per diode is used. From 2 to 10 nH, the redesign's rise time only moves from 2.74 to 2.84 ns.
- **Typical values only:** part tolerance and temperature are not included.
- **No board layout:** trace and inductor parasitics are not included.
- **Not built or measured:** all results are simulated.

## Running it

**LTspice:** open a schematic in `ltspice/`, run it, and plot `V(gen)` and the last node (`V(n24)` or `V(n6)`). In the SiC versions, `V(vj)` is the voltage across the most stressed diode. The settings are the `.param` lines on the schematic. The measurements appear in the log.

**Python:**

```
pip install -r requirements.txt
python python/nltl.py    # generic diode
python python/sic.py     # real SiC diode
```

Each prints its results and redraws its plot. To change a design, edit `P` in `nltl.py` (12 or more sections) or `DIRECT` and `RATED` in `sic.py`, then run `python python/make_asc.py` to regenerate the schematics.

## Files

| Path | Contents |
|---|---|
| `ltspice/nltl_basic.asc` | Generic diode |
| `ltspice/nltl_sic_direct.asc` | SiC diode, direct swap |
| `ltspice/nltl_sic_rated.asc` | SiC diode, redesigned |
| `python/nltl.py` | Python solver, generic design and section sweep |
| `python/sic.py` | Datasheet fit, SiC designs and ratings check |
| `python/make_asc.py` | Generates the schematics from the Python parameters |
| `results/` | Plots and the LTspice points used in them |

## Next steps

- [x] Replace the generic diode with a real SiC Schottky
- [x] Reduce the ringing and internal overvoltage
- [ ] Add part tolerance and layout parasitics
- [ ] Compare against the manufacturer's SPICE model

## Scope

This is an independent, simulation-only study based on openly published circuit theory. The designs do not represent any specific machine or product.

## References

1. R. Landauer, "Shock Waves in Nonlinear Transmission Lines and Their Effect on Parametric Amplification," *IBM Journal of Research and Development*, vol. 4, pp. 391–401, 1960.
2. M. J. W. Rodwell et al., "Active and Nonlinear Wave Propagation Devices in Ultrafast Electronics and Optoelectronics," *Proceedings of the IEEE*, vol. 82, no. 7, pp. 1037–1059, 1994. [doi:10.1109/5.293161](https://doi.org/10.1109/5.293161)
