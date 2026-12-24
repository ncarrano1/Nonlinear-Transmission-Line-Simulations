# Nonlinear Transmission Line Simulations

A simulated nonlinear transmission line (NLTL) that sharpens an 8 ns rising edge to about 0.54 ns at 300 V into 50 Ω. It is modeled in LTspice and checked against a separate Python solver.

![Input and output waveforms](results/nltl_basic.png)

## How it works

The line is 24 sections, each a series inductor and a reverse-biased diode to ground. The diode acts as a capacitor that shrinks as voltage rises:

$$C(V)=\frac{C_{J0}}{(1+V/V_J)^{M}}$$

The delay per section is $\sqrt{L\,C(V)}$, so the high-voltage part of the edge travels faster than the low-voltage part and catches up with it. The edge steepens until the discrete sections limit it.

The inductor is chosen so a full 0 to 300 V step sees 50 Ω, using the average capacitance over that step:

$$C_\text{eff}=\frac{1}{V}\int_0^V C(v)\,dv = 10.9\ \text{pF},\qquad L=Z_0^2\,C_\text{eff}=27.2\ \text{nH}$$

## Results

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

## Limitations

- **Internal overvoltage:** nodes inside the line reach about 489 V, well above the 300 V output.
- **Ringing:** the top of the pulse rings because the line is made of discrete sections.
- **Falling edge:** it slows from 8 ns to about 15.6 ns. Only the rising edge is sharpened.
- **Ideal parts:** the diode is a generic model, and layout parasitics are not included. Nothing here has been built or measured.

## Running it

**LTspice:** open `ltspice/nltl_basic.asc`, run it, and plot `V(gen)`, `V(n12)` and `V(n24)`. The settings are the `.param` lines on the schematic. The rise times appear in the log.

**Python:**

```
pip install -r requirements.txt
python python/nltl.py
```

This prints the results and redraws the plot. To change the section count, edit `N` in `python/nltl.py` (12 or more), then run `python python/make_asc.py` to regenerate the schematic.

## Files

| Path | Contents |
|---|---|
| `ltspice/nltl_basic.asc` | LTspice schematic |
| `python/nltl.py` | Python solver, plot and section sweep |
| `python/make_asc.py` | Generates the schematic from the Python parameters |
| `results/ltspice_out.csv` | LTspice output points used in the plot |

## Next steps

- [ ] Replace the generic diode with a manufacturer's SiC Schottky model
- [ ] Reduce the ringing and internal overvoltage
- [ ] Add layout parasitics

## Scope

This is an independent, simulation-only study based on openly published circuit theory. The component values are generic and do not represent any specific machine or product.

## References

1. R. Landauer, "Shock Waves in Nonlinear Transmission Lines and Their Effect on Parametric Amplification," *IBM Journal of Research and Development*, vol. 4, pp. 391–401, 1960.
2. M. J. W. Rodwell et al., "Active and Nonlinear Wave Propagation Devices in Ultrafast Electronics and Optoelectronics," *Proceedings of the IEEE*, vol. 82, no. 7, pp. 1037–1059, 1994. [doi:10.1109/5.293161](https://doi.org/10.1109/5.293161)
