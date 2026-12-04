# Automated Bode-Plot Measurement with Python, PyVISA and SCPI

Python script that drives a **Tektronix AFG1022** function generator and a **Tektronix TBS2102B** oscilloscope over USB (SCPI via PyVISA). It sweeps the frequency, captures gain and phase at every point, and fits a circuit model to the measured data. I used it to characterise a 1st-order and a 2nd-order RC low-pass filter on a test PCB.

![Sweep running](media/bench_sweep.gif)

*The full bench during a sweep: the script steps the AFG frequency, the scope re-ranges itself at each point, and the laptop logs the results (sped up 5×).*


https://github.com/user-attachments/assets/0ba0f67c-1024-4f15-a234-999063e0b933

<img width="480" height="270" alt="bench_sweep" src="https://github.com/user-attachments/assets/304f11f2-7e27-4e1a-91a6-56d4557fc4d9" />


---

## What the script does

For each of 25 log-spaced frequencies, the script:

1. **sets the generator**: sine wave, 5 Vpp, at the next frequency;
2. **sets the scope timebase** so a few periods fit on the screen;
3. **auto-ranges** each channel's V/div so the trace fills the screen without clipping;
4. **takes one single-sequence acquisition**, so all three readings come from the same capture;
5. **reads** CH1 amplitude (Vin), CH2 amplitude (Vout) and the CH2-vs-CH1 phase.

After the sweep it:

- saves the raw data to a CSV **before** any analysis, so a later error can't lose a run;
- **rejects corrupted points**: Vout below the scope's noise floor, or a positive phase, which a passive low-pass can't produce;
- **fits a circuit model that includes the scope's own loading** (1 MΩ ∥ ~115 pF on the output);
- reports the −3 dB corner, the roll-off slope, and the extracted time constant or capacitances;
- plots the measured points against the model.

The instruments are found automatically from their `*IDN?` strings. A `check` mode tests the connection, and a `--replay` mode re-analyses a saved CSV without any hardware.

## Setup

![Setup and circuits](docs/setup_and_circuits.png)

| | |
|---|---|
| Generator | Tektronix AFG1022 (25 MHz), Out1, High-Z load setting |
| Oscilloscope | Tektronix TBS2102B (100 MHz, 2 GS/s), CH1 = Vin, CH2 = Vout |
| Connection | USB-B (USBTMC) on both instruments, NI-VISA + PyVISA on the laptop |
| Leads | BNC-to-crocodile (1X) onto the board's edge-mount SMA connectors |
| DUT | Test PCB with coplanar-waveguide lines: U3 (1st-order RC), U9 + U10 (2nd-order RC ladder) |

**Vin is measured at the board, not at the generator.** The AFG has a 50 Ω output resistance, so the voltage at the board's input depends on the load. Measuring Vin directly at the filter input removes that effect from H = Vout/Vin.

| Bench | Test board (leads on the U3 row) | U9/U10 close-up |
|---|---|---|
| ![](media/setup_bench.jpg) | ![](media/board_top.jpg) | ![](media/board_closeup_U9_U10.jpg) |

---

## Results

### U3: 1st-order RC low-pass (R = 100 kΩ, C = 100 nF marked "104")

![U3 Bode plot](results/RC_lowpass_1st_order_U3_bode.png)

| Quantity | Measured | Nominal / ideal |
|---|---|---|
| Corner frequency (−3 dB point of data) | **23.2 Hz** | 17.5 Hz (with scope load) |
| Corner frequency (fitted model) | **26.6 Hz** | |
| Roll-off, top decade | **−18.9 dB/decade** | −20 dB/decade |
| Phase at 875 Hz | **−86.7°** | → −90° |
| **Time constant τ = R·C** | **6.78 ms** | 10.0 ms |
| Repeatability of τ (two sweeps) | **within 0.3 %** (6.76 / 6.78 ms) | |

**The measured τ is 32 % below nominal.** If R is exactly 100 kΩ, the effective capacitance is **68 nF** against the marked 100 nF. That fits a ceramic disc capacitor: those dielectrics often carry a −20 %/+80 % tolerance, and their capacitance falls with temperature and applied voltage. A single sweep measures only the product R·C. Telling R and C apart would need the capacitor measured separately on an LCR meter.

### U9 + U10: 2nd-order RC ladder (R1 = R2 = 749 kΩ, unmarked SMD capacitors)

![U9/U10 Bode plot](results/RC_lowpass_2nd_order_U10_U9_bode.png)

| Quantity | Measured | Note |
|---|---|---|
| Flat-band gain | **−8.0 dB** | Matches the 1.5 MΩ : 1 MΩ divider formed with the scope input (−7.95 dB) |
| Corner frequency (fitted model) | **1.70 kHz** | 1.65–1.73 kHz from the −3 dB point over two runs |
| Phase at 64 kHz | **−151°** | Beyond −90°, which a 1st-order network can't reach: **2nd order confirmed** |
| Local slope 41 → 64 kHz | **−40.7 dB/decade** | Reaches the 2nd-order asymptote just before the noise floor |
| **Extracted C1** | **≈ 12.5 pF** (12.2 / 12.8 pF, two runs) | |
| **Extracted C2** | **≈ 39 pF** (38.9 / 38.9 pF, two runs) | Assumes 115 pF of lead + scope capacitance in parallel |
| Model fit error | 0.15–0.27 dB rms, 1.3–1.5° rms | |

The capacitors are unmarked, so the script **extracts C1 and C2 by fitting the full ladder model**, with the scope load included, to the measured gain and phase (a Levenberg–Marquardt fit in NumPy). The result is repeatable: the same C2 to 0.1 pF across two runs.

### Main finding: the instrument is part of the circuit

With 750 kΩ resistors, the scope's 1 MΩ input and the lead's ~115 pF are **comparable to the circuit itself**:

- The flat-band level drops to **−8 dB** (the resistive divider with the scope input).
- The ~115 pF from the lead and scope is **about three times C2**, so it dominates the output node and largely sets the corner frequency.

Leaving this loading out of the model would give badly wrong component values. With it included, the model matches the data to within 0.3 dB over four decades of frequency. A **10× probe** (10 MΩ ∥ ~12 pF) would reduce the loading roughly tenfold.

---

## Usage

```bash
pip install pyvisa numpy matplotlib      # plus NI-VISA (or TekVISA) for USB instruments

python tek_bode_sweep.py check           # find both instruments, configure them, one 1 kHz reading
python tek_bode_sweep.py first           # sweep the 1st-order filter (U3)
python tek_bode_sweep.py second          # sweep the 2nd-order filter (U9 + U10)

# re-analyse saved data without instruments
python tek_bode_sweep.py second --replay data/RC_lowpass_2nd_order_U10_U9_raw.csv
python tek_bode_sweep.py first  --simulate   # test the analysis on synthetic data

python afg_test.py                       # generator diagnostic: sends each command and reads the state back
```

Component values, drive level, number of points, sweep range and lead loading are set at the top of `tek_bode_sweep.py`. For 10× probes, set `PROBE_ATT = 10` and `R_PROBE, C_PROBE = 10e6, 12e-12`.

## Repository layout

```
tek_bode_sweep.py        instrument control, sweep, model fitting, plots
afg_test.py              AFG1022 command / read-back diagnostic
data/                    raw sweeps (freq, Vin, Vout, phase)
results/                 processed CSVs and Bode plots
docs/                    setup and circuit diagrams
media/                   bench and board photos, sweep videos (MP4) and preview GIF
```

## Debugging notes

- **AFG output not switching on.** The first version checked each command with `*ESR?`. The AFG1022 reported no error, but its output stayed off. `afg_test.py` sends each command, reads back `OUTPut1:STATe?` and the amplitude, and checks `SYSTem:ERRor?`. The main script now uses the command sequence verified this way and confirms the output state before sweeping.
- **Phase sign.** A low-pass output must lag its input. The script checks that the measured phase is negative above fc and has a `PHASE_SIGN` switch.
- **Noise-floor points.** At 100 kHz, Vout on the 2nd-order filter was about 10 mV, and one run returned a +35° phase there. Points below 12 mV or with positive phase are now excluded, and the model fit is guarded against singular steps.

## Limitations

- The TBS2102B rejected the `ACQuire:MODe AVErage` command in this firmware, so every point is a single acquisition (8-bit vertical resolution). The data was still clean: all points above the noise floor were valid.
- 1X crocodile leads load the circuit heavily. The model corrects for it, but **C2 depends on the assumed 115 pF** of lead and scope capacitance. A 10× probe, or a measured lead capacitance, would tighten this.
- Resistor values were measured in-circuit with a handheld multimeter.

## Skills demonstrated

Python lab automation · PyVISA / SCPI instrument control (USBTMC) · automated frequency-response measurement · auto-ranging and data validation · circuit-model fitting with fixture/probe loading de-embedded · measurement uncertainty and repeatability analysis · RC filter theory (1st/2nd order).

---

*R Dharma Teja, M.Tech (IC & Microsystems Packaging), IIT Hyderabad*
