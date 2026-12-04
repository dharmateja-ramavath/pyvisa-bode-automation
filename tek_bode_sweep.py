"""
Automated Bode plot (gain + phase vs frequency) of RC low-pass filters on a test PCB.

Instruments, controlled from Python over USB (PyVISA + SCPI):
    Tektronix AFG1022 arbitrary function generator  ->  sine stimulus, frequency stepped by the script
    Tektronix TBS2102B oscilloscope                 ->  CH1 = Vin at the board, CH2 = Vout

Wiring (one filter at a time):
  AFG1022 Out1  -> filter INPUT SMA  (red clip = centre pin, black = SMA body)
  Scope CH1     -> the same INPUT SMA (Vin measured AT the board, so the AFG's 50 ohm cancels out)
  Scope CH2     -> filter OUTPUT SMA (Vout)

Usage
  python tek_bode_sweep.py check                find both instruments, configure them, one 1 kHz reading
  python tek_bode_sweep.py first                sweep the 1st-order filter (U3)
  python tek_bode_sweep.py second               sweep the 2nd-order filter (U9 + U10)
  python tek_bode_sweep.py second --replay data/RC_lowpass_2nd_order_U10_U9_raw.csv
                                                re-analyse a saved sweep without instruments
  python tek_bode_sweep.py first --simulate     test the analysis on synthetic data

What it does
  1. finds the AFG and the scope by their *IDN? strings
  2. per frequency: set the AFG, set the timebase, auto-range each channel's V/div,
     run one single-sequence acquisition, read amplitude (CH1, CH2) and phase (CH2 vs CH1)
  3. saves the raw sweep (data/), then fits a circuit model that includes the scope's own loading
     (R_PROBE || C_PROBE on the output) and reports fc, roll-off slope and extracted R*C / C values
     (processed CSV and Bode plot go to results/)

What the fit can and cannot tell apart
  * 1st order: only the product tau = R*(C + C_PROBE) is measured, not R and C separately.
  * 2nd order: C1 is identified, but on the output node only the TOTAL capacitance C2 + C_PROBE
    is identified. The split into C2 and C_PROBE comes from the assumed C_PROBE.

Settings
  * Leads: BNC-to-crocodile (1X) by default. For 10x probes set PROBE_ATT = 10 and
    R_PROBE, C_PROBE = 10e6, 12e-12, and set both scope channels to 10X.
  * Above fc the phase must go NEGATIVE (output lags). If it goes positive, set PHASE_SIGN = -1.
Needs: pip install pyvisa numpy matplotlib   + NI-VISA (or TekVISA)
"""
import os
import sys
import time
import numpy as np
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")          # raw sweeps
RESULTS_DIR = os.path.join(HERE, "results")    # processed CSVs and Bode plots

V_DRIVE = 5.0         # Vpp set on the AFG (High-Z setting); bigger = more dynamic range at high f
GEN_FMAX = 20e6       # Hz (AFG1022 sine goes to 25 MHz)
N_PTS = 25            # log-spaced frequency points
PROBE_ATT = 1        # 1 = BNC-crocodile leads, 10 = 10x probes (sets the minimum V/div)
V_MIN = 0.012         # Vpp; a Vout smaller than this is scope noise, not signal
PHASE_SIGN = 1
F_RANGE = None        # e.g. (2, 5000) to sweep 2 Hz - 5 kHz yourself; None = automatic from R, C

# Component values. R measured with a multimeter. U3's C is the marked value (104 = 100 nF);
# U9/U10's SMD capacitors are unmarked, so their C values are the ones extracted from the sweep.
FILTERS = {
    "first":  dict(name="RC_lowpass_1st_order_U3",     R=[100e3],    C=[0.1e-6]),
    "second": dict(name="RC_lowpass_2nd_order_U10_U9", R=[749e3, 749e3], C=[12e-12, 39e-12],
                   f_range=(2, 100000)),   # C = values extracted from an earlier sweep
}
R_PROBE, C_PROBE = 1e6, 115e-12   # crocodile lead into scope (1 Mohm + ~115 pF, ASSUMED, not measured);
                                  # 10x probe: 10e6, 12e-12


# ================================================================ theory and analysis
def h_theory(f, R, C, rp=R_PROBE, cp=C_PROBE):
    """Exact Vout/Vin of a 1- or 2-section R-C ladder with the scope probe loading the output."""
    s = 2j * np.pi * f
    z2 = 1 / (s * C[-1] + 1 / rp + s * cp)
    h = z2 / (R[-1] + z2)
    if len(R) == 2:
        z1 = 1 / (s * C[0] + 1 / (R[1] + z2))
        h = h * z1 / (R[0] + z1)
    return h


def f_3db(f, gain_db):
    """First frequency where the gain is 3 dB below its low-frequency value (log interpolation)."""
    ref = gain_db[0] - 3
    idx = np.where(gain_db <= ref)[0]
    if idx.size == 0 or idx[0] == 0:
        return np.nan
    i = idx[0]
    x0, x1 = np.log10(f[i - 1]), np.log10(f[i])
    return 10 ** (x0 + (ref - gain_db[i - 1]) * (x1 - x0) / (gain_db[i] - gain_db[i - 1]))


def fit_inverse(f, h, order):
    """Fit 1/H = a0 + j*w*b1 - w^2*b2 (b2 only for 2nd order), weighted linear least squares.
    1st order: b1 = R*(C + C_probe), so C can be extracted once R is known."""
    w = 2 * np.pi * f
    inv = 1 / h
    wt = np.concatenate([1 / np.abs(inv)] * 2)
    one, zero = np.ones_like(w), np.zeros_like(w)
    re_cols, im_cols = [one, zero], [zero, w]
    if order == 2:
        re_cols.append(-w ** 2); im_cols.append(zero)
    A = np.vstack([np.column_stack(re_cols), np.column_stack(im_cols)]) * wt[:, None]
    p, *_ = np.linalg.lstsq(A, np.concatenate([inv.real, inv.imag]) * wt, rcond=None)
    return p[0], p[1], (p[2] if order == 2 else 0.0)


def fit_caps(f, h, R, c_init):
    """Fit the capacitor values of the R-C ladder directly to the measured H, with the probe/cable
    load included exactly (Levenberg-Marquardt on log-parameters, numpy only)."""
    np.seterr(all='ignore')
    p = np.log(np.array(c_init, float))
    def resid(p):
        d = np.log(h_theory(f, R, list(np.exp(p)))) - np.log(h)   # complex log: gain (Np) + phase (rad)
        return np.concatenate([d.real, d.imag])
    lam = 1e-2
    r = resid(p)
    for _ in range(200):
        J = np.empty((r.size, p.size))
        for k in range(p.size):
            dp = np.zeros_like(p); dp[k] = 1e-6
            J[:, k] = (resid(p + dp) - r) / 1e-6
        A = J.T @ J
        step = np.linalg.lstsq(A + lam * np.diag(np.diag(A)) + 1e-12 * np.eye(p.size), -J.T @ r, rcond=None)[0]
        r_new = resid(p + step)
        if r_new @ r_new < r @ r:
            p, r, lam = p + step, r_new, lam / 3
            if np.max(np.abs(step)) < 1e-9:
                break
        else:
            lam *= 4
    rms_db = 20 / np.log(10) * np.sqrt(np.mean(r[: f.size] ** 2))
    rms_deg = np.degrees(np.sqrt(np.mean(r[f.size:] ** 2)))
    return np.exp(p), rms_db, rms_deg


def hz(x):
    return f"{x/1e3:8.2f} kHz" if x >= 1e3 else f"{x:8.2f} Hz "


def unwrap_deg(p):
    out = p.copy()
    ok = np.isfinite(p)
    out[ok] = np.degrees(np.unwrap(np.radians(p[ok])))
    return out


# ================================================================ Tektronix instruments
def _num(text):
    v = float(text)
    return np.nan if abs(v) > 1e30 else v          # Tek returns 9.9E37 for "no valid measurement"


def send(inst, variants, label, required=True):
    """Send the first command variant the instrument accepts (checked with *ESR?).
    Returns the accepted variant, or None. Different firmware versions accept different spellings."""
    for cmd in variants:
        inst.write("*CLS")
        inst.write(cmd)
        time.sleep(0.05)
        try:
            esr = int(inst.query("*ESR?"))
        except Exception:
            return cmd                            # cannot verify: assume it worked
        if esr & 0x34 == 0:                       # no command / execution / query error bits
            return cmd
    print(f"   !! {label}: rejected {variants}" + ("" if required else "  (optional, continuing)"))
    return None


def find_instruments(rm):
    gen = scope = None
    print("Looking for instruments ...")
    for res in rm.list_resources():
        if not res.upper().startswith("USB"):
            continue
        try:
            inst = rm.open_resource(res)
            inst.timeout = 5000
            idn = inst.query("*IDN?").strip()
        except Exception as e:
            print(f"   {res}: no reply ({e})")
            continue
        print(f"   {res}  ->  {idn}")
        if "AFG" in idn.upper():
            gen = inst
        elif "TBS" in idn.upper():
            scope = inst
        else:
            inst.close()
    if gen is None or scope is None:
        sys.exit("\nAFG1022 and/or TBS2102B not found. Check: both powered on, USB-B cables in the REAR "
                 "ports, NI-VISA installed (then restart). Found: " + str(rm.list_resources()))
    gen.timeout = 10_000
    scope.timeout = 90_000
    return gen, scope


class Setup:
    """Remembers which command spellings this particular pair of instruments accepted."""

    def __init__(self, gen, scope):
        self.gen, self.scope = gen, scope

    def configure(self, f0):
        g, s = self.gen, self.scope
        print("Configuring AFG1022 ...")
        # the exact command sequence that afg_test.py proved works on this AFG1022
        for cmd in ["*CLS", "SOURce1:FUNCtion:SHAPe SINusoid", f"SOURce1:FREQuency:FIXed {f0:.6g}",
                    f"SOURce1:VOLTage:LEVel:IMMediate:AMPLitude {V_DRIVE}",
                    "SOURce1:VOLTage:LEVel:IMMediate:OFFSet 0", "OUTPut1:STATe ON"]:
            g.write(cmd)
            time.sleep(0.2)
        self.freq_cmd = "SOURce1:FREQuency:FIXed"
        state = g.query("OUTPut1:STATe?").strip()
        ampl = g.query("SOURce1:VOLTage:LEVel:IMMediate:AMPLitude?").strip()
        print(f"   AFG output state = {state}, amplitude = {ampl} Vpp")
        if state not in ("1", "ON"):
            print("   !! AFG output did not turn on")

        print("Configuring TBS2102B ...")
        for ch in ("CH1", "CH2"):
            send(s, [f"SELect:{ch} ON"], f"{ch} display")
            send(s, [f"{ch}:COUPling DC"], f"{ch} DC coupling")
            send(s, [f"{ch}:POSition 0"], f"{ch} position", required=False)
            send(s, [f"{ch}:SCAle {V_DRIVE / 6:.3g}"], f"{ch} scale")
        hcmd = send(s, [f"HORizontal:MAIn:SCAle {0.3 / f0:.3g}", f"HORizontal:SCAle {0.3 / f0:.3g}"],
                    "timebase")
        self.h_cmd = (hcmd or "HORizontal:MAIn:SCAle 0").rsplit(" ", 1)[0]
        send(s, ["TRIGger:A:MODe AUTO", "TRIGger:MAIn:MODe AUTO"], "trigger mode", required=False)
        send(s, ["TRIGger:A:EDGE:SOUrce CH1", "TRIGger:MAIn:EDGE:SOUrce CH1"], "trigger source")
        send(s, ["TRIGger:A:LEVel:CH1 0", "TRIGger:A:LEVel 0", "TRIGger:MAIn:LEVel 0"], "trigger level", False)
        # ACQuire:MODe AVErage is rejected by this TBS2102B firmware, so sample mode is used
        send(s, ["ACQuire:MODe SAMple"], "sample acquisition mode", required=False)
        send(s, ["ACQuire:STOPAfter SEQuence"], "single-sequence mode")

    def set_freq(self, f):
        self.gen.write(f"{self.freq_cmd} {f:.6g}")
        self.scope.write(f"{self.h_cmd} {0.3 / f:.3g}")       # a few periods on screen
        time.sleep(0.15)

    def acquire(self):
        """One single-sequence acquisition, then stop, so all measurements use the same data."""
        s = self.scope
        s.write("ACQuire:STATE RUN")
        t0 = time.time()
        while time.time() - t0 < 60:
            time.sleep(0.05)
            if s.query("ACQuire:STATE?").strip() in ("0", "STOP", "OFF"):
                return
        print("   !! acquisition did not finish (no trigger?)")

    def measure(self, mtype, src1, src2=None):
        s = self.scope
        s.write(f"MEASUrement:IMMed:TYPe {mtype}")
        s.write(f"MEASUrement:IMMed:SOUrce1 {src1}")
        if src2:
            s.write(f"MEASUrement:IMMed:SOUrce2 {src2}")
        return _num(s.query("MEASUrement:IMMed:VALue?"))

    def autoscale(self, ch):
        """Set V/div so the trace fills about 6 divisions (clipped or tiny traces read badly)."""
        s = self.scope
        for _ in range(6):
            self.acquire()
            vpp = self.measure("PK2pk", ch)
            scale = float(s.query(f"{ch}:SCAle?"))
            if np.isnan(vpp) or vpp > 7.5 * scale:             # clipped: zoom out and retry
                s.write(f"{ch}:SCAle {scale * 4:.3g}")
                continue
            new = max(vpp / 6, 0.002 * PROBE_ATT)              # TBS2000B minimum 2 mV/div x probe
            s.write(f"{ch}:SCAle {new:.3g}")
            if 0.6 < new / scale < 1.6:
                return
        print(f"   !! {ch}: auto-range did not settle after 6 tries; reading may be clipped or too small")

    def point(self, f):
        self.set_freq(f)
        self.autoscale("CH1")
        self.autoscale("CH2")
        self.acquire()
        a1 = self.measure("AMPlitude", "CH1")
        a2 = self.measure("AMPlitude", "CH2")
        ph = self.measure("PHAse", "CH2", "CH1")
        return a1, a2, ph

    def finish(self):
        self.gen.write("OUTPut1:STATe OFF")
        self.scope.write("ACQuire:STOPAfter RUNSTop")
        self.scope.write("ACQuire:MODe SAMple")
        self.scope.write("ACQuire:STATE RUN")


def check():
    import pyvisa
    rm = pyvisa.ResourceManager()
    gen, scope = find_instruments(rm)
    st = Setup(gen, scope)
    st.configure(1e3)
    print("\nTest reading at 1 kHz (compare with the scope screen):")
    a1, a2, ph = st.point(1e3)
    print(f"   CH1 amplitude = {a1} V,  CH2 amplitude = {a2} V,  phase CH2 vs CH1 = {ph} deg")
    print("   Expected for 100 kohm + 0.1 uF (fc ~17 Hz): CH2 much smaller than CH1, phase near -90 deg.")
    st.finish()
    print("\nIf no '!!' lines appeared above, the setup works. Otherwise send the full output.")


def sweep_instruments(freqs):
    import pyvisa
    rm = pyvisa.ResourceManager()
    gen, scope = find_instruments(rm)
    st = Setup(gen, scope)
    st.configure(freqs[0])
    v1, v2, ph = [], [], []
    try:
        for f in freqs:
            a1, a2, p = st.point(f)
            v1.append(a1); v2.append(a2); ph.append(p)
            print(f"{f/1e3:10.3f} kHz   Vin={a1:.4f} V   Vout={a2:.4f} V   phase={PHASE_SIGN * p:8.2f} deg")
    finally:
        st.finish()
    return np.array(v1, float), np.array(v2, float), np.array(ph, float)


def simulate(f, R, C, noise=0.004):
    """Pretend measurement: parts 2-5 % off nominal, ~4 mVpp noise floor, phase noise."""
    rng = np.random.default_rng(3)
    h = h_theory(f, [r * 1.02 for r in R], [c * 0.95 for c in C])
    v1 = V_DRIVE * (1 + 0.003 * rng.standard_normal(f.size))
    v2 = np.sqrt((np.abs(h) * v1) ** 2 + noise ** 2) * (1 + 0.003 * rng.standard_normal(f.size))
    ph = np.degrees(np.angle(h)) + (0.3 + np.degrees(noise / v2)) * rng.standard_normal(f.size)
    return v1, v2, (ph + 180) % 360 - 180


# ================================================================ main
def main():
    if "check" in sys.argv:
        return check()
    key = "second" if "second" in sys.argv else "first"
    sim = "--simulate" in sys.argv
    R, C, name = FILTERS[key]["R"], FILTERS[key]["C"], FILTERS[key]["name"]
    order = len(R)

    fd = np.logspace(0, 8.5, 6000)
    h_th = h_theory(fd, R, C)
    fc_th = f_3db(fd, 20 * np.log10(np.abs(h_th)))
    rng = FILTERS[key].get("f_range") or F_RANGE
    lo, hi = rng if rng else (max(fc_th / 10, 2.0), min(fc_th * 50, GEN_FMAX))
    f = np.logspace(np.log10(lo), np.log10(hi), N_PTS)

    if "--replay" in sys.argv:                    # re-analyse a saved CSV without instruments
        d = np.loadtxt(sys.argv[sys.argv.index("--replay") + 1], delimiter=",", skiprows=1)
        f, v1, v2, ph = d[:, 0], d[:, 1], d[:, 2], d[:, 3]
    else:
        v1, v2, ph = simulate(f, R, C) if sim else sweep_instruments(f)
        os.makedirs(DATA_DIR, exist_ok=True)
        stamp = time.strftime("%Y%m%d_%H%M%S")            # never overwrite an earlier run
        raw_path = os.path.join(DATA_DIR, f"{name}_{'sim' if sim else 'raw'}_{stamp}.csv")
        np.savetxt(raw_path, np.column_stack([f, v1, v2, ph]), delimiter=",",
                   header="freq_Hz,Vin_Vpp,Vout_Vpp,phase_deg_raw", comments="")
        print(f"Raw sweep saved to {raw_path}")
    ph = unwrap_deg(PHASE_SIGN * ph)
    with np.errstate(divide="ignore", invalid="ignore"):
        gain = 20 * np.log10(v2 / v1)
    valid = np.isfinite(gain) & np.isfinite(ph) & (v2 >= V_MIN)
    valid &= ph <= 5                               # a low-pass never leads: positive phase = noise-corrupted point
    if order == 1:
        valid &= ph >= -95
    h = (v2 / v1) * np.exp(1j * np.radians(ph))

    fc_meas = f_3db(f[valid], gain[valid])
    a0, b1, b2 = fit_inverse(f[valid], h[valid], order)
    w = 2 * np.pi * fd
    h_fit = 1 / (a0 + 1j * w * b1 - w ** 2 * b2)
    fc_fit = f_3db(fd, 20 * np.log10(np.abs(h_fit)))
    top = valid & (f >= f[valid].max() / 10)
    slope = np.polyfit(np.log10(f[top]), gain[top], 1)[0] if top.sum() >= 3 else np.nan

    src = "simulated" if sim else "measured"
    print(f"\n{name}  ({src}; {valid.sum()}/{f.size} points above the noise floor)")
    print(f"  fc theory (your R, C + probe load) : {hz(fc_th)}")
    print(f"  fc measured (-3 dB point of data)  : {hz(fc_meas)}   ({100*(fc_meas/fc_th-1):+.1f} % vs theory)")
    print(f"  slope over the top valid decade    : {slope:10.1f} dB/decade   (asymptote {-20*order} dB/decade)")
    if order == 1:
        print(f"  fc of the fitted model             : {hz(fc_fit)}")
        # how well a single pole describes the data: structured residuals mean the model misses something,
        # so tau has a systematic uncertainty well above its run-to-run repeatability
        h_pts = 1 / (a0 + 1j * 2 * np.pi * f[valid] * b1)
        e_db = gain[valid] - 20 * np.log10(np.abs(h_pts))
        e_deg = ph[valid] - np.degrees(np.angle(h_pts))
        print(f"  single-pole fit residuals          : {np.sqrt(np.mean(e_db**2)):.2f} dB rms (max {np.max(np.abs(e_db)):.2f} dB), "
              f"{np.sqrt(np.mean(e_deg**2)):.1f} deg rms (max {np.max(np.abs(e_deg)):.1f} deg)")
        tau = b1                                           # = R*(C + C_probe) for a 1st-order RC
        c_eff = tau / R[0] - C_PROBE
        r_eff = tau / (C[0] + C_PROBE)
        print(f"  measured time constant tau = R*C   : {tau*1e3:10.3f} ms   (nominal {R[0]*(C[0]+C_PROBE)*1e3:.3f} ms)")
        print(f"     -> if R = {R[0]/1e3:g} kohm exactly, effective C = {c_eff*1e9:.1f} nF ({100*(c_eff/C[0]-1):+.0f} % vs marked {C[0]*1e9:g} nF)")
        print(f"     -> if C = {C[0]*1e9:g} nF exactly,  effective R = {r_eff/1e3:.1f} kohm ({100*(r_eff/R[0]-1):+.0f} % vs {R[0]/1e3:g} kohm)")

    if order == 2:
        # start from equal capacitors that reproduce the fitted b2, then fit C1, C2 with the load modelled exactly
        c0 = np.sqrt(max(b2 / a0, 1e-30) / (R[0] * R[1]))
        best = None
        for init in ([c0, c0], [3 * c0, c0 / 3], [c0 / 3, 3 * c0]):
            try:
                caps, e_db, e_deg = fit_caps(f[valid], h[valid], R, init)
            except Exception as e:
                print(f"   (C fit from start {init} failed: {e})")
                continue
            if best is None or e_db < best[1]:
                best = (caps, e_db, e_deg)
        if best is None:
            print("  !! could not extract C1, C2"); return
        (c1, c2), e_db, e_deg = best
        print(f"  extracted (R1 = {R[0]/1e3:g} k, R2 = {R[1]/1e3:g} k, load modelled):")
        print(f"     C1                                       = {c1*1e12:.1f} pF   (identified by the fit)")
        print(f"     total output-node capacitance C2 + C_lead = {(c2+C_PROBE)*1e12:.0f} pF   (identified by the fit)")
        print(f"     C2 alone                                 = {c2*1e12:.1f} pF   (ONLY if the lead/scope is {C_PROBE*1e12:.0f} pF;"
              f" the fit cannot separate the two)")
        print(f"     fit quality: rms error {e_db:.2f} dB in gain, {e_deg:.2f} deg in phase")
        h_fit = h_theory(fd, R, [c1, c2])            # plot the physical-model fit
        fc_fit = f_3db(fd, 20 * np.log10(np.abs(h_fit)))
        print(f"  fc of the fitted model             : {hz(fc_fit)}")
        if fc_meas > f[-1] / 20:
            print(f"  !! fc is close to the top of the sweep: widen f_range to (2, {min(fc_meas*60, GEN_FMAX):.0f}) and run again")

    os.makedirs(RESULTS_DIR, exist_ok=True)
    tag = "_sim" if sim else ""          # never let a simulated run overwrite real results
    out_csv = os.path.join(RESULTS_DIR, f"{name}{tag}.csv")
    out_png = os.path.join(RESULTS_DIR, f"{name}{tag}_bode.png")
    np.savetxt(out_csv, np.column_stack([f, v1, v2, ph, gain, valid]), delimiter=",",
               header="freq_Hz,Vin_Vpp,Vout_Vpp,phase_deg,gain_dB,valid", comments="")

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    ax1.semilogx(fd, 20 * np.log10(np.abs(h_th)), "--", c="gray", lw=1.3, label="theory (your R, C + probe load)")
    ax1.semilogx(fd, 20 * np.log10(np.abs(h_fit)), c="tab:blue", lw=1, alpha=0.6, label="fitted model")
    ax1.semilogx(f[valid], gain[valid], "o", ms=4, c="tab:blue", label=src)
    bad = ~valid & np.isfinite(gain)
    if bad.any():
        ax1.semilogx(f[bad], gain[bad], "o", ms=4, mfc="none", c="tab:red",
                     label=f"below noise floor (Vout < {V_MIN*1e3:.0f} mV)")
    ax1.axvline(fc_meas, ls=":", c="black", lw=1)
    ax1.axhline(gain[valid][0] - 3, ls=":", c="gray", lw=0.8)
    ax1.annotate(f"−3 dB at {hz(fc_meas).strip()}", (fc_meas, gain[valid][0] - 3),
                 xytext=(fc_meas / 12, gain[valid][0] - 18), arrowprops=dict(arrowstyle="->"))
    ax1.text(0.98, 0.95, f"top-decade slope: {slope:.1f} dB/decade", transform=ax1.transAxes,
             ha="right", va="top", fontsize=9)
    ax1.set_xlim(f[0] / 1.5, f[-1] * 1.5)
    ax1.set_ylim(np.nanmin(gain[np.isfinite(gain)]) - 10, 5)
    ax1.set_ylabel("Gain  20·log10(Vout/Vin)  (dB)")
    ax1.set_title(f"{name}: fc {hz(fc_meas).strip()} ({src}) vs {hz(fc_th).strip()} (theory)", fontsize=10)
    ax1.grid(True, which="both", alpha=0.3); ax1.legend(fontsize=8, loc="lower left")

    ax2.semilogx(fd, np.degrees(np.unwrap(np.angle(h_th))), "--", c="gray", lw=1.3)
    ax2.semilogx(fd, np.degrees(np.unwrap(np.angle(h_fit))), c="tab:orange", lw=1, alpha=0.6)
    ax2.semilogx(f[valid], ph[valid], "o", ms=4, c="tab:orange")
    ax2.axvline(fc_meas, ls=":", c="black", lw=1)
    ax2.set_ylim(-95 * order - 5, 10); ax2.set_yticks(np.arange(0, -90 * order - 1, -45))
    ax2.set_ylabel("Phase of Vout vs Vin (deg)"); ax2.set_xlabel("Frequency (Hz)")
    ax2.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_png, dpi=150)
    print(f"Saved {out_csv} and {out_png}")


if __name__ == "__main__":
    main()
