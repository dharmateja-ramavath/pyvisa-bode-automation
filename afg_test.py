"""
Quick diagnostic: does Python actually turn the AFG1022 output on, and does the scope see it?
Run:  python afg_test.py
Leaves the generator ON at 1 kHz, 2 Vpp so you can look at the scope afterwards.
"""
import sys
import time
import pyvisa

rm = pyvisa.ResourceManager()
gen = scope = None
for res in rm.list_resources():
    if not res.upper().startswith("USB"):
        continue
    try:
        inst = rm.open_resource(res)
        inst.timeout = 10000
        idn = inst.query("*IDN?").strip()
    except Exception as e:
        print(f"{res}: no reply ({e})")
        continue
    if "AFG" in idn.upper():
        gen = inst
    elif "TBS" in idn.upper():
        scope = inst
    else:
        inst.close()
if gen is None or scope is None:
    sys.exit("AFG1022 and/or TBS2102B not found. Check both are on, the USB-B cables are connected, "
             "and NI-VISA is installed. Found: " + str(rm.list_resources()))
print("Generator:", gen.query("*IDN?").strip())
print("Scope    :", scope.query("*IDN?").strip())


def try_cmd(inst, cmd):
    inst.write(cmd)
    time.sleep(0.2)
    try:
        err = inst.query("SYSTem:ERRor?").strip()
    except Exception as e:
        err = f"(no reply: {e})"
    print(f"   {cmd:<55} -> error queue: {err}")


print("\n--- Generator commands ---")
for cmd in ["*CLS",
            "SOURce1:FUNCtion:SHAPe SINusoid",
            "SOURce1:FREQuency:FIXed 1000",
            "SOURce1:VOLTage:LEVel:IMMediate:AMPLitude 2",
            "SOURce1:VOLTage:LEVel:IMMediate:OFFSet 0",
            "OUTPut1:STATe ON"]:
    try_cmd(gen, cmd)

print("\n--- Generator read-back ---")
for q in ["SOURce1:FUNCtion:SHAPe?", "SOURce1:FREQuency:FIXed?",
          "SOURce1:VOLTage:LEVel:IMMediate:AMPLitude?", "OUTPut1:STATe?"]:
    try:
        print(f"   {q:<45} = {gen.query(q).strip()}")
    except Exception as e:
        print(f"   {q:<45} = no reply ({e})")

print("\n--- Scope (free-running, 1 V/div, 200 us/div) ---")
scope.write("ACQuire:STOPAfter RUNSTop")
scope.write("ACQuire:MODe SAMple")
scope.write("CH1:SCAle 1")
scope.write("CH2:SCAle 0.05")
scope.write("HORizontal:MAIn:SCAle 2e-4")
scope.write("TRIGger:A:EDGE:SOUrce CH1")
scope.write("ACQuire:STATE RUN")
time.sleep(2)
for ch in ("CH1", "CH2"):
    scope.write("MEASUrement:IMMed:TYPe PK2pk")
    scope.write(f"MEASUrement:IMMed:SOUrce1 {ch}")
    time.sleep(0.5)
    print(f"   {ch} peak-to-peak = {scope.query('MEASUrement:IMMed:VALue?').strip()} V")
print("\nNow look at the AFG: is the Out1 On/Off button lit? Look at the scope: do you see a sine on CH1?")
