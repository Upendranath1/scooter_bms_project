"""Simulated 13S Li-ion scooter pack: SoC estimation and protection."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Assumed cell values; replace with your datasheet figures
N, Q = 13, 30*3600                 # cells in series, capacity in coulombs
R0, R1, C1 = 0.002, 0.0015, 20000  # ohm, ohm, farad
S = np.linspace(0, 1, 11)
V = np.array([3.00,3.45,3.55,3.62,3.68,3.74,3.81,3.89,3.98,4.08,4.20])
ocv = lambda s: np.interp(s, S, V)
docv = lambda s: (ocv(min(s+.01,1))-ocv(max(s-.01,0)))/(min(s+.01,1)-max(s-.01,0))

def ride(t=3600, seed=1):
    """City ride current in A (positive = discharge)."""
    r = np.random.default_rng(seed)
    return np.repeat(r.choice([0,10,20,35,-8], t//20, p=[.2,.25,.3,.15,.1]), 20).astype(float)

def simulate(I, soc0=0.9, weak=1.0, dt=1.0):
    cap = np.full(N, Q, float); cap[0] *= weak   # cell 0 may be weak
    s, v1, a = np.full(N, soc0), 0.0, np.exp(-dt/(R1*C1))
    soc, volt = [], []
    for i in I:
        s = np.clip(s - i*dt/cap, 0, 1)
        v1 = a*v1 + R1*(1-a)*i
        soc.append(s.copy()); volt.append(ocv(s) - v1 - R0*i)
    return np.array(soc), np.array(volt)

def coulomb(I, soc0, dt=1.0):
    return np.clip(soc0 - np.cumsum(I)*dt/Q, 0, 1)

def ekf(I, v, soc0, dt=1.0):
    a = np.exp(-dt/(R1*C1))
    x, P = np.array([soc0, 0.0]), np.diag([0.1, 1e-4])
    F, Qn, Rn = np.diag([1.0, a]), np.diag([1e-8, 1e-7]), 1e-3
    out = []
    for i, vm in zip(I, v):
        x = np.array([x[0]-i*dt/Q, a*x[1]+R1*(1-a)*i])   # predict
        P = F@P@F.T + Qn
        H = np.array([docv(x[0]), -1.0])                 # correct
        K = P@H/(H@P@H + Rn)
        x = x + K*(vm - (ocv(x[0]) - x[1] - R0*i))
        x[0] = min(max(x[0], 0), 1)
        P = (np.eye(2) - np.outer(K, H))@P
        out.append(x[0])
    return np.array(out)

def protect(v_cells, i, temp):
    """Return a list of faults for one sample."""
    f = []
    if max(v_cells) > 4.25: f.append("OVERVOLTAGE")
    if min(v_cells) < 2.80: f.append("UNDERVOLTAGE")
    if abs(i) > 60: f.append("OVERCURRENT")
    if temp > 60 or temp < -20 or (i < 0 and not 0 <= temp <= 45): f.append("TEMPERATURE")
    return f

def balance(v_cells):
    """Cells to bleed: more than 30 mV above the lowest."""
    return [k for k, v in enumerate(v_cells) if v - min(v_cells) > 0.03]

def run(name, soc_guess, noise=0.005, bias=0.0, weak=1.0):
    r = np.random.default_rng(2)
    I = ride(); soc, v = simulate(I, weak=weak)
    true = soc[:,1]                                      # a healthy cell
    Im = I + bias + r.normal(0, 0.2, len(I))
    vm = v[:,1] + r.normal(0, noise, len(I))
    est = {"Voltage lookup": np.interp(vm, V, S),
           "Coulomb counting": coulomb(Im, soc_guess),
           "EKF": ekf(Im, vm, soc_guess)}
    print(f"\n{name}: RMS SoC error (%)")
    for k, e in est.items():
        print(f"  {k:17s}{100*np.sqrt(np.mean((e-true)**2)):6.2f}")
    plt.figure(figsize=(8,4)); plt.plot(100*true, "k", label="True")
    for k, e in est.items(): plt.plot(100*e, label=k, lw=1)
    plt.title(name); plt.xlabel("Time (s)"); plt.ylabel("SoC (%)"); plt.legend()
    plt.tight_layout(); plt.savefig(name.replace(" ","_")+".png", dpi=110); plt.close()
    return v

if __name__ == "__main__":
    run("Correct start", 0.9)
    run("Wrong start", 0.6)
    run("Biased sensor", 0.9, bias=1.0)
    v = run("Weak cell", 0.9, weak=0.8)
    print("\nCells to balance at end of weak cell ride:", balance(v[-1]))
