"""Simulate a 1D photonic crystal cavity that senses kerosene in petrol.

Structure: glass | (L H)^N | fuel gap | (H L)^N | glass, normal incidence.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

N_H, N_L, N_GLASS = 2.40, 1.46, 1.52      # TiO2, SiO2, glass (assumed, lossless)
LAM0, PAIRS, ORDER = 589.0, 6, 4          # design wavelength (nm), mirror pairs, gap order

# Measured at 589 nm: Tomar & Tomar, J. Pure Appl. Ultrason. 33, 3-7 (2011)
FRACTION = np.array([0, 25, 50, 75, 100.0])            # % kerosene
INDEX = np.array([1.4130, 1.4199, 1.4248, 1.4296, 1.4345])
N_PETROL = INDEX[0]


def fuel_index(percent):
    return np.interp(percent, FRACTION, INDEX)


def ideal_stack(pairs=PAIRS, order=ORDER):
    """Return refractive indices and thicknesses (nm) of the designed device."""
    mirror = [N_L, N_H] * pairs
    n = np.array(mirror + [N_PETROL] + mirror[::-1])
    d = LAM0 / (4 * n)
    d[2 * pairs] = order * LAM0 / (2 * N_PETROL)        # the fuel gap
    return n, d


def transmission(lam, n, d):
    """Transfer matrix method. lam may be an array of wavelengths (nm)."""
    lam = np.atleast_1d(lam)
    B = np.ones(lam.size, complex)          # start at the exit glass
    C = np.full(lam.size, N_GLASS, complex)
    for nj, dj in zip(n[::-1], d[::-1]):    # work back towards the entrance
        k = 2 * np.pi * nj * dj / lam
        B, C = (np.cos(k) * B + 1j * np.sin(k) / nj * C,
                1j * nj * np.sin(k) * B + np.cos(k) * C)
    return 4 * N_GLASS * N_GLASS / abs(N_GLASS * B + C) ** 2


WINDOW = np.arange(520.0, 680.0, 0.02)      # inside the mirror stop band


def peaks(n, d):
    """Wavelengths of the resonance peaks in the window."""
    T = transmission(WINDOW, n, d)
    i = np.where((T[1:-1] > T[:-2]) & (T[1:-1] >= T[2:]) & (T[1:-1] > 0.05))[0] + 1
    found = []
    for j in i:                             # zoom in on each peak
        fine = np.linspace(WINDOW[j] - 0.02, WINDOW[j] + 0.02, 201)
        found.append(fine[np.argmax(transmission(fine, n, d))])
    return np.array(found)


def resonance(percent, n, d, near=LAM0):
    n = n.copy()
    n[len(n) // 2] = fuel_index(percent)
    p = peaks(n, d)
    return p[np.argmin(abs(p - near))] if p.size else np.nan


def checks():
    """Compare against a textbook quarter-wave mirror result."""
    n = np.array([N_H, N_L] * 8)
    T = transmission(LAM0, n, LAM0 / (4 * n))[0]
    Y = (N_H / N_L) ** 16 * N_GLASS
    exact = 1 - ((N_GLASS - Y) / (N_GLASS + Y)) ** 2
    assert abs(T - exact) < 1e-10, (T, exact)
    print(f"Mirror check: simulated T={T:.8f}, formula T={exact:.8f}")


def monte_carlo(sigma_layer, sigma_gap_nm, trials=400, noise_nm=0.02, seed=1):
    """RMS error (percentage points) in estimated kerosene content."""
    rng = np.random.default_rng(seed)
    n, d = ideal_stack()
    gap = len(n) // 2
    test = [10, 30, 60, 90]
    ideal_curve = np.array([resonance(f, n, d) for f in FRACTION])
    raw, cal, failed = [], [], 0
    for _ in range(trials):
        dd = d * (1 + sigma_layer * rng.standard_normal(d.size))
        dd[gap] = d[gap] + sigma_gap_nm * rng.standard_normal()
        lo = resonance(0, n, dd)
        hi = resonance(100, n, dd, near=lo)
        got = [resonance(f, n, dd, near=lo) for f in test]
        if np.isnan([lo, hi, *got]).any() or hi <= lo:
            failed += 1
            continue
        for f, lam in zip(test, got):
            lam += noise_nm * rng.standard_normal()     # read-out noise
            raw.append(np.interp(lam, ideal_curve, FRACTION) - f)
            # two-point calibration with pure petrol and pure kerosene
            x = (lam - lo) / (hi - lo)
            curve = (INDEX - INDEX[0]) / (INDEX[-1] - INDEX[0])
            cal.append(np.interp(x, curve, FRACTION) - f)
    rms = lambda e: float(np.sqrt(np.mean(np.square(e))))
    return rms(raw), rms(cal), failed


def stress_tests():
    """How much do the optimistic assumptions matter? (perfect device)"""
    n, d = ideal_stack()
    res = np.array([resonance(f, n, d) for f in FRACTION])
    per_point = (res[-1] - res[0]) / 100             # average nm per % kerosene
    for noise in (0.02, 0.1, 0.5):
        rng = np.random.default_rng(2)
        err = [np.interp(np.interp(f, FRACTION, res) + noise * rng.standard_normal(),
                         res, FRACTION) - f
               for f in (10, 30, 60, 90) for _ in range(2000)]
        print(f"read-out noise {noise} nm: RMS error {np.sqrt(np.mean(np.square(err))):.2f} points")
    # assuming a straight line between pure petrol and pure kerosene
    f = np.linspace(0, 100, 101)
    lam = np.interp(f, FRACTION, res)
    linear = 100 * (lam - res[0]) / (res[-1] - res[0])
    print(f"straight-line calibration: worst error {np.max(abs(linear - f)):.1f} points")
    # temperature: assumed dn/dT, typical order for liquid hydrocarbons
    dndt = -4e-4
    m = n.copy(); m[len(m) // 2] = N_PETROL + dndt
    shift = peaks(m, d)
    shift = shift[np.argmin(abs(shift - LAM0))] - res[0]
    print(f"1 C warming: shift {shift:.3f} nm = {abs(shift) / per_point:.1f} points")


def main():
    checks()
    n, d = ideal_stack()

    res = np.array([resonance(f, n, d) for f in FRACTION])
    for f, r in zip(FRACTION, res):
        print(f"{f:5.0f}% kerosene: resonance {r:.3f} nm")
    shift = res[-1] - res[0]
    sens = shift / (INDEX[-1] - INDEX[0])
    fine = np.arange(res[0] - 2, res[0] + 2, 0.001)
    T = transmission(fine, n, d)
    above = fine[T > T.max() / 2]
    fwhm = above[-1] - above[0]
    print(f"Shift {shift:.3f} nm, sensitivity {sens:.1f} nm/RIU, "
          f"FWHM {fwhm:.4f} nm, Q {res[0] / fwhm:.0f}, peak T {T.max():.3f}")

    plt.figure(figsize=(7, 4))
    x = np.linspace(res[0] - 2, res[-1] + 2, 6000)
    for f in (0, 50, 100):
        m = n.copy(); m[len(m) // 2] = fuel_index(f)
        plt.plot(x, transmission(x, m, d), label=f"{f}% kerosene")
    plt.xlabel("Wavelength (nm)"); plt.ylabel("Transmission"); plt.legend()
    plt.tight_layout(); plt.savefig("1_spectra.png", dpi=160); plt.close()

    f = np.linspace(0, 100, 41)
    plt.figure(figsize=(7, 4))
    plt.plot(f, [resonance(v, n, d) for v in f])
    plt.plot(FRACTION, res, "o", label="measured index points")
    plt.xlabel("Kerosene (%)"); plt.ylabel("Resonance wavelength (nm)"); plt.legend()
    plt.tight_layout(); plt.savefig("2_calibration.png", dpi=160); plt.close()

    cases = [(0.0, 0), (0.01, 0), (0.02, 0), (0.05, 0), (0.0, 2), (0.0, 10), (0.02, 10)]
    rows = []
    for sl, sg in cases:
        raw, cal, bad = monte_carlo(sl, sg)
        rows.append((sl * 100, sg, raw, cal, bad))
        print(f"layers {sl*100:.0f}%, gap {sg} nm: raw {raw:.1f}, "
              f"calibrated {cal:.2f}, failed {bad}/400")
    np.savetxt("results.csv", rows, delimiter=",", fmt="%.3f", comments="",
               header="layer_error_percent,gap_error_nm,rms_uncalibrated,rms_calibrated,failed_of_400")

    labels = [f"{r[0]:.0f}% / {r[1]} nm" for r in rows]
    i = np.arange(len(rows))
    plt.figure(figsize=(8, 4.5))
    plt.bar(i - 0.2, [r[2] for r in rows], 0.4, label="ideal calibration curve")
    plt.bar(i + 0.2, [r[3] for r in rows], 0.4, label="two-point calibration per device")
    plt.yscale("log"); plt.xticks(i, labels)
    plt.xlabel("Mirror layer error / gap error (standard deviation)")
    plt.ylabel("RMS error in kerosene (percentage points)"); plt.legend()
    plt.tight_layout(); plt.savefig("3_errors.png", dpi=160); plt.close()


if __name__ == "__main__":
    main()
    stress_tests()
