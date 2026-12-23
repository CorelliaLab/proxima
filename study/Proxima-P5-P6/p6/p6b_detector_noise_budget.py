#!/usr/bin/env python3
"""
Proxima P6B.2 — Detector Transfer Functions, Published Sensitivity Comparison,
and Quantitative Systematic / False-Positive Budget for P6A Double-Shell Source.

All sensitivity benchmarks cite measured published laboratory / space values:
- Westphal et al., Nature 591, 225-228 (2021) [arXiv:2009.09546]
- Fuchs et al., Sci. Adv. 10, eadk2949 (2024) [arXiv:2303.03545]
- Brack et al., Nature Physics 18, 952-957 (2022)
- Middlemiss et al., Nature 531, 614-617 (2016) & linear-spring MEMS (2024/2025)
- Freier et al., J. Phys.: Conf. Ser. 723, 012050 (2016) & D'Amico et al. (cold-atom)
- Armano et al., Phys. Rev. Lett. 120, 061101 (2018) (LISA Pathfinder)
- Peterson (1993), USGS Open-File Report 93-322 (New Low Noise Model microseism)
"""
import csv
import math
from pathlib import Path
import numpy as np

G = 6.67430e-11
G_EARTH = 9.80665
G_SIG = (G / 3.0) * (1.0 * 0.5 / 0.10**2 + 0.5 * (-0.5) / 0.20**2)  # 9.733354e-10 m/s^2
G_SIG_OPT = 2.0 * G_SIG  # e = +-1.0 (1.9467e-9 m/s^2, still 1.5 kg)
G_SIG_W15 = (G / 3.0) * (10.0 * 0.8 / 0.10**2 + 5.0 * (-0.8) / 0.20**2)  # 15 kg tungsten-graded (1.557e-8 m/s^2)
OUT_DIR = Path(__file__).resolve().parent


def pendulum_response(g_amp, f_drive, f0, Q):
    """Exact steady-state complex transfer function |x(w)| = g / sqrt((w0^2 - w^2)^2 + (w0*w/Q)^2)."""
    w = 2.0 * math.pi * f_drive
    w0 = 2.0 * math.pi * f0
    denom = math.hypot(w0**2 - w**2, w0 * w / Q)
    return g_amp / denom


def main():
    print("=" * 78)
    print("P6B.2A: EARTH FREE-FALL LIMIT & SUPPORTED TRANSDUCER TRANSFER FUNCTIONS")
    print("=" * 78)
    # 1. Free-fall drop limit inside 10 cm cavity
    drop_h = 0.05  # 5 cm available drop from center to bottom wall (R=10 cm, leaving 5 cm margin)
    t_drop = math.sqrt(2.0 * drop_h / G_EARTH)
    dx_drop_base = 0.5 * G_SIG * t_drop**2
    dx_drop_10s_z = 0.5 * G_EARTH * 10.0**2
    print(f"  10 s free fall in Earth gravity falls:      {dx_drop_10s_z:.2f} m (impossible in 10 cm cavity!)")
    print(f"  5 cm drop in 10 cm cavity lasts:            {t_drop*1e3:.2f} ms -> horizontal signal = {dx_drop_base*1e12:.3f} pm ({dx_drop_base/15.491e-9:.2e} of 15.49 nm)")

    # 2. Symmetric torsion dumbbell null theorem
    print("\n  Symmetric torsion dumbbell inside uniform cavity:")
    print("    Torque tau = m*(r_1 x g + r_2 x g) = m*(r_1 + r_2) x g = 0 identically for r_2 = -r_1!")
    print("    -> Requires either: (a) simple/flexure pendulum (1 mass), (b) asymmetric torsion arm (m1*r1 != m2*r2),")
    print("       (c) inside-vs-outside dumbbell straddling a port, or (d) cold-atom interferometer.")

    # 3. Transfer-function amplitudes for supported pendulums / oscillators
    tf_rows = []
    configs = [
        ("Simple pendulum L=1.0 m (f0=0.498 Hz, Q=100), drive f=0.10 Hz", 0.10, 0.4983, 100.0),
        ("Simple pendulum L=1.0 m (f0=0.498 Hz, Q=100), drive f=0.0127 Hz", 0.0127, 0.4983, 100.0),
        ("Simple pendulum L=1.0 m (f0=0.498 Hz, Q=100), resonant f=0.498 Hz", 0.4983, 0.4983, 100.0),
        ("Soft torsion (Westphal-like f0=3.59 mHz, Q=4.9), drive f=12.7 mHz", 0.0127, 0.00359, 4.9),
        ("Soft torsion (Westphal-like f0=3.59 mHz, Q=4.9), drive f=0.10 Hz", 0.10, 0.00359, 4.9),
        ("Cryo levitated resonator (Fuchs-like f0=4.8 Hz, Q=1e4), off-res 2 Hz", 2.0, 4.8, 1e4),
        ("Cryo levitated resonator (Fuchs-like f0=4.8 Hz, Q=1e4), detuned 10 mHz", 4.79, 4.8, 1e4),
    ]
    print(f"\n  {'Transducer configuration':68s} | {'x(base) nm':>10s} | {'x(15kg W) nm':>12s}")
    for name, fd, f0, Q in configs:
        x_b = pendulum_response(G_SIG, fd, f0, Q)
        x_w = pendulum_response(G_SIG_W15, fd, f0, Q)
        print(f"  {name:68s} | {x_b*1e9:10.4f} | {x_w*1e9:12.4f}")
        tf_rows.append([name, fd, f0, Q, x_b, x_w])
    with open(OUT_DIR / "p6b_transfer_functions.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["transducer", "f_drive_Hz", "f0_Hz", "Q", "x_base_m", "x_15kgW_m"])
        w.writerows(tf_rows)

    print("\n" + "=" * 78)
    print("P6B.2B: PUBLISHED DETECTOR NOISE FLOORS & INTEGRATION TIME TO SNR = 5")
    print("=" * 78)
    # SNR = (g_signal / S_a^(1/2)) * sqrt(T_int / 2) for coherent lock-in quadrature demodulation
    # => T_int(SNR=5) = 2 * (5 * S_a^(1/2) / g_signal)^2
    detectors = [
        ("MEMS gravimeter (Middlemiss et al., Nature 2016)", 4.0e-7, "0.01-1 Hz", "40 uGal/rtHz (1 s)"),
        ("Linear-spring MEMS gravimeter (modern, 2024)", 1.2e-8, "1 Hz", "1.2 uGal/rtHz"),
        ("Mobile cold-atom gravimeter (Freier 2016 / Birmingham)", 3.7e-7, "0.5-1 Hz", "37 ng/rtHz"),
        ("Lab cold-atom gravimeter (Hu 2013 / BEC ~42 nGal)", 4.2e-8, "0.25-1 Hz", "4.2 uGal/rtHz"),
        ("Torsion pendulum (Westphal et al., Nature 2021, night)", 4.2e-9, "12.7 mHz - 0.1 Hz", "<2e-11 m/s^2 in 12 h"),
        ("Cryo levitated magnet (Fuchs et al., Sci. Adv. 2024)", 1.16e-9, "4.8-26 Hz", "0.5 fN/rtHz / 0.43 mg"),
        ("Superconducting gravimeter (GWR iGrav benchmark)", 3.0e-9, "1 mHz - 0.1 Hz", "0.3 uGal/rtHz"),
        ("Space drag-free (LISA Pathfinder, Armano PRL 2018)", 1.74e-15, "2-30 mHz", "1.74 fm/s^2/rtHz"),
    ]
    det_rows = []
    print(f"  {'Instrument (published floor)':54s} | {'ASD m/s2/rtHz':>13s} | {'T(SNR=5) base':>13s} | {'T(SNR=5) 15kgW':>14s}")
    for name, asd, band, note in detectors:
        # For coherent lock-in of sinusoid A cos(wt), noise std on amplitude is sqrt(2)*asd / sqrt(T_int)
        t_base = 2.0 * (5.0 * asd / G_SIG) ** 2
        t_opt = 2.0 * (5.0 * asd / G_SIG_OPT) ** 2
        t_w15 = 2.0 * (5.0 * asd / G_SIG_W15) ** 2

        def fmt_t(sec):
            if sec < 60:
                return f"{sec:8.2f} s"
            if sec < 3600:
                return f"{sec/60:8.2f} min"
            if sec < 86400:
                return f"{sec/3600:8.2f} hr"
            if sec < 86400 * 365:
                return f"{sec/86400:8.1f} d"
            return f"{sec/(86400*365):7.1e} yr"

        print(f"  {name:54s} | {asd:13.2e} | {fmt_t(t_base):>13s} | {fmt_t(t_w15):>14s}")
        det_rows.append([name, asd, band, note, t_base, t_opt, t_w15])
    with open(OUT_DIR / "p6b_detector_benchmarks.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["instrument", "asd_m_s2_rthz", "band", "citation_note", "T_snr5_base_s", "T_snr5_opt_s", "T_snr5_15kgW_s"])
        w.writerows(det_rows)

    print("\n" + "=" * 78)
    print("P6B.2C: SYSTEMATIC & FALSE-POSITIVE BUDGET (AT f = 0.10 Hz vs 12.7 mHz)")
    print("=" * 78)
    # Compute explicit magnitudes of every major non-gravitational or parasitic acceleration
    M_tot = 1.5
    M_bench = 100.0  # 100 kg optical bench
    # 1. Ambient seismic noise (Peterson 1993 NLNM at 0.1 Hz ~ 1e-7 m/s^2/rtHz; typical lab ~ 1e-5 m/s^2/rtHz; at 12.7 mHz NLNM ~ 1e-8)
    # 2. Rotation-synchronous bearing vibration from machining residual delta_r_cm = 10 um and 100 um:
    #    F_shake = M_tot * w^2 * dr_cm; Bench accel = F_shake / M_bench (unisolated below resonance!)
    #    Note: above isolator resonance f_iso, transmissibility T ~ (f_iso/f)^2; at 0.1 Hz < f_iso (~1-2 Hz), NO passive isolation!
    sys_rows = []
    for f_d, lab_s in [(0.10, "0.10 Hz (T=10s, MICROSEISM PEAK)"), (0.0127, "12.7 mHz (T=78.7s, Westphal band)"), (2.0, "2.0 Hz (T=0.5s, above passive iso)")]:
        w_d = 2.0 * math.pi * f_d
        # Passive isolator f_iso = 1.0 Hz, Q_iso = 5
        T_iso = 1.0 / math.hypot(1.0 - (f_d / 1.0) ** 2, (f_d / 1.0) / 5.0)
        # Note: below resonance (0.1 Hz), bench moves on rigid spring k = M_bench * w_iso^2 -> x_bench = F / k -> a_bench = w_d^2 * F / (M_bench * w_iso^2) = (f_d/f_iso)^2 * (F/M_bench)!
        # WAIT: Good catch!! Check force-to-acceleration transfer function of a spring-mounted bench!
        # M x'' + k x = F_0 cos(w t) -> x_0 = F_0 / (k - M w^2) -> a_0 = w^2 x_0 = (F_0 / M) * (w^2 / |w_iso^2 - w^2|)!
        # If rotor is mounted ON THE SAME BENCH as sensor, and f_d << f_iso, bench accel is REDUCED by (f_d/f_iso)^2 (bench stays tied to floor),
        # whereas if rotor is on a SEPARATE frame coupled via floor impedance Z_floor, ground coupling is attenuated by floor mass (~10^4-10^5 kg)!
        # Let's compute BOTH: (a) shared 100 kg bench on f_iso=1 Hz springs, and (b) decoupled floor slab M_eff = 1e4 kg!
        f_iso = 1.0
        w_iso = 2.0 * math.pi * f_iso
        # Shared bench acceleration for dr_cm = 10 um (precision CNC + dynamic balancing):
        dr_cm_10u = 10e-6
        F_10u = M_tot * w_d**2 * dr_cm_10u
        a_shared_10u = (F_10u / M_bench) * (w_d**2 / math.hypot(w_iso**2 - w_d**2, w_iso * w_d / 5.0))
        # Decoupled floor slab (10 tons effective):
        a_floor_10u = F_10u / 1e4
        # Earth gravity gradient coupling from 1 um vertical bounce or 1 urad tilt:
        # Tilt theta = 1 urad -> horizontal component of g_Earth = g_Earth * theta = 9.81e-6 m/s^2!!
        # Wait: 1 nrad tilt = 9.81e-9 m/s^2 (10x signal!!)!
        a_tilt_1nrad = G_EARTH * 1e-9
        # Vertical gravity gradient (3.086e-6 s^-2) x 1 mm height error:
        a_grad_1mm = 3.086e-6 * 1e-3
        # Electrostatic: realistic unshielded triboelectric charge q = 10 pC on 1 g probe in 0.1 V/m stray wall patch field
        # (10 mV patch variation across 0.10 m cavity; Westphal 2021 required discharging + 150 um Faraday shield!)
        q_res = 1e-11  # 10 pC
        E_patch = 0.1  # 0.1 V/m (10 mV over 10 cm)
        a_elec_unshield = (q_res * E_patch) / 1e-3
        # Magnetic: diamagnetic Au/Cu probe (chi ~ -3e-5, m=1g, V=5e-8 m^3) in 10 nT rotating stray field gradient (10 nT / 0.1 m = 1e-7 T/m) in B_Earth=50 uT:
        mu_0 = 4e-7 * math.pi
        a_mag_10nT = (3e-5 * 5e-8 / mu_0) * (50e-6) * (10e-9 / 0.10) / 1e-3

        print(f"\n  Band: {lab_s}")
        print(f"    Signal g_base (1.5 kg)                  = {G_SIG:.2e} m/s^2")
        print(f"    Bearing shake (10 um CM, shared bench)  = {a_shared_10u:.2e} m/s^2 ({a_shared_10u/G_SIG:8.2e}x signal)")
        print(f"    Bearing shake (10 um CM, 10t floor)     = {a_floor_10u:.2e} m/s^2 ({a_floor_10u/G_SIG:8.2e}x signal)")
        print(f"    1 nrad synchronous table tilt           = {a_tilt_1nrad:.2e} m/s^2 ({a_tilt_1nrad/G_SIG:8.2e}x signal!)")
        print(f"    Earth vert gradient x 1 mm offset       = {a_grad_1mm:.2e} m/s^2 ({a_grad_1mm/G_SIG:8.2e}x signal)")
        print(f"    Unshielded 10 pC in 10 mV/10cm patch    = {a_elec_unshield:.2e} m/s^2 ({a_elec_unshield/G_SIG:8.2e}x signal!)")
        print(f"    10 nT rotating magnetic gradient (Au)   = {a_mag_10nT:.2e} m/s^2 ({a_mag_10nT/G_SIG:8.2e}x signal)")
        sys_rows.append([lab_s, f_d, G_SIG, a_shared_10u, a_floor_10u, a_tilt_1nrad, a_grad_1mm, a_elec_unshield, a_mag_10nT])

    with open(OUT_DIR / "p6b_systematics.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["band", "f_Hz", "g_signal", "bearing_shared_10um", "bearing_10t_floor_10um", "tilt_1nrad", "earth_grad_1mm", "elec_10fC_unshield", "mag_10nT_Au"])
        w.writerows(sys_rows)

    print("\n  CRITICAL BAND FINDING:")
    print("    At f = 0.10 Hz (T = 10 s), the drive sits directly on Earth's secondary oceanic microseism peak")
    print("    (NLNM ~ 1e-7 m/s^2/rtHz, typical lab ~ 1e-5 m/s^2/rtHz -> 100x to 10,000x above signal!).")
    print("    And a 1 nrad synchronous floor tilt produces 9.81e-9 m/s^2 (10x the signal).")
    print("    Therefore, ANY credible benchtop measurement requires:")
    print("      (1) Shifting f_drive off the microseism peak (e.g. 10-20 mHz or 2-5 Hz),")
    print("      (2) Differential inside-vs-outside sensing (exploiting zero exterior AC gravity for CMRR >= 10^4),")
    print("      (3) Separate mechanical support for rotor vs sensors, grounded Faraday shield & high vacuum.")


if __name__ == "__main__":
    main()
