#!/usr/bin/env python3
"""
Timisoara Swirl Generator - Validation Script
Compares CFD results with LDV experimental data (Bosioc et al.)
and performs FFT analysis of pressure probe signals.

References:
  Petit et al., "A swirl generator case study for OpenFOAM", 5th OF Workshop
  Bergman, "Numerical investigation of the flow in a swirl generator", Chalmers 2010
  Salehi & Nilsson (2024), Phys. Fluids 36, "Modal analysis of vortex rope using DMD"
  Salehi & Nilsson (2025), IOP Conf. Ser. 1561, "Parametric study of axial jet flow"

Usage:
    python3 validate.py <time_step> [--mean]

    <time_step>  : OpenFOAM time directory to sample from
    --mean       : use UMean instead of U (for time-averaged fields)
"""

import sys
import os
import math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path

# ============================================================================
# Constants
# ============================================================================
R_THROAT = 0.050        # throat minimum radius [m]
Q = 0.030               # flow discharge [m^3/s] (30 L/s)
V_THROAT = Q / (math.pi * R_THROAT**2)  # mean velocity at throat [m/s]
D_THROAT = 2 * R_THROAT  # throat diameter [m]
RHO = 998.2             # water density [kg/m^3]
OMEGA = 96.34           # angular velocity [rad/s] (920 rpm)
RPM = 920.0
N_BLADES = 10           # runner blades
N_GUIDE_VANES = 13      # guide vanes

# Expected frequencies at 920 rpm
F_RUNNER = RPM / 60.0                    # 15.33 Hz (runner rotation)
F_VORTEX_ROPE = 3.0                      # ~3 Hz (vortex rope)
F_ROTOR_STATOR = F_RUNNER * N_BLADES     # 153.3 Hz (rotor-stator interaction)

# Survey window parameters
WINDOW_PARAMS = {
    'W_0': {'beta': 25.0, 'angle': 0.0, 'label': 'Window 0 (near throat)'},
    'W_1': {'beta': 8.5,  'angle': 0.0, 'label': 'Window 1 (mid draft tube)'},
    'W_2': {'beta': 8.5,  'angle': 180.0, 'label': 'Window 2 (downstream)'},
}

CONV = math.pi / 180.0  # deg to rad


# ============================================================================
# Velocity profile comparison
# ============================================================================
def plot_velocity_profiles(sample_time, use_mean=False):
    """Compare CFD velocity profiles with LDV data at draft tube windows."""
    base_dir = Path(__file__).parent.parent
    data_dir = base_dir / 'measurements' / 'LDVdata'
    sample_dir = base_dir / 'postProcessing' / 'sampleVelocity' / str(sample_time)
    output_dir = Path(__file__).parent / 'plots'
    output_dir.mkdir(exist_ok=True)

    field_suffix = '_UMean.xy' if use_mean else '_U.xy'

    fig, axes = plt.subplots(3, 1, figsize=(10, 14))
    fig.suptitle(f'Velocity Profiles - CFD vs LDV Experiment (t = {sample_time})',
                 fontsize=14, fontweight='bold')

    for idx, (name, params) in enumerate(WINDOW_PARAMS.items()):
        ax = axes[idx]
        beta = params['beta']
        angle = params['angle']
        label = params['label']

        # Load experimental data
        exp_file = data_dir / f'{name}_tot'
        if exp_file.exists():
            exp_data = np.loadtxt(str(exp_file))
            length1 = exp_data[:, 0]
            Um_mean_exp = exp_data[:, 1]
            Um_rms_exp = exp_data[:, 2]
            Ut_mean_exp = exp_data[:, 4]
            Ut_rms_exp = exp_data[:, 5]

            ax.errorbar(length1, Um_mean_exp, yerr=Um_rms_exp,
                       fmt='s', color='blue', markersize=3, capsize=2,
                       elinewidth=0.5, label='Exp. meridional', alpha=0.7)
            ax.errorbar(length1, Ut_mean_exp, yerr=Ut_rms_exp,
                       fmt='^', color='red', markersize=3, capsize=2,
                       elinewidth=0.5, label='Exp. tangential', alpha=0.7)
        else:
            print(f'  Warning: experimental data not found: {exp_file}')

        # Load CFD data
        sample_file = sample_dir / f'{name}{field_suffix}'
        if sample_file.exists():
            cfd_data = np.loadtxt(str(sample_file))
            x = cfd_data[:, 0]
            Ux = cfd_data[:, 1]
            Uy = cfd_data[:, 2]
            Uz = cfd_data[:, 3]

            # Transform to meridional/tangential (same as original script)
            Um = Uz * math.cos(beta * CONV) + Uy * math.sin(beta * CONV)
            Utang = -Ux * math.cos(angle * CONV)

            # Normalize
            x_norm = x / R_THROAT
            Um_norm = Um / V_THROAT
            Utang_norm = Utang / V_THROAT

            ax.plot(x_norm, Um_norm, 'b-', linewidth=2, label='CFD meridional')
            ax.plot(x_norm, Utang_norm, 'r--', linewidth=2, label='CFD tangential')
        else:
            print(f'  Warning: CFD sample data not found: {sample_file}')
            print(f'    Run: postProcess -func sampleVelocity -time {sample_time}')

        ax.set_title(label, fontsize=12)
        ax.set_xlabel('Dimensionless survey axis [-]')
        ax.set_ylabel('Dimensionless velocity [-]')
        ax.legend(loc='best', fontsize=8)
        ax.grid(True, alpha=0.3)
        ax.set_xlim(left=0)

    plt.tight_layout()
    out_file = output_dir / f'velocity_profiles_t{sample_time}.png'
    plt.savefig(str(out_file), dpi=150, bbox_inches='tight')
    print(f'  Saved: {out_file}')
    plt.close()


# ============================================================================
# Pressure probe analysis + FFT
# ============================================================================
def plot_pressure_probes():
    """Plot pressure time history and FFT spectrum at probe locations."""
    base_dir = Path(__file__).parent.parent
    probe_dir = base_dir / 'postProcessing' / 'probes1'
    output_dir = Path(__file__).parent / 'plots'
    output_dir.mkdir(exist_ok=True)

    probe_names = ['MG0', 'MG1', 'MG2', 'MG3', 'MC1', 'MC2', 'MC3']

    # Find all time directories and concatenate
    time_dirs = sorted([d for d in probe_dir.iterdir() if d.is_dir()],
                       key=lambda x: float(x.name))

    if not time_dirs:
        print('  Warning: no probe data found in postProcessing/probes1/')
        return

    # Read and concatenate all probe data
    all_time = []
    all_pressure = []

    for td in time_dirs:
        p_file = td / 'p'
        if not p_file.exists():
            continue
        with open(str(p_file), 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith('#') or line.startswith('//') or not line:
                    continue
                # Parse: time p1 p2 p3 ...
                # OpenFOAM probe format uses parentheses for vectors
                vals = line.replace('(', '').replace(')', '').split()
                try:
                    t = float(vals[0])
                    pressures = [float(v) for v in vals[1:]]
                    all_time.append(t)
                    all_pressure.append(pressures)
                except (ValueError, IndexError):
                    continue

    if not all_time:
        print('  Warning: no pressure data could be parsed')
        return

    time_arr = np.array(all_time)
    pressure_arr = np.array(all_pressure)

    n_probes = min(pressure_arr.shape[1], len(probe_names))

    # --- Pressure time history ---
    fig, axes = plt.subplots(n_probes, 1, figsize=(12, 3 * n_probes))
    if n_probes == 1:
        axes = [axes]
    fig.suptitle('Pressure Time History at Probe Locations', fontsize=14, fontweight='bold')

    for i in range(n_probes):
        ax = axes[i]
        p_normalized = pressure_arr[:, i]  # p/rho (kinematic pressure)
        ax.plot(time_arr, p_normalized, 'k-', linewidth=0.5)
        ax.set_ylabel(f'{probe_names[i]}\np/rho [m²/s²]', fontsize=9)
        ax.grid(True, alpha=0.3)
        if i < n_probes - 1:
            ax.set_xticklabels([])

    axes[-1].set_xlabel('Time [s]')
    plt.tight_layout()
    out_file = output_dir / 'pressure_time_history.png'
    plt.savefig(str(out_file), dpi=150, bbox_inches='tight')
    print(f'  Saved: {out_file}')
    plt.close()

    # --- FFT Power Spectrum ---
    # Use second half of data (after flow is established)
    n_total = len(time_arr)
    start_idx = n_total // 2  # use second half

    if n_total - start_idx < 100:
        print('  Warning: insufficient data for FFT (need more timesteps)')
        return

    dt = np.mean(np.diff(time_arr[start_idx:]))
    if dt <= 0:
        print('  Warning: non-uniform or invalid timestep, cannot compute FFT')
        return

    fs = 1.0 / dt  # sampling frequency

    fig, axes = plt.subplots(4, 1, figsize=(12, 14))
    fig.suptitle(f'FFT Power Spectrum (sampling freq = {fs:.1f} Hz, dt = {dt:.6f} s)',
                 fontsize=14, fontweight='bold')

    for i in range(min(4, n_probes)):  # MG0-MG3 only
        ax = axes[i]
        signal = pressure_arr[start_idx:, i]
        signal = signal - np.mean(signal)  # remove DC component

        # Compute FFT
        N = len(signal)
        fft_vals = np.fft.rfft(signal)
        freqs = np.fft.rfftfreq(N, d=dt)
        power = np.abs(fft_vals)**2 / N

        # Convert to Strouhal number
        strouhal = freqs * D_THROAT / V_THROAT

        # Plot frequency spectrum
        ax.semilogy(freqs, power, 'k-', linewidth=0.5)

        # Mark expected frequencies
        for f_exp, label, color in [
            (F_VORTEX_ROPE, f'Vortex rope\n({F_VORTEX_ROPE:.1f} Hz)', 'green'),
            (F_RUNNER, f'Runner rotation\n({F_RUNNER:.1f} Hz)', 'blue'),
            (F_ROTOR_STATOR, f'Rotor-stator\n({F_ROTOR_STATOR:.1f} Hz)', 'red'),
        ]:
            if f_exp < freqs[-1]:
                ax.axvline(x=f_exp, color=color, linestyle='--', alpha=0.7, linewidth=1.5)
                ax.text(f_exp * 1.05, ax.get_ylim()[1] * 0.3, label,
                       fontsize=7, color=color, rotation=0, va='top')

        ax.set_ylabel(f'{probe_names[i]}\nPower')
        ax.set_xlim(0, min(200, freqs[-1]))
        ax.grid(True, alpha=0.3)
        if i < 3:
            ax.set_xticklabels([])

    axes[-1].set_xlabel('Frequency [Hz]')
    plt.tight_layout()
    out_file = output_dir / 'pressure_fft_spectrum.png'
    plt.savefig(str(out_file), dpi=150, bbox_inches='tight')
    print(f'  Saved: {out_file}')
    plt.close()

    # --- Strouhal number plot ---
    fig, axes = plt.subplots(4, 1, figsize=(12, 14))
    fig.suptitle('FFT Power Spectrum (Strouhal Number)', fontsize=14, fontweight='bold')

    for i in range(min(4, n_probes)):
        ax = axes[i]
        signal = pressure_arr[start_idx:, i] - np.mean(pressure_arr[start_idx:, i])
        N = len(signal)
        fft_vals = np.fft.rfft(signal)
        freqs = np.fft.rfftfreq(N, d=dt)
        power = np.abs(fft_vals)**2 / N
        strouhal = freqs * D_THROAT / V_THROAT

        ax.semilogy(strouhal, power, 'k-', linewidth=0.5)
        ax.set_ylabel(f'{probe_names[i]}\nPower')
        ax.set_xlim(0, 6)
        ax.grid(True, alpha=0.3)

        # Mark expected Strouhal numbers
        for f_exp, label, color in [
            (F_VORTEX_ROPE, 'Vortex rope', 'green'),
            (F_RUNNER, 'Runner', 'blue'),
            (F_ROTOR_STATOR, 'Rotor-stator', 'red'),
        ]:
            st = f_exp * D_THROAT / V_THROAT
            if st < 6:
                ax.axvline(x=st, color=color, linestyle='--', alpha=0.7)
                ax.text(st * 1.02, ax.get_ylim()[1] * 0.3, f'{label}\nSt={st:.2f}',
                       fontsize=7, color=color, va='top')

    axes[-1].set_xlabel('Strouhal Number St = f*D/V_throat [-]')
    plt.tight_layout()
    out_file = output_dir / 'pressure_fft_strouhal.png'
    plt.savefig(str(out_file), dpi=150, bbox_inches='tight')
    print(f'  Saved: {out_file}')
    plt.close()

    # --- Normalized frequency f/f_n plot (Salehi & Nilsson 2024) ---
    fig, axes = plt.subplots(4, 1, figsize=(12, 14))
    fig.suptitle('FFT Power Spectrum (Normalized Frequency f/f_n)',
                 fontsize=14, fontweight='bold')

    for i in range(min(4, n_probes)):
        ax = axes[i]
        signal = pressure_arr[start_idx:, i] - np.mean(pressure_arr[start_idx:, i])
        N = len(signal)
        fft_vals = np.fft.rfft(signal)
        freqs = np.fft.rfftfreq(N, d=dt)
        power = np.abs(fft_vals)**2 / N
        f_norm = freqs / F_RUNNER  # f/f_n

        ax.semilogy(f_norm, power, 'k-', linewidth=0.5)
        ax.set_ylabel(f'{probe_names[i]}\nPower')
        ax.set_xlim(0, 12)
        ax.grid(True, alpha=0.3)

        # Mark expected normalized frequencies
        for f_exp, label, color in [
            (F_VORTEX_ROPE, 'Vortex rope', 'green'),
            (F_RUNNER, 'Runner (f/f_n=1)', 'blue'),
            (F_ROTOR_STATOR, 'Blade passing', 'red'),
        ]:
            fn = f_exp / F_RUNNER
            if fn < 12:
                ax.axvline(x=fn, color=color, linestyle='--', alpha=0.7)
                ax.text(fn + 0.1, ax.get_ylim()[1] * 0.3, f'{label}\nf/f_n={fn:.2f}',
                       fontsize=7, color=color, va='top')

    axes[-1].set_xlabel('Normalized frequency f/f_n [-]')
    plt.tight_layout()
    out_file = output_dir / 'pressure_fft_normalized.png'
    plt.savefig(str(out_file), dpi=150, bbox_inches='tight')
    print(f'  Saved: {out_file}')
    plt.close()

    # Print dominant frequencies
    print('\n  Dominant frequencies:')
    for i in range(min(4, n_probes)):
        signal = pressure_arr[start_idx:, i] - np.mean(pressure_arr[start_idx:, i])
        N = len(signal)
        fft_vals = np.fft.rfft(signal)
        freqs = np.fft.rfftfreq(N, d=dt)
        power = np.abs(fft_vals)**2 / N

        # Find top 5 peaks
        peak_indices = np.argsort(power)[-5:][::-1]
        print(f'    {probe_names[i]}:')
        for pi in peak_indices:
            if freqs[pi] > 0.5:  # skip DC/very low
                st = freqs[pi] * D_THROAT / V_THROAT
                print(f'      f = {freqs[pi]:8.2f} Hz  (St = {st:.3f})  power = {power[pi]:.4e}')


# ============================================================================
# Runner forces/moment
# ============================================================================
def plot_runner_forces():
    """Plot runner moment from forces function object."""
    base_dir = Path(__file__).parent.parent
    forces_dir = base_dir / 'postProcessing' / 'runnerForces'
    output_dir = Path(__file__).parent / 'plots'
    output_dir.mkdir(exist_ok=True)

    # Find time directories
    if not forces_dir.exists():
        print('  Warning: no forces data found in postProcessing/runnerForces/')
        return

    time_dirs = sorted([d for d in forces_dir.iterdir() if d.is_dir()],
                       key=lambda x: float(x.name))

    if not time_dirs:
        return

    all_time = []
    all_moment_z = []

    for td in time_dirs:
        moment_file = td / 'moment.dat'
        if not moment_file.exists():
            continue
        with open(str(moment_file), 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith('#') or not line:
                    continue
                # Parse moment data: time ((px py pz) (vx vy vz) (px+vx py+vy pz+vz))
                vals = line.replace('(', '').replace(')', '').split()
                try:
                    t = float(vals[0])
                    # Total moment z-component is at index 9 (porous+viscous z)
                    mz_total = float(vals[9])
                    all_time.append(t)
                    all_moment_z.append(mz_total)
                except (ValueError, IndexError):
                    continue

    if not all_time:
        print('  Warning: no moment data parsed')
        return

    time_arr = np.array(all_time)
    moment_arr = np.array(all_moment_z)

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 8))
    fig.suptitle('Runner Axial Moment (z-component)', fontsize=14, fontweight='bold')

    ax1.plot(time_arr, moment_arr, 'k-', linewidth=0.5)
    ax1.axhline(y=0, color='gray', linestyle='-', alpha=0.3)
    ax1.set_ylabel('Moment Mz [Nm]')
    ax1.set_xlabel('Time [s]')
    ax1.grid(True, alpha=0.3)

    # Use second half for mean
    n = len(moment_arr)
    if n > 10:
        half = n // 2
        mean_moment = np.mean(moment_arr[half:])
        ax1.axhline(y=mean_moment, color='red', linestyle='--', alpha=0.7,
                    label=f'Mean (2nd half) = {mean_moment:.4f} Nm')
        ax1.legend()

        # Reference values from thesis
        ax1.text(0.02, 0.95,
                f'Reference (Bergman thesis, 920 rpm):\n'
                f'  Unsteady mean: -0.294 Nm\n'
                f'  Expected zero torque at ~890 rpm',
                transform=ax1.transAxes, fontsize=9, va='top',
                bbox=dict(boxstyle='round', facecolor='lightyellow', alpha=0.8))

    # FFT of moment signal
    if n > 100:
        dt = np.mean(np.diff(time_arr[half:]))
        signal = moment_arr[half:] - np.mean(moment_arr[half:])
        N = len(signal)
        fft_vals = np.fft.rfft(signal)
        freqs = np.fft.rfftfreq(N, d=dt)
        power = np.abs(fft_vals)**2 / N

        ax2.semilogy(freqs, power, 'k-', linewidth=0.5)
        ax2.axvline(x=F_RUNNER, color='blue', linestyle='--', alpha=0.7,
                   label=f'Runner rotation ({F_RUNNER:.1f} Hz)')
        ax2.axvline(x=F_ROTOR_STATOR, color='red', linestyle='--', alpha=0.7,
                   label=f'Rotor-stator ({F_ROTOR_STATOR:.1f} Hz)')
        ax2.set_xlabel('Frequency [Hz]')
        ax2.set_ylabel('Power')
        ax2.set_xlim(0, 200)
        ax2.grid(True, alpha=0.3)
        ax2.legend()

    plt.tight_layout()
    out_file = output_dir / 'runner_moment.png'
    plt.savefig(str(out_file), dpi=150, bbox_inches='tight')
    print(f'  Saved: {out_file}')
    plt.close()


# ============================================================================
# Pressure recovery coefficient (Salehi & Nilsson 2024)
# ============================================================================
def plot_pressure_recovery():
    """Plot pressure recovery coefficient along draft tube wall probes MG0-MG3.

    C_p = (p_mean - p_MG0) / (0.5 * V_throat^2)

    Note: OpenFOAM writes kinematic pressure p/rho, so the dynamic pressure
    denominator is 0.5*V_throat^2 (not 0.5*rho*V_throat^2).

    Reference: Salehi & Nilsson (2024), Physics of Fluids 36, Fig. 8
    """
    base_dir = Path(__file__).parent.parent
    probe_dir = base_dir / 'postProcessing' / 'probes1'
    output_dir = Path(__file__).parent / 'plots'
    output_dir.mkdir(exist_ok=True)

    probe_names = ['MG0', 'MG1', 'MG2', 'MG3']
    # Axial distance downstream of throat [mm]
    z_downstream = [0, 50, 100, 150]

    # Find time directories and concatenate
    if not probe_dir.exists():
        print('  Warning: no probe data found')
        return

    time_dirs = sorted([d for d in probe_dir.iterdir() if d.is_dir()],
                       key=lambda x: float(x.name))
    if not time_dirs:
        return

    all_time = []
    all_pressure = []

    for td in time_dirs:
        p_file = td / 'p'
        if not p_file.exists():
            continue
        with open(str(p_file), 'r') as f:
            for line in f:
                line = line.strip()
                if line.startswith('#') or line.startswith('//') or not line:
                    continue
                vals = line.replace('(', '').replace(')', '').split()
                try:
                    t = float(vals[0])
                    pressures = [float(v) for v in vals[1:5]]  # MG0-MG3
                    if len(pressures) == 4:
                        all_time.append(t)
                        all_pressure.append(pressures)
                except (ValueError, IndexError):
                    continue

    if not all_time:
        print('  Warning: no pressure data for C_p')
        return

    pressure_arr = np.array(all_pressure)
    n = len(pressure_arr)
    half = n // 2

    if half < 10:
        print('  Warning: insufficient data for time-averaged C_p')
        return

    # Time-averaged pressure at each probe (2nd half of simulation)
    p_mean = np.mean(pressure_arr[half:, :], axis=0)  # kinematic pressure p/rho
    p_MG0 = p_mean[0]
    q_dyn = 0.5 * V_THROAT**2  # kinematic dynamic pressure

    C_p = (p_mean - p_MG0) / q_dyn

    fig, ax = plt.subplots(1, 1, figsize=(8, 5))
    ax.plot(z_downstream, C_p, 'bo-', linewidth=2, markersize=8, label='CFD')
    ax.set_xlabel('Distance downstream of throat [mm]')
    ax.set_ylabel(r'$C_p = (p - p_{MG0}) / (0.5 \, V_{throat}^2)$')
    ax.set_title('Pressure Recovery Coefficient Along Draft Tube Wall',
                 fontsize=12, fontweight='bold')
    ax.grid(True, alpha=0.3)
    ax.legend()

    # Print values
    print('  Pressure recovery coefficient C_p:')
    for name, z, cp in zip(probe_names, z_downstream, C_p):
        print(f'    {name} (z = {z:3d} mm):  C_p = {cp:+.4f}')

    plt.tight_layout()
    out_file = output_dir / 'pressure_recovery.png'
    plt.savefig(str(out_file), dpi=150, bbox_inches='tight')
    print(f'  Saved: {out_file}')
    plt.close()


# ============================================================================
# Main
# ============================================================================
def main():
    if len(sys.argv) < 2:
        print(__doc__)
        print('\nReference values:')
        print(f'  R_throat  = {R_THROAT} m')
        print(f'  V_throat  = {V_THROAT:.4f} m/s')
        print(f'  Q         = {Q} m^3/s ({Q*1000:.0f} L/s)')
        print(f'  omega     = {OMEGA} rad/s ({RPM:.0f} rpm)')
        print(f'  rho       = {RHO} kg/m^3')
        print(f'\nExpected frequencies (920 rpm):')
        print(f'  Vortex rope:       ~{F_VORTEX_ROPE:.1f} Hz  (St = {F_VORTEX_ROPE*D_THROAT/V_THROAT:.3f}, f/f_n = {F_VORTEX_ROPE/F_RUNNER:.2f})')
        print(f'  Runner rotation:    {F_RUNNER:.2f} Hz  (St = {F_RUNNER*D_THROAT/V_THROAT:.3f}, f/f_n = 1.00)')
        print(f'  Blade passing:      {F_ROTOR_STATOR:.1f} Hz  (St = {F_ROTOR_STATOR*D_THROAT/V_THROAT:.3f}, f/f_n = {F_ROTOR_STATOR/F_RUNNER:.1f})')
        sys.exit(1)

    sample_time = sys.argv[1]
    use_mean = '--mean' in sys.argv

    print('='*60)
    print('Timisoara Swirl Generator - Validation')
    print('='*60)

    print(f'\n[1] Velocity profiles (t = {sample_time}, {"UMean" if use_mean else "U"})...')
    plot_velocity_profiles(sample_time, use_mean)

    print(f'\n[2] Pressure probe analysis + FFT...')
    plot_pressure_probes()

    print(f'\n[3] Runner forces/moment...')
    plot_runner_forces()

    print(f'\n[4] Pressure recovery coefficient (Salehi & Nilsson 2024)...')
    plot_pressure_recovery()

    print('\n' + '='*60)
    print('Validation complete. Check validation/plots/ for results.')
    print('='*60)


if __name__ == '__main__':
    main()
