#!/usr/bin/env python3
"""
Finite size scaling analysis for 1D quantum Ising model

For the transverse field Ising model:
- Critical point: Γ_c ≈ 1.0 (J=1)
- Correlation length exponent: ν = 1
- Dynamic exponent: z = 1
- Gap scaling: Δ ~ N^(-z) at Γ_c
- Gap scaling: Δ ~ |Γ - Γ_c|^(νz) for N → ∞
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import sys

def load_fss_data(filename):
    """Load finite size scaling data

    Returns dictionary mapping N -> {Gamma, E0, Mz, Mx, Gap}
    """
    data = {}
    current_N = None

    with open(filename, 'r') as f:
        for line in f:
            line = line.strip()

            # Check for N= markers
            if '# Starting N=' in line:
                current_N = int(line.split('N=')[1])
                data[current_N] = {
                    'Gamma': [], 'E0': [], 'Mz': [], 'Mx': [], 'Gap': []
                }
                continue

            # Skip other comments and blank lines
            if line.startswith('#') or not line:
                continue

            parts = line.split()
            if len(parts) < 6:
                continue

            N = int(parts[0])
            if N not in data:
                data[N] = {'Gamma': [], 'E0': [], 'Mz': [], 'Mx': [], 'Gap': []}

            data[N]['Gamma'].append(float(parts[1]))
            data[N]['E0'].append(float(parts[2]))
            data[N]['Mz'].append(float(parts[3]))
            data[N]['Mx'].append(float(parts[4]))
            data[N]['Gap'].append(float(parts[5]))

    # Convert to numpy arrays
    for N in data:
        for key in data[N]:
            data[N][key] = np.array(data[N][key])

    return data

def find_gap_minimum(Gamma, Gap):
    """Find the Γ where gap is minimum (estimate of Γ_c)"""
    idx = np.argmin(Gap)
    return Gamma[idx], Gap[idx]

def power_law(x, a, b):
    """Power law: y = a * x^b"""
    return a * np.power(x, b)

def gap_scaling(delta_gamma, L, nu=1.0, z=1.0):
    """Scaling form: Δ * L^z = f(δΓ * L^(1/ν))

    For plotting, we use: Δ * L^z vs δΓ * L^(1/ν)
    where δΓ = |Γ - Γ_c|
    """
    return delta_gamma * np.power(L, 1.0/nu)

def plot_finite_size_scaling(data, output='finite_size_scaling.png'):
    """Create comprehensive finite size scaling plots"""

    fig = plt.figure(figsize=(16, 12))

    # Sort system sizes
    sizes = sorted(data.keys())
    colors = plt.cm.viridis(np.linspace(0, 1, len(sizes)))

    # 1. Gap vs Gamma for different sizes
    ax1 = plt.subplot(2, 3, 1)
    for i, N in enumerate(sizes):
        ax1.plot(data[N]['Gamma'], data[N]['Gap'], 'o-',
                label=f'N={N}', color=colors[i], markersize=4)
    ax1.set_xlabel('Transverse Field Γ', fontsize=12)
    ax1.set_ylabel('Energy Gap Δ', fontsize=12)
    ax1.set_title('Gap vs Transverse Field', fontsize=14, fontweight='bold')
    ax1.legend()
    ax1.grid(True, alpha=0.3)
    ax1.axvline(1.0, color='red', linestyle='--', alpha=0.5, label='Γ_c ≈ 1.0')

    # 2. Magnetization vs Gamma
    ax2 = plt.subplot(2, 3, 2)
    for i, N in enumerate(sizes):
        ax2.plot(data[N]['Gamma'], np.abs(data[N]['Mz']), 'o-',
                label=f'N={N}', color=colors[i], markersize=4)
    ax2.set_xlabel('Transverse Field Γ', fontsize=12)
    ax2.set_ylabel('|⟨σ^z⟩|', fontsize=12)
    ax2.set_title('Order Parameter', fontsize=14, fontweight='bold')
    ax2.legend()
    ax2.grid(True, alpha=0.3)
    ax2.axvline(1.0, color='red', linestyle='--', alpha=0.5)

    # 3. Gap at critical point vs system size
    ax3 = plt.subplot(2, 3, 3)
    N_array = []
    gap_at_gamma_c = []

    # Estimate Γ_c from largest system
    largest_N = max(sizes)
    Gamma_c_est, _ = find_gap_minimum(data[largest_N]['Gamma'], data[largest_N]['Gap'])

    for N in sizes:
        N_array.append(N)
        # Find gap closest to Γ_c
        idx = np.argmin(np.abs(data[N]['Gamma'] - Gamma_c_est))
        gap_at_gamma_c.append(data[N]['Gap'][idx])

    N_array = np.array(N_array)
    gap_at_gamma_c = np.array(gap_at_gamma_c)

    # Fit: Δ ~ N^(-z), expect z=1
    try:
        popt, _ = curve_fit(lambda x, a, z: a * x**(-z), N_array, gap_at_gamma_c, p0=[1.0, 1.0])
        a_fit, z_fit = popt

        N_fit = np.linspace(min(N_array), max(N_array), 100)
        gap_fit = a_fit * N_fit**(-z_fit)

        ax3.plot(N_array, gap_at_gamma_c, 'o', markersize=8, label='Data')
        ax3.plot(N_fit, gap_fit, '-', label=f'Fit: Δ ~ N^(-z), z={z_fit:.3f}')
        ax3.text(0.05, 0.95, f'Expected: z = 1.0\nFitted: z = {z_fit:.3f}',
                transform=ax3.transAxes, verticalalignment='top',
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.5))
    except:
        ax3.plot(N_array, gap_at_gamma_c, 'o-', markersize=8)

    ax3.set_xlabel('System Size N', fontsize=12)
    ax3.set_ylabel('Gap Δ at Γ_c', fontsize=12)
    ax3.set_title(f'Gap Scaling (Γ_c ≈ {Gamma_c_est:.3f})', fontsize=14, fontweight='bold')
    ax3.set_xscale('log')
    ax3.set_yscale('log')
    ax3.legend()
    ax3.grid(True, alpha=0.3, which='both')

    # 4. Scaled gap: Δ * N^z
    ax4 = plt.subplot(2, 3, 4)
    z = 1.0  # Known value for 1D quantum Ising
    for i, N in enumerate(sizes):
        scaled_gap = data[N]['Gap'] * N**z
        ax4.plot(data[N]['Gamma'], scaled_gap, 'o-',
                label=f'N={N}', color=colors[i], markersize=4)
    ax4.set_xlabel('Transverse Field Γ', fontsize=12)
    ax4.set_ylabel('Scaled Gap Δ × N^z', fontsize=12)
    ax4.set_title(f'Gap Scaling (z={z})', fontsize=14, fontweight='bold')
    ax4.legend()
    ax4.grid(True, alpha=0.3)
    ax4.axvline(Gamma_c_est, color='red', linestyle='--', alpha=0.5)

    # 5. Data collapse: Δ * N^z vs (Γ - Γ_c) * N^(1/ν)
    ax5 = plt.subplot(2, 3, 5)
    nu = 1.0  # Known value
    z = 1.0

    for i, N in enumerate(sizes):
        delta_gamma = data[N]['Gamma'] - Gamma_c_est
        x_scaled = delta_gamma * N**(1.0/nu)
        y_scaled = data[N]['Gap'] * N**z
        ax5.plot(x_scaled, y_scaled, 'o',
                label=f'N={N}', color=colors[i], markersize=4, alpha=0.7)

    ax5.set_xlabel('(Γ - Γ_c) × N^(1/ν)', fontsize=12)
    ax5.set_ylabel('Δ × N^z', fontsize=12)
    ax5.set_title(f'Data Collapse (ν={nu}, z={z})', fontsize=14, fontweight='bold')
    ax5.legend()
    ax5.grid(True, alpha=0.3)
    ax5.set_xlim(-5, 5)

    # 6. Magnetization data collapse
    ax6 = plt.subplot(2, 3, 6)
    beta = 0.125  # Critical exponent for 1D quantum Ising (= 2D classical Ising)

    for i, N in enumerate(sizes):
        delta_gamma = data[N]['Gamma'] - Gamma_c_est
        x_scaled = delta_gamma * N**(1.0/nu)
        y_scaled = np.abs(data[N]['Mz']) * N**(beta/nu)
        ax6.plot(x_scaled, y_scaled, 'o',
                label=f'N={N}', color=colors[i], markersize=4, alpha=0.7)

    ax6.set_xlabel('(Γ - Γ_c) × N^(1/ν)', fontsize=12)
    ax6.set_ylabel('|M_z| × N^(β/ν)', fontsize=12)
    ax6.set_title(f'Magnetization Collapse (β={beta})', fontsize=14, fontweight='bold')
    ax6.legend()
    ax6.grid(True, alpha=0.3)
    ax6.set_xlim(-5, 5)

    plt.tight_layout()
    plt.savefig(output, dpi=300, bbox_inches='tight')
    print(f"Saved finite size scaling plots to {output}")

    # Print summary
    print(f"\n=== Finite Size Scaling Analysis ===")
    print(f"Estimated Γ_c = {Gamma_c_est:.4f} (exact: 1.0)")
    print(f"System sizes: {sizes}")
    print(f"\nTheoretical critical exponents (1D Quantum Ising):")
    print(f"  ν = 1.0 (correlation length)")
    print(f"  z = 1.0 (dynamic)")
    print(f"  β = 0.125 (magnetization)")
    if 'z_fit' in locals():
        print(f"\nFitted exponents:")
        print(f"  z = {z_fit:.3f} ± (from gap scaling)")

def main():
    if len(sys.argv) < 2:
        print("Usage: python3 analyze_finite_scaling.py <data_file>")
        print("Example: python3 analyze_finite_scaling.py fss_data.txt")
        sys.exit(1)

    filename = sys.argv[1]
    data = load_fss_data(filename)

    if not data:
        print(f"Error: No data loaded from {filename}")
        print("Make sure the file contains data from finite_size_scaling.sh")
        sys.exit(1)

    print(f"Loaded data for system sizes: {sorted(data.keys())}")
    plot_finite_size_scaling(data)

if __name__ == '__main__':
    main()
