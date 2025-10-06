#!/usr/bin/env python3
"""
Visualization for quantum Ising phase transition
"""

import numpy as np
import matplotlib.pyplot as plt
import sys

def load_1d_data(filename):
    """Load 1D exact diagonalization data"""
    Gamma, E0, Mz, Mx, Gap = [], [], [], [], []

    with open(filename, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            parts = line.strip().split()
            if len(parts) < 5:
                continue

            Gamma.append(float(parts[0]))
            E0.append(float(parts[1]))
            Mz.append(float(parts[2]))
            Mx.append(float(parts[3]))
            Gap.append(float(parts[4]))

    return {
        'Gamma': np.array(Gamma),
        'E0': np.array(E0),
        'Mz': np.array(Mz),
        'Mx': np.array(Mx),
        'Gap': np.array(Gap)
    }

def plot_phase_transition(data, output='quantum_phase_transition.png'):
    """Plot quantum phase transition"""
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))

    # Ground state energy
    axes[0, 0].plot(data['Gamma'], data['E0'], 'o-', markersize=4)
    axes[0, 0].set_xlabel('Transverse Field Γ')
    axes[0, 0].set_ylabel('Ground State Energy $E_0$')
    axes[0, 0].set_title('Ground State Energy')
    axes[0, 0].grid(True, alpha=0.3)

    # Magnetizations
    axes[0, 1].plot(data['Gamma'], np.abs(data['Mz']), 'o-',
                    label='$|⟨σ^z⟩|$', markersize=4)
    axes[0, 1].plot(data['Gamma'], data['Mx'], 's-',
                    label='$⟨σ^x⟩$', markersize=4)
    axes[0, 1].axvline(1.0, color='red', linestyle='--', alpha=0.5,
                       label='$Γ_c ≈ 1.0$')
    axes[0, 1].set_xlabel('Transverse Field Γ')
    axes[0, 1].set_ylabel('Magnetization')
    axes[0, 1].set_title('Order Parameters')
    axes[0, 1].legend()
    axes[0, 1].grid(True, alpha=0.3)

    # Energy gap
    axes[1, 0].plot(data['Gamma'], data['Gap'], 'o-', markersize=4)
    axes[1, 0].axvline(1.0, color='red', linestyle='--', alpha=0.5,
                       label='$Γ_c ≈ 1.0$')
    axes[1, 0].set_xlabel('Transverse Field Γ')
    axes[1, 0].set_ylabel('Energy Gap Δ')
    axes[1, 0].set_title('Energy Gap (closes at $Γ_c$)')
    axes[1, 0].legend()
    axes[1, 0].grid(True, alpha=0.3)

    # Log-log gap (for critical exponent)
    mask = (data['Gamma'] > 0.3) & (data['Gamma'] < 1.7)
    gamma_centered = np.abs(data['Gamma'][mask] - 1.0)
    gap_masked = data['Gap'][mask]

    # Avoid log(0)
    valid = (gamma_centered > 0.01) & (gap_masked > 1e-6)
    if np.sum(valid) > 5:
        axes[1, 1].loglog(gamma_centered[valid], gap_masked[valid], 'o')
        axes[1, 1].set_xlabel('$|Γ - Γ_c|$')
        axes[1, 1].set_ylabel('Energy Gap Δ')
        axes[1, 1].set_title('Gap Scaling (log-log)')
        axes[1, 1].grid(True, alpha=0.3, which='both')
    else:
        axes[1, 1].text(0.5, 0.5, 'Insufficient data\nfor log-log plot',
                       ha='center', va='center', transform=axes[1, 1].transAxes)

    fig.suptitle('1D Transverse Field Ising Model: Quantum Phase Transition',
                 fontsize=14, y=0.995)
    plt.tight_layout()
    plt.savefig(output, dpi=150, bbox_inches='tight')
    print(f"Saved {output}")
    plt.close()

if __name__ == '__main__':
    if len(sys.argv) != 2:
        print("Usage: python3 plot_quantum_transition.py <data_file>")
        print("Example: python3 plot_quantum_transition.py phase_scan.txt")
        sys.exit(1)

    filename = sys.argv[1]

    print(f"Loading data from {filename}...")
    data = load_1d_data(filename)

    print(f"Found {len(data['Gamma'])} data points")
    print(f"Γ range: {data['Gamma'].min():.3f} - {data['Gamma'].max():.3f}")

    plot_phase_transition(data)

    # Estimate critical point from gap minimum
    min_gap_idx = np.argmin(data['Gap'])
    print(f"\nEstimated Γ_c ≈ {data['Gamma'][min_gap_idx]:.3f}")
    print(f"  (minimum gap = {data['Gap'][min_gap_idx]:.6f})")

    print("Done!")
