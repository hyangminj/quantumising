#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "pcg_random.h"

// 3D Quantum Ising Model using Path Integral Monte Carlo (PIMC)
// Maps quantum 3D to classical 4D via Suzuki-Trotter decomposition

typedef struct {
    int **spin;  // spin[tau][site], tau=0..M-1
    int N;       // Spatial size (N x N x N)
    int M;       // Number of time slices
    double J;
    double Gamma;
    double beta;
} PIMC_System;

int coord_to_index(int i, int j, int k, int N) {
    return i * N * N + j * N + k;
}

void get_neighbors(int idx, int N, int *neighbors) {
    int i = idx / (N * N);
    int j = (idx / N) % N;
    int k = idx % N;

    neighbors[0] = ((i - 1 + N) % N) * N * N + j * N + k;  // up
    neighbors[1] = ((i + 1) % N) * N * N + j * N + k;      // down
    neighbors[2] = i * N * N + ((j - 1 + N) % N) * N + k;  // left
    neighbors[3] = i * N * N + ((j + 1) % N) * N + k;      // right
    neighbors[4] = i * N * N + j * N + (k - 1 + N) % N;    // front
    neighbors[5] = i * N * N + j * N + (k + 1) % N;        // back
}

void initialize_system(PIMC_System *sys) {
    sys->spin = (int **)malloc(sys->M * sizeof(int *));
    for (int tau = 0; tau < sys->M; tau++) {
        sys->spin[tau] = (int *)malloc(sys->N * sys->N * sys->N * sizeof(int));
        for (int i = 0; i < sys->N * sys->N * sys->N; i++) {
            sys->spin[tau][i] = (pcg32_random() & 1) ? 1 : -1;
        }
    }
}

void free_system(PIMC_System *sys) {
    for (int tau = 0; tau < sys->M; tau++) {
        free(sys->spin[tau]);
    }
    free(sys->spin);
}

double delta_energy(PIMC_System *sys, int tau, int site) {
    int s = sys->spin[tau][site];
    int N = sys->N;
    int M = sys->M;

    // Spatial neighbors (6 neighbors in 3D)
    int neighbors[6];
    get_neighbors(site, N, neighbors);

    int spatial_sum = 0;
    for (int i = 0; i < 6; i++) {
        spatial_sum += sys->spin[tau][neighbors[i]];
    }

    // Temporal neighbors
    int tau_prev = (tau - 1 + M) % M;
    int tau_next = (tau + 1) % M;
    int temporal_sum = sys->spin[tau_prev][site] + sys->spin[tau_next][site];

    double dtau = sys->beta / M;
    double K = -0.5 * log(tanh(sys->Gamma * dtau));

    double dE = 2.0 * s * (sys->J * spatial_sum + K * temporal_sum);

    return dE;
}

void mc_sweep(PIMC_System *sys) {
    int N = sys->N;
    int M = sys->M;
    int nsites = N * N * N;

    for (int tau = 0; tau < M; tau++) {
        for (int site = 0; site < nsites; site++) {
            double dE = delta_energy(sys, tau, site);

            if (dE <= 0.0 || drnd() < exp(-dE)) {
                sys->spin[tau][site] *= -1;
            }
        }
    }
}

double magnetization_z(PIMC_System *sys) {
    double sum = 0.0;
    for (int tau = 0; tau < sys->M; tau++) {
        for (int site = 0; site < sys->N * sys->N * sys->N; site++) {
            sum += sys->spin[tau][site];
        }
    }
    return sum / (sys->M * sys->N * sys->N * sys->N);
}

double energy(PIMC_System *sys) {
    double E = 0.0;
    int N = sys->N;
    int M = sys->M;
    int nsites = N * N * N;

    for (int tau = 0; tau < M; tau++) {
        for (int site = 0; site < nsites; site++) {
            int s = sys->spin[tau][site];

            // Spatial interactions (count each once: right, down, back)
            int i = site / (N * N);
            int j = (site / N) % N;
            int k = site % N;

            int right = i * N * N + ((j + 1) % N) * N + k;
            int down = ((i + 1) % N) * N * N + j * N + k;
            int back = i * N * N + j * N + (k + 1) % N;

            E -= sys->J * s * (sys->spin[tau][right] +
                               sys->spin[tau][down] +
                               sys->spin[tau][back]);

            // Temporal interaction
            int tau_next = (tau + 1) % M;
            double dtau = sys->beta / M;
            double K = -0.5 * log(tanh(sys->Gamma * dtau));
            E -= K * s * sys->spin[tau_next][site];
        }
    }

    return E / (M * nsites);
}

int main(int argc, char *argv[]) {
    if (argc != 4) {
        fprintf(stderr, "Usage: %s N Gamma beta\n", argv[0]);
        fprintf(stderr, "  N: spatial lattice size (N x N x N)\n");
        fprintf(stderr, "  Gamma: transverse field strength\n");
        fprintf(stderr, "  beta: inverse temperature\n");
        return 1;
    }

    int N = atoi(argv[1]);
    double Gamma = atof(argv[2]);
    double beta = atof(argv[3]);

    if (N <= 0 || beta <= 0 || N > 16) {
        fprintf(stderr, "Error: N must be 1-16, beta must be positive\n");
        return 1;
    }

    int M = (int)(beta * Gamma * 5);
    if (M < 10) M = 10;
    if (M > 200) M = 200;

    PIMC_System sys;
    sys.N = N;
    sys.M = M;
    sys.J = 1.0;
    sys.Gamma = Gamma;
    sys.beta = beta;

    init_rnd(gus());
    initialize_system(&sys);

    fprintf(stderr, "# 3D Quantum Ising (PIMC): N=%d, M=%d, Gamma=%.3f, beta=%.3f\n",
            N, M, Gamma, beta);

    // Thermalization
    fprintf(stderr, "# Thermalizing...\n");
    for (int step = 0; step < 50000; step++) {
        mc_sweep(&sys);
    }

    // Measurement
    fprintf(stderr, "# Measuring...\n");
    double sum_mz = 0, sum_mz2 = 0;
    double sum_e = 0, sum_e2 = 0;
    int n_measure = 50000;

    for (int step = 0; step < n_measure; step++) {
        mc_sweep(&sys);

        double mz = fabs(magnetization_z(&sys));
        double e = energy(&sys);

        sum_mz += mz;
        sum_mz2 += mz * mz;
        sum_e += e;
        sum_e2 += e * e;
    }

    int nsites = N * N * N;
    double avg_mz = sum_mz / n_measure;
    double avg_e = sum_e / n_measure;
    double chi = (sum_mz2 / n_measure - avg_mz * avg_mz) * nsites * beta;
    double C = (sum_e2 / n_measure - avg_e * avg_e) * nsites * beta * beta;

    printf("# Gamma\tM_z\tE\tchi\tC\n");
    printf("%.6f\t%.6f\t%.6f\t%.6f\t%.6f\n", Gamma, avg_mz, avg_e, chi, C);

    free_system(&sys);
    return 0;
}
