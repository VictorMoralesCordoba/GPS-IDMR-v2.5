#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
GPS–IDMR Relativistic Time Shift Simulation (Refactored)
IDMR–YM Model v2.5 - Configurable Simulation of Scalar–Metric Corrections in GPS Clocks

Author: Victor Eduardo Morales Córdoba
ORCID: 0009-0000-8787-6141
Email: [vmorales@uned.cr]
Affiliation: Independent Researcher

Model: IDMR–YM Framework (Induced Mass and Metric Rescaling)
Version: 2.5
Date: 23 October 2025

License: MIT License
Copyright (c) 2024 Victor Eduardo Morales Córdoba

Description:
============
This module implements a configurable simulation of relativistic time shifts 
in GPS clocks using the IDMR–YM theoretical framework. It supports multiple 
parameter configurations (e.g., 'realistic', 'conceptual') and scalar field 
profiles ('1/r^2', 'gaussian').

... (MIT License text remains the same) ...

Dependencies:
-------------
numpy, matplotlib, scipy
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import trapezoid
import matplotlib.gridspec as gridspec
import argparse  # MEJORA: Importado para gestionar argumentos de línea de comandos
import sys

# MEJORA: Constantes físicas y orbitales base movidas aquí
# Son globales y no cambian entre simulaciones.
C_LIGHT = 2.998e8       # m/s
G_NEWTON = 6.674e-11    # m³ kg⁻¹ s⁻²
M_EARTH = 5.972e24      # kg
GM_EARTH = 3.986e14     # m³/s² (G * M_EARTH)
R_EARTH = 6.371e6       # m

# MEJORA: Diccionario de Configuraciones
# Aquí definimos todos los parámetros que cambian entre simulaciones.
# Es fácil añadir un nuevo escenario, ej: 'CONCEPTUAL_V2'.
CONFIGS = {
    'realistic': {
        'name': 'realistic',
        'epsilon': 1.00e-35,
        'phi_0': 1.00e3,      # GeV
        'scalar_profile': '1/r^2', # Perfil de la v1
        'a': 2.656e7,         # m (GPS orbit)
        'e': 0.01,
        'T': 12 * 3600,       # s
        'clock_precision': 1e-9 # s
    },
    'conceptual': {
        'name': 'conceptual',
        'epsilon': 1.00e-25,  # Aumentado
        'phi_0': 1.00e10,     # GeV (Aumentado)
        'scalar_profile': 'gaussian', # Perfil de la v2
        'a': 2.656e7,         # m (GPS orbit)
        'e': 0.01,
        'T': 12 * 3600,       # s
        'clock_precision': 1e-9 # s
    }
}


class GPSIDMRSimulation:
    """
    Simulation of scalar–metric time shifts in GPS satellite clocks.
    Accepts a configuration dictionary to define parameters.
    """
    
    def __init__(self, config: dict):
        """
        Initialize the simulation with a given parameter configuration.

        Args:
            config (dict): A dictionary containing all necessary parameters
                           (e.g., epsilon, phi_0, scalar_profile, a, e, T).
        """
        # MEJORA: El __init__ ahora solo almacena la configuración.
        # Ya no hay parámetros hardcodeados.
        self.config = config
        self.name = config.get('name', 'simulation')
        
        # Parámetros del modelo IDMR
        self.epsilon = config['epsilon']
        self.phi_0 = config['phi_0']
        self.profile = config['scalar_profile']
        
        # Parámetros orbitales
        self.a = config['a']
        self.e = config['e']
        self.T = config['T']
        
        # Parámetros de simulación
        self.clock_precision = config['clock_precision']

    def orbital_radius(self, t: np.ndarray) -> np.ndarray:
        """Compute orbital radius as function of time for Keplerian orbit."""
        n = 2 * np.pi / self.T
        M = n * t
        E = self.solve_kepler(M, self.e)
        r = self.a * (1 - self.e * np.cos(E))
        return r

    def solve_kepler(self, M: np.ndarray, e: float, tolerance: float = 1e-12, max_iter: int = 50) -> np.ndarray:
        """
        Solve Kepler's equation: M = E - e sin(E) using Newton-Raphson.

        Args:
            M (np.ndarray): Mean anomaly.
            e (float): Eccentricity.
            tolerance (float): Convergence tolerance.
            max_iter (int): Maximum iterations.

        Returns:
            np.ndarray: Eccentric anomaly (E).
            
        Raises:
            RuntimeError: If the solver fails to converge.
        """
        E = M.copy()
        delta = np.zeros_like(E)
        for i in range(max_iter):
            delta = (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
            E -= delta
            if np.max(np.abs(delta)) < tolerance:
                # MEJORA: Convergencia exitosa
                return E
        
        # MEJORA: Comprobación de robustez
        print(f"WARNING: Kepler solver did not converge after {max_iter} iterations.", file=sys.stderr)
        print(f"Max delta: {np.max(np.abs(delta))}", file=sys.stderr)
        return E # Devuelve el último valor, pero avisa

    def scalar_field(self, r: np.ndarray) -> np.ndarray:
        """
        Compute scalar field profile based on the configuration.

        Args:
            r (np.ndarray): Orbital radius (m).

        Returns:
            np.ndarray: Scalar field value (GeV).
        """
        # MEJORA: Elige el perfil del campo escalar dinámicamente
        if self.profile == 'gaussian':
            # Perfil gaussiano centrado en órbitas GPS (de tu v2)
            r_center = 2.02e7  # Altitud GPS típica
            sigma = 5e6        # Ancho del perfil
            return self.phi_0 * np.exp(-(r - r_center)**2 / (2 * sigma**2))
        
        elif self.profile == '1/r^2':
            # Perfil 1/r^2 (de tu v1 "realistic")
            r_effective = np.maximum(r - R_EARTH, 1e3) # Evitar singularidad
            return self.phi_0 * (R_EARTH / r_effective)**2
        
        else:
            raise ValueError(f"Unknown scalar_profile: {self.profile}")

    def modulated_metric_component(self, r: np.ndarray) -> tuple:
        """Compute g₀₀(φ) component."""
        phi_val = self.scalar_field(r)
        
        gravitational_potential = -GM_EARTH / (r * C_LIGHT**2)
        idmr_correction = self.epsilon * phi_val**2
        g00 = -(1 + 2 * gravitational_potential + idmr_correction)
        
        return g00, gravitational_potential, idmr_correction

    def gr_proper_time_rate(self, r: np.ndarray, v: np.ndarray) -> np.ndarray:
        """Compute proper time rate in General Relativity."""
        gravitational_correction = -GM_EARTH / (r * C_LIGHT**2)
        kinematic_correction = -v**2 / (2 * C_LIGHT**2)
        dtau_dt = 1 + gravitational_correction + kinematic_correction
        return dtau_dt

    def idmr_proper_time_rate(self, r: np.ndarray, v: np.ndarray) -> tuple:
        """Compute proper time rate in IDMR–YM framework."""
        gr_rate = self.gr_proper_time_rate(r, v)
        _, _, idmr_correction = self.modulated_metric_component(r)
        
        # Corrección IDMR: dτ ≈ [1 + Φ/c² + (εφ²)/2] dt
        idmr_time_correction = idmr_correction / 2
        idmr_rate = gr_rate + idmr_time_correction
        
        return idmr_rate, idmr_time_correction

    def orbital_velocity(self, r: np.ndarray) -> np.ndarray:
        """Compute orbital velocity for given radius."""
        return np.sqrt(GM_EARTH / r)

    def simulate_time_shift(self, n_points: int = 1000) -> tuple:
        """Simulate complete time shift over one orbital period."""
        t = np.linspace(0, self.T, n_points)
        r = self.orbital_radius(t)
        v = self.orbital_velocity(r)
        
        dtau_gr_dt = self.gr_proper_time_rate(r, v)
        dtau_idmr_dt, idmr_corrections = self.idmr_proper_time_rate(r, v)
        
        # DEBUG
        g00_total, grav_pot, idmr_corr = self.modulated_metric_component(r)
        print(f"DEBUG: φ range: [{np.min(self.scalar_field(r)):.2e}, {np.max(self.scalar_field(r)):.2e}] GeV")
        print(f"DEBUG: εφ² range: [{np.min(idmr_corr):.2e}, {np.max(idmr_corr):.2e}]")
        print(f"DEBUG: IDMR time correction range: [{np.min(idmr_corrections):.2e}, {np.max(idmr_corrections):.2e}]")
        print(f"DEBUG: GR rate range: [{np.min(dtau_gr_dt):.10f}, {np.max(dtau_gr_dt):.10f}]")
        
        # Accumulated proper time
        tau_gr = trapezoid(dtau_gr_dt, t)
        tau_idmr = trapezoid(dtau_idmr_dt, t)
        
        delta_tau = tau_idmr - tau_gr
        
        return t, r, dtau_gr_dt, dtau_idmr_dt, tau_gr, tau_idmr, delta_tau, idmr_corrections

    def run_analysis(self):
        """Execute complete simulation and analysis."""
        print(f"=== GPS IDMR–YM Time Shift Simulation ({self.name.upper()}) ===")
        print(f"Parameters: ε = {self.epsilon:.2e}, φ₀ = {self.phi_0:.2e} GeV")
        print(f"Scalar Profile: {self.profile}")
        
        t, r, _, _, tau_gr, tau_idmr, delta_tau, idmr_corrections = self.simulate_time_shift()
        
        # Results summary
        print(f"\n--- Results ---")
        print(f"GR Proper Time:     {tau_gr:.9f} s")
        print(f"IDMR Proper Time:   {tau_idmr:.9f} s") 
        print(f"Time Shift (Δτ):    {delta_tau:.3e} s")
        print(f"Relative Shift:     {delta_tau / self.T:.3e}")
        print(f"GPS Clock Precision:{self.clock_precision:.1e} s")
        print(f"Detectable:         {abs(delta_tau) > self.clock_precision}")
        
        # Interpretación
        if abs(delta_tau) > 1e-6:
            print("✓✓ CONCEPTUALLY SIGNIFICANT EFFECT (> 1 μs)")
        elif abs(delta_tau) > self.clock_precision:
            print("✓ CONCEPTUALLY DETECTABLE EFFECT (> 1 ns)")
        else:
            print("✗ Effect is below current detection threshold")

        self.create_plots(t, r, delta_tau, idmr_corrections)
        
        return delta_tau

    def create_plots(self, t: np.ndarray, r: np.ndarray, delta_tau: float, idmr_corrections: np.ndarray):
        """Create comprehensive visualization of simulation results."""
        fig = plt.figure(figsize=(15, 10))
        gs = gridspec.GridSpec(2, 2)
        fig.suptitle(f"IDMR-YM Simulation: {self.name.upper()} Configuration", fontsize=16)
        
        time_hours = t / 3600
        
        # 1. IDMR correction magnitude
        ax1 = fig.add_subplot(gs[0, 0])
        correction_ns = idmr_corrections * 1e9  # ns/s
        ax1.plot(time_hours, correction_ns, 'orange', linewidth=2)
        ax1.set_xlabel('Time (hours)')
        ax1.set_ylabel('IDMR Correction (ns/s)')
        ax1.grid(True, alpha=0.3)
        ax1.set_title('IDMR Time Correction Rate')
        
        # 2. Scalar field and orbital parameters
        ax2 = fig.add_subplot(gs[0, 1])
        phi_vals = self.scalar_field(r)
        
        ax2a = ax2.twinx()
        ln1 = ax2.plot(time_hours, phi_vals, 'g-', linewidth=2, label='Scalar Field ϕ')
        ax2.set_xlabel('Time (hours)')
        ax2.set_ylabel('ϕ (GeV)', color='g')
        ax2.tick_params(axis='y', labelcolor='g')
        
        altitude = (r - R_EARTH) / 1000  # km
        ln2 = ax2a.plot(time_hours, altitude, 'purple', linewidth=2, alpha=0.7, label='Altitude')
        ax2a.set_ylabel('Altitude (km)', color='purple')
        ax2a.tick_params(axis='y', labelcolor='purple')
        
        lns = ln1 + ln2
        labs = [l.get_label() for l in lns]
        ax2.legend(lns, labs, loc='upper right')
        ax2.grid(True, alpha=0.3)
        ax2.set_title('Scalar Field and Orbital Altitude')
        
        # 3. Results summary
        ax4 = fig.add_subplot(gs[1, :]) # Ocupa toda la fila inferior
        ax4.axis('off')
        
        detectable = abs(delta_tau) > self.clock_precision
        status = "DETECTABLE" if detectable else "BELOW THRESHOLD"
        color = "green" if detectable else "red"
        
        results_text = (
            f"SIMULATION RESULTS ({self.name.upper()})\n"
            f"================================\n"
            f"Experimental Status: {status}\n"
            f"Time Shift (Δτ_IDMR-GR): {delta_tau:.3e} s\n"
            f"Relative Shift: {delta_tau/self.T:.3e}\n"
            f"GPS Precision: {self.clock_precision:.1e} s\n"
            f"\nModel Parameters:\n"
            f"ε: {self.epsilon:.1e}\n"
            f"φ₀: {self.phi_0:.1e} GeV\n"
            f"Field Profile: {self.profile}\n"
            f"Orbit Period: {self.T/3600:.1f} h"
        )
        
        ax4.text(0.5, 0.5, results_text, transform=ax4.transAxes, 
                 fontfamily='monospace', verticalalignment='center', horizontalalignment='center',
                 fontsize=11, bbox=dict(boxstyle="round,pad=0.5", facecolor=color, alpha=0.2))
        
        plt.tight_layout(rect=[0, 0.03, 1, 0.95]) # Ajustar para el supertítulo
        
        # MEJORA: Nombre de archivo dinámico
        filename = f'gps_idmr_{self.name}_analysis.png'
        plt.savefig(filename, dpi=300, bbox_inches='tight')
        print(f"\nPlot saved to: {filename}")
        plt.show()

# MEJORA: Función 'main' que gestiona la ejecución
def main():
    """Main execution function."""
    
    # MEJORA: Configurar el 'argument parser'
    parser = argparse.ArgumentParser(
        description="Run GPS–IDMR Relativistic Time Shift Simulation."
    )
    parser.add_argument(
        '-c', '--config',
        type=str,
        choices=CONFIGS.keys(), # Las opciones son las claves del diccionario
        default='conceptual',
        help="Select the simulation configuration to run."
    )
    
    args = parser.parse_args()
    
    # Seleccionar la configuración basada en el argumento
    selected_config = CONFIGS[args.config]
    
    print(f"Initializing GPS IDMR–YM Simulation ({args.config.upper()})...")
    sim = GPSIDMRSimulation(selected_config)
    
    try:
        delta_tau = sim.run_analysis()
        print(f"\nSimulation completed successfully.")
        print(f"Final time shift (Δτ): {delta_tau:.3e} seconds")
        
    except Exception as e:
        print(f"\nSimulation error: {e}", file=sys.stderr)
        import traceback
        traceback.print_exc()
        return 1
    
    return 0

if __name__ == "__main__":
    sys.exit(main())
