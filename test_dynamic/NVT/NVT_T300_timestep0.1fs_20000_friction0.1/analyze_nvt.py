import re
import numpy as np
import matplotlib.pyplot as plt

# --- Configuration ---
LOG_FILE = 'info.log'
OUTPUT_PREFIX = 'nvt_analysis'

def parse_log_file(filename):
    """Parses the info.log file to extract simulation data."""
    steps, times, temps = [], [], []
    etots, epots, ekins = [], [], []
    
    # Regex to match the log line format:
    # Step:  2000 | Time: 11:35:43 | Natoms: 192 | Vol: 1876.022 A^3 | T:  202.84 K | Etot: -128157.7982 eV | Epot: -128162.8323 eV | Ekin:       5.0341 eV
    pattern = re.compile(
        r"Step:\s*(\d+).*?"
        r"T:\s*([\d\.]+)\s*K.*?"
        r"Etot:\s*([-\d\.]+)\s*eV.*?"
        r"Epot:\s*([-\d\.]+)\s*eV.*?"
        r"Ekin:\s*([-\d\.]+)\s*eV"
    )

    print(f"Reading {filename} ...")
    with open(filename, 'r') as f:
        for line in f:
            match = pattern.search(line)
            if match:
                steps.append(int(match.group(1)))
                temps.append(float(match.group(2)))
                etots.append(float(match.group(3)))
                epots.append(float(match.group(4)))
                ekins.append(float(match.group(5)))
    
    return np.array(steps), np.array(temps), np.array(etots), np.array(epots), np.array(ekins)

def plot_results(steps, temps, etots, epots, ekins):
    """Generates plots for Temperature and Energies."""
    
    # 1. Temperature Plot
    plt.figure(figsize=(10, 6))
    plt.plot(steps, temps, label='Temperature', color='blue', linewidth=0.8, alpha=0.8)
    plt.axhline(y=300, color='r', linestyle='--', label='Target (300K)')
    
    # Calculate moving average (window=100 steps)
    window = 100
    if len(temps) > window:
        weights = np.repeat(1.0, window) / window
        sma = np.convolve(temps, weights, 'valid')
        plt.plot(steps[window-1:], sma, color='orange', linewidth=2, label=f'Moving Avg ({window} steps)')

    plt.xlabel('Step')
    plt.ylabel('Temperature [K]')
    plt.title('NVT Simulation: Temperature vs Step')
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.savefig(f'{OUTPUT_PREFIX}_temperature.png')
    plt.close()
    
    # 2. Energy Plot
    plt.figure(figsize=(10, 6))
    plt.plot(steps, etots, label='Total Energy', color='black', linewidth=1.5)
    plt.plot(steps, epots, label='Potential Energy', color='green', linewidth=1)
    
    plt.xlabel('Step')
    plt.ylabel('Energy [eV]')
    plt.title('NVT Simulation: Energy vs Step')
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.savefig(f'{OUTPUT_PREFIX}_energy.png')
    plt.close()

    print(f"Plots saved to {OUTPUT_PREFIX}_temperature.png and {OUTPUT_PREFIX}_energy.png")

    # Statistics (Last 5000 steps if available, else last 20%)
    n_stats = min(5000, int(len(steps) * 0.2))
    if n_stats > 0:
        avg_temp = np.mean(temps[-n_stats:])
        std_temp = np.std(temps[-n_stats:])
        drift_etot = (etots[-1] - etots[-n_stats]) / (steps[-1] - steps[-n_stats]) * 1000 # eV/1000steps
        
        print(f"\nStatistics (Last {n_stats} steps):")
        print(f"Average Temperature: {avg_temp:.2f} +/- {std_temp:.2f} K")
        print(f"Final Total Energy:  {etots[-1]:.4f} eV")
        print(f"Est. Energy Drift:   {drift_etot:.5f} eV/1000steps")

if __name__ == "__main__":
    try:
        data = parse_log_file(LOG_FILE)
        if len(data[0]) == 0:
            print("No data found in log file.")
        else:
            plot_results(*data)
    except FileNotFoundError:
        print(f"Error: {LOG_FILE} not found.")