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
    plt.plot(steps, temps, label='Temperature', color='blue', linewidth=1)
    plt.axhline(y=300, color='r', linestyle='--', label='Target (300K)')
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
    # Ekin is much smaller, maybe plot on twin axis or separate, but for overview this is fine
    # or just shift it to see fluctuations. Let's keep it simple.
    plt.xlabel('Step')
    plt.ylabel('Energy [eV]')
    plt.title('NVT Simulation: Energy vs Step')
    plt.legend()
    plt.grid(True, alpha=0.3)
    plt.savefig(f'{OUTPUT_PREFIX}_energy.png')
    plt.close()

    print(f"Plots saved to {OUTPUT_PREFIX}_temperature.png and {OUTPUT_PREFIX}_energy.png")

    # Statistics
    avg_temp = np.mean(temps)
    std_temp = np.std(temps)
    print(f"\nStatistics (over {len(steps)} steps):")
    print(f"Average Temperature: {avg_temp:.2f} +/- {std_temp:.2f} K")
    print(f"Final Total Energy:  {etots[-1]:.4f} eV")

if __name__ == "__main__":
    try:
        data = parse_log_file(LOG_FILE)
        if len(data[0]) == 0:
            print("No data found in log file.")
        else:
            plot_results(*data)
    except FileNotFoundError:
        print(f"Error: {LOG_FILE} not found.")
