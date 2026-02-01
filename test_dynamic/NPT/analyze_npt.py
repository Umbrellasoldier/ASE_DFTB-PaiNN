import re
import numpy as np
import matplotlib.pyplot as plt
import os

def parse_npt_log(filename):
    steps, temps, pressures, epots = [], [], [], []
    # 2026-01-28 16:36:31,205 - INFO - root - Step:     0 | Time: 16:36:31 | T:  313.21 K | P:   11277.2 bar | Epot: -128167.6960 eV
    pattern = re.compile(
        r"Step:\s*(\d+).*?T:\s*([\d\.]+)\s*K.*?P:\s*([-\d\.]+)\s*bar.*?Epot:\s*([-\d\.]+)\s*eV"
    )
    if not os.path.exists(filename):
        return [], [], [], []
    with open(filename, 'r') as f:
        for line in f:
            match = pattern.search(line)
            if match:
                steps.append(int(match.group(1)))
                temps.append(float(match.group(2)))
                pressures.append(float(match.group(3)))
                epots.append(float(match.group(4)))
    return np.array(steps), np.array(temps), np.array(pressures), np.array(epots)

def plot_npt(steps, temps, pressures, epots, prefix):
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
    
    ax1.plot(steps, temps, color='#800080', label='Temperature') # NJU Purple-ish
    ax1.axhline(y=300, color='black', linestyle='--', alpha=0.5, label='Target 300K')
    ax1.set_ylabel('Temperature [K]', fontsize=12)
    ax1.legend(loc='upper right')
    ax1.grid(True, alpha=0.3)
    ax1.set_title(f'NPT Simulation Stability ({prefix})', fontsize=14)

    ax2.plot(steps, pressures, color='tab:blue', label='Pressure')
    ax2.axhline(y=1.01325, color='black', linestyle='--', alpha=0.5, label='Target 1.01 bar')
    ax2.set_ylabel('Pressure [bar]', fontsize=12)
    ax2.set_xlabel('Step', fontsize=12)
    ax2.legend(loc='upper right')
    ax2.grid(True, alpha=0.3)
    
    plt.tight_layout()
    plt.savefig(f'{prefix}_npt_stability.png', dpi=300)
    plt.close()
    print(f"Saved {prefix}_npt_stability.png")

if __name__ == "__main__":
    # Analyze delta_NPT
    log_delta = 'delta_NPT/info.log'
    data_delta = parse_npt_log(log_delta)
    if len(data_delta[0]) > 0:
        plot_npt(*data_delta, 'delta')
    else:
        print(f"No data found in {log_delta}")
            
    # Analyze direct_NPT
    log_direct = 'direct_NPT/info.log'
    data_direct = parse_npt_log(log_direct)
    if len(data_direct[0]) > 0:
        plot_npt(*data_direct, 'direct')
    else:
        print(f"No data found in {log_direct}")
