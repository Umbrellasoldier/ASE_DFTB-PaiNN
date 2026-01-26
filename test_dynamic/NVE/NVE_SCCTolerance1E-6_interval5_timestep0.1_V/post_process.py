import re
import numpy as np
import matplotlib.pyplot as plt

# --- 配置部分 ---
LOG_FILE = 'info.log'
# 是否跳过前几步（热身/平衡阶段）不参与统计？
# 设置为 0 表示统计所有数据；设置为 N 表示跳过前 N 帧
SKIP_STEPS = 300 

def parse_log_file(filename):
    """解析 info.log 文件，提取数据"""
    steps, times, temps = [], [], []
    etots, epots, ekins = [], [], []
    
    # 正则表达式匹配新的日志格式
    # 新格式包含 Natoms 和 Vol 字段，且行首有时间戳（re.search 会自动跳过行首非匹配内容）
    pattern = re.compile(
        r"Step:\s*(\d+)\s*\|\s*"
        r"Time:\s*[\d:]+\s*\|\s*"
        r"Natoms:\s*\d+\s*\|\s*"
        r"Vol:\s*[\d\.]+\s*A\^3\s*\|\s*"
        r"T:\s*([\d\.]+)\s*K\s*\|\s*"
        r"Etot:\s*([-\d\.]+)\s*eV\s*\|\s*"
        r"Epot:\s*([-\d\.]+)\s*eV\s*\|\s*"
        r"Ekin:\s*([-\d\.]+)\s*eV"
    )

    print(f"正在读取 {filename} ...")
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

def calculate_stats(etot, ekin, steps):
    """计算相对波动比率 R 和能量漂移"""
    # 切片：跳过前 SKIP_STEPS 步
    e_tot_cut = etot[SKIP_STEPS:]
    e_kin_cut = ekin[SKIP_STEPS:]
    steps_cut = steps[SKIP_STEPS:]
    
    if len(e_tot_cut) < 2:
        print("数据点太少，无法计算统计信息。")
        return

    # 1. 计算标准差
    std_etot = np.std(e_tot_cut)
    std_ekin = np.std(e_kin_cut)
    
    # 2. 计算 R 值
    if std_ekin == 0:
        R = 0.0
    else:
        R = std_etot / std_ekin
        
    # 3. 计算漂移 (线性拟合)
    slope, intercept = np.polyfit(steps_cut, e_tot_cut, 1)
    
    print("\n" + "="*40)
    print(f"{'MD 模拟质量统计报告':^40}")
    print("="*40)
    print(f"统计范围: Step {steps_cut[0]} -> {steps_cut[-1]}")
    print(f"总能量波动 (Std) : {std_etot:.2e} eV")
    print(f"动能波动 (Std)   : {std_ekin:.2e} eV")
    print("-" * 40)
    print(f"★ 相对波动比率 R : {R:.5f}  (理想值 < 1e-3)")
    print(f"★ 能量漂移率     : {slope:.2e} eV/step")
    print("="*40 + "\n")

def plot_energy_subplots(steps, etot, epot, ekin):
    """绘制三子图：总能、势能、动能"""
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(10, 12), sharex=True)
    
    # 子图 1: 总能量
    ax1.plot(steps, etot, 'k-', linewidth=1.5, label='Total Energy')
    ax1.set_ylabel('Total Energy (eV)', fontsize=12)
    ax1.set_title('Energy Conservation Check', fontsize=14, fontweight='bold')
    ax1.legend(loc='upper right')
    ax1.grid(True, linestyle='--', alpha=0.6)
    
    # 为了看清总能量的微小波动，这里不强制设置 ylim，让 matplotlib 自动缩放
    # 这样如果有漂移或震荡会看得很清楚

    # 子图 2: 势能
    ax2.plot(steps, epot, 'b-', linewidth=1, label='Potential Energy')
    ax2.set_ylabel('Potential Energy (eV)', fontsize=12)
    ax2.legend(loc='upper right')
    ax2.grid(True, linestyle='--', alpha=0.6)

    # 子图 3: 动能
    ax3.plot(steps, ekin, 'r-', linewidth=1, label='Kinetic Energy')
    ax3.set_ylabel('Kinetic Energy (eV)', fontsize=12)
    ax3.set_xlabel('Simulation Step', fontsize=14)
    ax3.legend(loc='upper right')
    ax3.grid(True, linestyle='--', alpha=0.6)

    plt.tight_layout()
    plt.savefig('Energy_Subplots.png', dpi=300)
    print("已保存能量图: Energy_Subplots.png")
    # plt.show() # 如果在服务器上运行，请注释掉这一行

def plot_temperature(steps, temps):
    """绘制独立温度图"""
    plt.figure(figsize=(10, 6))
    
    plt.plot(steps, temps, color='green', linewidth=1.5, label='Temperature')
    
    # 计算平均温度画参考线
    mean_temp = np.mean(temps[SKIP_STEPS:])
    plt.axhline(y=mean_temp, color='gray', linestyle='--', alpha=0.8, label=f'Mean: {mean_temp:.1f} K')
    
    plt.title('Temperature Fluctuation', fontsize=16, fontweight='bold')
    plt.xlabel('Simulation Step', fontsize=14)
    plt.ylabel('Temperature (K)', fontsize=14)
    plt.legend(loc='best')
    plt.grid(True, linestyle='--', alpha=0.6)
    
    plt.tight_layout()
    plt.savefig('Temperature_Curve.png', dpi=300)
    print("已保存温度图: Temperature_Curve.png")
    # plt.show() # 如果在服务器上运行，请注释掉这一行

# --- 主程序 ---
if __name__ == "__main__":
    # 1. 解析
    try:
        steps, temps, etots, epots, ekins = parse_log_file(LOG_FILE)
    except FileNotFoundError:
        print(f"错误：找不到文件 {LOG_FILE}")
        exit()

    if len(steps) == 0:
        print("错误：日志文件为空或格式不匹配，未提取到数据。")
        exit()

    # 2. 计算统计
    calculate_stats(etots, ekins, steps)

    # 3. 绘图
    plot_energy_subplots(steps, etots, epots, ekins)
    plot_temperature(steps, temps)