"""直接运行读取同目录最新数据。--model 启动 intPLUS 并跟踪每轮更新。"""
import csv
import math
import re
import subprocess
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import networkx as nx
from matplotlib.lines import Line2D

MIN_WEIGHT = 0.0003
POS = ['#ff9895', '#ef5137', '#b42c2b']
NEG = ['#80b7ec', '#808bcc', '#405ab0']
WIDTH = [1, 2, 4]


def find_files(folder):
    files = {}
    for path in folder.glob('Contribution_consistency*.csv'):
        match = re.fullmatch(r'Contribution_consistency([0-9]+)\.csv', path.name, re.I)
        if match:
            k = int(match[1])
            if k in files:
                raise ValueError(f'重复的地类编号 {k}')
            files[k] = path
    return files


def load_network(folder, files=None):
    if files is None:
        files = find_files(folder)
    n = len(files)
    ids = range(1, n + 1)
    if not n or set(files) != set(ids):
        raise ValueError(f'{folder} 需要从 1 连续编号的 Contribution_consistency 文件，找到 {sorted(files)}')

    columns = [[f'{kind}_{i}' for i in ids] for kind in ('Prob', 'Growth', 'Neig')]
    columns[2].append('Random')
    graph = nx.DiGraph()
    for nodes in columns:
        graph.add_nodes_from(nodes)
    for k in ids:
        path = files[k]
        with path.open(encoding='utf-8-sig', newline='') as f:
            factors, values = [[v.strip() for v in row] for row in csv.reader(f) if row]
        expected = {name if name in ('Random', f'Prob_{k}', f'Neig_{k}') else '1-' + name
                    for name in columns[0] + columns[2]}
        if (factors[:1] != ['Factor'] or values[:1] != ['Contribution']
                or len(factors) != len(values) or len(factors) != 2*n + 2
                or set(factors[1:]) != expected):
            raise ValueError(f'{path.name} 应有 {2*n+1} 个因子，请检查地类数、编号与 1- 前缀')
        weights = list(map(float, values[1:]))
        if not all(math.isfinite(w) for w in weights):
            raise ValueError(f'{path.name} 存在非有限贡献值')
        for factor, w in zip(factors[1:], weights):
            if factor.startswith('1-'):
                factor, w = factor[2:], -w
            if abs(w) >= MIN_WEIGHT and abs(w) != 0.5:
                graph.add_edge(factor, f'Growth_{k}', weight=w)
    return graph, columns


def grade(w):
    return 2 if abs(w) > 0.3 else 1 if abs(w) > 0.1 else 0


def draw(graph, columns, output):
    n = len(columns[0])
    plt.rcParams['font.family'] = ['Microsoft YaHei', 'SimHei', 'DejaVu Sans']
    # 按英寸计算中心距，调整留白时不改变节点间距。
    dx = 7.2 / 2.44 / 2
    dy = (0.78*n + 1.08) / (n + 1.36) / 2
    width, height = 2*dx + 1.38, n*dy + 1.78
    fig = plt.figure(figsize=(width, height))
    ax = fig.add_axes([0, 1/height, 1, 1-1/height])
    ax.set(xlim=(-.69/dx, 2+.69/dx), ylim=(-n-.23/dy, .55/dy))
    ax.axis('off')
    pos = {node: (x, -i) for x, nodes in enumerate(columns) for i, node in enumerate(nodes)}
    strength = {v: 0.0 for v in graph}
    for u, v, w in graph.edges(data='weight'):
        strength[u] += abs(w)
        strength[v] += abs(w)
    centrality = nx.in_degree_centrality(graph)
    for v in graph:
        print(v, 'strength=%.6f' % strength[v],
              'in_degree_centrality=%.6f' % centrality[v] if v in columns[1] else '')
    sizes = {v: 275 + 695*s/(1+s) for v, s in strength.items()}
    styles = [('适宜性', '#e1f2ef', '#36bcb3'), ('地类扩张', '#e4e7f6', '#7187dc'),
              ('邻域聚集效应', '#fff0df', '#eda340')]
    for x, nodes in enumerate(columns):
        title, fill, rim = styles[x]
        ax.text(x, .68, title, ha='center', va='center', fontsize=10)
        for node in nodes:
            code = 'R' if node == 'Random' else ('S', 'LU', 'N')[x] + node.split('_')[1]
            ax.scatter(*pos[node], s=sizes[node], color=fill, edgecolors=rim, zorder=3)
            ax.text(*pos[node], code, ha='center', va='center', fontfamily='DejaVu Sans',
                    fontsize=min(9, 21/len(code)), zorder=4)
    for u, v, data in sorted(graph.edges(data=True), key=lambda e: abs(e[2]['weight'])):
        w = data['weight']
        j = grade(w)
        ax.annotate('', xy=pos[v], xytext=pos[u], zorder=1, arrowprops=dict(
            arrowstyle='-|>', color=(POS if w > 0 else NEG)[j], lw=WIDTH[j],
            mutation_scale=9, shrinkA=math.sqrt(sizes[u])/2+1, shrinkB=math.sqrt(sizes[v])/2+1))
        if j:
            x, y = pos[u]
            ax.text(.56*x+.44, .56*y+.44*pos[v][1], f'{w:.3f}', ha='center', va='center',
                    fontsize=8, fontfamily='DejaVu Serif', bbox=dict(fc='white', ec='none', pad=1))
    ax.text(.84, -n, '数字为地类编号    R 为随机因子', ha='center', va='center', fontsize=8)
    handles = [Line2D([], [], color=colors[i], lw=WIDTH[i], label=label)
               for i in range(3) for colors, label in (
                   (POS, ['(0, 0.1]', '(0.1, 0.3]', '> 0.3'][i]),
                   (NEG, ['[−0.1, 0)', '[−0.3, −0.1)', '< −0.3'][i]))]
    fig.legend(handles=handles, loc='lower center', ncol=3, frameon=False,
               fontsize=8, columnspacing=1.3, bbox_to_anchor=(.5, .37/height))
    note = f'节点面积随强度增大    |w| ≥ {MIN_WEIGHT}    '
    fig.text(.5, .19/height, note, ha='center', fontsize=8, color='#475569')
    fig.savefig(output, dpi=600, facecolor='white')
    plt.close(fig)


def snapshot(folder):
    result = {}
    for k, path in find_files(folder).items():
        stat = path.stat()
        result[k] = (path, stat.st_mtime_ns, stat.st_size)
    return result


def publish(folder, state, changed):
    files = {k: state[k][0] for k in changed}
    graph, layers = load_network(folder, files)
    output = folder / 'LUIN.png'
    temp = folder / 'LUIN.tmp.png'
    try:
        draw(graph, layers, temp)
        if snapshot(folder) != state:
            return False
        temp.replace(output)
    finally:
        if temp.exists():
            temp.unlink()
    print(time.strftime('%H:%M:%S'), '已更新', output, '各列节点数', list(map(len, layers)),
          '边数', graph.number_of_edges(), flush=True)
    return True


def monitor(folder, baseline, running):
    previous = None
    last_error = None
    while True:
        time.sleep(1)
        try:
            state = snapshot(folder)
            changed = {k for k in state if state[k] != baseline.get(k)}
            if changed:
                if state != previous:
                    previous = state
                    continue
                if not publish(folder, state, changed):
                    continue
                baseline = state
                last_error = None
            if not running():
                return
        except (OSError, ValueError, csv.Error) as error:
            if not running():
                raise
            if str(error) != last_error:
                print('等待 CSV 写完或图片解除占用', error)
                last_error = str(error)



if __name__ == '__main__':
    folder = Path(__file__).resolve().parent
    state = snapshot(folder)
    if '--model' in sys.argv:
        model = subprocess.Popen([str(folder.parent / 'intPLUS V1.0_boxed.exe')], cwd=folder.parent)
        print('等待 intPLUS 更新全部贡献文件，请保持此窗口打开。')
        monitor(folder, state, lambda: model.poll() is None)
    elif not publish(folder, state, state):
        raise RuntimeError('出图期间数据发生变化，请在模型写完后重新运行。')
