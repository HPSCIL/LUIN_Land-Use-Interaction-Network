"""Archive intPLUS consistency tables and generate T-LUIN figures."""
import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import tempfile
import time
from datetime import datetime
from pathlib import Path

import numpy as np

from network_intplus_LUIN import draw, load_network, plt, snapshot

DPI = 300
BATCH_RE = re.compile(r'batch_[0-9]{8}_[0-9]{6}(?:_[0-9]+)?')
RUN_RE = re.compile(r'run_([0-9]{4,})')
PANELS = ('抑制出度', '抑制出强度', '抑制入度', '抑制入强度', '同类支持强度')
MECHANISMS = ('适宜性', '邻域影响')


def batch_folder(root, batch_id, create):
    if batch_id:
        if not BATCH_RE.fullmatch(batch_id) or not (root / batch_id).is_dir():
            raise ValueError(f'找不到批次 {batch_id}，请填写已有的完整批次目录名。')
        return root / batch_id
    if not create:
        raise ValueError('重绘时需用 --batch 指定批次。')
    root.mkdir(exist_ok=True)
    base = datetime.now().strftime('batch_%Y%m%d_%H%M%S')
    index = 0
    while True:
        batch = root / (base if index == 0 else f'{base}_{index:02d}')
        try:
            batch.mkdir()
            return batch
        except FileExistsError:
            index += 1


def run_folders(batch):
    runs = [(int(match[1]), path) for path in batch.iterdir()
            if path.is_dir() and (match := RUN_RE.fullmatch(path.name))]
    return [path for _, path in sorted(runs)]


def validate_pairs(pairs, n):
    seen = set()
    for first, second in pairs:
        key = tuple(sorted((first, second)))
        if first == second or not (1 <= first <= n and 1 <= second <= n):
            raise ValueError(f'--pair {first} {second} 需要两个不同的地类编号，范围为 1 至 {n}。')
        if key in seen:
            raise ValueError(f'地类组合 {first}、{second} 已指定。每组图同时展示两个方向。')
        seen.add(key)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def capture(source, batch, state, changed):
    if not changed:
        raise ValueError('当前没有可归档的 Analyze_Contribution_value CSV。')
    with tempfile.TemporaryDirectory(prefix='.pending_', dir=batch) as temporary:
        staged = Path(temporary) / 'run'
        staged.mkdir()
        for number in sorted(changed):
            path = state[number][0]
            shutil.copy2(path, staged / path.name)
        if snapshot(source) != state:
            return None
        graph, layers = load_network(staged)
        n = len(layers[0])
        prior = run_folders(batch)
        if prior:
            previous = json.loads((prior[-1] / 'run.json').read_text(encoding='utf-8'))
            if previous['land_use_classes'] != n:
                raise ValueError(f'本批次已有 {previous["land_use_classes"]} 类，本轮有 {n} 类。请为新分类新建批次。')
        metadata = {
            'archived_at': datetime.now().astimezone().isoformat(timespec='seconds'),
            'land_use_classes': n,
            'files': {p.name: sha256(p) for p in sorted(staged.glob('*.csv'))},
        }
        (staged / 'run.json').write_text(json.dumps(metadata, indent=2) + '\n', encoding='utf-8')
        draw(graph, layers, staged / 'LUIN.png')
        seq = int(RUN_RE.fullmatch(prior[-1].name)[1]) + 1 if prior else 1
        target = batch / f'run_{seq:04d}'
        os.rename(staged, target)
    return target


def read_weights(run):
    metadata = json.loads((run / 'run.json').read_text(encoding='utf-8'))
    for name, checksum in metadata['files'].items():
        if sha256(run / name) != checksum:
            raise ValueError(f'{run.name}/{name} 已被修改，请恢复原始归档后重绘。')
    graph, layers = load_network(run)
    sources = layers[0] + layers[2]
    n = len(layers[0])
    if n != metadata['land_use_classes'] or len(metadata['files']) != n:
        raise ValueError(f'{run.name} 的地类数与归档记录不一致。')
    return np.array([[graph.get_edge_data(src, dst, {}).get('weight', 0.0)
                      for dst in layers[1]] for src in sources])


def calculate(weights):
    runs, _, n = weights.shape
    flat = weights.reshape(runs, -1)
    norms = np.linalg.norm(flat, axis=1)
    unit = np.divide(flat, norms[:, None], out=np.zeros_like(flat), where=norms[:, None] > 0)
    similarity = np.clip(unit @ unit.T, -1, 1)
    similarity[norms == 0, :] = np.nan
    similarity[:, norms == 0] = np.nan
    density = np.count_nonzero(flat, axis=1) / (n * (2*n + 1))

    # Axis order: round, mechanism (S/N), source class, target class.
    land_use = weights[:, :2*n, :].reshape(runs, 2, n, n)
    same_class = np.eye(n, dtype=bool)
    inhibition = np.where((land_use < 0) & ~same_class, -land_use, 0)
    support = np.maximum(np.diagonal(land_use, axis1=2, axis2=3), 0)
    node_metrics = ((inhibition > 0).sum(axis=3), inhibition.sum(axis=3),
                    (inhibition > 0).sum(axis=2), inhibition.sum(axis=2), support)
    return similarity, density, node_metrics, inhibition


def save_figure(fig, output):
    try:
        with tempfile.TemporaryDirectory(prefix='.figure_', dir=output.parent) as temporary:
            rendered = Path(temporary) / output.name
            fig.savefig(rendered, dpi=DPI, facecolor='white')
            rendered.replace(output)
    finally:
        plt.close(fig)


def plot_similarity(values, labels, output):
    size = max(4.4, 2 + .6*len(labels))
    fig, ax = plt.subplots(figsize=(size, size-.4), layout='constrained')
    cmap = plt.get_cmap('RdBu_r').with_extremes(bad='#e5e7eb')
    image = ax.imshow(np.ma.masked_invalid(values), vmin=-1, vmax=1, cmap=cmap)
    ax.set_xticks(range(len(labels)), labels, rotation=45, ha='right')
    ax.set_yticks(range(len(labels)), labels)
    ax.set_title('LUIN 余弦相似度', pad=12)
    for (row, col), value in np.ndenumerate(values):
        ax.text(col, row, f'{value:.3f}' if np.isfinite(value) else 'NA',
                ha='center', va='center', fontsize=8,
                color='white' if np.isfinite(value) and abs(value) > .68 else '#1e293b')
    fig.colorbar(image, ax=ax, shrink=.8, label='余弦相似度')
    save_figure(fig, output)


def plot_density(density, labels, output):
    fig, ax = plt.subplots(figsize=(max(5.2, .76*len(labels)+2), 3.7), layout='constrained')
    x = np.arange(len(labels))
    bars = ax.bar(x, density, width=.61, color='#3b7390', zorder=3)
    ax.bar_label(bars, fmt='%.3f', padding=3, fontsize=9)
    ax.set_xticks(x, labels, rotation=35, ha='right')
    ax.set_ylim(0, 1.10)
    ax.set_yticks(np.linspace(0, 1, 6))
    ax.set_ylabel('网络密度')
    ax.set_title('LUIN 网络密度')
    ax.grid(axis='y', color='#e2e8f0', zorder=0)
    ax.spines[['top', 'right']].set_visible(False)
    save_figure(fig, output)


def plot_nodes(metrics, labels, n, output):
    from matplotlib.ticker import FuncFormatter, MaxNLocator

    fig, axes = plt.subplots(3, 2, figsize=(11, max(6.6, 3*(1.05+.23*len(labels)))),
                             layout='constrained')
    palette = plt.get_cmap('tab20').colors
    y = np.arange(len(labels))
    legend = []
    for index, (ax, title, values) in enumerate(zip(axes.flat, PANELS, metrics)):
        offsets = np.zeros((len(labels), 2))
        for k in range(n):
            for dim, sign in enumerate((-1, 1)):
                height = values[:, dim, k]
                bars = ax.barh(y, sign*height, left=sign*offsets[:, dim], height=.69,
                               color=palette[k % len(palette)], label=f'LU{k+1}')
                offsets[:, dim] += height
                if index == 0 and dim == 0:
                    legend.append(bars[0])
        bound = max(float(offsets.max()) * 1.10, 1 if index in (0, 2) else .05)
        ax.set_xlim(-bound, bound)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=6, integer=index in (0, 2), symmetric=True))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f'{abs(x):g}'))
        ax.set_yticks(y, labels)
        ax.set_ylim(-.55, len(y)-.45)
        ax.set_title(f'{title}   |   适宜性 ←  → 邻域影响', fontsize=10)
        ax.axvline(0, linewidth=.8, color='#64748b')
        ax.set_axisbelow(True)
        ax.grid(axis='x', color='#edf2f7', linewidth=.7)
        ax.spines[['top', 'right', 'left']].set_visible(False)
    axes.flat[-1].axis('off')
    axes.flat[-1].legend(legend, [f'LU{k+1}' for k in range(n)], loc='center',
                         ncols=min(4, n), frameon=False, title='地类')
    fig.suptitle('LUIN 节点特征', fontsize=14)
    save_figure(fig, output)


def plot_edges(inhibition, labels, pairs, output):
    fig, axes = plt.subplots(len(pairs), 2,
                             figsize=(10, len(pairs)*max(2.25, 1.20+.31*len(labels))+.55),
                             squeeze=False, layout='constrained')
    y = np.arange(len(labels))
    for row, (first, second) in enumerate(pairs):
        weights = [inhibition[:, :, first-1, second-1], inhibition[:, :, second-1, first-1]]
        bound = max(float(np.max(weights))*1.12, .05)
        for side, (ax, values) in enumerate(zip(axes[row], weights)):
            for dim, color in enumerate(('#4775a4', '#db8a36')):
                ax.barh(y + (dim-.5)*.33, values[:, dim], height=.29,
                        color=color, label=MECHANISMS[dim], zorder=3)
            src, target = (first, second) if side == 0 else (second, first)
            ax.set_title(f'LU{src} → LU{target}', fontsize=11)
            ax.set_yticks(y, labels)
            ax.set_xlim((bound, 0) if side == 0 else (0, bound))
            ax.grid(axis='x', color='#e2e8f0')
            ax.spines[['top', 'right']].set_visible(False)
            ax.set_xlabel('抑制强度（权重绝对值）', fontsize=9)
            if row == 0 and side == 1:
                ax.legend(frameon=False, loc='upper right', fontsize=8)
    fig.suptitle('LUIN 重点地类双向抑制', fontsize=14)
    save_figure(fig, output)


def analyze(batch, pairs=(), periods=None):
    runs = run_folders(batch)
    if not runs:
        raise ValueError(f'{batch.name} 没有完成归档的轮次。')
    if periods is not None and (len(periods) != len(runs) or len(set(periods)) != len(periods)):
        raise ValueError('--periods 需要按归档顺序为每一轮提供一个唯一标签。')
    labels = periods if periods is not None else [run.name for run in runs]
    series = [read_weights(run) for run in runs]
    if any(weights.shape != series[0].shape for weights in series):
        raise ValueError('该批次内地类数不一致，无法按地类对齐。')
    n = series[0].shape[1]
    validate_pairs(pairs, n)
    similarity, density, node_metrics, inhibition = calculate(np.stack(series))

    plt.rcParams['font.family'] = ['Microsoft YaHei', 'SimHei', 'DejaVu Sans']
    output = batch / 'figures'
    output.mkdir(exist_ok=True)
    plot_similarity(similarity, labels, output / 'similarity.png')
    plot_density(density, labels, output / 'density.png')
    plot_nodes(node_metrics, labels, n, output / 'node_features.png')
    if pairs:
        plot_edges(inhibition, labels, pairs, output / 'edge_features.png')
    else:
        print('本次未指定地类组合。需绘制边特征时，用 --pair 指定组合后重绘。')
    print(f'已输出 {len(runs)} 轮分析图  {output}', flush=True)


def publish_latest(folder, run):
    with tempfile.TemporaryDirectory(prefix='.latest_', dir=folder) as temporary:
        image = Path(temporary) / 'LUIN.png'
        shutil.copyfile(run / 'LUIN.png', image)
        image.replace(folder / 'LUIN.png')


def watch(source, batch, pairs):
    baseline = snapshot(source)
    previous = None
    last_error = None
    print('请在 intPLUS 中运行模拟。每轮出现归档提示后再开始下一轮。Ctrl+C 结束。', flush=True)
    while True:
        time.sleep(1)
        try:
            state = snapshot(source)
            changed = {k for k in state if state[k] != baseline.get(k)}
            if state != previous or not changed:
                previous = state
                continue
            run = capture(source, batch, state, changed)
            if run is None:
                previous = None
                continue
        except (OSError, ValueError, csv.Error) as error:
            if str(error) != last_error:
                print(f'等待可归档的整轮数据  {error}', flush=True)
            last_error = str(error)
            continue
        baseline = state
        last_error = None
        print(f'已归档 {batch.name}/{run.name}', flush=True)
        try:
            publish_latest(source, run)
            analyze(batch, pairs)
        except (OSError, ValueError, csv.Error) as error:
            print(f'原始 CSV 已归档，更新图片时遇到问题，可关闭占用的图片后重绘  {error}', flush=True)
        print('本轮文件已保存。', flush=True)


def main():
    parser = argparse.ArgumentParser(description='归档 intPLUS 带符号贡献值并绘制 T-LUIN 时序图。')
    parser.add_argument('mode', choices=('watch', 'archive', 'analyze'))
    parser.add_argument('--batch', help='已有批次目录的英文名称，省略时新建批次')
    parser.add_argument('--pair', action='append', nargs=2, type=int, default=[],
                        metavar=('CLASS_A', 'CLASS_B'), help='双向竞争地类编号，可按组重复')
    parser.add_argument('--periods', nargs='+', help='重绘时按归档顺序指定时段标签')
    args = parser.parse_args()
    if args.periods is not None and args.mode != 'analyze':
        parser.error('--periods 用于 analyze。')
    source = Path(__file__).resolve().parent
    try:
        batch = batch_folder(source / 'LUIN_archive', args.batch, create=args.mode != 'analyze')
        print(f'当前批次  {batch.name}', flush=True)
        if args.mode == 'watch':
            watch(source, batch, args.pair)
        elif args.mode == 'archive':
            state = snapshot(source)
            run = capture(source, batch, state, state)
            if run is None:
                raise ValueError('归档时 CSV 发生变化，请等模型写完再执行。')
            print(f'已归档 {batch.name}/{run.name}', flush=True)
            publish_latest(source, run)
            analyze(batch, args.pair)
        else:
            analyze(batch, args.pair, args.periods)
    except KeyboardInterrupt:
        print('\n已结束监听。')
    except (OSError, ValueError, csv.Error) as error:
        parser.exit(1, f'{error}\n')


if __name__ == '__main__':
    main()
