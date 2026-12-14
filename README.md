# intPLUS 土地利用相互作用网络（LUIN）

本工具读取 intPLUS 输出的 `Analyze_Contribution_value*.csv`，绘制土地利用相互作用网络，并支持多轮结果的归档和时序分析。

## 安装

把 `network_intplus_LUIN.py`、`luin_timeseries.py` 和 `README.md` 放入 intPLUS 的 `Parameterfile` 文件夹。用 Python 3.10 或更高版本，在该目录打开 PowerShell 并安装依赖。图中文字使用微软雅黑或黑体。

```powershell
python -m pip install matplotlib networkx numpy
```

## 用户参数

下表集中列出运行时需要选择或填写的参数。地类编号沿用模型编号。

| 参数 | 何时填写 | 示例与作用 |
| --- | --- | --- |
| 运行方式 | 运行 `luin_timeseries.py` 时选择一个 | `watch` 等待并归档后续轮次。 `archive` 归档当前已经写完的一轮。 `analyze` 重绘已归档的批次。 |
| `--batch` | 已有批次接着归档或重绘时 | 填完整目录名，例如 `--batch batch_20261214_153000`。 `watch` 和 `archive` 省略此项时会新建批次。 `analyze` 必填。 |
| `--pair` | 需要边特征图时 | 填两个不同的地类编号。 `--pair 1 2 --pair 1 7` 绘制两组，每组两个方向。在重绘时填入本次需要绘制的组合。 |
| `--periods` | 重绘时可选 | 用 `--periods 1985-1990 1990-1995` 给两轮分别加标签。按 `run` 编号顺序填写，标签数量与归档轮数一致，且不能重复。默认使用 `run_0001` 等目录名。含空格的标签用引号。 |

同一批次应使用同一套地类含义和编号顺序，并按所需的时序运行模拟。程序可检查地类数量和因子编号，地类的实际含义由建模者确认。

## 单轮出图

intPLUS 写完本轮 CSV 后，运行以下命令。同目录的 `LUIN.png` 会更新为本轮网络图（600 dpi）。单轮模式读取目录内全部匹配文件，请确认它们都来自本轮模拟。

```powershell
python network_intplus_LUIN.py
```

## 自动归档和分析

先在 `Parameterfile` 运行监听命令，再在 intPLUS 中照常运行模型。例子中选择地类 1 与 2、地类 1 与 7 作边对比。

```powershell
python luin_timeseries.py watch --pair 1 2 --pair 1 7
```

程序创建批次目录并显示目录名。每轮表格写完后，程序复制更新的源 CSV，检查编号和因子结构，保存原始文件及其校验值，并更新批次图。看到“本轮文件已保存”后再开始下一轮。完成后在终端按 Ctrl+C。同一批次使用一个监听窗口。

已有一轮结果且未开启监听时，可执行以下命令保存当前文件。确认目录内所有匹配的 CSV 均来自同一轮。每执行一次 `archive` 都会增加一轮归档。

```powershell
python luin_timeseries.py archive --pair 1 2
```

继续已有批次时，在 `watch` 或 `archive` 命令中加上对应的 `--batch`。不同研究区、不同地类体系或独立实验可以各自新建批次。若模型中途取消或文件由其他程序改写，应核对输出后再归档。监听通过文件修改时间、大小和内容结构识别一轮，无法读取模型内部的运行状态。

### 归档结构

```text
Parameterfile/
└── LUIN_archive/
    └── batch_20261214_153000/
        ├── run_0001/
        │   ├── Analyze_Contribution_value1.csv
        │   ├── ...
        │   ├── run.json
        │   └── LUIN.png
        ├── run_0002/
        └── figures/
            ├── similarity.png
            ├── density.png
            ├── node_features.png
            └── edge_features.png
```

批次名按本机日期和时间生成。各轮从 0001 开始顺序编号，轮内 CSV 保留模型生成的文件名。批次续跑时接续轮次编号。备份时可复制整个批次目录。重绘时程序核对原始 CSV 内容的 SHA-256 校验值。

## 重绘指定批次

例如，为两轮归档添加研究时段，并绘制地类 1 和 2 的双向竞争。

```powershell
python luin_timeseries.py analyze --batch batch_20261214_153000 --pair 1 2 --periods 1985-1990 1990-1995
```

`figures` 中的图片按当前选择生成。省略 `--pair` 时仅更新相似度、网络密度和节点特征三张图。目录内若已有边图，其内容仍对应上次指定的地类组合和当时的轮次。

## 输入格式与计算口径

每个扩张目标对应一个 CSV，文件编号从 1 到 N 连续。第 1 号文件表示指向地类 1 扩张的各因子权重。表格包括 `Factor` 和 `Contribution` 两列，含 N 个 `Prob`、N 个 `Neig` 和一个 `Random`。两类用地的第 1 号文件示例如下。

```csv
Factor,Contribution
Prob_1,0.42
Prob_2,-0.12
Neig_1,0.30
Neig_2,-0.06
Random,0.01
```

程序直接读取 CSV 中的正负号。各图统一排除等于 ±0.5 的权重，以及绝对值小于 0.0003 的权重。

| 输出 | 计算与表达 |
| --- | --- |
| `LUIN.png` | 三列节点分别表示适宜性 S、地类扩张 LU、邻域影响 N 和随机因子 R，节点数为 N、N、N+1。箭头指向中列，红色为正、蓝色为负。节点面积随关联边权重绝对值之和增大。边权分级为 [0.0003, 0.1]、(0.1, 0.3]、大于 0.3，后两级标注三位小数。 |
| `similarity.png` | 各轮按同一因子和目标地类编号展开为向量，计算带符号权重的余弦相似度。未保留的边补零，零向量的相似度显示为 NA。 |
| `density.png` | 按论文公式（5）计算，即有效边数除以 N(2N+1)。分子包含有效的同类边、异类边和随机因子边。 |
| `node_features.png` | 分适宜性和邻域影响绘制抑制出度、出强度、入度、入强度，以及同类支持强度。抑制只统计异类负边，强度取权重绝对值之和。同类支持只统计同类正边。这五项不计随机因子。 |
| `edge_features.png` | 每组地类绘制 A→B 和 B→A 两个方向，对比适宜性与邻域抑制强度，柱长为负权重的绝对值。被筛除或不存在的抑制边按零处理。 |
