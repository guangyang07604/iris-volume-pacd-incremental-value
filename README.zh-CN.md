# 虹膜体积对原发性房角关闭疾病的增量判别价值：复现指南

论文题目：*Limited Incremental Value of Iris Volume for Discriminating Primary Angle Closure Disease Beyond Standard Ocular Biometry: A Community-Based Cross-Sectional Study*（拟投 Bioengineering，MDPI）

这份指南说明如何在一台新电脑上重新跑出论文的全部统计结果，并核对结果是否一致。

## 1. 先看这里

只想读稿，不需要运行任何东西：

- 正文：`manuscript/build/main.pdf`（黄色高亮是待确认或待填写的内容）
- 补充材料：`manuscript/supplementary/supplementary.pdf`

想复现，按需要选择下面的步骤。只有第 3 节是必做的。

| 步骤 | 做什么 | 需要的软件 | 大约耗时 | 是否必做 |
|---|---|---|---|---|
| 第 3 节 | 跑主分析，生成所有表格、图和结果，并核对数字 | Python | 安装 1–5 分钟，运行约 30 秒 | 必做 |
| 第 5 节 | 重新编译论文 PDF | LaTeX | 约 1 分钟 | 可选 |
| 第 6 节 | 用 MATLAB 独立复算一部分结果 | MATLAB 和统计工具箱 | 1–2 分钟 | 可选 |
| 第 7 节 | 从原始数据重新生成脱敏数据 | Python 和原始文件 | 几秒 | 仅限持有原始文件的人 |

## 2. 文件夹里有什么

```text
README.md                 英文版说明
README.zh-CN.md           本指南（中文）
MANIFEST.sha256           关键文件的校验和，用来确认文件没有变化
Data/deidentified/
  pacd_iv_analysis_dataset.csv   脱敏分析数据（804 行，23 列）
  DATA_DICTIONARY.md             每个变量的含义和排除规则
Code/
  pipeline/               主分析（Python）
    run_all.py                   主程序
    check_manuscript_numbers.py  核对手稿数字与结果文件
    requirements.txt             依赖包及其确切版本
    output/                      已有的运行结果，重新运行时会被覆盖
  matlab_IVPNi/           MATLAB 交叉验证
    main_analysis.m              主程序
    functions/                   各统计函数
    results/                     已有的 MATLAB 运行结果
  deidentify/
    make_deidentified_dataset.py 由原始文件生成脱敏数据
manuscript/
  main.tex, references.bib       论文源文件
  figures/                       论文使用的图
  supplementary/                 补充材料（生成脚本、tex、pdf）
  Definitions/                   MDPI 官方模板文件
  build/main.pdf                 编译好的论文
```

含姓名和身份证号的原始文件 `keep_eye.csv` / `keep_eye.xlsx` **不在这里**。主分析也不需要它。

## 3. 复现主分析（Python）

### 3.1 安装 Python

需要 Python 3.11 到 3.14，推荐 3.14，这是实际测试过的版本。先检查电脑上有没有：

- macOS / Linux：在终端输入 `python3 --version`
- Windows：在"命令提示符"（cmd）输入 `py --version`

如果没有，从 <https://www.python.org/downloads/> 下载安装。Windows 安装时请勾选 "Add python.exe to PATH"。

### 3.2 运行

先打开终端（Windows 请用"命令提示符"cmd，不要用 PowerShell），进入本文件夹，也就是 `README.zh-CN.md` 所在的位置。然后依次运行下面的命令。

**macOS / Linux：**

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r Code/pipeline/requirements.txt
cd Code/pipeline
python run_all.py
python check_manuscript_numbers.py
cd ../..
shasum -a 256 -c MANIFEST.sha256
```

**Windows（命令提示符）：**

```bat
py -m venv .venv
.venv\Scripts\activate
set PYTHONUTF8=1
python -m pip install -r Code\pipeline\requirements.txt
cd Code\pipeline
python run_all.py
python check_manuscript_numbers.py
cd ..\..
```

每条命令的作用：

- 前两行（Windows 是前三行）建立一个独立的 Python 环境，不影响电脑上的其他软件。
- `pip install` 安装固定版本的依赖包，需要联网。
- `run_all.py` 跑完整分析，并覆盖 `Code/pipeline/output/` 里的结果。
- `check_manuscript_numbers.py` 用新结果核对手稿中的数字。
- `shasum`（仅 macOS / Linux）核对文件是否与项目存档逐字节一致。

### 3.3 怎样算复现成功

**第一，`run_all.py` 正常跑完。** 第一行和最后一行应该是这样，秒数因电脑而异：

```text
[0] n=784, events=219
DONE in 30 s
```

**第二，数字核对全部通过。** 这是判断复现成功的主要依据，在任何系统上都适用：

```text
91/91 numeric statements in main.tex match results.json
undefined cross-references: none
```

这个脚本只检查 91 条主要数字是否出现在手稿中，不检查它们出现的位置，也没有覆盖所有数字。所以它通过，说明分析结果复现了，但不能证明手稿里每个数字都写对了。

**第三，校验和全部显示 `OK`（仅 macOS / Linux）。** 这是最严格的检查，要求结果文件逐字节相同。它只在系统和版本都与第 9 节相同时才有意义。换了系统，图和文本文件的字节可能不同，这时出现 `FAILED` 不代表结果错了，以第二项为准。`Code/matlab_IVPNi/results/console_log.txt` 和 `Code/pipeline/output/results_summary.md` 不在校验范围内，因为它们记录了运行时间。

## 4. 手稿中的结果对应哪个文件

下面的路径都在 `Code/pipeline/output/` 下。`results.json` 保存了全部估计值，表中写的是它里面的字段名。

| 手稿位置 | 结果文件或 `results.json` 字段 |
|---|---|
| 图 1（流程图）、3.1 节 | `figures/fig1_flow`；`flow` |
| 表 1 | `table1_baseline.csv` |
| 表 2、3.2 节 | `table2_logistic_models.csv`；`models`；`vif` |
| 2.4 节的样本量计算 | `sample_size_riley` |
| 图 2、3.3 节 | `figures/fig2_roc`；`discrimination_apparent` |
| 表 3 | `discrimination_apparent`、`internal_validation`、`cross_validation`、`dca` |
| 图 3、3.4 节 | `figures/fig3_calibration`；`internal_validation.calibration` |
| 3.5 节（NRI、IDI） | `internal_validation.NRI`、`internal_validation.IDI` |
| 图 4、3.6 节 | `figures/fig4_dca`；`dca.csv`；`dca` |
| 表 4、3.7 节 | `sensitivity`；`AUC_AOD750_alone` |
| 表 5、3.8 节 | `table4_ordinal.csv`；`ordinal` |
| 表 6、3.9 节 | `specification`；`nonlinearity_LRT` |
| 图 5、3.9 节的三分位结果 | `figures/fig5_interaction`；`table5_IV_by_AD_tertile.csv` |
| 图 S1 | `figures/figS1_bootstrap_delta_auc`；`boot_delta_auc.npy` |
| 图 S2 | `figures/figS2_AD_spline` |
| 表 S1 | `standardisation` |
| 表 S2 | `ordinal.separate_logits` |
| 表 S3 | `models.model1`、`models.model2` |

需要注意两点：

- **文件名里的表号是旧编号。** `table4_ordinal.csv` 对应手稿的表 5，`table5_IV_by_AD_tertile.csv` 对应 3.9 节和图 5b，不是手稿的表 5。
- **少数数字不在结果文件里。** 例如 3.9 节 B2 模型中 IV 的 95% CI（1.26–2.32）是由模型另外算出的，`results.json` 只保存了它的 OR 和 p 值。

`results_summary.md` 是这些结果的文字摘要，适合快速浏览。

## 5. 重新编译论文（可选）

需要 LaTeX 发行版：macOS 用 MacTeX，Windows 用 TeX Live 或 MiKTeX，并且要有 `latexmk`。在第 3 节的环境中，从本文件夹运行：

```bash
cd manuscript/supplementary
python make_supplementary.py
latexmk -pdf -outdir=build supplementary.tex
cp build/supplementary.pdf .
cd ..
latexmk -pdf -outdir=build main.tex
```

Windows 请把 `cp build/supplementary.pdf .` 换成 `copy build\supplementary.pdf .`，路径中的 `/` 换成 `\`。

结果是 `manuscript/build/main.pdf`（18 页）和 `manuscript/supplementary/supplementary.pdf`。

如果想要没有行号的阅读版，在 `manuscript` 文件夹中运行：

```bash
latexmk -pdf -outdir=build -jobname=main_reading_copy -usepretex='\def\readingcopy{}' main.tex
```

论文使用的是 `manuscript/figures/` 里的图。`run_all.py` 不会自动更新这个文件夹。目前它与 `Code/pipeline/output/figures/` 完全相同。如果分析改了，需要手动复制过去。

## 6. MATLAB 交叉验证（可选）

需要 MATLAB 和 Statistics and Machine Learning Toolbox，测试版本是 R2025b。

在 MATLAB 中打开 `Code/matlab_IVPNi/main_analysis.m`，点"运行"。也可以在终端里从本文件夹运行：

```bash
matlab -batch "cd('Code/matlab_IVPNi'); main_analysis"
```

如果提示找不到 `matlab`，请写完整路径，例如 macOS 上的 `/Applications/MATLAB_R2025b.app/bin/matlab`。

结果写入 `Code/matlab_IVPNi/results/`。程序开头有 `clear`，会清空当前工作区。每运行一次，`console_log.txt` 都会追加一遍内容，这是正常现象。

**MATLAB 复算了什么：** 样本筛选、表 1 的均值、标准差和 p 值（不含 SMD）、Model 1 和 Model 2 的系数、AUC、配对 DeLong 检验、ΔAUC 的 bootstrap、NRI/IDI、排除 PAC/PACG 后的 AUC 比较，以及有序回归。

**与 Python 的比较结果：**

| 内容 | 比较结果 |
|---|---|
| 样本、表 1、logistic 系数和标准误、AUC、DeLong、NRI 和 IDI 点估计 | 一致，差异小于 1e-10 |
| ΔAUC 的 bootstrap CI、乐观校正 | 两边随机数不同，保留 4 位小数后一致 |
| NRI、IDI 的 bootstrap CI | 随机数不同，略有差异（NRI 为 0.030–0.481 与 0.033–0.465），在蒙特卡洛误差范围内 |
| 有序回归的 OR | 保留 2 位小数后一致 |
| 有序回归的 p 值和 CI | 略有差异（IV 的 p 为 0.067 与 0.069）。MATLAB 用期望信息矩阵计算标准误，Python 用观测信息矩阵。结论不变 |

手稿报告的是 Python 的结果。

**MATLAB 没有复算的内容：** 交叉验证、校准、Brier 评分、决策曲线、VIF、似然比检验和 AIC、样本量计算、其余敏感性分析、比例优势检验、样条、交互项、三分位分析，以及手稿中的图。

**独立性的限度：** 模型拟合是真正独立的（MATLAB 的 `fitglm`、`mnrfit` 与 statsmodels）。而 DeLong、bootstrap 和 NRI/IDI 的代码是从同一算法翻译过来的，所以算法层面的共同错误查不出来。这部分另外用独立写的代码做过复核，复核代码不在这个文件夹里。

## 7. 从原始数据重新生成脱敏数据（仅限持有原始文件的人）

一般不需要做这一步。

1. 把 `keep_eye.csv` 放到 `Data/` 文件夹中。
2. 在第 3 节的环境中，从本文件夹运行：

```bash
python Code/deidentify/make_deidentified_dataset.py
```

3. 运行 `shasum -a 256 -c MANIFEST.sha256`，确认 `Data/deidentified/pacd_iv_analysis_dataset.csv` 显示 `OK`。

程序应该输出 804 行、23 列，以及 8 条数据质量排除记录（诊断含问号 3 条，人工晶体编码矛盾 3 条，晶状体厚度异常 1 条，眼压异常 1 条）。脚本会删除姓名、身份证号、对侧眼测量值和诊断文字，加入排除原因，并打乱行序。

做完后请把原始文件移走，不要让它留在这个文件夹里，更不要转发或上传。

## 8. 数据说明

- 分析流程：804 人（每人一只研究眼）→ 排除数据质量问题 8 人 → 排除缺失值 12 人 → 分析 784 人（开角 565，PACS 198，PAC 14，PACG 7）。
- 变量定义见 `Data/deidentified/DATA_DICTIONARY.md`。
- 脱敏数据虽然不含姓名、身份证号和日期，但仍是个体水平数据。在伦理批准数据共享之前，只限项目组内部使用，不要转发或公开。

## 9. 测试环境

本指南的第 3、5、6、7 节，都在一份全新解压的副本上按上面的命令完整运行过（2026 年 11 月）：

| 项目 | 版本 |
|---|---|
| 系统 | macOS 15.6（Apple Silicon） |
| Python | 3.14.5 |
| 依赖包 | numpy 2.4.6、pandas 3.0.3、scipy 1.17.1、statsmodels 0.14.6、scikit-learn 1.8.0、patsy 1.0.2、matplotlib 3.10.9 |
| MATLAB | R2025b，Statistics and Machine Learning Toolbox |

**Windows 和 Linux 没有实际运行过。** 目前只确认了 Windows 上 Python 3.11–3.14 都能装到这些版本的依赖包。

所有随机过程都使用固定种子（Python `SEED = 2026`，MATLAB `rng(2026)`），所以重复运行结果相同。

## 10. 常见问题

**提示找不到 `python` 或 `py`。** Python 没有安装好，或者安装时没有加入 PATH。请重新安装，并勾选 "Add python.exe to PATH"。

**`pip install` 很慢或失败。** 在国内可以改用清华镜像：

```bash
python -m pip install -r Code/pipeline/requirements.txt -i https://pypi.tuna.tsinghua.edu.cn/simple
```

**提示没有匹配的版本（`No matching distribution`）。** 通常是 Python 版本不在 3.11–3.14 范围内。用 `python --version` 查看。

**`FileNotFoundError` 或 MATLAB 的 `fileNotFound`，提到 `pacd_iv_analysis_dataset.csv`。** 数据文件不在 `Data/deidentified/` 中。从公开代码库下载的副本不含这个文件，需要向通讯作者申请。

**Windows 上跑到最后报 `UnicodeEncodeError`。** 没有运行 `set PYTHONUTF8=1`。这个设置只对当前窗口有效，新开窗口要重新设置。

**PowerShell 提示无法运行激活脚本。** 请改用"命令提示符"（cmd）。

**`latexmk` 找不到。** 没有安装 LaTeX，或者 `latexmk` 不在 PATH 中。这一步是可选的，不影响复现分析结果。

**校验和显示 `FAILED`，但数字核对是 91/91。** 见第 3.3 节，多半是系统或版本不同造成的字节差异，分析结果不受影响。
