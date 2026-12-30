# Quantum readout notes · 量子读出的两个决策问题

**什么时候值得再测一次？什么时候值得等？** 这两个问题分别取决于信号是否保持不变，以及稍后得到的设备状态能否改变决策。

Independent, AI-assisted research notes with reproducible calculations. These working drafts have not been peer reviewed. The numbers below are model predictions or numerical checks. No new hardware measurements are reported.

| 问题 | 读者可以核对的结论 | 入口 |
|---|---|---|
| memory-flag-readout · 存储状态提示有多大价值？ | 在指定的对称误报模型下，标记错误率达到约 12.774% 后，即使仍能预测存活，也无法再改善最优判别率 | [中文稿](memory-flag-readout/memory-flag-readout_V2_zh.pdf) · [English](memory-flag-readout/memory-flag-readout_V2_en.pdf) · [复算](memory-flag-readout/README.md) |
| repeated-displacement-readout · 同一个随机位移能读几次？ | 每个事件最多访问 128 次时，两种固定探针方案达到目标的数值最小调用量分别为 445 和 65 | [English](repeated-displacement-readout/repeat_readout_boundaries_v2.pdf) · [中文导读与复算](repeated-displacement-readout/README.md) |

## Quick start

从仓库根目录运行。Python 3.9 或更高版本即可复算 memory-flag-readout，无需第三方库。The quick test runs memory-flag-readout only.

~~~sh
python3 test.py
~~~

Expected output includes the symmetric flag threshold (12.773958%) and the unequal-prior gain (0.435386 percentage points). These numbers belong to different examples. See [memory-flag-readout](memory-flag-readout/README.md).

复算两篇的模型与模拟。The pinned versions were tested on CPython 3.9.6, macOS arm64. Use Python 3.11 for a fresh environment with compatible wheels. The optical dataset is optional.

~~~sh
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r repeated-displacement-readout/code/requirements.txt
python test.py --full
~~~

To include Table 4, follow [the data instructions](repeated-displacement-readout/README.md) and pass the raw directory. The runner uses a temporary directory and compares generated CSVs with committed reference values. A skipped data check is printed explicitly. Do not run Python with optimization enabled.

## How to read the results

- **memory-flag-readout** asks whether a noisy memory-status flag improves a delayed binary decision after optimizing the early measurement. The threshold assumes equal axis priors, undistorted survival, maximally mixed replacement and a fixed symmetric reporting channel. It is not a hardware error budget.
- **repeated-displacement-readout** compares vacuum and squeezed homodyne receivers under shared latent draws, a common batch size and equal cost per call. It does not compare arbitrary quantum and classical strategies at equal energy.
- 数据与模型分开看。repeated-displacement-readout 的光学记录只用于检查相邻列能否当作同一事件的重读。memory-flag-readout 仅使用模型和模拟。

## Feedback

A counterexample, a different baseline, or a failed reproduction is useful. Include the note ID, section, model parameters, command, Python version and observed result. Please omit credentials and private device logs.

The manuscripts retain their V2 text. The repository guides add interpretation, related work and reproducibility checks. AI tools assisted drafting, analysis and verification. No open-source license is attached to this snapshot. External data remain with the cited providers.
